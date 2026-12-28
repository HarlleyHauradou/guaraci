//! Medical image formats for Guaraci: MetaImage (`.mhd`/`.raw`, `.mha`),
//! NIfTI-1 (`.nii`, `.nii.gz`, `.hdr`/`.img`) and DICOM series.
//!
//! Every reader returns an [`Image`] in the patient frame used by DICOM and
//! ITK (LPS: x towards the patient's left, y towards the back, z towards the
//! head), in millimetres. [`Image::axis_aligned`] then reorders the voxels
//! so that the index axes run along +x, +y and +z, which is what the
//! voxelised geometry of Guaraci needs.

// the orientation code reads better with explicit axis indices
#![allow(clippy::needless_range_loop)]

pub mod dicom;
pub mod metaimage;
pub mod nifti;

use std::path::{Path, PathBuf};

#[derive(Debug, thiserror::Error)]
pub enum ImageError {
    #[error("{path}: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("{path}: {message}")]
    Format { path: PathBuf, message: String },
}

impl ImageError {
    pub(crate) fn format(path: &Path, message: impl Into<String>) -> ImageError {
        ImageError::Format {
            path: path.to_path_buf(),
            message: message.into(),
        }
    }
    pub(crate) fn io(path: &Path, source: std::io::Error) -> ImageError {
        ImageError::Io {
            path: path.to_path_buf(),
            source,
        }
    }
}

pub type Result<T> = std::result::Result<T, ImageError>;

/// Voxel values in the type they were stored with.
#[derive(Debug, Clone, PartialEq)]
pub enum Data {
    U8(Vec<u8>),
    I8(Vec<i8>),
    U16(Vec<u16>),
    I16(Vec<i16>),
    U32(Vec<u32>),
    I32(Vec<i32>),
    F32(Vec<f32>),
    F64(Vec<f64>),
}

macro_rules! each {
    ($d:expr, $v:ident => $e:expr) => {
        match $d {
            Data::U8($v) => $e,
            Data::I8($v) => $e,
            Data::U16($v) => $e,
            Data::I16($v) => $e,
            Data::U32($v) => $e,
            Data::I32($v) => $e,
            Data::F32($v) => $e,
            Data::F64($v) => $e,
        }
    };
}

impl Data {
    pub fn len(&self) -> usize {
        each!(self, v => v.len())
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    #[allow(clippy::unnecessary_cast)] // the F64 arm of the macro
    pub fn get(&self, i: usize) -> f64 {
        each!(self, v => v[i] as f64)
    }

    #[allow(clippy::unnecessary_cast)] // the F32 arm of the macro
    pub fn to_f32(&self) -> Vec<f32> {
        each!(self, v => v.iter().map(|&x| x as f32).collect())
    }

    /// Name of the stored type, for messages.
    pub fn type_name(&self) -> &'static str {
        match self {
            Data::U8(_) => "unsigned 8-bit",
            Data::I8(_) => "signed 8-bit",
            Data::U16(_) => "unsigned 16-bit",
            Data::I16(_) => "signed 16-bit",
            Data::U32(_) => "unsigned 32-bit",
            Data::I32(_) => "signed 32-bit",
            Data::F32(_) => "32-bit float",
            Data::F64(_) => "64-bit float",
        }
    }

    /// Integer types only (label maps must be stored as integers).
    pub fn is_integer(&self) -> bool {
        !matches!(self, Data::F32(_) | Data::F64(_))
    }

    /// The values at `order[i]`, for every i.
    fn gather(&self, order: &[usize]) -> Data {
        macro_rules! g {
            ($v:expr, $t:ident) => {
                Data::$t(order.iter().map(|&i| $v[i]).collect())
            };
        }
        match self {
            Data::U8(v) => g!(v, U8),
            Data::I8(v) => g!(v, I8),
            Data::U16(v) => g!(v, U16),
            Data::I16(v) => g!(v, I16),
            Data::U32(v) => g!(v, U32),
            Data::I32(v) => g!(v, I32),
            Data::F32(v) => g!(v, F32),
            Data::F64(v) => g!(v, F64),
        }
    }

    /// Smallest and largest values.
    pub fn range(&self) -> (f64, f64) {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for i in 0..self.len() {
            let x = self.get(i);
            if x < lo {
                lo = x;
            }
            if x > hi {
                hi = x;
            }
        }
        (lo, hi)
    }
}

/// A 3D image in the LPS patient frame, in millimetres.
#[derive(Debug, Clone, PartialEq)]
pub struct Image {
    pub dims: [usize; 3],
    /// Voxel size along each index axis, mm.
    pub spacing: [f64; 3],
    /// Centre of the first voxel, mm (LPS).
    pub origin: [f64; 3],
    /// `direction[a]`: unit vector (LPS) along which index `a` grows.
    pub direction: [[f64; 3]; 3],
    /// Values, index 0 fastest.
    pub data: Data,
    /// What the values mean, when the file says (e.g. `HU`, `BQML`).
    pub units: Option<String>,
}

/// The file formats.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    MetaImage,
    Nifti,
    Dicom,
}

impl Format {
    pub fn name(self) -> &'static str {
        match self {
            Format::MetaImage => "MetaImage",
            Format::Nifti => "NIfTI-1",
            Format::Dicom => "DICOM",
        }
    }

    /// The format by name (`metaimage`, `mhd`, `nifti`, `dicom`...).
    pub fn parse(name: &str) -> Option<Format> {
        match name.to_ascii_lowercase().as_str() {
            "metaimage" | "mhd" | "mha" => Some(Format::MetaImage),
            "nifti" | "nii" => Some(Format::Nifti),
            "dicom" | "dcm" => Some(Format::Dicom),
            _ => None,
        }
    }

    /// The format from the file name; directories are DICOM series.
    pub fn guess(path: &Path) -> Option<Format> {
        if path.is_dir() {
            return Some(Format::Dicom);
        }
        let name = path.file_name()?.to_string_lossy().to_ascii_lowercase();
        if name.ends_with(".mhd") || name.ends_with(".mha") {
            Some(Format::MetaImage)
        } else if name.ends_with(".nii") || name.ends_with(".nii.gz") || name.ends_with(".hdr") {
            Some(Format::Nifti)
        } else if name.ends_with(".dcm") || name.ends_with(".ima") {
            Some(Format::Dicom)
        } else {
            None
        }
    }
}

/// Read an image; the format comes from `format` or else from the file name.
pub fn read(path: &Path, format: Option<Format>) -> Result<Image> {
    let format = format
        .or_else(|| Format::guess(path))
        .ok_or_else(|| ImageError::format(path, "unknown image format; give `format` (metaimage, nifti or dicom)"))?;
    match format {
        Format::MetaImage => metaimage::read(path),
        Format::Nifti => nifti::read(path),
        Format::Dicom => dicom::read(path),
    }
}

impl Image {
    pub fn len(&self) -> usize {
        self.dims.iter().product()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Whether every index axis runs along +x, +y and +z.
    pub fn is_identity(&self) -> bool {
        (0..3).all(|a| (0..3).all(|b| (self.direction[a][b] - f64::from(u8::from(a == b))).abs() < 1e-6))
    }

    /// The same image with its voxels reordered so that the index axes run
    /// along +x, +y and +z (permutations and flips only). Oblique images
    /// are an error: resample them first.
    pub fn axis_aligned(self, path: &Path) -> Result<Image> {
        if self.is_identity() {
            return Ok(self);
        }
        // the world axis and sign of each index axis
        let mut world_of = [0usize; 3];
        let mut flip = [false; 3];
        for a in 0..3 {
            let d = self.direction[a];
            let b = (0..3).max_by(|&x, &y| d[x].abs().total_cmp(&d[y].abs())).unwrap_or(0);
            if (d[b].abs() - 1.0).abs() > 1e-4 {
                return Err(ImageError::format(
                    path,
                    format!(
                        "oblique orientation ({:.4} {:.4} {:.4}) is not supported; resample the image to the patient axes",
                        d[0], d[1], d[2]
                    ),
                ));
            }
            world_of[a] = b;
            flip[a] = d[b] < 0.0;
        }
        if world_of[0] == world_of[1] || world_of[1] == world_of[2] || world_of[0] == world_of[2] {
            return Err(ImageError::format(path, "degenerate orientation matrix"));
        }
        // index axis feeding each world axis
        let mut axis_of = [0usize; 3];
        for a in 0..3 {
            axis_of[world_of[a]] = a;
        }
        let new_dims = [self.dims[axis_of[0]], self.dims[axis_of[1]], self.dims[axis_of[2]]];
        let new_spacing = [
            self.spacing[axis_of[0]],
            self.spacing[axis_of[1]],
            self.spacing[axis_of[2]],
        ];
        // the new first voxel is the old voxel at the low end of every world axis
        let mut corner = self.origin;
        for a in 0..3 {
            if flip[a] {
                let len = (self.dims[a] - 1) as f64 * self.spacing[a];
                for (b, c) in corner.iter_mut().enumerate() {
                    *c += self.direction[a][b] * len;
                }
            }
        }
        let [nx, ny, nz] = new_dims;
        let (ox, oy) = (self.dims[0], self.dims[1]);
        let mut order = Vec::with_capacity(self.len());
        for z in 0..nz {
            for y in 0..ny {
                for x in 0..nx {
                    let w = [x, y, z];
                    let mut idx = [0usize; 3];
                    for a in 0..3 {
                        let v = w[world_of[a]];
                        idx[a] = if flip[a] { self.dims[a] - 1 - v } else { v };
                    }
                    order.push(idx[0] + ox * (idx[1] + oy * idx[2]));
                }
            }
        }
        Ok(Image {
            dims: new_dims,
            spacing: new_spacing,
            origin: corner,
            direction: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            data: self.data.gather(&order),
            units: self.units,
        })
    }

    /// Centre of the image box, mm.
    pub fn center(&self) -> [f64; 3] {
        let mut c = self.origin;
        for a in 0..3 {
            let half = (self.dims[a] - 1) as f64 * self.spacing[a] * 0.5;
            for (b, x) in c.iter_mut().enumerate() {
                *x += self.direction[a][b] * half;
            }
        }
        c
    }
}

#[cfg(test)]
mod tests;
