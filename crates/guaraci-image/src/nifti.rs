//! NIfTI-1: a 348-byte header followed by the voxels (`.nii`, gzipped as
//! `.nii.gz`), or a `.hdr`/`.img` pair.
//!
//! The voxel-to-world mapping comes from the sform matrix when its code is
//! set, else from the quaternion (qform), else from the voxel sizes alone.
//! NIfTI world coordinates are RAS; they are turned into LPS (x and y change
//! sign) like the other formats.

use crate::metaimage::{decode_raw, encode, Kind};
use crate::{Data, Image, ImageError, Result};
use flate2::read::GzDecoder;
use flate2::write::GzEncoder;
use std::io::{Read, Write};
use std::path::Path;

const HEADER: usize = 348;

fn read_bytes(path: &Path) -> Result<Vec<u8>> {
    let raw = std::fs::read(path).map_err(|e| ImageError::io(path, e))?;
    if raw.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        GzDecoder::new(&raw[..])
            .read_to_end(&mut out)
            .map_err(|e| ImageError::format(path, format!("gzip: {e}")))?;
        Ok(out)
    } else {
        Ok(raw)
    }
}

/// Read a NIfTI-1 image.
pub fn read(path: &Path) -> Result<Image> {
    let bytes = read_bytes(path)?;
    if bytes.len() < HEADER {
        return Err(ImageError::format(path, "file too short for a NIfTI-1 header"));
    }
    let size_le = i32::from_le_bytes(bytes[0..4].try_into().unwrap());
    let msb = match size_le {
        348 => false,
        _ if i32::from_be_bytes(bytes[0..4].try_into().unwrap()) == 348 => true,
        _ if size_le == 540 || i32::from_be_bytes(bytes[0..4].try_into().unwrap()) == 540 => {
            return Err(ImageError::format(
                path,
                "NIfTI-2 is not supported; save the image as NIfTI-1",
            ));
        }
        _ => return Err(ImageError::format(path, "not a NIfTI-1 file")),
    };
    let h = &bytes[..HEADER];
    let i16_at = |o: usize| {
        let a: [u8; 2] = h[o..o + 2].try_into().unwrap();
        if msb {
            i16::from_be_bytes(a)
        } else {
            i16::from_le_bytes(a)
        }
    };
    let f32_at = |o: usize| {
        let a: [u8; 4] = h[o..o + 4].try_into().unwrap();
        (if msb {
            f32::from_be_bytes(a)
        } else {
            f32::from_le_bytes(a)
        }) as f64
    };
    let magic = &h[344..348];
    let single = match magic {
        b"n+1\0" => true,
        b"ni1\0" => false,
        _ => {
            return Err(ImageError::format(
                path,
                "bad NIfTI-1 magic (ANALYZE 7.5 files are not supported)",
            ))
        }
    };
    let ndim = i16_at(40);
    if !(1..=7).contains(&ndim) {
        return Err(ImageError::format(path, format!("bad number of dimensions {ndim}")));
    }
    let dim: Vec<usize> = (1..=7).map(|k| i16_at(40 + 2 * k).max(1) as usize).collect();
    if (ndim as usize) > 3 && dim[3..ndim as usize].iter().any(|&d| d > 1) {
        return Err(ImageError::format(
            path,
            "4D images (time series, vectors) are not supported",
        ));
    }
    let dims = [
        dim[0],
        if ndim >= 2 { dim[1] } else { 1 },
        if ndim >= 3 { dim[2] } else { 1 },
    ];
    let kind = match i16_at(70) {
        2 => Kind::U8,
        4 => Kind::I16,
        8 => Kind::I32,
        16 => Kind::F32,
        64 => Kind::F64,
        256 => Kind::I8,
        512 => Kind::U16,
        768 => Kind::U32,
        t => {
            return Err(ImageError::format(
                path,
                format!("NIfTI data type {t} is not supported"),
            ))
        }
    };
    let size = match kind {
        Kind::U8 | Kind::I8 => 1,
        Kind::U16 | Kind::I16 => 2,
        Kind::U32 | Kind::I32 | Kind::F32 => 4,
        Kind::F64 => 8,
    };
    let pixdim: Vec<f64> = (0..8).map(|k| f32_at(76 + 4 * k)).collect();
    let vox_offset = f32_at(108).max(0.0) as usize;
    let (slope, inter) = (f32_at(112), f32_at(116));
    let qform_code = i16_at(252);
    let sform_code = i16_at(254);

    let n = dims[0] * dims[1] * dims[2];
    let data_bytes = if single {
        bytes
            .get(vox_offset.max(HEADER)..)
            .ok_or_else(|| ImageError::format(path, "vox_offset beyond the end of the file"))?
            .to_vec()
    } else {
        let img = img_path(path);
        read_bytes(&img)?
    };
    if data_bytes.len() < n * size {
        return Err(ImageError::format(
            path,
            format!("{} bytes of voxel data, {} expected", data_bytes.len(), n * size),
        ));
    }
    let mut data = decode_raw(kind, &data_bytes[..n * size], msb);
    if slope != 0.0 && slope.is_finite() && (slope != 1.0 || inter != 0.0) {
        let v = data.to_f32();
        data = Data::F32(v.iter().map(|&x| (x as f64 * slope + inter) as f32).collect());
    }

    // voxel → RAS world: columns of `m` are the index axes (mm per voxel)
    let mut m = [[0.0f64; 3]; 3];
    let mut offset = [0.0f64; 3];
    if sform_code > 0 {
        for (r, base) in [280usize, 296, 312].into_iter().enumerate() {
            for c in 0..3 {
                m[r][c] = f32_at(base + 4 * c);
            }
            offset[r] = f32_at(base + 12);
        }
    } else if qform_code > 0 {
        let (b, c, d) = (f32_at(256), f32_at(260), f32_at(264));
        let a = (1.0 - (b * b + c * c + d * d)).max(0.0).sqrt();
        let r = [
            [
                a * a + b * b - c * c - d * d,
                2.0 * (b * c - a * d),
                2.0 * (b * d + a * c),
            ],
            [
                2.0 * (b * c + a * d),
                a * a + c * c - b * b - d * d,
                2.0 * (c * d - a * b),
            ],
            [
                2.0 * (b * d - a * c),
                2.0 * (c * d + a * b),
                a * a + d * d - c * c - b * b,
            ],
        ];
        let qfac = if pixdim[0] < 0.0 { -1.0 } else { 1.0 };
        let sp = [pixdim[1].abs(), pixdim[2].abs(), pixdim[3].abs() * qfac];
        for (row, rr) in m.iter_mut().zip(r) {
            for c in 0..3 {
                row[c] = rr[c] * sp[c];
            }
        }
        offset = [f32_at(268), f32_at(272), f32_at(276)];
    } else {
        for (c, row) in m.iter_mut().enumerate() {
            row[c] = pixdim[c + 1].abs().max(f64::MIN_POSITIVE);
        }
    }
    let mut spacing = [0.0; 3];
    let mut direction = [[0.0; 3]; 3];
    for c in 0..3 {
        let col = [m[0][c], m[1][c], m[2][c]];
        let norm = (col[0] * col[0] + col[1] * col[1] + col[2] * col[2]).sqrt();
        if norm <= 0.0 {
            return Err(ImageError::format(path, "singular orientation matrix"));
        }
        spacing[c] = norm;
        // RAS → LPS
        direction[c] = [-col[0] / norm, -col[1] / norm, col[2] / norm];
    }
    let origin = [-offset[0], -offset[1], offset[2]];
    Ok(Image {
        dims,
        spacing,
        origin,
        direction,
        data,
        units: None,
    })
}

fn img_path(path: &Path) -> std::path::PathBuf {
    let s = path.to_string_lossy();
    if let Some(stem) = s.strip_suffix(".hdr.gz") {
        return format!("{stem}.img.gz").into();
    }
    path.with_extension("img")
}

/// Write a single-file NIfTI-1 image (`.nii`, or gzipped when the name ends
/// in `.gz`), with the orientation in the sform and qform.
pub fn write(path: &Path, image: &Image) -> Result<()> {
    let mut h = vec![0u8; HEADER + 4];
    let put_i16 = |h: &mut [u8], o: usize, v: i16| h[o..o + 2].copy_from_slice(&v.to_le_bytes());
    let put_f32 = |h: &mut [u8], o: usize, v: f64| h[o..o + 4].copy_from_slice(&(v as f32).to_le_bytes());
    h[0..4].copy_from_slice(&348i32.to_le_bytes());
    put_i16(&mut h, 40, 3);
    for a in 0..3 {
        put_i16(&mut h, 42 + 2 * a, image.dims[a] as i16);
    }
    for k in 3..7 {
        put_i16(&mut h, 42 + 2 * k, 1);
    }
    let (code, bitpix) = match &image.data {
        Data::U8(_) => (2, 8),
        Data::I16(_) => (4, 16),
        Data::I32(_) => (8, 32),
        Data::F32(_) => (16, 32),
        Data::F64(_) => (64, 64),
        Data::I8(_) => (256, 8),
        Data::U16(_) => (512, 16),
        Data::U32(_) => (768, 32),
    };
    put_i16(&mut h, 70, code);
    put_i16(&mut h, 72, bitpix);
    put_f32(&mut h, 76, 1.0);
    for a in 0..3 {
        put_f32(&mut h, 80 + 4 * a, image.spacing[a]);
    }
    put_f32(&mut h, 108, (HEADER + 4) as f64);
    put_f32(&mut h, 112, 1.0);
    h[123] = 2; // xyzt_units: mm
    put_i16(&mut h, 252, 1);
    put_i16(&mut h, 254, 1);
    // LPS → RAS rows of the voxel-to-world matrix
    let sign = [-1.0, -1.0, 1.0];
    for (r, base) in [280usize, 296, 312].into_iter().enumerate() {
        for c in 0..3 {
            put_f32(&mut h, base + 4 * c, sign[r] * image.direction[c][r] * image.spacing[c]);
        }
        put_f32(&mut h, base + 12, sign[r] * image.origin[r]);
    }
    // qform from the same rotation (proper rotations only; else qfac = −1)
    let mut rot = [[0.0f64; 3]; 3];
    for r in 0..3 {
        for c in 0..3 {
            rot[r][c] = sign[r] * image.direction[c][r];
        }
    }
    let det = rot[0][0] * (rot[1][1] * rot[2][2] - rot[1][2] * rot[2][1])
        - rot[0][1] * (rot[1][0] * rot[2][2] - rot[1][2] * rot[2][0])
        + rot[0][2] * (rot[1][0] * rot[2][1] - rot[1][1] * rot[2][0]);
    let qfac = if det < 0.0 { -1.0 } else { 1.0 };
    if qfac < 0.0 {
        for row in &mut rot {
            row[2] = -row[2];
        }
    }
    put_f32(&mut h, 76, qfac);
    let a = 0.5 * (1.0 + rot[0][0] + rot[1][1] + rot[2][2]).max(0.0).sqrt();
    let (b, c, d) = if a > 1e-3 {
        (
            0.25 * (rot[2][1] - rot[1][2]) / a,
            0.25 * (rot[0][2] - rot[2][0]) / a,
            0.25 * (rot[1][0] - rot[0][1]) / a,
        )
    } else {
        // 180° rotations
        let b = 0.5 * (1.0 + rot[0][0] - rot[1][1] - rot[2][2]).max(0.0).sqrt();
        let c = 0.5 * (1.0 - rot[0][0] + rot[1][1] - rot[2][2]).max(0.0).sqrt();
        let d = 0.5 * (1.0 - rot[0][0] - rot[1][1] + rot[2][2]).max(0.0).sqrt();
        (b, c.copysign(rot[0][1] + rot[1][0]), d.copysign(rot[0][2] + rot[2][0]))
    };
    put_f32(&mut h, 256, b);
    put_f32(&mut h, 260, c);
    put_f32(&mut h, 264, d);
    for r in 0..3 {
        put_f32(&mut h, 268 + 4 * r, sign[r] * image.origin[r]);
    }
    h[344..348].copy_from_slice(b"n+1\0");
    h.extend_from_slice(&encode(&image.data));
    let gz = path.to_string_lossy().to_ascii_lowercase().ends_with(".gz");
    let out = if gz {
        let mut e = GzEncoder::new(Vec::new(), flate2::Compression::default());
        e.write_all(&h)
            .and_then(|_| e.finish())
            .map_err(|e| ImageError::io(path, e))?
    } else {
        h
    };
    std::fs::write(path, out).map_err(|e| ImageError::io(path, e))
}
