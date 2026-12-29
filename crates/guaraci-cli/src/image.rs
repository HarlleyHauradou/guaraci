//! Images of voxelised volumes, and `guaraci image info <file>`.

use clap::Subcommand;
use guaraci_core::problem::{activity_map_key, VoxelImage, VoxelImages};
use guaraci_core::vec3::Vec3;
use guaraci_image::{Format, Image};
use guaraci_input::config::{Placement, Shape};
use guaraci_input::{Config, Diagnostic};
use std::path::{Path, PathBuf};

#[derive(Subcommand)]
pub enum ImageCommand {
    /// Show the size, voxel spacing, orientation and value range of an image.
    Info {
        /// MetaImage (.mhd, .mha), NIfTI (.nii, .nii.gz) or DICOM file or directory.
        file: PathBuf,
        /// Format, when the file name does not tell (metaimage, nifti, dicom).
        #[arg(long)]
        format: Option<String>,
    },
}

pub fn run(cmd: ImageCommand) -> Result<(), ()> {
    match cmd {
        ImageCommand::Info { file, format } => {
            let format = match format.as_deref().map(Format::parse) {
                Some(None) => {
                    eprintln!("error: unknown format; use metaimage, nifti or dicom");
                    return Err(());
                }
                Some(f) => f,
                None => None,
            };
            let im = guaraci_image::read(&file, format).map_err(|e| eprintln!("error: {e}"))?;
            print!("{}", describe(&im));
            Ok(())
        }
    }
}

fn describe(im: &Image) -> String {
    let (lo, hi) = im.data.range();
    let size: Vec<String> = (0..3)
        .map(|a| format!("{:.2}", im.dims[a] as f64 * im.spacing[a] / 10.0))
        .collect();
    let axis = |d: [f64; 3]| {
        let names = [("R", "L"), ("A", "P"), ("I", "S")];
        let b = (0..3).max_by(|&x, &y| d[x].abs().total_cmp(&d[y].abs())).unwrap_or(0);
        let oblique = (d[b].abs() - 1.0).abs() > 1e-4;
        let to = if d[b] > 0.0 { names[b].1 } else { names[b].0 };
        if oblique {
            format!("({:.3}, {:.3}, {:.3}) oblique", d[0], d[1], d[2])
        } else {
            format!("towards {to}")
        }
    };
    let mut o = String::new();
    o += &format!("Size        {} × {} × {} voxels\n", im.dims[0], im.dims[1], im.dims[2]);
    o += &format!(
        "Voxel       {} × {} × {} mm\n",
        trim(im.spacing[0]),
        trim(im.spacing[1]),
        trim(im.spacing[2])
    );
    o += &format!("Extent      {} × {} × {} cm\n", size[0], size[1], size[2]);
    o += &format!(
        "Origin      [{}, {}, {}] mm (centre of the first voxel, LPS)\n",
        trim(im.origin[0]),
        trim(im.origin[1]),
        trim(im.origin[2])
    );
    for (a, name) in ["i", "j", "k"].iter().enumerate() {
        o += &format!("Axis {name}      {}\n", axis(im.direction[a]));
    }
    o += &format!("Values      {} to {} ({})\n", trim(lo), trim(hi), im.data.type_name());
    if let Some(u) = &im.units {
        o += &format!("Units       {u}\n");
    }
    o
}

fn trim(x: f64) -> String {
    let s = format!("{x:.4}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" {
        "0".into()
    } else {
        s.into()
    }
}

/// Read the image of every voxelised volume; paths are relative to the
/// folder of the input file.
pub fn load_voxels(c: &Config, input: &Path) -> Result<VoxelImages, Vec<Diagnostic>> {
    let base = input.parent().unwrap_or(Path::new("."));
    let mut out = VoxelImages::new();
    let mut errs = Vec::new();
    for v in &c.volumes {
        if let Shape::Phantom { name, .. } = &v.shape {
            match guaraci_data::library::load_phantom(&guaraci_data::library::data_dir(), &name.node) {
                Ok((_, ph)) => {
                    let spacing = Vec3::new(ph.spacing_mm[0], ph.spacing_mm[1], ph.spacing_mm[2]) * 0.1;
                    let size = Vec3::new(
                        ph.dims[0] as f64 * spacing.x,
                        ph.dims[1] as f64 * spacing.y,
                        ph.dims[2] as f64 * spacing.z,
                    );
                    out.insert(
                        v.name.node.clone(),
                        VoxelImage {
                            dims: ph.dims,
                            spacing,
                            values: Vec::new(),
                            // the phantom's own frame: the corner of its first voxel at the origin
                            center: size * 0.5,
                            phantom: Some(std::sync::Arc::new(ph)),
                        },
                    );
                }
                Err(e) => errs.push(Diagnostic::error(e.to_string()).at(name.span)),
            }
            continue;
        }
        let Shape::Voxels { image, format, .. } = &v.shape else {
            continue;
        };
        let path = base.join(&image.node);
        let format = format.as_ref().and_then(|f| Format::parse(&f.node));
        let read = guaraci_image::read(&path, format).and_then(|im| im.axis_aligned(&path));
        match read {
            Ok(im) => {
                out.insert(v.name.node.clone(), to_voxels(&im));
            }
            Err(e) => errs.push(Diagnostic::error(e.to_string()).at(image.span)),
        }
    }
    for s in &c.sources {
        let Placement::Map { image, format, .. } = &s.placement else {
            continue;
        };
        let path = base.join(&image.node);
        let format = format.as_ref().and_then(|f| Format::parse(&f.node));
        match guaraci_image::read(&path, format).and_then(|im| im.axis_aligned(&path)) {
            Ok(im) => {
                out.insert(activity_map_key(&s.name), to_voxels(&im));
            }
            Err(e) => errs.push(Diagnostic::error(e.to_string()).at(image.span)),
        }
    }
    if errs.is_empty() {
        Ok(out)
    } else {
        Err(errs)
    }
}

/// An axis-aligned image in Guaraci units (cm).
pub fn to_voxels(im: &Image) -> VoxelImage {
    let c = im.center();
    VoxelImage {
        dims: im.dims,
        spacing: Vec3::new(im.spacing[0], im.spacing[1], im.spacing[2]) * 0.1,
        values: im.data.to_f32(),
        center: Vec3::new(c[0], c[1], c[2]) * 0.1,
        phantom: None,
    }
}
