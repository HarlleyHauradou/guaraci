//! DICOM series: CT (values in HU from the rescale slope and intercept),
//! PET (in the units of the `Units` attribute, usually Bq/mL) and NM/SPECT.
//!
//! A directory, or one file of a series (its siblings with the same series
//! UID are read too), gives a series of single-frame slices sorted along
//! the slice normal; a multi-frame NM file is read on its own. Only
//! uncompressed transfer syntaxes are read: compressed files can be
//! converted first (e.g. `gdcmconv --raw` or `dcmdjpeg`).

use crate::{Data, Image, ImageError, Result};
use dicom_dictionary_std::tags;
use dicom_object::{open_file, DefaultDicomObject, InMemDicomObject};
use std::path::{Path, PathBuf};

type Tag = dicom_core::Tag;

fn text(obj: &InMemDicomObject, tag: Tag) -> Option<String> {
    let e = obj.element_opt(tag).ok()??;
    e.to_str()
        .ok()
        .map(|s| s.trim_matches(|c: char| c == '\0' || c.is_whitespace()).to_string())
}

fn floats(obj: &InMemDicomObject, tag: Tag) -> Option<Vec<f64>> {
    obj.element_opt(tag).ok()??.to_multi_float64().ok()
}

fn float(obj: &InMemDicomObject, tag: Tag) -> Option<f64> {
    floats(obj, tag).and_then(|v| v.first().copied())
}

fn int(obj: &InMemDicomObject, tag: Tag) -> Option<i64> {
    obj.element_opt(tag).ok()??.to_int::<i64>().ok()
}

/// One single-frame slice, or one multi-frame file.
struct Slice {
    file: PathBuf,
    obj: DefaultDicomObject,
    series: String,
}

fn is_dicom_image(obj: &DefaultDicomObject) -> bool {
    obj.element_opt(tags::PIXEL_DATA).ok().flatten().is_some()
}

fn open(file: &Path) -> Option<Slice> {
    let obj = open_file(file).ok()?;
    if !is_dicom_image(&obj) {
        return None;
    }
    let series = text(&obj, tags::SERIES_INSTANCE_UID).unwrap_or_default();
    Some(Slice {
        file: file.to_path_buf(),
        obj,
        series,
    })
}

fn files_in(dir: &Path) -> Result<Vec<PathBuf>> {
    let mut out = Vec::new();
    for entry in std::fs::read_dir(dir).map_err(|e| ImageError::io(dir, e))? {
        let p = entry.map_err(|e| ImageError::io(dir, e))?.path();
        if p.is_file() {
            out.push(p);
        }
    }
    out.sort();
    Ok(out)
}

/// Read a DICOM series from a directory or from one of its files.
pub fn read(path: &Path) -> Result<Image> {
    let mut slices: Vec<Slice> = if path.is_dir() {
        let all: Vec<Slice> = files_in(path)?.iter().filter_map(|f| open(f)).collect();
        if all.is_empty() {
            return Err(ImageError::format(path, "no DICOM images in the directory"));
        }
        let first = all[0].series.clone();
        if all.iter().any(|s| s.series != first) {
            let mut series: Vec<(String, usize, String)> = Vec::new();
            for s in &all {
                match series.iter_mut().find(|x| x.0 == s.series) {
                    Some(x) => x.1 += 1,
                    None => series.push((
                        s.series.clone(),
                        1,
                        text(&s.obj, tags::SERIES_DESCRIPTION).unwrap_or_default(),
                    )),
                }
            }
            let list: Vec<String> = series
                .iter()
                .map(|(uid, n, d)| format!("{uid} ({n} files) {d}"))
                .collect();
            return Err(ImageError::format(
                path,
                format!(
                    "the directory holds several series; give one file of the series or move each to its own directory: {}",
                    list.join("; ")
                ),
            ));
        }
        all
    } else {
        let one = open(path).ok_or_else(|| ImageError::format(path, "not a DICOM image"))?;
        let frames = int(&one.obj, tags::NUMBER_OF_FRAMES).unwrap_or(1);
        if frames > 1 {
            vec![one]
        } else {
            let dir = path.parent().unwrap_or(Path::new("."));
            let series = one.series.clone();
            let mut all: Vec<Slice> = files_in(dir)?
                .iter()
                .filter(|f| f.as_path() != path)
                .filter_map(|f| open(f))
                .filter(|s| s.series == series)
                .collect();
            all.push(one);
            all
        }
    };

    let first = &slices[0].obj;
    if int(first, tags::SAMPLES_PER_PIXEL).unwrap_or(1) != 1 {
        return Err(ImageError::format(path, "colour images are not supported"));
    }
    if first
        .element_opt(tags::PER_FRAME_FUNCTIONAL_GROUPS_SEQUENCE)
        .ok()
        .flatten()
        .is_some()
    {
        return Err(ImageError::format(
            path,
            "enhanced multi-frame DICOM is not supported; export the series as single-frame slices",
        ));
    }
    let modality = text(first, tags::MODALITY).unwrap_or_default();
    let units = match modality.as_str() {
        "CT" => Some("HU".to_string()),
        "PT" => text(first, tags::UNITS),
        _ => None,
    };
    let frames = int(first, tags::NUMBER_OF_FRAMES).unwrap_or(1).max(1) as usize;
    if frames > 1 && slices.len() > 1 {
        return Err(ImageError::format(
            path,
            "a series of multi-frame files is not supported",
        ));
    }
    let rows = int(first, tags::ROWS).ok_or_else(|| ImageError::format(path, "no Rows"))? as usize;
    let cols = int(first, tags::COLUMNS).ok_or_else(|| ImageError::format(path, "no Columns"))? as usize;
    let ps = floats(first, tags::PIXEL_SPACING).unwrap_or_else(|| vec![1.0, 1.0]);
    if ps.len() < 2 {
        return Err(ImageError::format(path, "bad PixelSpacing"));
    }

    // multi-frame NM: geometry in the detector information sequence
    let geometry_of = |obj: &InMemDicomObject| -> Option<(Vec<f64>, Vec<f64>)> {
        if let (Some(p), Some(o)) = (
            floats(obj, tags::IMAGE_POSITION_PATIENT),
            floats(obj, tags::IMAGE_ORIENTATION_PATIENT),
        ) {
            return Some((p, o));
        }
        let det = obj.element_opt(tags::DETECTOR_INFORMATION_SEQUENCE).ok()??;
        let item = det.items()?.first()?;
        Some((
            floats(item, tags::IMAGE_POSITION_PATIENT)?,
            floats(item, tags::IMAGE_ORIENTATION_PATIENT)?,
        ))
    };
    let (pos0, iop) = geometry_of(first)
        .ok_or_else(|| ImageError::format(path, "no ImagePositionPatient / ImageOrientationPatient"))?;
    if iop.len() != 6 || pos0.len() != 3 {
        return Err(ImageError::format(
            path,
            "bad ImageOrientationPatient or ImagePositionPatient",
        ));
    }
    let row_dir = [iop[0], iop[1], iop[2]];
    let col_dir = [iop[3], iop[4], iop[5]];
    let normal = [
        row_dir[1] * col_dir[2] - row_dir[2] * col_dir[1],
        row_dir[2] * col_dir[0] - row_dir[0] * col_dir[2],
        row_dir[0] * col_dir[1] - row_dir[1] * col_dir[0],
    ];
    let dot = |a: &[f64], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

    let (origin, slice_spacing, nz) = if frames > 1 {
        let dz = float(first, tags::SPACING_BETWEEN_SLICES)
            .or_else(|| float(first, tags::SLICE_THICKNESS))
            .ok_or_else(|| ImageError::format(path, "no SpacingBetweenSlices for the frames"))?;
        ([pos0[0], pos0[1], pos0[2]], dz.abs(), frames)
    } else {
        let mut keyed: Vec<(f64, Vec<f64>)> = Vec::with_capacity(slices.len());
        for s in &slices {
            let (p, o) = geometry_of(&s.obj).ok_or_else(|| ImageError::format(&s.file, "no ImagePositionPatient"))?;
            if o.iter().zip(&iop).any(|(a, b)| (a - b).abs() > 1e-4) {
                return Err(ImageError::format(&s.file, "slices with different orientations"));
            }
            if int(&s.obj, tags::ROWS) != Some(rows as i64) || int(&s.obj, tags::COLUMNS) != Some(cols as i64) {
                return Err(ImageError::format(&s.file, "slices of different sizes"));
            }
            keyed.push((dot(&p, &normal), p));
        }
        let mut idx: Vec<usize> = (0..slices.len()).collect();
        idx.sort_by(|&a, &b| keyed[a].0.total_cmp(&keyed[b].0));
        let n = idx.len();
        let dz = if n > 1 {
            keyed[idx[1]].0 - keyed[idx[0]].0
        } else {
            float(first, tags::SLICE_THICKNESS).unwrap_or(1.0)
        };
        if n > 1 && dz <= 1e-6 {
            return Err(ImageError::format(path, "two slices at the same position"));
        }
        for w in idx.windows(2) {
            let d = keyed[w[1]].0 - keyed[w[0]].0;
            if (d - dz).abs() > 0.01 * dz.max(0.01) {
                return Err(ImageError::format(
                    path,
                    format!(
                        "the slice spacing is not uniform ({dz:.3} mm and {d:.3} mm); resample the series to a regular grid"
                    ),
                ));
            }
            // the offset between slices must be along the normal (no gantry tilt)
            let off: Vec<f64> = (0..3).map(|a| keyed[w[1]].1[a] - keyed[w[0]].1[a]).collect();
            let along = dot(&off, &normal);
            let perp = (off.iter().map(|x| x * x).sum::<f64>() - along * along).max(0.0).sqrt();
            if perp > 0.01 * dz.max(0.01) {
                return Err(ImageError::format(
                    path,
                    "the slices are shifted sideways (gantry tilt); resample the series to a regular grid",
                ));
            }
        }
        let p0 = &keyed[idx[0]].1;
        // reorder the slices
        let mut ordered = Vec::with_capacity(n);
        let mut taken: Vec<Option<Slice>> = slices.drain(..).map(Some).collect();
        for &i in &idx {
            ordered.push(taken[i].take().unwrap());
        }
        slices = ordered;
        ([p0[0], p0[1], p0[2]], dz, n)
    };

    // voxels, rescaled slice by slice
    let per_frame = rows * cols;
    let mut values: Vec<f32> = Vec::with_capacity(per_frame * nz);
    for s in &slices {
        let obj = &s.obj;
        let ts = obj.meta().transfer_syntax().trim_end_matches('\0');
        if ts == "1.2.840.10008.1.2.2" {
            return Err(ImageError::format(&s.file, "explicit VR big endian is not supported"));
        }
        let pixel = obj
            .element(tags::PIXEL_DATA)
            .map_err(|e| ImageError::format(&s.file, e.to_string()))?;
        if pixel.fragments().is_some() {
            return Err(ImageError::format(
                &s.file,
                format!("compressed pixel data (transfer syntax {ts}) is not supported; decompress the files first (e.g. gdcmconv --raw)"),
            ));
        }
        let bytes = pixel
            .to_bytes()
            .map_err(|e| ImageError::format(&s.file, e.to_string()))?;
        let bits = int(obj, tags::BITS_ALLOCATED).unwrap_or(16);
        let signed = int(obj, tags::PIXEL_REPRESENTATION).unwrap_or(0) == 1;
        let slope = float(obj, tags::RESCALE_SLOPE).unwrap_or(1.0);
        let inter = float(obj, tags::RESCALE_INTERCEPT).unwrap_or(0.0);
        let n = per_frame * frames;
        let raw: Vec<f64> = match (bits, signed) {
            (8, false) => bytes.iter().take(n).map(|&b| b as f64).collect(),
            (8, true) => bytes.iter().take(n).map(|&b| b as i8 as f64).collect(),
            (16, false) => bytes
                .chunks_exact(2)
                .take(n)
                .map(|c| u16::from_le_bytes([c[0], c[1]]) as f64)
                .collect(),
            (16, true) => bytes
                .chunks_exact(2)
                .take(n)
                .map(|c| i16::from_le_bytes([c[0], c[1]]) as f64)
                .collect(),
            (32, false) => bytes
                .chunks_exact(4)
                .take(n)
                .map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]]) as f64)
                .collect(),
            (32, true) => bytes
                .chunks_exact(4)
                .take(n)
                .map(|c| i32::from_le_bytes([c[0], c[1], c[2], c[3]]) as f64)
                .collect(),
            _ => {
                return Err(ImageError::format(
                    &s.file,
                    format!("{bits}-bit pixels are not supported"),
                ))
            }
        };
        if raw.len() < n {
            return Err(ImageError::format(&s.file, "pixel data shorter than the image"));
        }
        values.extend(raw.iter().map(|&v| (v * slope + inter) as f32));
    }
    Ok(Image {
        dims: [cols, rows, nz],
        spacing: [ps[1], ps[0], slice_spacing],
        origin,
        direction: [row_dir, col_dir, normal],
        data: Data::F32(values),
        units,
    })
}
