use super::*;
use std::io::Write;

fn tmp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("guaraci-image-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A 4 × 3 × 2 image whose value is its own flat index.
fn ramp() -> Image {
    Image {
        dims: [4, 3, 2],
        spacing: [1.5, 2.0, 3.0],
        origin: [-10.0, 5.0, 7.5],
        direction: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        data: Data::I16((0..24).collect()),
        units: None,
    }
}

#[test]
fn metaimage_round_trip() {
    let dir = tmp("mhd");
    for name in ["a.mhd", "b.mha"] {
        let p = dir.join(name);
        metaimage::write(&p, &ramp()).unwrap();
        let back = read(&p, None).unwrap();
        assert_eq!(back, ramp(), "{name}");
    }
    // big-endian, compressed, written by hand
    let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
    for v in [1.0f32, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0] {
        z.write_all(&v.to_be_bytes()).unwrap();
    }
    let body = z.finish().unwrap();
    let mut file = b"NDims = 3\nDimSize = 2 2 2\nElementSpacing = 1 1 1\nElementType = MET_FLOAT\n\
                     BinaryDataByteOrderMSB = True\nCompressedData = True\nElementDataFile = LOCAL\n"
        .to_vec();
    file.extend_from_slice(&body);
    let p = dir.join("c.mha");
    std::fs::write(&p, file).unwrap();
    let im = read(&p, None).unwrap();
    assert_eq!(im.data, Data::F32(vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]));
    // too little data
    std::fs::write(
        dir.join("d.mhd"),
        "NDims = 3\nDimSize = 9 9 9\nElementType = MET_UCHAR\nElementDataFile = d.raw\n",
    )
    .unwrap();
    std::fs::write(dir.join("d.raw"), [0u8; 10]).unwrap();
    let e = read(&dir.join("d.mhd"), None).unwrap_err().to_string();
    assert!(e.contains("expected"), "{e}");
}

#[test]
fn nifti_round_trip_and_orientation() {
    let dir = tmp("nii");
    for name in ["a.nii", "b.nii.gz"] {
        let p = dir.join(name);
        nifti::write(&p, &ramp()).unwrap();
        let back = read(&p, None).unwrap();
        assert_eq!(back.dims, [4, 3, 2]);
        assert_eq!(back.data, ramp().data);
        for a in 0..3 {
            assert!((back.spacing[a] - ramp().spacing[a]).abs() < 1e-5);
            assert!((back.origin[a] - ramp().origin[a]).abs() < 1e-5);
        }
        assert!(back.is_identity(), "{:?}", back.direction);
    }
    // a flipped, permuted image survives the round trip too
    let mut odd = ramp();
    odd.direction = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]];
    let p = dir.join("odd.nii");
    nifti::write(&p, &odd).unwrap();
    let back = read(&p, None).unwrap();
    for a in 0..3 {
        for b in 0..3 {
            assert!(
                (back.direction[a][b] - odd.direction[a][b]).abs() < 1e-6,
                "{:?}",
                back.direction
            );
        }
    }
    // the qform alone (sform code 0) gives the same geometry
    let mut bytes = std::fs::read(&p).unwrap();
    bytes[254..256].copy_from_slice(&0i16.to_le_bytes());
    let q = dir.join("q.nii");
    std::fs::write(&q, &bytes).unwrap();
    let qb = read(&q, None).unwrap();
    for a in 0..3 {
        assert!((qb.origin[a] - odd.origin[a]).abs() < 1e-4, "{:?}", qb.origin);
        for b in 0..3 {
            assert!(
                (qb.direction[a][b] - odd.direction[a][b]).abs() < 1e-5,
                "{:?}",
                qb.direction
            );
        }
    }
}

#[test]
fn axis_alignment() {
    // index axis 0 runs along −y, axis 1 along +x, axis 2 along −z
    let mut im = ramp();
    im.direction = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]];
    // world position of every voxel and its value, before
    let world = |im: &Image, i: usize, j: usize, k: usize| -> [f64; 3] {
        let mut p = im.origin;
        let idx = [i, j, k];
        for a in 0..3 {
            for (b, x) in p.iter_mut().enumerate() {
                *x += im.direction[a][b] * idx[a] as f64 * im.spacing[a];
            }
        }
        p
    };
    let mut before = Vec::new();
    for k in 0..2 {
        for j in 0..3 {
            for i in 0..4 {
                before.push((world(&im, i, j, k), im.data.get(i + 4 * (j + 3 * k))));
            }
        }
    }
    let al = im.clone().axis_aligned(Path::new("x")).unwrap();
    assert!(al.is_identity());
    assert_eq!(al.dims, [3, 4, 2]);
    assert_eq!(al.spacing, [2.0, 1.5, 3.0]);
    for (p, v) in before {
        // find the voxel at p in the aligned image
        let idx: Vec<usize> = (0..3)
            .map(|a| ((p[a] - al.origin[a]) / al.spacing[a]).round() as usize)
            .collect();
        let got = al.data.get(idx[0] + al.dims[0] * (idx[1] + al.dims[1] * idx[2]));
        assert_eq!(got, v, "{p:?}");
    }
    assert!((al.center()[0] - im.center()[0]).abs() < 1e-9);
    // oblique images are refused
    let mut ob = ramp();
    let c = 0.5f64.sqrt();
    ob.direction = [[c, c, 0.0], [-c, c, 0.0], [0.0, 0.0, 1.0]];
    let e = ob.axis_aligned(Path::new("x")).unwrap_err().to_string();
    assert!(e.contains("oblique"), "{e}");
}

fn ct_slice(z: f64, values: &[i16], uid: &str) -> InMemDicomObjectFile {
    use dicom_core::{DataElement, PrimitiveValue, VR};
    use dicom_dictionary_std::{tags, uids};
    use dicom_object::meta::FileMetaTableBuilder;
    use dicom_object::InMemDicomObject;
    let mut obj = InMemDicomObject::new_empty();
    let sop = format!("2.25.{}", (z * 10.0 + 1000.0) as u64);
    obj.put(DataElement::new(tags::SOP_CLASS_UID, VR::UI, uids::CT_IMAGE_STORAGE));
    obj.put(DataElement::new(tags::SOP_INSTANCE_UID, VR::UI, sop.as_str()));
    obj.put(DataElement::new(tags::MODALITY, VR::CS, "CT"));
    obj.put(DataElement::new(tags::SERIES_INSTANCE_UID, VR::UI, uid));
    obj.put(DataElement::new(tags::ROWS, VR::US, PrimitiveValue::from(2u16)));
    obj.put(DataElement::new(tags::COLUMNS, VR::US, PrimitiveValue::from(3u16)));
    obj.put(DataElement::new(
        tags::BITS_ALLOCATED,
        VR::US,
        PrimitiveValue::from(16u16),
    ));
    obj.put(DataElement::new(tags::BITS_STORED, VR::US, PrimitiveValue::from(16u16)));
    obj.put(DataElement::new(
        tags::PIXEL_REPRESENTATION,
        VR::US,
        PrimitiveValue::from(1u16),
    ));
    obj.put(DataElement::new(
        tags::SAMPLES_PER_PIXEL,
        VR::US,
        PrimitiveValue::from(1u16),
    ));
    obj.put(DataElement::new(tags::PIXEL_SPACING, VR::DS, "0.5\\0.8"));
    obj.put(DataElement::new(
        tags::IMAGE_ORIENTATION_PATIENT,
        VR::DS,
        "1\\0\\0\\0\\1\\0",
    ));
    obj.put(DataElement::new(
        tags::IMAGE_POSITION_PATIENT,
        VR::DS,
        format!("-1\\-2\\{z}").as_str(),
    ));
    obj.put(DataElement::new(tags::RESCALE_SLOPE, VR::DS, "1"));
    obj.put(DataElement::new(tags::RESCALE_INTERCEPT, VR::DS, "-1024"));
    obj.put(DataElement::new(
        tags::PIXEL_DATA,
        VR::OW,
        PrimitiveValue::U16(values.iter().map(|&v| v as u16).collect()),
    ));
    obj.with_meta(FileMetaTableBuilder::new().transfer_syntax(uids::EXPLICIT_VR_LITTLE_ENDIAN))
        .unwrap()
}

type InMemDicomObjectFile = dicom_object::FileDicomObject<dicom_object::InMemDicomObject>;

#[test]
fn dicom_ct_series() {
    let dir = tmp("dcm");
    // written out of order: the reader sorts them along the normal
    for (name, z, base) in [("c.dcm", 6.0, 2000), ("a.dcm", 0.0, 1000), ("b.dcm", 3.0, 1500)] {
        let v: Vec<i16> = (0..6).map(|i| base + i).collect();
        ct_slice(z, &v, "1.2.3").write_to_file(dir.join(name)).unwrap();
    }
    std::fs::write(dir.join("notes.txt"), "not dicom").unwrap();
    let im = read(&dir, None).unwrap();
    assert_eq!(im.dims, [3, 2, 3]);
    assert_eq!(im.spacing, [0.8, 0.5, 3.0]);
    assert_eq!(im.origin, [-1.0, -2.0, 0.0]);
    assert_eq!(im.units.as_deref(), Some("HU"));
    assert_eq!(im.data.get(0), -24.0);
    assert_eq!(im.data.get(6), 476.0);
    assert_eq!(im.data.get(17), 981.0);
    // one file of the series finds its siblings
    let one = read(&dir.join("b.dcm"), None).unwrap();
    assert_eq!(one, im);

    // irregular spacing
    let bad = tmp("dcm-bad");
    for (name, z) in [("a.dcm", 0.0), ("b.dcm", 3.0), ("c.dcm", 7.0)] {
        ct_slice(z, &[0; 6], "1.2.4").write_to_file(bad.join(name)).unwrap();
    }
    let e = read(&bad, None).unwrap_err().to_string();
    assert!(e.contains("not uniform"), "{e}");

    // two series in one directory
    ct_slice(9.0, &[0; 6], "1.2.5")
        .write_to_file(dir.join("other.dcm"))
        .unwrap();
    let e = read(&dir, None).unwrap_err().to_string();
    assert!(e.contains("several series"), "{e}");
}

#[test]
fn format_from_the_name() {
    assert_eq!(Format::guess(Path::new("x.nii.gz")), Some(Format::Nifti));
    assert_eq!(Format::guess(Path::new("x.MHA")), Some(Format::MetaImage));
    assert_eq!(Format::guess(Path::new("x.dcm")), Some(Format::Dicom));
    assert_eq!(Format::guess(Path::new("x.png")), None);
    assert_eq!(Format::parse("NIfTI"), Some(Format::Nifti));
}
