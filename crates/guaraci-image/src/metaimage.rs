//! MetaImage (ITK): a text header (`.mhd`) with the voxels in a separate
//! file, or header and voxels in one file (`.mha`).

use crate::{Data, Image, ImageError, Result};
use flate2::read::ZlibDecoder;
use std::collections::HashMap;
use std::io::Read;
use std::path::Path;

/// Read a `.mhd` or `.mha` file.
pub fn read(path: &Path) -> Result<Image> {
    let bytes = std::fs::read(path).map_err(|e| ImageError::io(path, e))?;
    // the header is text lines up to (and including) ElementDataFile
    let mut fields: HashMap<String, String> = HashMap::new();
    let mut pos = 0;
    let mut data_file = None;
    while pos < bytes.len() {
        let end = bytes[pos..]
            .iter()
            .position(|&b| b == b'\n')
            .map_or(bytes.len(), |e| pos + e);
        let line = String::from_utf8_lossy(&bytes[pos..end]).trim().to_string();
        pos = (end + 1).min(bytes.len());
        if line.is_empty() {
            continue;
        }
        let Some((k, v)) = line.split_once('=') else {
            return Err(ImageError::format(path, format!("bad header line `{line}`")));
        };
        let (k, v) = (k.trim().to_string(), v.trim().to_string());
        if k == "ElementDataFile" {
            data_file = Some(v);
            break;
        }
        fields.insert(k, v);
    }
    let data_file = data_file.ok_or_else(|| ImageError::format(path, "no `ElementDataFile` in the header"))?;
    let get = |k: &str| fields.get(k).map(String::as_str);
    let numbers = |k: &str| -> Result<Option<Vec<f64>>> {
        match get(k) {
            None => Ok(None),
            Some(v) => v
                .split_whitespace()
                .map(|x| x.parse::<f64>())
                .collect::<std::result::Result<Vec<_>, _>>()
                .map(Some)
                .map_err(|_| ImageError::format(path, format!("bad `{k}`"))),
        }
    };
    let ndims = numbers("NDims")?.and_then(|v| v.first().copied()).unwrap_or(3.0) as usize;
    if !(2..=3).contains(&ndims) {
        return Err(ImageError::format(
            path,
            format!("{ndims}-dimensional images are not supported"),
        ));
    }
    let pad = |v: Vec<f64>, fill: f64| -> Vec<f64> {
        let mut v = v;
        v.resize(3, fill);
        v
    };
    let dim_size = numbers("DimSize")?.ok_or_else(|| ImageError::format(path, "no `DimSize`"))?;
    if dim_size.len() != ndims || dim_size.iter().any(|&d| d < 1.0) {
        return Err(ImageError::format(path, "bad `DimSize`"));
    }
    let dims = pad(dim_size, 1.0);
    let spacing = pad(
        numbers("ElementSpacing")?
            .or(numbers("ElementSize")?)
            .unwrap_or_else(|| vec![1.0; ndims]),
        1.0,
    );
    let origin = pad(
        numbers("Offset")?
            .or(numbers("Origin")?)
            .or(numbers("Position")?)
            .unwrap_or_else(|| vec![0.0; ndims]),
        0.0,
    );
    let matrix = numbers("TransformMatrix")?
        .or(numbers("Rotation")?)
        .or(numbers("Orientation")?);
    let mut direction = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    if let Some(m) = matrix {
        if m.len() != ndims * ndims {
            return Err(ImageError::format(path, "bad `TransformMatrix`"));
        }
        // row a: direction of index axis a (as ITK reads it)
        for a in 0..ndims {
            for b in 0..ndims {
                direction[a][b] = m[a * ndims + b];
            }
        }
    }
    if let Some(c) = get("ElementNumberOfChannels") {
        if c.trim() != "1" {
            return Err(ImageError::format(path, "only single-channel images are supported"));
        }
    }
    let msb = matches!(
        get("BinaryDataByteOrderMSB").or(get("ElementByteOrderMSB")),
        Some(v) if v.eq_ignore_ascii_case("true")
    );
    let compressed = matches!(get("CompressedData"), Some(v) if v.eq_ignore_ascii_case("true"));
    let etype = get("ElementType").ok_or_else(|| ImageError::format(path, "no `ElementType`"))?;
    let dims = [dims[0] as usize, dims[1] as usize, dims[2] as usize];
    let n = dims[0] * dims[1] * dims[2];

    let raw = if data_file.eq_ignore_ascii_case("LOCAL") {
        bytes[pos..].to_vec()
    } else {
        if data_file.contains('%') || data_file.eq_ignore_ascii_case("LIST") {
            return Err(ImageError::format(
                path,
                "voxel data split over several files is not supported",
            ));
        }
        let file = path.parent().unwrap_or(Path::new(".")).join(&data_file);
        std::fs::read(&file).map_err(|e| ImageError::io(&file, e))?
    };
    let raw = if compressed {
        let mut out = Vec::new();
        ZlibDecoder::new(&raw[..])
            .read_to_end(&mut out)
            .map_err(|e| ImageError::format(path, format!("compressed data: {e}")))?;
        out
    } else {
        raw
    };
    let data = decode(path, etype, &raw, n, msb)?;
    Ok(Image {
        dims,
        spacing: [spacing[0], spacing[1], spacing[2]],
        origin: [origin[0], origin[1], origin[2]],
        direction,
        data,
        units: None,
    })
}

fn decode(path: &Path, etype: &str, raw: &[u8], n: usize, msb: bool) -> Result<Data> {
    let size = match etype {
        "MET_UCHAR" | "MET_CHAR" => 1,
        "MET_SHORT" | "MET_USHORT" => 2,
        "MET_INT" | "MET_UINT" | "MET_LONG" | "MET_ULONG" | "MET_FLOAT" => 4,
        "MET_DOUBLE" => 8,
        _ => {
            return Err(ImageError::format(
                path,
                format!("element type `{etype}` is not supported"),
            ))
        }
    };
    if raw.len() < n * size {
        return Err(ImageError::format(
            path,
            format!("{} bytes of voxel data, {} expected", raw.len(), n * size),
        ));
    }
    Ok(decode_raw(etype_kind(etype), &raw[..n * size], msb))
}

#[derive(Clone, Copy)]
pub(crate) enum Kind {
    U8,
    I8,
    U16,
    I16,
    U32,
    I32,
    F32,
    F64,
}

fn etype_kind(etype: &str) -> Kind {
    match etype {
        "MET_UCHAR" => Kind::U8,
        "MET_CHAR" => Kind::I8,
        "MET_SHORT" => Kind::I16,
        "MET_USHORT" => Kind::U16,
        "MET_INT" | "MET_LONG" => Kind::I32,
        "MET_UINT" | "MET_ULONG" => Kind::U32,
        "MET_FLOAT" => Kind::F32,
        _ => Kind::F64,
    }
}

/// Decode packed values of one type (little- or big-endian).
pub(crate) fn decode_raw(kind: Kind, raw: &[u8], msb: bool) -> Data {
    macro_rules! conv {
        ($t:ty, $n:expr, $var:ident) => {
            Data::$var(
                raw.chunks_exact($n)
                    .map(|c| {
                        let a: [u8; $n] = c.try_into().unwrap();
                        if msb {
                            <$t>::from_be_bytes(a)
                        } else {
                            <$t>::from_le_bytes(a)
                        }
                    })
                    .collect(),
            )
        };
    }
    match kind {
        Kind::U8 => Data::U8(raw.to_vec()),
        Kind::I8 => Data::I8(raw.iter().map(|&b| b as i8).collect()),
        Kind::U16 => conv!(u16, 2, U16),
        Kind::I16 => conv!(i16, 2, I16),
        Kind::U32 => conv!(u32, 4, U32),
        Kind::I32 => conv!(i32, 4, I32),
        Kind::F32 => conv!(f32, 4, F32),
        Kind::F64 => conv!(f64, 8, F64),
    }
}

/// Little-endian bytes of the values.
pub(crate) fn encode(data: &Data) -> Vec<u8> {
    macro_rules! enc {
        ($v:expr) => {
            $v.iter().flat_map(|x| x.to_le_bytes()).collect()
        };
    }
    match data {
        Data::U8(v) => v.clone(),
        Data::I8(v) => v.iter().map(|&x| x as u8).collect(),
        Data::U16(v) => enc!(v),
        Data::I16(v) => enc!(v),
        Data::U32(v) => enc!(v),
        Data::I32(v) => enc!(v),
        Data::F32(v) => enc!(v),
        Data::F64(v) => enc!(v),
    }
}

fn element_type(data: &Data) -> &'static str {
    match data {
        Data::U8(_) => "MET_UCHAR",
        Data::I8(_) => "MET_CHAR",
        Data::U16(_) => "MET_USHORT",
        Data::I16(_) => "MET_SHORT",
        Data::U32(_) => "MET_UINT",
        Data::I32(_) => "MET_INT",
        Data::F32(_) => "MET_FLOAT",
        Data::F64(_) => "MET_DOUBLE",
    }
}

/// Write an image: `.mha` holds header and voxels, `.mhd` gets a `.raw`
/// file next to it.
pub fn write(path: &Path, image: &Image) -> Result<()> {
    let local = path.extension().is_some_and(|e| e.eq_ignore_ascii_case("mha"));
    let raw_path = path.with_extension("raw");
    let data_file = if local {
        "LOCAL".to_string()
    } else {
        raw_path.file_name().unwrap().to_string_lossy().to_string()
    };
    let d = &image.direction;
    let header = format!(
        "ObjectType = Image\nNDims = 3\nBinaryData = True\nBinaryDataByteOrderMSB = False\nCompressedData = False\n\
         TransformMatrix = {} {} {} {} {} {} {} {} {}\nOffset = {} {} {}\nCenterOfRotation = 0 0 0\n\
         AnatomicalOrientation = RAI\nElementSpacing = {} {} {}\nDimSize = {} {} {}\nElementType = {}\n\
         ElementDataFile = {data_file}\n",
        d[0][0],
        d[0][1],
        d[0][2],
        d[1][0],
        d[1][1],
        d[1][2],
        d[2][0],
        d[2][1],
        d[2][2],
        image.origin[0],
        image.origin[1],
        image.origin[2],
        image.spacing[0],
        image.spacing[1],
        image.spacing[2],
        image.dims[0],
        image.dims[1],
        image.dims[2],
        element_type(&image.data),
    );
    let bytes = encode(&image.data);
    if local {
        let mut all = header.into_bytes();
        all.extend_from_slice(&bytes);
        std::fs::write(path, all).map_err(|e| ImageError::io(path, e))
    } else {
        std::fs::write(path, header).map_err(|e| ImageError::io(path, e))?;
        std::fs::write(&raw_path, bytes).map_err(|e| ImageError::io(&raw_path, e))
    }
}
