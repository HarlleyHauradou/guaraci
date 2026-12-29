//! Reference computational phantoms of the ICRP: the adults of Publication
//! 110 and the children of Publication 143.
//!
//! The files are downloaded from www.icrp.org (see [`crate::library`]) and
//! never shipped with Guaraci. Each phantom is an array of organ
//! identification numbers, a list of organs (ID, name, medium, density) and a
//! list of media (elemental mass fractions). The array runs column by column
//! (right to left of the body), then row by row (front to back), then slice
//! by slice (toes to vertex): +x, +y, +z of the patient frame LPS.

use serde::{Deserialize, Serialize};

/// One reference phantom, as converted from the ICRP files.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Phantom {
    /// Guaraci name, e.g. `icrp110_male`.
    pub name: String,
    /// e.g. `ICRP Publication 110, adult male (AM)`.
    pub title: String,
    pub dims: [usize; 3],
    /// Voxel size, mm.
    pub spacing_mm: [f64; 3],
    /// Organ ID of each voxel (0 outside the body), x fastest.
    pub ids: Vec<u8>,
    pub organs: Vec<PhantomOrgan>,
    pub media: Vec<PhantomMedium>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct PhantomOrgan {
    pub id: u8,
    /// As written by the ICRP, e.g. `Kidney, left, cortex`.
    pub name: String,
    /// Medium number, or `None` for structures absent from this phantom
    /// (e.g. the uterus of a male).
    pub medium: Option<u16>,
    /// g/cm³.
    pub density: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct PhantomMedium {
    pub id: u16,
    pub name: String,
    /// (Z, mass fraction), adding up to 1.
    pub fractions: Vec<(u32, f64)>,
}

/// Organ ID of the skin on the first and last slices of the Publication 110
/// phantoms.
pub const SKIN_ENDS: u8 = 141;

/// A phantom of the catalogue: where its files are and how big it is.
#[derive(Debug, Clone, Copy)]
pub struct PhantomSpec {
    pub name: &'static str,
    pub title: &'static str,
    /// Library (archive) that holds it.
    pub library: &'static str,
    /// Prefix of its files in the archive, e.g. `AM/AM` or `Revised/00M/00M`.
    pub prefix: &'static str,
    pub dims: [usize; 3],
    pub spacing_mm: [f64; 3],
    /// Organ IDs as ASCII text (Publication 110) or one byte per voxel (143).
    pub binary: bool,
}

/// The ICRP phantoms. Array sizes and voxel sizes: Publication 110, Table 3,
/// and Publication 143, Table 4.1.
pub static PHANTOMS: &[PhantomSpec] = &[
    spec(
        "icrp110_male",
        "ICRP Publication 110, adult male (AM)",
        "icrp110",
        "AM/AM",
        [254, 127, 222],
        [2.137, 2.137, 8.0],
        false,
    ),
    spec(
        "icrp110_female",
        "ICRP Publication 110, adult female (AF)",
        "icrp110",
        "AF/AF",
        [299, 137, 348],
        [1.775, 1.775, 4.84],
        false,
    ),
    spec(
        "icrp143_newborn_male",
        "ICRP Publication 143, newborn male",
        "icrp143",
        "00M/00M",
        [345, 211, 716],
        [0.663, 0.663, 0.663],
        true,
    ),
    spec(
        "icrp143_newborn_female",
        "ICRP Publication 143, newborn female",
        "icrp143",
        "00F/00F",
        [345, 211, 716],
        [0.663, 0.663, 0.663],
        true,
    ),
    spec(
        "icrp143_1y_male",
        "ICRP Publication 143, 1-year-old male",
        "icrp143",
        "01M/01M",
        [393, 248, 546],
        [0.663, 0.663, 1.4],
        true,
    ),
    spec(
        "icrp143_1y_female",
        "ICRP Publication 143, 1-year-old female",
        "icrp143",
        "01F/01F",
        [393, 248, 546],
        [0.663, 0.663, 1.4],
        true,
    ),
    spec(
        "icrp143_5y_male",
        "ICRP Publication 143, 5-year-old male",
        "icrp143",
        "05M/05M",
        [419, 230, 572],
        [0.85, 0.85, 1.928],
        true,
    ),
    spec(
        "icrp143_5y_female",
        "ICRP Publication 143, 5-year-old female",
        "icrp143",
        "05F/05F",
        [419, 230, 572],
        [0.85, 0.85, 1.928],
        true,
    ),
    spec(
        "icrp143_10y_male",
        "ICRP Publication 143, 10-year-old male",
        "icrp143",
        "10M/10M",
        [419, 226, 576],
        [0.99, 0.99, 2.425],
        true,
    ),
    spec(
        "icrp143_10y_female",
        "ICRP Publication 143, 10-year-old female",
        "icrp143",
        "10F/10F",
        [419, 226, 576],
        [0.99, 0.99, 2.425],
        true,
    ),
    spec(
        "icrp143_15y_male",
        "ICRP Publication 143, 15-year-old male",
        "icrp143",
        "15M/15M",
        [407, 225, 586],
        [1.25, 1.25, 2.832],
        true,
    ),
    spec(
        "icrp143_15y_female",
        "ICRP Publication 143, 15-year-old female",
        "icrp143",
        "15F/15F",
        [401, 236, 571],
        [1.2, 1.2, 2.828],
        true,
    ),
];

#[allow(clippy::too_many_arguments)]
const fn spec(
    name: &'static str,
    title: &'static str,
    library: &'static str,
    prefix: &'static str,
    dims: [usize; 3],
    spacing_mm: [f64; 3],
    binary: bool,
) -> PhantomSpec {
    PhantomSpec {
        name,
        title,
        library,
        prefix,
        dims,
        spacing_mm,
        binary,
    }
}

pub fn phantom_spec(name: &str) -> Option<&'static PhantomSpec> {
    PHANTOMS.iter().find(|p| p.name.eq_ignore_ascii_case(name))
}

/// A phantom's organ name as an input identifier: lower case, words joined
/// by `_` (`Kidney, left, cortex` → `kidney_left_cortex`).
pub fn organ_key(name: &str) -> String {
    let mut out = String::new();
    for c in name.chars() {
        if c.is_ascii_alphanumeric() {
            out.push(c.to_ascii_lowercase());
        } else if !out.ends_with('_') && !out.is_empty() {
            out.push('_');
        }
    }
    out.trim_end_matches('_').to_string()
}

/// Organ groups: a name and a test on the organ keys of its members.
/// Doses to a group are averages over the mass of its members.
/// Whether an organ key belongs to a group.
pub type GroupTest = fn(&str) -> bool;

pub static ORGAN_GROUPS: &[(&str, GroupTest)] = &[
    ("adrenals", |k| k.starts_with("adrenal_")),
    ("kidneys", |k| k.starts_with("kidney_")),
    ("lungs", |k| k.starts_with("lung_")),
    ("breasts", |k| k.starts_with("breast_")),
    ("eye_lenses", |k| k.starts_with("eye_lens")),
    ("eyes", |k| k.starts_with("eye_")),
    ("salivary_glands", |k| k.starts_with("salivary_glands_")),
    ("testes", |k| k.starts_with("testis_")),
    ("ovaries", |k| k.starts_with("ovary_")),
    ("ureters", |k| k.starts_with("ureter_")),
    ("skin", |k| k.starts_with("skin_")),
    ("muscle", |k| k.starts_with("muscle_")),
    ("lymphatic_nodes", |k| k.starts_with("lymphatic_nodes_")),
    ("blood_vessels", |k| k.starts_with("blood_vessels_")),
    ("cartilage", |k| k.starts_with("cartilage_")),
    ("residual_tissue", |k| k.starts_with("residual_tissue_")),
    ("colon_wall", |k| k.ends_with("colon_wall") || k.contains("colon_wall_")),
    ("cortical_bone", |k| k.ends_with("_cortical")),
    ("spongiosa", |k| k.ends_with("_spongiosa")),
    ("medullary_cavities", |k| k.ends_with("_medullary_cavity")),
    ("skeleton", |k| {
        k.ends_with("_cortical") || k.ends_with("_spongiosa") || k.ends_with("_medullary_cavity")
    }),
];

#[derive(Debug, thiserror::Error)]
#[error("{file}: {msg}")]
pub struct PhantomError {
    pub file: String,
    pub msg: String,
}

fn err(file: &str, msg: impl Into<String>) -> PhantomError {
    PhantomError {
        file: file.into(),
        msg: msg.into(),
    }
}

/// The organ list (`*_organs.dat`): ID, name, medium (or `n/a`), density.
pub fn parse_organs(file: &str, text: &str) -> Result<Vec<PhantomOrgan>, PhantomError> {
    let mut out = Vec::new();
    for line in text.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        let Some(id) = t.first().and_then(|s| s.parse::<u8>().ok()) else {
            continue;
        };
        if t.len() < 4 {
            return Err(err(file, format!("short line `{}`", line.trim())));
        }
        let (m, d) = (t[t.len() - 2], t[t.len() - 1]);
        let medium = if m.eq_ignore_ascii_case("n/a") {
            None
        } else {
            Some(
                m.parse::<u16>()
                    .map_err(|_| err(file, format!("bad medium in `{}`", line.trim())))?,
            )
        };
        let density = if d.eq_ignore_ascii_case("n/a") {
            None
        } else {
            Some(
                d.parse::<f64>()
                    .map_err(|_| err(file, format!("bad density in `{}`", line.trim())))?,
            )
        };
        out.push(PhantomOrgan {
            id,
            name: t[1..t.len() - 2].join(" "),
            medium,
            density,
        });
    }
    if out.is_empty() {
        return Err(err(file, "no organs"));
    }
    Ok(out)
}

/// Elements of the media columns, by atomic number (both publications):
/// H, C, N, O, Na, Mg, P, S, Cl, K, Ca, Fe, I.
const MEDIA_ELEMENTS: [u32; 13] = [1, 6, 7, 8, 11, 12, 15, 16, 17, 19, 20, 26, 53];

/// The media list (`*_media.dat`): number, name, 13 mass percentages (and,
/// in Publication 143, a density, not used: the organ list gives it).
pub fn parse_media(file: &str, text: &str) -> Result<Vec<PhantomMedium>, PhantomError> {
    let mut out = Vec::new();
    for line in text.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        let Some(id) = t.first().and_then(|s| s.parse::<u16>().ok()) else {
            continue;
        };
        // trailing numbers
        let nums: Vec<f64> = t
            .iter()
            .rev()
            .map_while(|s| s.parse::<f64>().ok())
            .collect::<Vec<_>>()
            .into_iter()
            .rev()
            .collect();
        // a line of numbers only is the header of atomic numbers
        if t.len() < nums.len() + 2 {
            continue;
        }
        let w = match nums.len() {
            13 => &nums[..],
            n if n >= 14 => &nums[n - 14..n - 1],
            _ => return Err(err(file, format!("expected 13 mass fractions in `{}`", line.trim()))),
        };
        let name_end = t.len() - nums.len();
        let total: f64 = w.iter().sum();
        if total <= 0.0 {
            return Err(err(file, format!("empty composition for medium {id}")));
        }
        out.push(PhantomMedium {
            id,
            name: t[1..name_end].join(" "),
            fractions: MEDIA_ELEMENTS
                .iter()
                .zip(w)
                .filter(|(_, &x)| x > 0.0)
                .map(|(&z, &x)| (z, x / total))
                .collect(),
        });
    }
    if out.is_empty() {
        return Err(err(file, "no media"));
    }
    Ok(out)
}

/// Organ IDs written as text, any number per line (Publication 110 writes
/// 16 per line, running on across the rows).
pub fn parse_ascii_ids(file: &str, text: &[u8], n: usize) -> Result<Vec<u8>, PhantomError> {
    let mut out = Vec::with_capacity(n);
    let mut cur: Option<u32> = None;
    for &b in text {
        if b.is_ascii_digit() {
            cur = Some(cur.unwrap_or(0) * 10 + (b - b'0') as u32);
        } else if let Some(v) = cur.take() {
            out.push(u8::try_from(v).map_err(|_| err(file, format!("organ ID {v} out of range")))?);
        }
    }
    if let Some(v) = cur {
        out.push(u8::try_from(v).map_err(|_| err(file, format!("organ ID {v} out of range")))?);
    }
    if out.len() != n {
        return Err(err(file, format!("{} organ IDs, {n} expected", out.len())));
    }
    Ok(out)
}

/// Build a phantom from its files: `read(suffix)` returns the bytes of the
/// file whose name is the phantom's prefix followed by `suffix`.
pub fn read_phantom(
    spec: &PhantomSpec,
    mut read: impl FnMut(&str) -> Result<Vec<u8>, PhantomError>,
) -> Result<Phantom, PhantomError> {
    let n = spec.dims[0] * spec.dims[1] * spec.dims[2];
    let ids = if spec.binary {
        let b = read("_binary.dat")?;
        if b.len() != n {
            return Err(err(spec.prefix, format!("{} voxels, {n} expected", b.len())));
        }
        b
    } else {
        parse_ascii_ids(spec.prefix, &read(".dat")?, n)?
    };
    let text = |b: Vec<u8>| String::from_utf8_lossy(&b).into_owned();
    let mut organs = parse_organs(&format!("{}_organs.dat", spec.prefix), &text(read("_organs.dat")?))?;
    // Publication 110 puts skin with its own ID (141, not in the organ list)
    // on the first and last slices, "to be used or neglected"; it is kept as
    // skin, as a structure of its own
    if ids.contains(&SKIN_ENDS) && !organs.iter().any(|o| o.id == SKIN_ENDS) {
        if let Some(skin) = organs.iter().find(|o| organ_key(&o.name) == "skin_trunk").cloned() {
            organs.push(PhantomOrgan {
                id: SKIN_ENDS,
                name: "Skin, top and bottom slices".into(),
                ..skin
            });
        }
    }
    let media = parse_media(&format!("{}_media.dat", spec.prefix), &text(read("_media.dat")?))?;
    // every ID in the array must be an organ with a medium
    let mut seen = [false; 256];
    for &i in &ids {
        seen[i as usize] = true;
    }
    for (i, _) in seen.iter().enumerate().filter(|(i, &s)| s && *i > 0) {
        match organs.iter().find(|o| o.id as usize == i) {
            Some(o) if o.medium.is_some() && o.density.is_some() => {
                let m = o.medium.unwrap();
                if !media.iter().any(|x| x.id == m) {
                    return Err(err(
                        spec.prefix,
                        format!("organ {i} uses medium {m}, which is not listed"),
                    ));
                }
            }
            _ => return Err(err(spec.prefix, format!("organ ID {i} has no medium"))),
        }
    }
    Ok(Phantom {
        name: spec.name.into(),
        title: spec.title.into(),
        dims: spec.dims,
        spacing_mm: spec.spacing_mm,
        ids,
        organs,
        media,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const ORGANS: &str = "Organs and tissues of a test phantom\n\nOrgan Organ    Tissue Density\nID          number\n\
                          1     Kidney, left, cortex     35    1.050\n2     Liver     30    1.05\n\
                          3     Uterus       n/a   n/a\n4     Air inside body    53    0.001\n";
    const MEDIA_110: &str = "     1     6     7     8    11    12    15    16    17    19    20    26    53\n\
                             No. name (% by mass)\n\
                             30    Liver     10.2  13.0   3.1  72.3   0.2   0.0   0.2   0.3   0.2   0.3   0.0   0.0   0.0\n\
                             35    Kidneys   10.3  12.5   3.1  73.0   0.2   0.0   0.2   0.2   0.2   0.2   0.1   0.0   0.0\n\
                             53    Air        0.0   0.0  80.0  20.0   0.0   0.0   0.0   0.0   0.0   0.0   0.0   0.0   0.0\n";
    const MEDIA_143: &str = "Media ID\tH1\tC6 ... Density (g/cm3)\n\
                             30\tLiver\t\t10.2\t13.0\t3.1\t72.3\t0.2\t0.0\t0.2\t0.3\t0.2\t0.3\t0.0\t0.0\t0.0\t1.05\n";

    #[test]
    fn organ_and_media_lists() {
        let o = parse_organs("o", ORGANS).unwrap();
        assert_eq!(o.len(), 4);
        assert_eq!(o[0].name, "Kidney, left, cortex");
        assert_eq!((o[0].medium, o[0].density), (Some(35), Some(1.05)));
        assert_eq!((o[2].medium, o[2].density), (None, None));
        let m = parse_media("m", MEDIA_110).unwrap();
        assert_eq!(m.len(), 3);
        assert_eq!(m[0].name, "Liver");
        let s: f64 = m[0].fractions.iter().map(|f| f.1).sum();
        assert!((s - 1.0).abs() < 1e-12);
        assert_eq!(m[2].fractions.len(), 2);
        // the density column of Publication 143 is not a mass fraction
        let m143 = parse_media("m", MEDIA_143).unwrap();
        assert_eq!(m143[0].fractions, m[0].fractions);
        assert_eq!(organ_key("Kidney, left, cortex"), "kidney_left_cortex");
        assert_eq!(organ_key("Eye lense, left"), "eye_lense_left");
        assert_eq!(
            organ_key("Lymphatic nodes, extrathoracic airways"),
            "lymphatic_nodes_extrathoracic_airways"
        );
    }

    #[test]
    fn a_tiny_phantom() {
        let spec = PhantomSpec {
            name: "tiny",
            title: "tiny",
            library: "test",
            prefix: "T",
            dims: [3, 2, 2],
            spacing_mm: [1.0, 1.0, 2.0],
            binary: false,
        };
        // 12 IDs, written 5 per line across the rows
        let ids = "\t 0 1 1 2 2\n\t 2 0 4 4 0\n\t 1 2\n";
        let p = read_phantom(&spec, |suffix| match suffix {
            ".dat" => Ok(ids.as_bytes().to_vec()),
            "_organs.dat" => Ok(ORGANS.as_bytes().to_vec()),
            "_media.dat" => Ok(MEDIA_110.as_bytes().to_vec()),
            s => Err(err(s, "missing")),
        })
        .unwrap();
        assert_eq!(p.ids, [0, 1, 1, 2, 2, 2, 0, 4, 4, 0, 1, 2]);
        // an ID without a medium in the array is an error
        let bad = "0 3 0 0 0 0 0 0 0 0 0 0";
        let e = read_phantom(&spec, |suffix| match suffix {
            ".dat" => Ok(bad.as_bytes().to_vec()),
            "_organs.dat" => Ok(ORGANS.as_bytes().to_vec()),
            _ => Ok(MEDIA_110.as_bytes().to_vec()),
        })
        .unwrap_err();
        assert!(e.msg.contains("organ ID 3 has no medium"), "{e}");
        // and the count must match
        assert!(parse_ascii_ids("x", b"1 2 3", 4).is_err());
    }

    #[test]
    fn catalogue_sizes() {
        // total voxels of Publication 143, Table 4.1, and of Publication 110
        let total = |n: &str| phantom_spec(n).unwrap().dims.iter().product::<usize>();
        assert_eq!(total("icrp110_male"), 7_161_276);
        assert_eq!(total("icrp110_female"), 14_255_124);
        assert_eq!(total("icrp143_newborn_male"), 52_121_220);
        assert_eq!(total("icrp143_1y_female"), 53_215_344);
        assert_eq!(total("icrp143_5y_male"), 55_123_640);
        assert_eq!(total("icrp143_10y_female"), 54_543_744);
        assert_eq!(total("icrp143_15y_male"), 53_662_950);
        assert_eq!(total("icrp143_15y_female"), 54_037_156);
    }
}
