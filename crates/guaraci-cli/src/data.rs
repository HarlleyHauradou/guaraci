//! `guaraci data ...`

use clap::Subcommand;
use guaraci_data::library::{self, data_dir, install, installed, Kind, Progress, CATALOG};
use guaraci_data::phantom::{organ_key, phantom_spec, Phantom, PHANTOMS};
use std::io::Write;
use std::path::{Path, PathBuf};

#[derive(Subcommand)]
pub enum DataCommand {
    /// Show the available libraries and which are installed.
    List,
    /// Download, verify and convert a library (e.g. `endfb8`, `icrp110`, or
    /// `phantoms` for every ICRP reference phantom).
    Install {
        /// Library id (see `guaraci data list`).
        library: String,
        /// Only this part: `photoatomic`, `decay`, `electron` or `relaxation`.
        #[arg(long)]
        kind: Option<String>,
        /// Use a file already downloaded (zip archive or directory of ENDF files).
        #[arg(long)]
        from: Option<PathBuf>,
        /// Reinstall even if already installed.
        #[arg(long)]
        force: bool,
    },
    /// Show where data is stored.
    Path,
    /// Write an ICRP reference phantom as images, to view it with the dose
    /// maps (e.g. in 3D Slicer): `<name>_density.nii.gz`, `<name>_labels.nii.gz`
    /// and the colour table `<name>_labels.ctbl`.
    Export {
        /// Phantom name, e.g. `icrp110_male` or `icrp143_10y_female`.
        phantom: String,
        /// Folder for the files (default: the current folder).
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Never download data; fail if the phantom is not installed.
        #[arg(long)]
        offline: bool,
    },
}

pub struct Bar {
    last: u64,
}

impl Bar {
    pub fn new() -> Self {
        Bar { last: u64::MAX }
    }
}

impl Progress for Bar {
    fn message(&mut self, msg: &str) {
        if self.last != u64::MAX {
            eprintln!();
            self.last = u64::MAX;
        }
        eprintln!("  {msg}");
    }
    fn bytes(&mut self, done: u64, total: u64) {
        let pct = (done * 100).checked_div(total).unwrap_or(0);
        if pct != self.last {
            self.last = pct;
            eprint!(
                "\r  {:>6.1} MB of {:.1} MB ({pct}%)",
                done as f64 / 1e6,
                total as f64 / 1e6
            );
            let _ = std::io::stderr().flush();
        }
    }
}

fn parse_kind(s: &str) -> Option<Kind> {
    match s {
        "photoatomic" | "photon" => Some(Kind::Photoatomic),
        "decay" => Some(Kind::Decay),
        "electron" | "electrons" => Some(Kind::Electron),
        "relaxation" | "atomic_relax" => Some(Kind::Relaxation),
        "phantoms" | "phantom" => Some(Kind::Phantoms),
        _ => None,
    }
}

pub fn run(cmd: DataCommand) -> Result<(), ()> {
    let dir = data_dir();
    match cmd {
        DataCommand::Export {
            phantom,
            output,
            offline,
        } => {
            let Some(spec) = phantom_spec(&phantom) else {
                eprintln!("error: unknown phantom `{phantom}`");
                eprintln!(
                    "  phantoms: {}",
                    PHANTOMS.iter().map(|p| p.name).collect::<Vec<_>>().join(", ")
                );
                return Err(());
            };
            ensure(spec.library, Kind::Phantoms, offline)?;
            let ph = match library::load_phantom(&dir, spec.name) {
                Ok((_, ph)) => ph,
                Err(e) => {
                    eprintln!("error: {e}");
                    return Err(());
                }
            };
            let out = output.unwrap_or_else(|| PathBuf::from("."));
            match export_phantom(&ph, &ph.name, &out) {
                Ok(files) => {
                    for f in files {
                        println!("{}", f.display());
                    }
                    eprintln!("  {} — © ICRP; for your own use, do not redistribute.", ph.title);
                    Ok(())
                }
                Err(e) => {
                    eprintln!("error: writing to {}: {e}", out.display());
                    Err(())
                }
            }
        }
        DataCommand::Path => {
            println!("{}", dir.display());
            Ok(())
        }
        DataCommand::List => {
            println!("Data directory: {}\n", dir.display());
            for lib in CATALOG {
                println!("{:<10} {}  ({})", lib.id, lib.title, lib.publisher);
                for c in lib.components {
                    let state = match installed(&dir, lib.id, c.kind) {
                        Some(p) => format!("installed {} ({} entries)", p.installed, p.entries),
                        None if c.url.is_some() => format!("not installed — {:.0} MB download", c.size as f64 / 1e6),
                        None => format!("not installed — manual download from {}", c.page),
                    };
                    println!("           {:<12} {state}", c.kind.name());
                }
            }
            Ok(())
        }
        DataCommand::Install {
            library: lib,
            kind,
            from,
            force,
        } => {
            // every reference phantom: both ICRP libraries
            if lib.eq_ignore_ascii_case("phantoms") {
                if from.is_some() {
                    eprintln!("error: with --from, name the library: icrp110 or icrp143");
                    return Err(());
                }
                let mut ok = true;
                for id in ["icrp110", "icrp143"] {
                    ok &= run(DataCommand::Install {
                        library: id.into(),
                        kind: None,
                        from: None,
                        force,
                    })
                    .is_ok();
                }
                return if ok { Ok(()) } else { Err(()) };
            }
            let Some(info) = library::library_info(&lib) else {
                eprintln!("error: unknown library `{lib}`");
                eprintln!(
                    "  libraries: {}",
                    CATALOG.iter().map(|l| l.id).collect::<Vec<_>>().join(", ")
                );
                return Err(());
            };
            let kinds: Vec<Kind> = match kind.as_deref() {
                None => info.components.iter().map(|c| c.kind).collect(),
                Some(k) => match parse_kind(k) {
                    Some(k) => vec![k],
                    None => {
                        eprintln!("error: unknown kind `{k}` (use `photoatomic`, `decay`, `electron` or `relaxation`)");
                        return Err(());
                    }
                },
            };
            if from.is_some() && kinds.len() > 1 {
                eprintln!(
                    "error: with --from, say which part the file contains: --kind photoatomic, decay, electron or relaxation"
                );
                return Err(());
            }
            let mut ok = true;
            for k in kinds {
                if !force && installed(&dir, info.id, k).is_some() {
                    eprintln!(
                        "{} {} data is already installed (use --force to reinstall)",
                        info.title,
                        k.name()
                    );
                    continue;
                }
                eprintln!("{} — {} data", info.title, k.name());
                if let Err(e) = library::install(&dir, info.id, k, from.as_deref(), &mut Bar::new()) {
                    eprintln!("\nerror: {e}");
                    ok = false;
                }
            }
            if ok {
                Ok(())
            } else {
                Err(())
            }
        }
    }
}

/// Make sure a library is installed, downloading it on first use (unless offline).
pub fn ensure(lib: &str, kind: Kind, offline: bool) -> Result<(), ()> {
    let dir = data_dir();
    if installed(&dir, lib, kind).is_some() {
        return Ok(());
    }
    if offline {
        eprintln!(
            "error: {lib} {} data is not installed and downloads are disabled (--offline)",
            kind.name()
        );
        eprintln!("  install it with: guaraci data install {lib} --kind {}", kind.name());
        return Err(());
    }
    eprintln!(
        "First use of {lib} {} data: downloading from the official source (once).",
        kind.name()
    );
    install(&dir, lib, kind, None, &mut Bar::new())
        .map(|_| ())
        .map_err(|e| eprintln!("error: {e}"))
}

/// Downloads are disabled by `--offline` or by the `GUARACI_OFFLINE` variable.
pub fn offline_env() -> bool {
    std::env::var_os("GUARACI_OFFLINE").is_some()
}

/// The images of a phantom in its own frame, the one dose maps over the
/// phantom are written in: LPS, the corner of the first voxel at the origin
/// (so the centre of the first voxel at half a voxel).
fn phantom_image(ph: &Phantom, data: guaraci_image::Data) -> guaraci_image::Image {
    let s = ph.spacing_mm;
    guaraci_image::Image {
        dims: ph.dims,
        spacing: s,
        origin: [0.5 * s[0], 0.5 * s[1], 0.5 * s[2]],
        direction: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        data,
        units: None,
    }
}

/// Write `<prefix>_density.nii.gz` (g/cm³), `<prefix>_labels.nii.gz` (ICRP
/// organ IDs), `<prefix>_labels.ctbl` (3D Slicer colour table with the
/// organ names used in Guaraci input), and the tables `<prefix>_organs.csv`
/// and `<prefix>_media.csv` (elemental mass fractions) into `dir`.
pub fn export_phantom(ph: &Phantom, prefix: &str, dir: &Path) -> std::io::Result<Vec<PathBuf>> {
    std::fs::create_dir_all(dir)?;
    let mut density = [0.001205f32; 256];
    for o in &ph.organs {
        if let (Some(d), true) = (o.density, o.medium.is_some() && o.id != 0) {
            density[o.id as usize] = d as f32;
        }
    }
    let rho: Vec<f32> = ph.ids.iter().map(|&i| density[i as usize]).collect();
    let mut used = [false; 256];
    for &i in &ph.ids {
        used[i as usize] = true;
    }
    let dens_path = dir.join(format!("{prefix}_density.nii.gz"));
    let mut im = phantom_image(ph, guaraci_image::Data::F32(rho));
    im.units = Some("g/cm3".into());
    guaraci_image::nifti::write(&dens_path, &im).map_err(std::io::Error::other)?;
    let label_path = dir.join(format!("{prefix}_labels.nii.gz"));
    let im = phantom_image(ph, guaraci_image::Data::U8(ph.ids.clone()));
    guaraci_image::nifti::write(&label_path, &im).map_err(std::io::Error::other)?;

    let table_path = dir.join(format!("{prefix}_labels.ctbl"));
    let mut t = String::new();
    t.push_str(&format!("# Color table file {}\n", table_path.display()));
    t.push_str(&format!("# {}: ICRP organ IDs and their Guaraci names\n", ph.title));
    t.push_str("0 background 0 0 0 0\n");
    for o in ph.organs.iter().filter(|o| o.id != 0 && used[o.id as usize]) {
        let [r, g, b] = label_colour(o.id);
        t.push_str(&format!("{} {} {r} {g} {b} 255\n", o.id, organ_key(&o.name)));
    }
    std::fs::write(&table_path, t)?;

    // organs and media as tables, e.g. to build the phantom in another code
    let organs_path = dir.join(format!("{prefix}_organs.csv"));
    let mut t = String::from("id,name,icrp_name,medium,density_g_cm3,voxels\n");
    let mut count = [0usize; 256];
    for &i in &ph.ids {
        count[i as usize] += 1;
    }
    for o in ph.organs.iter().filter(|o| o.id != 0 && used[o.id as usize]) {
        let opt = |v: Option<String>| v.unwrap_or_default();
        t.push_str(&format!(
            "{},{},\"{}\",{},{},{}\n",
            o.id,
            organ_key(&o.name),
            o.name.replace('"', "'"),
            opt(o.medium.map(|m| m.to_string())),
            opt(o.density.map(|d| d.to_string())),
            count[o.id as usize]
        ));
    }
    std::fs::write(&organs_path, t)?;
    let media_path = dir.join(format!("{prefix}_media.csv"));
    let mut t = String::from("medium,name,Z,mass_fraction\n");
    for m in &ph.media {
        for (z, w) in &m.fractions {
            t.push_str(&format!("{},\"{}\",{z},{w}\n", m.id, m.name.replace('"', "'")));
        }
    }
    std::fs::write(&media_path, t)?;
    Ok(vec![dens_path, label_path, table_path, organs_path, media_path])
}

/// A fixed, well-spread colour for each label (golden-angle hues).
fn label_colour(id: u8) -> [u8; 3] {
    let h = (id as f64 * 137.508).rem_euclid(360.0) / 60.0;
    let (s, v) = (0.65, if id % 2 == 0 { 0.95 } else { 0.75 });
    let c = v * s;
    let x = c * (1.0 - (h % 2.0 - 1.0).abs());
    let (r, g, b) = match h as u32 {
        0 => (c, x, 0.0),
        1 => (x, c, 0.0),
        2 => (0.0, c, x),
        3 => (0.0, x, c),
        4 => (x, 0.0, c),
        _ => (c, 0.0, x),
    };
    let m = v - c;
    [r, g, b].map(|u| ((u + m) * 255.0).round() as u8)
}

#[cfg(test)]
mod tests {
    use super::*;
    use guaraci_data::phantom::{PhantomMedium, PhantomOrgan};

    #[test]
    fn export_round_trip() {
        let ph = Phantom {
            name: "tiny".into(),
            title: "test".into(),
            dims: [3, 2, 2],
            spacing_mm: [2.0, 2.0, 5.0],
            ids: vec![0, 1, 1, 0, 2, 2, 0, 1, 1, 0, 2, 2],
            organs: vec![
                PhantomOrgan {
                    id: 1,
                    name: "Liver".into(),
                    medium: Some(1),
                    density: Some(1.06),
                },
                PhantomOrgan {
                    id: 2,
                    name: "Kidney, left, cortex".into(),
                    medium: Some(1),
                    density: Some(1.05),
                },
                PhantomOrgan {
                    id: 3,
                    name: "Uterus".into(),
                    medium: None,
                    density: None,
                },
            ],
            media: vec![PhantomMedium {
                id: 1,
                name: "soft".into(),
                fractions: vec![(1, 0.1), (8, 0.9)],
            }],
        };
        let dir = std::env::temp_dir().join(format!("guaraci_export_{}", std::process::id()));
        let files = export_phantom(&ph, "body", &dir).unwrap();
        assert!(files[1].ends_with("body_labels.nii.gz"));
        let labels = guaraci_image::read(&files[1], None).unwrap();
        assert_eq!(labels.dims, [3, 2, 2]);
        assert_eq!(labels.spacing, [2.0, 2.0, 5.0]);
        // the dose-map frame: corner of the first voxel at the origin
        assert_eq!(labels.origin, [1.0, 1.0, 2.5]);
        assert_eq!(labels.data, guaraci_image::Data::U8(ph.ids.clone()));
        let dens = guaraci_image::read(&files[0], None).unwrap();
        assert_eq!(dens.origin, labels.origin);
        let guaraci_image::Data::F32(d) = dens.data else {
            panic!()
        };
        assert_eq!(d[1], 1.06);
        assert_eq!(d[4], 1.05);
        assert_eq!(d[0], 0.001205);
        let table = std::fs::read_to_string(&files[2]).unwrap();
        assert!(table.contains("\n1 liver "));
        assert!(table.contains("\n2 kidney_left_cortex "));
        assert!(!table.contains("uterus"), "absent organs are not listed");
        let organs = std::fs::read_to_string(&files[3]).unwrap();
        assert!(
            organs.contains("\n2,kidney_left_cortex,\"Kidney, left, cortex\",1,1.05,4\n"),
            "{organs}"
        );
        let media = std::fs::read_to_string(&files[4]).unwrap();
        assert!(media.contains("\n1,\"soft\",8,0.9\n"), "{media}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
