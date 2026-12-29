//! `guaraci run <input>`: build the problem, run it and write the results.

use crate::data::ensure;
use crate::{check, report, BUILTINS};
use guaraci_core::problem::{Normalization, Probe, Problem, MEV_TO_J};
use guaraci_cpu::{Options, Results, RngChoice};
use guaraci_data::library::{data_dir, load_decay, load_electron, load_photon, load_relaxation, Kind, Provenance};
use guaraci_input::config::{Backend, Emission, RngKind};
use guaraci_input::{load, Config, Diagnostic};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Arc;
use std::time::{Duration, Instant};

pub struct RunArgs {
    pub input: PathBuf,
    pub output: Option<PathBuf>,
    pub histories: Option<u64>,
    pub threads: Option<usize>,
    pub offline: bool,
}

pub fn run(args: RunArgs) -> Result<(), ()> {
    let prog = load(&args.input, BUILTINS).map_err(|(p, d)| report(&d, &p.sources))?;
    let mut config = Config::from_program(&prog).map_err(|d| report(&d, &prog.sources))?;
    report(&config.warnings, &prog.sources);
    if let Some(h) = args.histories {
        config.run.histories = h;
    }
    if let Some(t) = args.threads {
        config.run.threads = t;
    }
    if config.run.backend == Backend::Cuda {
        eprintln!("error: the CUDA backend is not available yet; use `backend = cpu`");
        return Err(());
    }
    let offline = args.offline || std::env::var_os("GUARACI_OFFLINE").is_some();

    // ---- data
    let lib = config.physics.data.clone();
    ensure(&lib, Kind::Photoatomic, offline)?;
    let needs_decay = config
        .sources
        .iter()
        .any(|s| matches!(s.emission, Emission::Nuclide { .. }));
    if needs_decay {
        ensure("endfb8", Kind::Decay, offline)?;
    }
    if config.physics.electrons {
        ensure("endfb8", Kind::Electron, offline)?;
    }
    if config.physics.fluorescence {
        ensure("endfb8", Kind::Relaxation, offline)?;
    }
    for v in &config.volumes {
        if let guaraci_input::config::Shape::Phantom { name, .. } = &v.shape {
            let spec = guaraci_data::phantom::phantom_spec(&name.node).expect("checked by the config");
            ensure(spec.library, Kind::Phantoms, offline)?;
        }
    }
    let dir = data_dir();
    let (photon_prov, photon) = load_photon(&dir, &lib).map_err(|e| eprintln!("error: {e}"))?;
    let electron = if config.physics.electrons {
        Some(load_electron(&dir, "endfb8").map_err(|e| eprintln!("error: {e}"))?)
    } else {
        None
    };
    let relaxation = if config.physics.fluorescence {
        Some(load_relaxation(&dir, "endfb8").map_err(|e| eprintln!("error: {e}"))?)
    } else {
        None
    };
    let decay = if needs_decay {
        Some(load_decay(&dir, "endfb8").map_err(|e| eprintln!("error: {e}"))?)
    } else {
        None
    };

    // ---- problem
    eprintln!("Preparing geometry and cross-section tables...");
    let images = crate::image::load_voxels(&config, &args.input).map_err(|d| report(&d, &prog.sources))?;
    let problem = Problem::build_with(
        &config,
        &photon,
        decay.as_ref().map(|d| &d.1),
        electron.as_ref().map(|d| &d.1),
        relaxation.as_ref().map(|d| &d.1),
        &images,
    )
    .map_err(|d: Vec<Diagnostic>| report(&d, &prog.sources))?;
    if !problem.warnings.is_empty() {
        report(&problem.warnings, &prog.sources);
    }
    drop(photon);

    // ---- output directory
    let stem = args
        .input
        .file_stem()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| "guaraci".into());
    let out = args
        .output
        .clone()
        .unwrap_or_else(|| PathBuf::from(format!("{stem}_results")));
    std::fs::create_dir_all(&out).map_err(|e| eprintln!("error: cannot create {}: {e}", out.display()))?;

    // ---- run
    let opts = Options {
        histories: config.run.histories,
        batches: config.run.batches,
        seed: config.run.seed,
        rng: match config.run.rng {
            RngKind::Philox => RngChoice::Philox,
            RngKind::Xoshiro => RngChoice::Xoshiro,
            RngKind::Pcg => RngChoice::Pcg,
            RngKind::Mt19937 => RngChoice::Mt19937,
        },
        threads: config.run.threads,
    };
    let done = Arc::new(AtomicU64::new(0));
    let stop = Arc::new(AtomicBool::new(false));
    {
        let stop = stop.clone();
        let _ = ctrlc::set_handler(move || {
            if stop.swap(true, Ordering::SeqCst) {
                std::process::exit(130);
            }
            eprintln!("\nStopping after the current batch (press Ctrl-C again to quit now)...");
        });
    }
    let finished = Arc::new(AtomicBool::new(false));
    let printer = {
        let (done, finished) = (done.clone(), finished.clone());
        let total = opts.histories;
        std::thread::spawn(move || progress(&done, &finished, total))
    };
    let results = guaraci_cpu::run(&problem, &opts, &done, &stop);
    finished.store(true, Ordering::SeqCst);
    let _ = printer.join();

    // ---- write
    let mut files = Vec::new();
    for (pi, probe) in problem.probes.iter().enumerate() {
        match write_probe(&out, &problem, &results, pi, probe) {
            Ok(mut f) => files.append(&mut f),
            Err(e) => {
                eprintln!("error: writing probe `{}`: {e}", probe.name());
                return Err(());
            }
        }
    }
    // the anatomy of phantoms with `export = on`, in the frame of their dose maps
    for v in &config.volumes {
        let guaraci_input::config::Shape::Phantom { export: true, .. } = &v.shape else {
            continue;
        };
        if let Some(ph) = images.get(&v.name.node).and_then(|im| im.phantom.as_ref()) {
            let written = crate::data::export_phantom(ph, &v.name.node, &out).map_err(|e| {
                eprintln!("error: writing phantom `{}`: {e}", v.name.node);
            })?;
            files.extend(
                written
                    .iter()
                    .filter_map(|f| f.file_name().map(|n| n.to_string_lossy().to_string())),
            );
        }
    }
    let input_copy = out.join("input");
    let _ = std::fs::create_dir_all(&input_copy);
    for f in prog.sources.files().iter().filter(|f| f.path.is_some()) {
        let name = Path::new(&f.display)
            .file_name()
            .map(|n| n.to_owned())
            .unwrap_or_default();
        let _ = std::fs::write(input_copy.join(name), f.text());
    }
    let text = report_text(
        &config,
        &prog,
        &problem,
        &results,
        &photon_prov,
        decay.as_ref().map(|d| &d.0),
        electron.as_ref().map(|d| &d.0),
        relaxation.as_ref().map(|d| &d.0),
        &files,
        &args.input,
    );
    let report_path = out.join("report.txt");
    std::fs::write(&report_path, &text).map_err(|e| eprintln!("error: {e}"))?;

    println!("{}", summary(&problem, &results));
    println!("Results in {}/ (report.txt, {})", out.display(), files.join(", "));
    if results.interrupted {
        println!(
            "Note: the run was stopped early; results use {} histories.",
            results.total.histories
        );
    }
    Ok(())
}

fn progress(done: &AtomicU64, finished: &AtomicBool, total: u64) {
    let start = Instant::now();
    let tty = std::io::IsTerminal::is_terminal(&std::io::stderr());
    let mut last_print = Instant::now() - Duration::from_secs(10);
    loop {
        let fin = finished.load(Ordering::SeqCst);
        let d = done.load(Ordering::Relaxed);
        let interval = if tty {
            Duration::from_millis(250)
        } else {
            Duration::from_secs(10)
        };
        if fin || last_print.elapsed() >= interval {
            last_print = Instant::now();
            let t = start.elapsed().as_secs_f64();
            let rate = d as f64 / t.max(1e-9);
            let frac = d as f64 / total.max(1) as f64;
            let eta = if d > 0 {
                (total - d.min(total)) as f64 / rate
            } else {
                f64::NAN
            };
            let width = 30;
            let filled = (frac * width as f64) as usize;
            let line = format!(
                "  [{}{}] {:>5.1}%  {:.3e} histories/s  elapsed {}  left {}",
                "=".repeat(filled.min(width)),
                " ".repeat(width - filled.min(width)),
                frac * 100.0,
                rate,
                clock(t),
                if eta.is_finite() { clock(eta) } else { "?".into() }
            );
            if tty {
                eprint!("\r{line}");
            } else {
                eprintln!("{line}");
            }
            let _ = std::io::stderr().flush();
        }
        if fin {
            if tty {
                eprintln!();
            }
            return;
        }
        std::thread::sleep(Duration::from_millis(100));
    }
}

/// Relative uncertainty as a percentage with two significant digits.
fn pct(rel: f64) -> String {
    if !rel.is_finite() {
        return "–".into();
    }
    let p = rel * 100.0;
    if p == 0.0 {
        "0 %".into()
    } else if p < 0.1 {
        format!("{p:.1e} %")
    } else {
        format!("{p:.2} %")
    }
}

fn clock(s: f64) -> String {
    let s = s.round() as u64;
    if s >= 3600 {
        format!("{}h{:02}m", s / 3600, s % 3600 / 60)
    } else if s >= 60 {
        format!("{}m{:02}s", s / 60, s % 60)
    } else {
        format!("{s}s")
    }
}

/// Factor and unit name for doses.
fn dose_unit(p: &Problem) -> (f64, &'static str) {
    match p.normalization {
        Normalization::PerDecay => (1.0, "Gy per decay"),
        Normalization::PerSecond { activity } => (activity, "Gy/s"),
        Normalization::Total { decays } => (decays, "Gy"),
    }
}

fn write_probe(out: &Path, p: &Problem, r: &Results, pi: usize, probe: &Probe) -> std::io::Result<Vec<String>> {
    let (scale, unit) = dose_unit(p);
    match probe {
        Probe::DoseGrid {
            output,
            origin,
            spacing,
            dims,
            mass_kg,
            frame_shift,
            ..
        } => {
            let origin = &(*origin + *frame_shift);
            let n = mass_kg.len();
            let mut dose = vec![0f32; n];
            let mut unc = vec![0f32; n];
            for i in 0..n {
                let (m, e) = r.mean_and_error(pi, i);
                if mass_kg[i] > 0.0 && m > 0.0 {
                    dose[i] = (m * MEV_TO_J / mass_kg[i] * scale) as f32;
                    unc[i] = (e / m) as f32;
                }
            }
            // absorbed dose in `unit`, and its relative standard uncertainty (1 σ);
            // NIfTI when the name asks for it, MetaImage otherwise
            let (base, ext) = match [".nii.gz", ".nii", ".mha", ".mhd"]
                .iter()
                .find(|e| output.ends_with(*e))
            {
                Some(e) => (&output[..output.len() - e.len()], *e),
                None => (output.as_str(), ".mhd"),
            };
            let unc_name = format!("{base}_uncertainty{ext}");
            write_image(&out.join(output), &dose, origin, spacing, dims)?;
            write_image(&out.join(&unc_name), &unc, origin, spacing, dims)?;
            Ok(vec![output.clone(), unc_name])
        }
        Probe::OrganDose {
            output,
            organs,
            mass_kg,
            voxels,
            saf,
            ..
        } => {
            let emitted = r.total.emitted / r.total.histories.max(1) as f64;
            let mut s = if *saf {
                "organ,voxels,mass_g,absorbed_fraction,saf_per_kg,uncertainty_percent\n".to_string()
            } else {
                "organ,voxels,mass_g,energy_MeV_per_decay,dose,dose_unit,uncertainty_percent\n".to_string()
            };
            for (k, (organ, _)) in organs.iter().enumerate() {
                let (m, e) = r.mean_and_error(pi, k);
                let rel = if m > 0.0 { 100.0 * e / m } else { f64::NAN };
                if *saf {
                    let phi = if emitted > 0.0 { m / emitted } else { 0.0 };
                    let saf = if mass_kg[k] > 0.0 { phi / mass_kg[k] } else { 0.0 };
                    let _ = writeln!(
                        s,
                        "{},{},{:.6e},{:.6e},{:.6e},{:.3}",
                        organ,
                        voxels[k],
                        mass_kg[k] * 1e3,
                        phi,
                        saf,
                        rel
                    );
                } else {
                    let dose = if mass_kg[k] > 0.0 {
                        m * MEV_TO_J / mass_kg[k] * scale
                    } else {
                        0.0
                    };
                    let _ = writeln!(
                        s,
                        "{},{},{:.6e},{:.6e},{:.6e},{unit},{:.3}",
                        organ,
                        voxels[k],
                        mass_kg[k] * 1e3,
                        m,
                        dose,
                        rel
                    );
                }
            }
            std::fs::write(out.join(output), s)?;
            Ok(vec![output.clone()])
        }
        Probe::Dvh {
            output,
            grid,
            volume,
            organs,
            bins,
            ..
        } => {
            let Probe::DoseGrid { mass_kg, .. } = &p.probes[*grid] else {
                unreachable!("checked when the problem was built")
            };
            let g = p.geometry.volumes[*volume].grid.as_ref().expect("DVHs are on voxels");
            let labels = g.labels.as_ref().expect("organs come with labels");
            let dose_of = |i: usize| {
                let (m, _) = r.mean_and_error(*grid, i);
                if mass_kg[i] > 0.0 {
                    m * MEV_TO_J / mass_kg[i] * scale
                } else {
                    0.0
                }
            };
            // doses of the voxels of each organ (or group)
            let mut per_organ: Vec<Vec<f64>> = vec![Vec::new(); organs.len()];
            let mut slots: Vec<Vec<usize>> = vec![Vec::new(); g.organs.len()];
            for (k, (_, members)) in organs.iter().enumerate() {
                for &o in members {
                    slots[o as usize].push(k);
                }
            }
            for (i, &l) in labels.iter().enumerate() {
                if l != guaraci_core::voxel::NO_ORGAN {
                    for &k in &slots[l as usize] {
                        per_organ[k].push(dose_of(i));
                    }
                }
            }
            let dmax = per_organ.iter().flatten().copied().fold(0.0, f64::max);
            let mut s = format!("dose_{}", unit.replace(' ', "_").replace('/', "_per_"));
            for (name, _) in organs {
                let _ = write!(s, ",{name}");
            }
            s.push('\n');
            for b in 0..=*bins {
                let d = dmax * b as f64 / *bins as f64;
                let _ = write!(s, "{d:.6e}");
                for doses in &per_organ {
                    // fraction of the organ's voxels with at least dose d
                    let f = if doses.is_empty() {
                        0.0
                    } else {
                        doses.iter().filter(|&&x| x >= d).count() as f64 / doses.len() as f64
                    };
                    let _ = write!(s, ",{f:.6}");
                }
                s.push('\n');
            }
            std::fs::write(out.join(output), s)?;
            Ok(vec![output.clone()])
        }
        Probe::VolumeDose {
            output,
            volumes,
            mass_kg,
            ..
        } => {
            let mut s = "volume,material,mass_g,energy_MeV_per_decay,dose,dose_unit,uncertainty_percent\n".to_string();
            for (k, &v) in volumes.iter().enumerate() {
                let (m, e) = r.mean_and_error(pi, k);
                let vol = &p.geometry.volumes[v];
                let dose = if mass_kg[k] > 0.0 {
                    m * MEV_TO_J / mass_kg[k] * scale
                } else {
                    0.0
                };
                let _ = writeln!(
                    s,
                    "{},{},{:.6e},{:.6e},{:.6e},{unit},{:.3}",
                    vol.name,
                    if vol.grid.is_some() {
                        "voxels"
                    } else {
                        p.materials[vol.material].name.as_str()
                    },
                    mass_kg[k] * 1e3,
                    m,
                    dose,
                    if m > 0.0 { 100.0 * e / m } else { f64::NAN }
                );
            }
            std::fs::write(out.join(output), s)?;
            Ok(vec![output.clone()])
        }
        Probe::Spectrum {
            output,
            emax,
            bins,
            volume_cm3,
            ..
        } => {
            let (fscale, funit) = match p.normalization {
                Normalization::PerDecay => (1.0, "cm^-2 per decay"),
                Normalization::PerSecond { activity } => (activity, "cm^-2 s^-1"),
                Normalization::Total { decays } => (decays, "cm^-2"),
            };
            let mut s = "energy_low_keV,energy_high_keV,fluence,fluence_per_keV,unit,uncertainty_percent\n".to_string();
            let w = emax / *bins as f64 * 1e3;
            for b in 0..*bins {
                let (m, e) = r.mean_and_error(pi, b);
                let f = m / volume_cm3 * fscale;
                let _ = writeln!(
                    s,
                    "{:.4},{:.4},{:.6e},{:.6e},{funit},{:.3}",
                    b as f64 * w,
                    (b + 1) as f64 * w,
                    f,
                    f / w,
                    if m > 0.0 { 100.0 * e / m } else { f64::NAN }
                );
            }
            std::fs::write(out.join(output), s)?;
            Ok(vec![output.clone()])
        }
        Probe::PulseHeight { output, emax, bins, .. } => {
            let (scale, unit) = match p.normalization {
                Normalization::PerDecay => (1.0, "per history"),
                Normalization::PerSecond { activity } => (activity, "s^-1"),
                Normalization::Total { decays } => (decays, "counts"),
            };
            let mut s = "energy_low_keV,energy_high_keV,pulses,pulses_per_keV,unit,uncertainty_percent\n".to_string();
            let w = emax / *bins as f64 * 1e3;
            for b in 0..*bins {
                let (m, e) = r.mean_and_error(pi, b);
                let _ = writeln!(
                    s,
                    "{:.4},{:.4},{:.6e},{:.6e},{unit},{:.3}",
                    b as f64 * w,
                    (b + 1) as f64 * w,
                    m * scale,
                    m * scale / w,
                    if m > 0.0 { 100.0 * e / m } else { f64::NAN }
                );
            }
            std::fs::write(out.join(output), s)?;
            Ok(vec![output.clone()])
        }
    }
}

fn write_image(
    path: &Path,
    data: &[f32],
    origin: &guaraci_core::vec3::Vec3,
    spacing: &guaraci_core::vec3::Vec3,
    dims: &[usize; 3],
) -> std::io::Result<()> {
    // MetaImage uses mm and the centre of the first voxel as offset
    let off = (*origin + *spacing * 0.5) * 10.0;
    let image = guaraci_image::Image {
        dims: *dims,
        spacing: (*spacing * 10.0).to_array(),
        origin: off.to_array(),
        direction: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        data: guaraci_image::Data::F32(data.to_vec()),
        units: None,
    };
    let name = path.to_string_lossy();
    if name.ends_with(".nii") || name.ends_with(".nii.gz") {
        guaraci_image::nifti::write(path, &image).map_err(std::io::Error::other)
    } else {
        guaraci_image::metaimage::write(path, &image).map_err(std::io::Error::other)
    }
}

fn summary(p: &Problem, r: &Results) -> String {
    let mut o = String::new();
    let t = &r.total;
    let secs = r.elapsed.as_secs_f64();
    let _ = writeln!(
        o,
        "\nDone: {} histories in {} ({:.3e} histories/s, {} threads)",
        t.histories,
        clock(secs),
        t.histories as f64 / secs.max(1e-9),
        r.threads
    );
    let (scale, unit) = dose_unit(p);
    for (pi, probe) in p.probes.iter().enumerate() {
        match probe {
            Probe::VolumeDose {
                volumes, mass_kg, name, ..
            } => {
                let _ = writeln!(o, "  probe {name}:");
                for (k, &v) in volumes.iter().enumerate() {
                    let (m, e) = r.mean_and_error(pi, k);
                    let dose = if mass_kg[k] > 0.0 {
                        m * MEV_TO_J / mass_kg[k] * scale
                    } else {
                        0.0
                    };
                    let _ = writeln!(
                        o,
                        "    {:<16} {:.4e} {unit}  ± {}",
                        p.geometry.volumes[v].name,
                        dose,
                        pct(if m > 0.0 { e / m } else { f64::NAN })
                    );
                }
            }
            Probe::DoseGrid { name, mass_kg, .. } => {
                // the maximum of noisy voxels is meaningless: only voxels known to 10 % or better
                let mut best: Option<(f64, f64, usize)> = None;
                let mut reliable = 0usize;
                for (i, &mk) in mass_kg.iter().enumerate() {
                    let (m, e) = r.mean_and_error(pi, i);
                    let rel = e / m;
                    if mk <= 0.0 || m <= 0.0 || rel.is_nan() || rel > 0.10 {
                        continue;
                    }
                    reliable += 1;
                    let d = m / mk;
                    if best.is_none_or(|b| d > b.0) {
                        best = Some((d, e / m, i));
                    }
                }
                match best {
                    Some((d, rel, _)) => {
                        let _ = writeln!(
                            o,
                            "  probe {name}: maximum dose {:.4e} {unit} ± {} (among the {reliable} voxels with uncertainty ≤ 10 %)",
                            d * MEV_TO_J * scale,
                            pct(rel)
                        );
                    }
                    None => {
                        let _ = writeln!(
                            o,
                            "  probe {name}: no voxel has an uncertainty below 10 %; run more histories"
                        );
                    }
                }
            }
            Probe::OrganDose {
                name,
                organs,
                mass_kg,
                saf,
                ..
            } => {
                let emitted = r.total.emitted / r.total.histories.max(1) as f64;
                let _ = writeln!(o, "  probe {name}:");
                for (k, (org, _)) in organs.iter().enumerate() {
                    let (m, e) = r.mean_and_error(pi, k);
                    let value = if mass_kg[k] <= 0.0 {
                        "–".to_string()
                    } else if *saf {
                        format!("SAF {:.4e} kg^-1", m / emitted.max(1e-300) / mass_kg[k])
                    } else {
                        format!("{:.4e} {unit}", m * MEV_TO_J / mass_kg[k] * scale)
                    };
                    let _ = writeln!(
                        o,
                        "    {:<16} {value}  ± {}  ({:.4} kg)",
                        org,
                        pct(if m > 0.0 { e / m } else { f64::NAN }),
                        mass_kg[k]
                    );
                }
            }
            Probe::Dvh { .. } => {}
            Probe::Spectrum { name, volume_cm3, .. } => {
                let total: f64 = (0..probe.cells()).map(|b| r.mean_and_error(pi, b).0).sum();
                let _ = writeln!(
                    o,
                    "  probe {name}: total photon fluence {:.4e} cm^-2 per decay",
                    total / volume_cm3
                );
            }
            Probe::PulseHeight { name, bins, emax, .. } => {
                let (zero, _) = r.mean_and_error(pi, *bins);
                let (above, _) = r.mean_and_error(pi, bins + 1);
                let _ = writeln!(
                    o,
                    "  probe {name}: {:.4} of the histories deposit energy in the detector, {:.4} above {} keV; \
                     {:.4} deposit nothing",
                    1.0 - zero,
                    above,
                    (emax * 1e6).round() / 1e3,
                    zero
                );
            }
        }
    }
    o
}

/// Where the number of decays (or the activity) of each source comes from,
/// and how the doses follow from it.
fn normalisation_detail(c: &Config, p: &Problem) -> String {
    use guaraci_input::config::Placement;
    let mut o = String::new();
    if matches!(p.normalization, Normalization::PerDecay) {
        return o;
    }
    for s in &c.sources {
        let what = match (s.activity, s.duration, s.decays) {
            (_, _, Some(d)) => format!("cumulated activity {:.6e} MBq·h = {d:.6e} decays", d / 3.6e9),
            (Some(a), Some(t), _) => format!(
                "activity {:.6e} MBq × duration {:.6e} h = {:.6e} decays",
                a / 1e6,
                t / 3600.0,
                a * t
            ),
            (Some(a), None, _) => format!("activity {:.6e} MBq", a / 1e6),
            _ => continue,
        };
        let _ = writeln!(o, "  {}: {what}", s.name);
        if let Placement::Map { image, .. } = &s.placement {
            let _ = writeln!(
                o,
                "    the activity map \"{}\" only gives how the decays are shared among its voxels \
                 (its values are relative); the total comes from the line above",
                image.node
            );
        }
    }
    let rule = match p.normalization {
        Normalization::Total { .. } => "dose = energy deposited per decay × decays ÷ mass",
        _ => "dose rate = energy deposited per decay × activity (decays/s) ÷ mass",
    };
    let _ = writeln!(o, "  {rule}");
    o
}

#[allow(clippy::too_many_arguments)]
fn report_text(
    c: &Config,
    prog: &guaraci_input::Program,
    p: &Problem,
    r: &Results,
    photon: &Provenance,
    decay: Option<&Provenance>,
    electron: Option<&Provenance>,
    relaxation: Option<&Provenance>,
    files: &[String],
    input: &Path,
) -> String {
    let mut o = String::new();
    let line = "=".repeat(78);
    let _ = writeln!(
        o,
        "{line}\nGuaraci {} — simulation report\n{line}",
        guaraci_core::VERSION_LINE
    );
    let _ = writeln!(o, "Input       {}", input.display());
    let _ = writeln!(
        o,
        "Files read  {}",
        prog.sources
            .files()
            .iter()
            .filter(|f| f.path.is_some())
            .map(|f| f.display.as_str())
            .collect::<Vec<_>>()
            .join(", ")
    );
    let _ = writeln!(o, "A copy of every input file is in input/.\n");

    let _ = writeln!(o, "{}", check::describe(c, &prog.sources));

    let _ = writeln!(o, "Data");
    let _ = writeln!(o, "  photon interactions  {} — {}", photon.title, photon.source);
    let _ = writeln!(
        o,
        "                       sha256 {}, installed {}",
        photon.sha256, photon.installed
    );
    if let Some(d) = decay {
        let _ = writeln!(o, "  radioactive decay    {} — {}", d.title, d.source);
        let _ = writeln!(
            o,
            "                       sha256 {}, installed {}",
            d.sha256, d.installed
        );
    }
    if let Some(e) = electron {
        let _ = writeln!(o, "  electrons            {} — {}", e.title, e.source);
        let _ = writeln!(
            o,
            "                       sha256 {}, installed {}",
            e.sha256, e.installed
        );
        let _ = writeln!(
            o,
            "  mean excitation      ICRU Report 37 (Bragg rule, condensed-phase values)"
        );
    }
    if let Some(e) = relaxation {
        let _ = writeln!(o, "  atomic relaxation    {} — {}", e.title, e.source);
        let _ = writeln!(
            o,
            "                       sha256 {}, installed {}",
            e.sha256, e.installed
        );
    }
    let _ = writeln!(
        o,
        "  materials            PNNL-15870 Rev. 1 (built-in database) and user definitions"
    );

    let _ = writeln!(o, "\nNormalisation");
    let _ = writeln!(
        o,
        "  {}",
        match p.normalization {
            Normalization::PerDecay => "Results are per decay (no activity given).".to_string(),
            Normalization::PerSecond { activity } =>
                format!("Results are per second for a total activity of {activity:.6e} Bq (dose rates)."),
            Normalization::Total { decays } => format!("Results are totals for {decays:.6e} decays."),
        }
    );
    let _ = write!(o, "{}", normalisation_detail(c, p));

    let t = &r.total;
    let n = t.histories.max(1) as f64;
    let _ = writeln!(o, "\nEnergy balance (per decay)");
    let _ = writeln!(o, "  emitted     {:.6e} MeV", t.emitted / n);
    let _ = writeln!(
        o,
        "  deposited   {:.6e} MeV  ({:.3} %)",
        t.deposited / n,
        100.0 * t.deposited / t.emitted.max(1e-300)
    );
    let _ = writeln!(
        o,
        "  escaped     {:.6e} MeV  ({:.3} %)",
        t.escaped / n,
        100.0 * t.escaped / t.emitted.max(1e-300)
    );
    for (k, name) in ["photons", "electrons", "positrons", "alphas"].iter().enumerate() {
        if t.escaped_count[k] > 0 {
            let _ = writeln!(
                o,
                "    {name:<10}{:.6e} MeV, {:.6e} particles",
                t.escaped_energy[k] / n,
                t.escaped_count[k] as f64 / n
            );
        }
    }
    let _ = writeln!(
        o,
        "  difference  {:.3e} %  (should be ~0)",
        100.0 * (t.emitted - t.deposited - t.escaped) / t.emitted.max(1e-300)
    );

    let _ = writeln!(o, "\nResults{}", summary(p, r));
    let _ = writeln!(o, "Files: {}", files.join(", "));
    let _ = writeln!(
        o,
        "  .mhd/.raw images open in 3D Slicer, ImageJ/Fiji and Amide (spacing and offset in mm)."
    );
    let _ = writeln!(
        o,
        "  Uncertainties are 1 standard deviation of the mean, from {} batches.",
        r.batches
    );

    let _ = writeln!(o, "\nRun");
    let _ = writeln!(o, "  photons tracked  {}", t.photons);
    let _ = writeln!(
        o,
        "  time             {:.2} s on {} threads",
        r.elapsed.as_secs_f64(),
        r.threads
    );
    let _ = writeln!(
        o,
        "  speed            {:.4e} histories/s",
        n / r.elapsed.as_secs_f64().max(1e-9)
    );
    if r.interrupted {
        let _ = writeln!(o, "  NOTE             stopped early by the user");
    }
    let _ = writeln!(o, "\nLimitations of this version");
    if p.electrons {
        let _ = writeln!(
            o,
            "  - Electrons below the cut-off deposit their energy on the spot; no energy-loss straggling below"
        );
        let _ = writeln!(
            o,
            "    the δ-ray and bremsstrahlung thresholds; positrons do not annihilate in flight."
        );
        let _ = writeln!(
            o,
            "  - Auger and conversion electrons are emitted with the decay, but not after photoelectric absorption."
        );
    } else {
        let _ = writeln!(o, "  - Electrons (β, Auger, conversion, Compton and photo-electrons) deposit their energy at the point where they are created.");
    }
    let _ = writeln!(
        o,
        "  - No fluorescence after photoelectric absorption; no Doppler broadening in Compton scattering."
    );
    let _ = writeln!(o, "  - The dose in a voxel cut by a boundary is the mean over the materials it contains (mass from 27 points per voxel).");
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The report says where the number of decays comes from.
    #[test]
    fn normalisation_names_the_cumulated_activity() {
        let Some(dir) = std::env::var_os("GUARACI_TEST_DATA").map(PathBuf::from) else {
            return;
        };
        let photon = load_photon(&dir, "endfb8").unwrap().1;
        let text = "[world]\nmaterial = Water\nsize = 10 cm\n\
                    [source]\nenergy = 100 keV\nposition = [0, 0, 0]\ncumulated_activity = 2 MBq*h\n";
        let prog = guaraci_input::load_str("n.gci", text, BUILTINS)
            .map_err(|(_, d)| d)
            .unwrap();
        let c = Config::from_program(&prog).unwrap();
        let p = Problem::build(&c, &photon, None, None, None).unwrap();
        let s = normalisation_detail(&c, &p);
        assert!(
            s.contains("cumulated activity 2.000000e0 MBq·h = 7.200000e9 decays"),
            "{s}"
        );
        assert!(s.contains("dose = energy deposited per decay × decays ÷ mass"), "{s}");
    }
}
