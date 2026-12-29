//! `guaraci check <input>`: validate and describe a simulation.

use crate::{report, BUILTINS};
use guaraci_data::library::{data_dir, installed, library_info, load_decay, Kind};
use guaraci_input::config::{Composition, Emission, Placement, ProbeKind, Shape, VoxelKind};
use guaraci_input::{load, Config};
use std::fmt::Write as _;
use std::path::Path;

pub fn run(input: &Path) -> Result<(), ()> {
    let prog = match load(input, BUILTINS) {
        Ok(p) => p,
        Err((prog, diags)) => {
            report(&diags, &prog.sources);
            return Err(());
        }
    };
    let config = match Config::from_program(&prog) {
        Ok(c) => c,
        Err(diags) => {
            report(&diags, &prog.sources);
            return Err(());
        }
    };
    report(&config.warnings, &prog.sources);
    let images = crate::image::load_voxels(&config, input).map_err(|d| report(&d, &prog.sources))?;
    print!("{}", describe(&config, &prog.sources));
    for (name, im) in &images {
        println!(
            "  {name}: {} × {} × {} voxels of {} × {} × {} mm",
            im.dims[0],
            im.dims[1],
            im.dims[2],
            trim(im.spacing.x * 10.0),
            trim(im.spacing.y * 10.0),
            trim(im.spacing.z * 10.0)
        );
    }
    println!("\nInput is valid.");
    Ok(())
}

fn fmt_len(cm: f64) -> String {
    format!("{} cm", trim(cm))
}

fn trim(x: f64) -> String {
    let s = format!("{x:.6}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" {
        "0".into()
    } else {
        s.into()
    }
}

fn v3(v: [f64; 3]) -> String {
    format!("[{}, {}, {}] cm", trim(v[0]), trim(v[1]), trim(v[2]))
}

fn shape(s: &Shape) -> String {
    match s {
        Shape::Box { size } => format!("box {}", v3(*size)),
        Shape::Sphere { radius } => format!("sphere, radius {}", fmt_len(*radius)),
        Shape::Cylinder { radius, height } => {
            format!("cylinder, radius {}, height {}", fmt_len(*radius), fmt_len(*height))
        }
        Shape::Ellipsoid { semi_axes } => format!("ellipsoid, semi-axes {}", v3(*semi_axes)),
        Shape::Voxels {
            image,
            materials,
            kind: VoxelKind::Labels,
            organs,
            ..
        } => {
            let organs = if organs.is_empty() {
                String::new()
            } else {
                format!(", {} organ labels", organs.len())
            };
            format!("voxels from \"{}\" ({} materials{organs})", image.node, materials.len())
        }
        Shape::Phantom { name, export } => {
            let spec = guaraci_data::phantom::phantom_spec(&name.node).expect("checked by the config");
            let export = if *export {
                "; written as images with the results"
            } else {
                ""
            };
            format!(
                "reference phantom {} ({} × {} × {} voxels of {} × {} × {} mm{export})",
                spec.title,
                spec.dims[0],
                spec.dims[1],
                spec.dims[2],
                trim(spec.spacing_mm[0]),
                trim(spec.spacing_mm[1]),
                trim(spec.spacing_mm[2])
            )
        }
        Shape::Voxels { image, ct, .. } => {
            let cal = if ct.density.is_none() && ct.materials.is_none() {
                "Schneider et al. 2000 calibration".to_string()
            } else {
                "own calibration".to_string()
            };
            format!(
                "CT voxels from \"{}\" ({cal}, density bins of {} g/cm3)",
                image.node,
                trim(ct.density_step)
            )
        }
    }
}

/// Number with `n` significant digits, without trailing zeros.
fn sig(x: f64, n: usize) -> String {
    if x == 0.0 {
        return "0".into();
    }
    let mag = x.abs().log10().floor() as i32;
    if !(-4..6).contains(&mag) {
        return format!("{:.*e}", n.saturating_sub(1), x);
    }
    let decimals = (n as i32 - 1 - mag).max(0) as usize;
    trim_str(&format!("{x:.decimals$}"))
}

fn trim_str(s: &str) -> String {
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s.to_string()
    }
}

fn energy(mev: f64) -> String {
    if mev < 1.0 {
        format!("{} keV", sig(mev * 1e3, 6))
    } else {
        format!("{} MeV", sig(mev, 6))
    }
}

fn sig_energy(mev: f64) -> String {
    if mev < 1.0 {
        format!("{} keV", sig(mev * 1e3, 4))
    } else {
        format!("{} MeV", sig(mev, 4))
    }
}

fn activity(bq: f64) -> String {
    for (f, u) in [(1e12, "TBq"), (1e9, "GBq"), (1e6, "MBq"), (1e3, "kBq")] {
        if bq >= f {
            return format!("{} {u}", trim(bq / f));
        }
    }
    format!("{} Bq", trim(bq))
}

fn half_life(s: f64) -> String {
    if s.is_infinite() {
        return "stable".into();
    }
    for (f, u) in [(365.25 * 86400.0, "y"), (86400.0, "d"), (3600.0, "h"), (60.0, "min")] {
        if s >= f {
            return format!("{:.4} {u}", s / f)
                .trim_end_matches('0')
                .trim_end_matches('.')
                .to_string();
        }
    }
    format!("{} s", trim(s))
}

pub fn describe(c: &Config, sources: &guaraci_input::SourceMap) -> String {
    let mut o = String::new();
    let r = &c.run;
    let _ = writeln!(o, "Run");
    let _ = writeln!(o, "  histories  {}", r.histories);
    let _ = writeln!(o, "  batches    {}", r.batches);
    let _ = writeln!(o, "  random     {} (seed {})", r.rng.name(), r.seed);
    let backend = match r.backend {
        guaraci_input::config::Backend::Cpu => "CPU",
        guaraci_input::config::Backend::Cuda => "CUDA (GPU)",
    };
    let _ = writeln!(
        o,
        "  backend    {backend}{}",
        if r.threads == 0 {
            ", all CPU cores".to_string()
        } else {
            format!(", {} threads", r.threads)
        }
    );

    let p = &c.physics;
    let _ = writeln!(o, "\nPhysics  (list {})", p.list);
    let dir = data_dir();
    let lib = library_info(&p.data);
    let title = lib.map(|l| l.title).unwrap_or("?");
    let state = |kind| match installed(&dir, &p.data, kind) {
        Some(_) => "installed".to_string(),
        None => match lib.and_then(|l| l.components.iter().find(|c| c.kind == kind)) {
            Some(comp) if comp.url.is_some() => "will be downloaded on the first run".to_string(),
            Some(comp) => format!(
                "NOT INSTALLED — download it from {} and run `guaraci data install {} --from <file>`",
                comp.page, p.data
            ),
            None => "not available in this library".to_string(),
        },
    };
    let _ = writeln!(
        o,
        "  data           {title}, photon interactions: {}",
        state(Kind::Photoatomic)
    );
    let onoff = |b: bool| if b { "on" } else { "off" };
    let _ = writeln!(o, "  photoelectric  {}", onoff(p.photoelectric));
    let compton = match p.compton {
        Some(guaraci_input::config::ComptonModel::KleinNishinaSf) => {
            "on, Klein-Nishina with incoherent scattering function S(x,Z)"
        }
        Some(guaraci_input::config::ComptonModel::KleinNishina) => "on, Klein-Nishina (free electron at rest)",
        None => "off",
    };
    let _ = writeln!(o, "  compton        {compton}");
    let _ = writeln!(o, "  rayleigh       {}", onoff(p.rayleigh));
    let _ = writeln!(o, "  pair           {}", onoff(p.pair));
    let _ = writeln!(o, "  photon cut     {}", energy(p.photon_cut));
    if p.fluorescence {
        let _ = writeln!(
            o,
            "  fluorescence   on: photoelectric absorption per subshell, Compton scattering on bound\n\
             \x20                electrons; vacancies relax by X-rays and Auger electrons (EADL,\n\
             \x20                ENDF/B-VIII.0 atomic relaxation data: {})",
            if installed(&dir, "endfb8", Kind::Relaxation).is_some() {
                "installed"
            } else {
                "will be downloaded on the first run"
            }
        );
        if p.electron_impact_ionisation {
            let _ = writeln!(
                o,
                "  electron impact ionisation  on: inner-shell vacancies along electron steps (EEDL)"
            );
        }
    } else {
        let _ = writeln!(
            o,
            "  fluorescence   off: the photoelectron takes the whole photon energy"
        );
    }
    if p.electrons {
        let _ = writeln!(
            o,
            "  electrons      transported (electrons and positrons), cut-off {}",
            energy(p.electron_cut)
        );
        let _ = writeln!(
            o,
            "                 mixed condensed history: continuous loss with the restricted stopping power\n\
             \x20                (Bethe, ICRU 37 mean excitation energies); δ-rays above the cut-off (Møller,\n\
             \x20                Bhabha) and bremsstrahlung photons above the photon cut (library spectra)\n\
             \x20                produced one by one; multiple scattering matched to the elastic transport\n\
             \x20                mean free path; positrons annihilate in flight (Heitler) or at rest into\n\
             \x20                two photons; pairs share the energy by the Bethe–Heitler cross section"
        );
        let alphas = c.sources.iter().any(|s| {
            matches!(
                s.emission,
                guaraci_input::config::Emission::Lines {
                    particle: guaraci_input::config::SourceParticle::Alpha,
                    ..
                }
            )
        });
        if alphas {
            let _ = writeln!(
                o,
                "  alphas         transported, cut-off {}\n\
                 \x20                continuous slowing down: ICRU 49 electronic stopping (Bethe above 8 MeV)\n\
                 \x20                and ZBL nuclear stopping; straggling; δ-rays above the electron cut-off",
                energy(p.alpha_cut)
            );
        }
    } else {
        let _ = writeln!(
            o,
            "  electrons      deposited where they are created (list photon_local)"
        );
    }

    let _ = writeln!(o, "\nGeometry");
    let _ = writeln!(o, "  world  box {}  {}", v3(c.world.size), c.world.material.node);
    fn tree(c: &Config, parent: Option<&str>, depth: usize, o: &mut String) {
        for v in c
            .volumes
            .iter()
            .filter(|v| v.parent.as_ref().map(|p| p.node.as_str()).filter(|p| *p != "world") == parent)
        {
            let material = match &v.shape {
                Shape::Voxels { .. } | Shape::Phantom { .. } => String::new(),
                _ => format!("  {}", v.material.node),
            };
            let _ = writeln!(
                o,
                "  {}{}  {}{}  at {}",
                "  ".repeat(depth + 1),
                v.name.node,
                shape(&v.shape),
                material,
                v3(v.center)
            );
            tree(c, Some(&v.name.node), depth + 1, o);
        }
    }
    tree(c, None, 0, &mut o);

    let used: std::collections::BTreeSet<&str> = std::iter::once(c.world.material.node.as_str())
        .chain(c.volumes.iter().flat_map(|v| {
            match &v.shape {
                Shape::Voxels { materials, ct, .. } => materials
                    .iter()
                    .map(|m| m.1.node.as_str())
                    .chain(ct.materials.iter().flatten().map(|m| m.1.node.as_str()))
                    .collect(),
                Shape::Phantom { .. } => Vec::new(),
                _ => vec![v.material.node.as_str()],
            }
        }))
        .collect();
    let _ = writeln!(o, "\nMaterials");
    for name in used {
        let Some(m) = c.material(name) else { continue };
        let comp = match &m.composition {
            Composition::Formula(f) => format!("formula {}", f.node),
            Composition::MassFractions(v) => {
                let total: f64 = v.iter().map(|x| x.1).sum();
                v.iter()
                    .map(|(e, w)| format!("{} {}", e.node, sig(w / total, 4)))
                    .collect::<Vec<_>>()
                    .join(", ")
            }
        };
        let from = m
            .copied_from
            .as_ref()
            .map(|f| format!(" (copy of {f})"))
            .unwrap_or_default();
        let _ = writeln!(o, "  {name}{from}: {} g/cm3", trim(m.density));
        if let Some(t) = &m.title {
            let _ = writeln!(
                o,
                "      {t}{}",
                m.number
                    .map(|n| format!(", PNNL-15870 Rev. 1 no. {n}"))
                    .unwrap_or_default()
            );
        }
        let _ = writeln!(o, "      {comp}");
    }

    let _ = writeln!(o, "\nSources");
    let decay = c
        .sources
        .iter()
        .any(|s| matches!(s.emission, Emission::Nuclide { .. }))
        .then(|| load_decay(&dir, "endfb8").ok())
        .flatten();
    for s in &c.sources {
        let place = match &s.placement {
            Placement::In(v) => format!("uniform in {}", v.node),
            Placement::Point(p) => format!("point at {}", v3(*p)),
            Placement::Map { image, volume, .. } => {
                format!("activity map \"{}\" registered to {}", image.node, volume.node)
            }
        };
        let place = match s.direction {
            Some(d) => format!("{place}, beam along [{}, {}, {}]", trim(d[0]), trim(d[1]), trim(d[2])),
            None => format!("{place}, isotropic"),
        };
        let act = match (s.activity, s.duration, s.decays) {
            (_, _, Some(d)) => format!(", cumulated activity {d:.4e} decays"),
            (Some(a), Some(t), _) => format!(", {} for {} s ({:.4e} decays)", activity(a), trim(t), a * t),
            (Some(a), None, _) => format!(", {}", activity(a)),
            _ => ", results per decay".into(),
        };
        match &s.emission {
            Emission::Nuclide { id, .. } => {
                let _ = writeln!(o, "  {}  {id}  {place}{act}", s.name);
                match &decay {
                    Some((prov, d)) => match d.get(id) {
                        Some(n) => {
                            let alphas = if n.mean_heavy_energy > 0.0 {
                                format!(", {} in alphas and recoils", sig_energy(n.mean_heavy_energy))
                            } else {
                                String::new()
                            };
                            let _ = writeln!(
                                o,
                                "      half-life {}; per decay: {} in photons, {} in electrons{alphas} ({})",
                                half_life(n.half_life),
                                sig_energy(n.discrete_photon_energy()),
                                sig_energy(n.mean_electron_energy),
                                prov.title
                            );
                            if s.atomic_cascade {
                                let _ = writeln!(
                                    o,
                                    "      X-rays and Auger electrons from the atomic cascade (EADL) of the\n\
                                     \x20     electron-capture and internal-conversion vacancies"
                                );
                            }
                            if s.chain {
                                let (chain, notes) = guaraci_core::problem::decay_chain(d, n);
                                let members = chain
                                    .iter()
                                    .skip(1)
                                    .map(|(m, w)| format!("{} ({})", m.id, trim(*w)))
                                    .collect::<Vec<_>>();
                                let _ = writeln!(
                                    o,
                                    "      chain in secular equilibrium, decays per decay of {id}: {}",
                                    if members.is_empty() {
                                        "no radioactive daughters".to_string()
                                    } else {
                                        members.join(", ")
                                    }
                                );
                                for note in notes {
                                    let _ = writeln!(o, "      note: {note}");
                                }
                            }
                            for l in n.photons.iter().take(4) {
                                let _ = writeln!(
                                    o,
                                    "      {:>12}  {:>8.4} %  {:?}",
                                    energy(l.energy),
                                    l.intensity * 100.0,
                                    l.kind
                                );
                            }
                            if n.photons.len() > 4 {
                                let _ = writeln!(o, "      ... {} more lines", n.photons.len() - 4);
                            }
                            if n.photons.is_empty() {
                                let _ = writeln!(o, "      no photon lines");
                            }
                        }
                        None => {
                            let _ = writeln!(o, "      WARNING: {id} is not in {}", prov.title);
                        }
                    },
                    None => {
                        let _ = writeln!(
                            o,
                            "      decay data (ENDF/B-VIII.0) will be downloaded on the first run"
                        );
                    }
                }
            }
            Emission::Lines { particle, lines } => {
                let ls = lines
                    .iter()
                    .map(|(e, i)| format!("{} ({}/decay)", energy(*e), trim(*i)))
                    .collect::<Vec<_>>()
                    .join(", ");
                let _ = writeln!(o, "  {}  {} {ls}  {place}{act}", s.name, particle.name());
            }
        }
    }

    let _ = writeln!(o, "\nProbes");
    for pr in &c.probes {
        let what = match &pr.kind {
            ProbeKind::DoseGrid {
                region,
                voxel: Some(voxel),
            } => format!("dose grid over {}, voxels {}", region.node, v3(*voxel)),
            ProbeKind::DoseGrid { region, voxel: None } => format!("dose grid on the voxels of {}", region.node),
            ProbeKind::OrganDose { region, organs, saf } => {
                let which = match organs {
                    Some(list) => list.iter().map(|v| v.node.as_str()).collect::<Vec<_>>().join(", "),
                    None => "all organs".into(),
                };
                let q = if *saf { "specific absorbed fractions" } else { "dose" };
                format!("{q} in the organs of {} ({which})", region.node)
            }
            ProbeKind::Dvh { grid, organs, bins } => {
                let which = match organs {
                    Some(list) => list.iter().map(|v| v.node.as_str()).collect::<Vec<_>>().join(", "),
                    None => "all organs".into(),
                };
                format!("dose-volume histograms from {} ({which}), {bins} bins", grid.node)
            }
            ProbeKind::VolumeDose { volumes } => format!(
                "dose in {}",
                volumes.iter().map(|v| v.node.as_str()).collect::<Vec<_>>().join(", ")
            ),
            ProbeKind::Spectrum { region, emax, bins } => {
                format!("photon spectrum in {}, 0–{} in {bins} bins", region.node, energy(*emax))
            }
            ProbeKind::PulseHeight { volumes, emax, bins } => format!(
                "pulse-height spectrum (energy deposited per history) in {}, 0–{} in {bins} bins",
                volumes.iter().map(|v| v.node.as_str()).collect::<Vec<_>>().join(" + "),
                energy(*emax)
            ),
        };
        let _ = writeln!(o, "  {}  {what}  -> {}", pr.name.node, pr.output);
    }

    let user_defaults: Vec<_> = c.defaults.iter().collect();
    if !user_defaults.is_empty() {
        let _ = writeln!(o, "\nDefaults applied (not written in the input)");
        for d in user_defaults {
            let _ = writeln!(o, "  {} {} = {}", d.section, d.key, d.value);
        }
    }
    if !c.implicit_units.is_empty() {
        let _ = writeln!(o, "\nNumbers written without a unit");
        for u in &c.implicit_units {
            let _ = writeln!(
                o,
                "  {}  `{}` read as {}",
                sources.location(u.span),
                sources.slice(u.span),
                u.unit
            );
        }
    }
    o
}
