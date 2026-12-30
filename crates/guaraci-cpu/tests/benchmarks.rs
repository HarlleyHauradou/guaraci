//! Physics benchmarks against reference values.
//!
//! They need installed data: set `GUARACI_TEST_DATA` to a Guaraci data
//! directory where `guaraci data install endfb8` was run. Without it the tests
//! are skipped.

use guaraci_core::physics::{interact, Grid, Interaction, Material, ELECTRON_MASS, HC};
use guaraci_core::problem::{Probe, Problem};
use guaraci_core::rng::{Philox, StreamRng};
use guaraci_core::vec3::Vec3;
use guaraci_cpu::{run, Options, RngChoice};
use guaraci_data::library::{
    load_decay, load_electron, load_photon, load_relaxation, DecayData, ElectronData, PhotonData, RelaxationData,
};
use guaraci_input::{load_str, Builtin, Config};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicU64};
use std::sync::OnceLock;

const MATERIALS: Builtin = Builtin {
    name: "materials",
    text: include_str!("../../../data/materials.gci"),
};

fn data() -> Option<&'static (PhotonData, DecayData)> {
    static DATA: OnceLock<Option<(PhotonData, DecayData)>> = OnceLock::new();
    DATA.get_or_init(|| {
        let dir = PathBuf::from(std::env::var_os("GUARACI_TEST_DATA")?);
        Some((load_photon(&dir, "endfb8").ok()?.1, load_decay(&dir, "endfb8").ok()?.1))
    })
    .as_ref()
}

fn electron_data() -> Option<&'static ElectronData> {
    static DATA: OnceLock<Option<ElectronData>> = OnceLock::new();
    DATA.get_or_init(|| {
        let dir = PathBuf::from(std::env::var_os("GUARACI_TEST_DATA")?);
        Some(load_electron(&dir, "endfb8").ok()?.1)
    })
    .as_ref()
}

fn relaxation_data() -> Option<&'static RelaxationData> {
    static DATA: OnceLock<Option<RelaxationData>> = OnceLock::new();
    DATA.get_or_init(|| {
        let dir = PathBuf::from(std::env::var_os("GUARACI_TEST_DATA")?);
        Some(load_relaxation(&dir, "endfb8").ok()?.1)
    })
    .as_ref()
}

/// The converted atomic data is consistent: K binding energies, K
/// fluorescence yields (EADL; Hubbell et al. 1994 give 0.163, 0.441, 0.884,
/// 0.963), transition probabilities that add up to one, and subshell
/// photoelectric cross sections that add up to the total.
#[test]
fn atomic_relaxation_data() {
    let (Some((photon, _)), Some(relax)) = (data(), relaxation_data()) else {
        return;
    };
    for (z, binding_kev, omega_k) in [
        (20, 4.04, 0.163),
        (29, 8.98, 0.441),
        (53, 33.17, 0.884),
        (82, 88.0, 0.963),
    ] {
        let k = relax[&z].subshell(1).unwrap();
        assert!(
            (k.binding * 1e3 / binding_kev - 1.0).abs() < 0.01,
            "Z {z}: K binding {}",
            k.binding
        );
        assert!(
            (k.fluorescence_yield() - omega_k).abs() < 0.02,
            "Z {z}: ω_K {}",
            k.fluorescence_yield()
        );
        assert_eq!(k.electrons, 2.0);
    }
    for (z, el) in relax {
        let electrons: f64 = el.subshells.iter().map(|s| s.electrons).sum();
        assert!((electrons - *z as f64).abs() < 1e-6, "Z {z}: {electrons} electrons");
        for s in &el.subshells {
            let p: f64 = s.transitions.iter().map(|t| t.probability).sum();
            assert!(
                s.transitions.is_empty() || (p - 1.0).abs() < 1e-3,
                "Z {z} subshell {}: Σp = {p}",
                s.designator
            );
        }
    }
    for z in [1, 8, 11, 53, 82] {
        let el = &photon[&z];
        assert!(!el.photo_subshells.is_empty());
        for e in [0.03, 0.1, 0.364, 1.0] {
            let sum: f64 = el.photo_subshells.iter().map(|s| s.eval(e)).sum();
            let total = el.photoelectric.eval(e);
            assert!((sum / total - 1.0).abs() < 1e-3, "Z {z} at {e} MeV: {sum} vs {total}");
        }
    }
}

/// The cascade of a K vacancy emits K X-rays with the fluorescence yield of
/// the EADL, and conserves energy (emitted + deposited − created = binding).
#[test]
fn k_vacancy_cascade() {
    use guaraci_core::atom::Atom;
    use guaraci_core::rng::{Philox, StreamRng};
    let (Some((photon, _)), Some(relax)) = (data(), relaxation_data()) else {
        return;
    };
    for z in [29, 53, 82] {
        let atom = Atom::new(&photon[&z], relax.get(&z));
        let k = &relax[&z].subshells[0];
        let l1 = relax[&z].subshell(2).unwrap().binding;
        let mut rng = Philox::stream(1, z as u64);
        let n = 200_000;
        let mut k_xrays = 0u64;
        for _ in 0..n {
            let mut emitted = 0.0;
            let (local, created) = atom.relax(0, 1e-6, &mut rng, |em| {
                emitted += em.energy;
                if em.photon && em.energy > l1 {
                    k_xrays += 1;
                }
            });
            assert!((emitted + local - created - k.binding).abs() < 1e-12, "Z {z}");
        }
        let omega = k_xrays as f64 / n as f64;
        let sigma = (k.fluorescence_yield() * (1.0 - k.fluorescence_yield()) / n as f64).sqrt();
        assert!(
            (omega - k.fluorescence_yield()).abs() < 4.0 * sigma,
            "Z {z}: ω_K sampled {omega}, EADL {}",
            k.fluorescence_yield()
        );
    }
}

/// Pulse-height spectrum in a NaI crystal: one entry per history, its mean
/// equals the energy deposited in the crystal, and the iodine K escape peak
/// appears only with fluorescence.
#[test]
fn pulse_height_in_nai() {
    let input = |fluo: &str| {
        format!(
            "[physics]\nfluorescence = {fluo}\n[world]\nmaterial = Air\nsize = 30\n\
             [volume crystal]\nshape = cylinder\nradius = 2.54 cm\nheight = 5.08 cm\nmaterial = NaI\n\
             [source]\nenergy = 140.5 keV\nposition = [0, 0, 4] cm\ndirection = [0, 0, -1]\n\
             [probe ph]\ntype = pulse_height\nin = crystal\nemax = 150 keV\nbins = 300\n\
             [probe e]\ntype = volume_dose\nvolumes = [crystal]\n"
        )
    };
    let mut escape = [0.0; 2];
    for (k, fluo) in ["on", "off"].iter().enumerate() {
        let Some(p) = problem(&input(fluo)) else { return };
        let r = run(&p, &options(200_000, 0), &AtomicU64::new(0), &AtomicBool::new(false));
        let n = r.total.histories as f64;
        let cells = &r.total.cells[0];
        let count: f64 = cells.iter().sum();
        assert_eq!(count, n, "one pulse per history");
        let mean: f64 = (0..300).map(|b| cells[b] * (b as f64 + 0.5) * 0.5e-3).sum::<f64>() / n;
        let deposited = r.total.cells[1][0] / n;
        assert!((mean - deposited).abs() < 0.25e-3, "{mean} vs {deposited}");
        // iodine K escape: 140.5 keV minus 28.3 to 33 keV
        escape[k] = (215..226).map(|b| cells[b]).sum::<f64>() / n;
    }
    assert!(escape[0] > 0.005, "escape peak with fluorescence: {}", escape[0]);
    assert!(escape[1] < 0.2 * escape[0], "without fluorescence: {}", escape[1]);
}

/// Energy-loss straggling: with a high cut-off (100 keV) the depth-dose curve
/// of a 1 MeV electron beam in water stays close to the one with a low cut-off
/// (10 keV); without straggling its fall-off is far too steep.
#[test]
fn straggling_restores_the_fall_off() {
    let input = |cut: &str, straggling: &str| {
        format!(
            "[physics]\nelectron_cut = {cut}\nstraggling = {straggling}\nfluorescence = off\n\
             [material Vac]\ndensity = 1e-10 g/cm3\ncomposition = {{ H = 1 }}\n\
             [world]\nmaterial = Vac\nsize = 30\n\
             [volume slab]\nshape = box\nsize = [20, 20, 0.6] cm\ncenter = [0, 0, 0.3] cm\nmaterial = Water\n\
             [source]\nparticle = electron\nenergy = 1 MeV\nposition = [0, 0, -0.001] cm\ndirection = [0, 0, 1]\n\
             [probe depth]\ntype = dose_grid\nin = slab\nvoxel = [20, 20, 0.02] cm\n"
        )
    };
    let curve = |cut: &str, straggling: &str| -> Option<Vec<f64>> {
        let p = problem(&input(cut, straggling))?;
        let r = run(&p, &options(100_000, 0), &AtomicU64::new(0), &AtomicBool::new(false));
        Some(r.total.cells[0].clone())
    };
    let Some(reference) = curve("10 keV", "on") else { return };
    let max = reference.iter().cloned().fold(0.0, f64::max);
    // the fall-off: slices between 5 % and 50 % of the maximum, beyond it
    let peak = reference.iter().position(|&x| x == max).unwrap();
    let fall: Vec<usize> = (peak..reference.len())
        .filter(|&i| reference[i] > 0.05 * max && reference[i] < 0.5 * max)
        .collect();
    let rms =
        |c: &[f64]| (fall.iter().map(|&i| (c[i] / reference[i] - 1.0).powi(2)).sum::<f64>() / fall.len() as f64).sqrt();
    let with = rms(&curve("100 keV", "on").unwrap());
    let without = rms(&curve("100 keV", "off").unwrap());
    assert!(with < 0.06, "fall-off with straggling: rms {with}");
    assert!(
        without > 2.0 * with,
        "fall-off without straggling: rms {without} (with: {with})"
    );
}

/// Elastic transport cross sections of the converted EEDL data in the gap of
/// its angular tables (256 keV to 10 MeV) against ELSEPA (Salvat, Jablonski
/// and Powell, Comput. Phys. Commun. 165 (2005) 157; Dirac partial waves,
/// Dirac–Fock density, Furness–McCarthy exchange), in barn. For gold the
/// EEDL itself is 18 % above ELSEPA at 10 MeV, and the interpolated values
/// approach that difference near the end of the gap (+8 % at 2 MeV). The
/// former log-log interpolation of 1 − ⟨cos θ⟩ gave +20 % for oxygen and
/// −10 % for gold at 1 MeV.
#[test]
fn elastic_transport_in_the_table_gap() {
    let Some(e) = electron_data() else { return };
    let reference = [
        (8, 0.05, [(0.5, 130.21), (1.0, 45.166), (2.0, 15.438), (5.0, 3.4351)]),
        (13, 0.05, [(0.5, 332.75), (1.0, 115.88), (2.0, 39.747), (5.0, 8.8743)]),
        (79, 0.15, [(0.5, 12756.6), (1.0, 4562.5), (2.0, 1574.2), (5.0, 347.03)]),
    ];
    for (z, tolerance, points) in reference {
        let el = &e[&z];
        let table = guaraci_data::Table {
            x: el.energy.clone(),
            y: el.elastic_transport.clone(),
        };
        for (energy, elsepa) in points {
            let value = table.eval(energy);
            assert!(
                (value / elsepa - 1.0).abs() < tolerance,
                "Z {z} at {energy} MeV: {value} b, ELSEPA {elsepa} b"
            );
        }
    }
}

/// Positron annihilation in flight: the fraction of 1 MeV positrons that
/// annihilate before stopping in water is close to the CSDA estimate
/// 1 − exp(−∫ Σ_an/S dE) with the total stopping power. Photons do not
/// interact; the annihilations at rest give two 511 keV photons each, counted
/// with the fluence in a thin vacuum shell far away (radial photons). The
/// discrete (δ-ray) losses make the simulated fraction a little lower.
#[test]
fn positron_annihilation_in_flight() {
    let text = "[physics]\nphotoelectric = off\ncompton = off\nrayleigh = off\npair = off\nfluorescence = off\n\
                [material Vac]\ndensity = 1e-10 g/cm3\ncomposition = { H = 1 }\n\
                [world]\nmaterial = Vac\nsize = 110\n\
                [volume shell]\nshape = sphere\nradius = 50.01 cm\nmaterial = Vac\n\
                [volume inner]\nparent = shell\nshape = sphere\nradius = 50 cm\nmaterial = Vac\n\
                [volume water]\nparent = inner\nshape = sphere\nradius = 1 cm\nmaterial = Water\n\
                [source]\nparticle = positron\nenergy = 1 MeV\nposition = [0, 0, 0]\n\
                [probe sp]\ntype = spectrum\nin = shell\nemax = 1100 keV\nbins = 1100\n";
    let Some(p) = problem(text) else { return };
    let n = 200_000;
    let r = run(&p, &options(n, 0), &AtomicU64::new(0), &AtomicBool::new(false));
    // photons per positron at 511 keV: track length in the shell / its thickness
    let at_rest = r.total.cells[0][505..517].iter().sum::<f64>() / 0.01 / n as f64;
    let in_flight = 1.0 - at_rest / 2.0;
    // CSDA estimate
    let water = p.materials.iter().position(|m| m.name == "Water").unwrap();
    let em = &p.emats[water];
    let (lo, hi) = (p.electron_cut.ln(), 1.0_f64.ln());
    let steps = 4000;
    let integral: f64 = (0..steps)
        .map(|i| {
            let e = (lo + (hi - lo) * (i as f64 + 0.5) / steps as f64).exp();
            em.annihilation(&p.egrid, e) / em.total_stopping(&p.egrid, e, true) * e * (hi - lo) / steps as f64
        })
        .sum();
    let expected = 1.0 - (-integral).exp();
    assert!(
        (in_flight / expected - 1.0).abs() < 0.10,
        "in flight: {in_flight} per positron, CSDA estimate {expected}"
    );
}

/// 5.5 MeV alphas in water: the distal 50 % point of the Bragg curve is
/// close to the ASTAR projected range (43.18 µm; ICRU Report 49), and all the
/// energy is accounted for. For alphas it lies about 1 µm before the end of
/// the range: the stopping power halves below 0.1 MeV, whose residual range
/// is 1.4 µm.
#[test]
fn alpha_bragg_curve_in_water() {
    let text = "[physics]\nfluorescence = off\n\
                [material Vac]\ndensity = 1e-10 g/cm3\ncomposition = { H = 1 }\n\
                [world]\nmaterial = Vac\nsize = 1\n\
                [volume slab]\nshape = box\nsize = [0.5, 0.5, 0.006] cm\ncenter = [0, 0, 0.003] cm\nmaterial = Water\n\
                [source]\nparticle = alpha\nenergy = 5.5 MeV\nposition = [0, 0, -0.0001] cm\ndirection = [0, 0, 1]\n\
                [probe depth]\ntype = dose_grid\nin = slab\nvoxel = [0.5, 0.5, 0.0001] cm\n";
    let Some(p) = problem(text) else { return };
    let n = 20_000;
    let r = run(&p, &options(n, 0), &AtomicU64::new(0), &AtomicBool::new(false));
    let t = &r.total;
    assert!(((t.emitted - t.deposited - t.escaped) / t.emitted).abs() < 1e-9);
    assert!((t.deposited / n as f64 / 5.5 - 1.0).abs() < 1e-9);
    let c = &t.cells[0];
    let max = c.iter().cloned().fold(0.0, f64::max);
    let peak = c.iter().position(|&x| x == max).unwrap();
    // distal 50 % point (µm), interpolated between voxel centres
    let i = (peak..c.len()).find(|&i| c[i] < 0.5 * max).unwrap();
    let f = (c[i - 1] - 0.5 * max) / (c[i - 1] - c[i]);
    let depth = (i - 1) as f64 + 0.5 + f;
    assert!((depth / 43.18 - 1.0).abs() < 0.03, "distal 50 % at {depth} µm");
    // the peak is a few micrometres before the end of the range
    assert!((36..=41).contains(&peak), "peak at voxel {peak}");
}

/// Decay chains in secular equilibrium (ENDF/B-VIII.0): alphas per decay of
/// the parent, and the energy emitted per decay of the parent against the sum
/// of the mean energies of the members in the library.
#[test]
fn decay_chains_in_equilibrium() {
    let Some((_, decay)) = data() else { return };
    let id = |z, a| guaraci_data::NuclideId { z, a, isomer: 0 };
    // (parent, alphas per decay, main daughters, the one that is left out)
    for (parent, alphas, daughters, last) in [
        (
            id(89, 225),
            4.0,
            vec![id(87, 221), id(85, 217), id(83, 213), id(84, 213), id(82, 209)],
            id(83, 209),
        ),
        (
            id(88, 223),
            4.0,
            vec![id(86, 219), id(84, 215), id(82, 211), id(83, 211), id(81, 207)],
            id(82, 207),
        ),
        (
            id(82, 212),
            1.0,
            vec![id(83, 212), id(84, 212), id(81, 208)],
            id(82, 208),
        ),
    ] {
        let n = &decay[&parent];
        let (chain, _) = guaraci_core::problem::decay_chain(decay, n);
        let has = |d| chain.iter().any(|(m, _)| m.id == d);
        assert!(
            daughters.iter().all(|&d| has(d)) && !has(last),
            "{parent}: {:?}",
            chain.iter().map(|(m, w)| (m.id.to_string(), *w)).collect::<Vec<_>>()
        );
        let a: f64 = chain
            .iter()
            .map(|(m, w)| w * m.alphas.iter().map(|x| x.intensity).sum::<f64>())
            .sum();
        assert!((a - alphas).abs() < 0.01, "{parent}: {a} alphas per decay");
        assert!(chain.iter().all(|(m, _)| m.half_life <= n.half_life));
    }
    // emitted energy of a chain source: all the energy is accounted for, and
    // it agrees with the mean energies of the library within 1 %
    let text = "[physics]\nfluorescence = off\n[world]\nmaterial = Water\nsize = 200\n\
                [volume s]\nshape = sphere\nradius = 50 cm\nmaterial = Water\n\
                [source]\nnuclide = Ra-223\nchain = equilibrium\nposition = [0, 0, 0]\n\
                [probe d]\ntype = volume_dose\nvolumes = [s]\n";
    let Some(p) = problem(text) else { return };
    let r = run(&p, &options(20_000, 0), &AtomicU64::new(0), &AtomicBool::new(false));
    let t = &r.total;
    assert!(((t.emitted - t.deposited - t.escaped) / t.emitted).abs() < 1e-9);
    let (chain, _) = guaraci_core::problem::decay_chain(decay, &decay[&id(88, 223)]);
    let library: f64 = chain
        .iter()
        .map(|(m, w)| w * (m.mean_electron_energy + m.mean_photon_energy + m.mean_heavy_energy))
        .sum();
    let emitted = t.emitted / t.histories as f64;
    assert!(
        (emitted / library - 1.0).abs() < 0.01,
        "emitted {emitted} MeV, library {library} MeV"
    );
}

/// The atomic cascade of the electron-capture and conversion vacancies
/// (`atomic = cascade`) against the mean X-ray and electron lines of the
/// library: energy and number of the photons and electrons that leave a
/// vacuum world, per decay (cut-offs of 1 keV).
#[test]
fn decay_cascade_matches_the_library_lines() {
    if relaxation_data().is_none() {
        return;
    }
    let out = |nuclide: &str, atomic: &str| -> Option<[f64; 4]> {
        let text = format!(
            "[physics]\nelectron_cut = 1 keV\nphoton_cut = 1 keV\n\
             [material Vac]\ndensity = 1e-10 g/cm3\ncomposition = {{ H = 1 }}\n\
             [world]\nmaterial = Vac\nsize = 10\n\
             [source]\nnuclide = {nuclide}\natomic = {atomic}\nposition = [0, 0, 0]\n"
        );
        let p = problem(&text)?;
        let n = 100_000;
        let r = run(&p, &options(n, 0), &AtomicU64::new(0), &AtomicBool::new(false));
        let t = &r.total;
        assert!(((t.emitted - t.deposited - t.escaped) / t.emitted).abs() < 1e-9);
        let n = n as f64;
        Some([
            t.escaped_energy[0] / n,
            t.escaped_count[0] as f64 / n,
            t.escaped_energy[1] / n,
            t.escaped_count[1] as f64 / n,
        ])
    };
    for nuclide in ["I-125", "In-111", "Tc-99m"] {
        let (Some(lines), Some(cascade)) = (out(nuclide, "lines"), out(nuclide, "cascade")) else {
            return;
        };
        for (k, what) in ["photon energy", "photons", "electron energy", "electrons"]
            .iter()
            .enumerate()
        {
            assert!(
                (cascade[k] / lines[k] - 1.0).abs() < 0.03,
                "{nuclide}, {what}: cascade {} against lines {}",
                cascade[k],
                lines[k]
            );
        }
    }
}

fn problem(text: &str) -> Option<Problem> {
    let (photon, decay) = data()?;
    let prog = load_str("bench.gci", text, &[MATERIALS])
        .map_err(|(_, d)| d)
        .expect("input");
    let c = Config::from_program(&prog).expect("config");
    Some(Problem::build(&c, photon, Some(decay), electron_data(), relaxation_data()).expect("problem"))
}

fn options(histories: u64, threads: usize) -> Options {
    Options {
        histories,
        batches: 10,
        seed: 42,
        rng: RngChoice::Philox,
        threads,
    }
}

fn material<'a>(p: &'a Problem, name: &str) -> &'a Material {
    p.materials.iter().find(|m| m.name == name).unwrap()
}

/// μ/ρ (cm²/g) with coherent scattering, NIST XCOM.
#[test]
fn attenuation_matches_xcom() {
    // Bone, Cortical (ICRU-44) as in the XCOM table
    let text = "[material BoneICRU44]\ndensity = 1.92 g/cm3\n\
                composition = { H = 0.034, C = 0.155, N = 0.042, O = 0.435, Na = 0.001, Mg = 0.002, P = 0.103, S = 0.003, Ca = 0.225 }\n\
                [world]\nmaterial = Water\nsize = 10\n[volume pb]\nshape = sphere\nradius = 1\nmaterial = Lead\n\
                [volume bone]\nshape = sphere\nradius = 0.5\ncenter = [0, 0, -3]\nmaterial = BoneICRU44\n\
                [source]\nenergy = 10 MeV\nposition = [0, 0, 4]\n";
    let Some(p) = problem(text) else { return };
    let water = [
        (0.010, 5.329),
        (0.020, 0.8096),
        (0.030, 0.3756),
        (0.060, 0.2059),
        (0.100, 0.1707),
        (0.200, 0.1370),
        (0.500, 0.09687),
        (1.0, 0.07072),
        (2.0, 0.04942),
        (10.0, 0.02219),
    ];
    let lead = [(0.100, 5.549), (0.500, 0.1614), (1.0, 0.07102)];
    let check = |m: &Material, g: &Grid, table: &[(f64, f64)], tol: f64| {
        for &(e, xcom) in table {
            let v = m.mass_attenuation(g, e);
            let dev = (v - xcom) / xcom;
            eprintln!(
                "{:<6} {:>8.1} keV  {v:>9.5}  XCOM {xcom:>9.5}  {:+.2} %",
                m.name,
                e * 1e3,
                dev * 100.0
            );
            assert!(
                dev.abs() < tol,
                "{} at {} keV: {v:.5} vs XCOM {xcom} ({:+.2} %)",
                m.name,
                e * 1e3,
                dev * 100.0
            );
        }
    };
    check(material(&p, "Water"), &p.grid, &water, 0.02);
    check(material(&p, "Lead"), &p.grid, &lead, 0.03);
    // the photoelectric range of bone, where self-absorbed fractions in the
    // body are most sensitive to it
    let bone = [
        (0.030, 1.331),
        (0.050, 0.4242),
        (0.060, 0.3148),
        (0.080, 0.2229),
        (0.100, 0.1855),
        (1.0, 0.06566),
    ];
    check(material(&p, "BoneICRU44"), &p.grid, &bone, 0.02);
}

/// The momentum transfer of the scattering functions is in the units of the
/// samplers (x = E/hc · sin(θ/2), 1/cm): Klein–Nishina × S(x, Z) and
/// Thomson × F²(x, Z) integrated over angle give back the tabulated
/// incoherent and coherent cross sections. With x off by a factor 10⁸ (the
/// 1/Å of ENDF MF27), S = Z and F = 0 at every angle of the samplers.
#[test]
fn scattering_functions_reproduce_cross_sections() {
    let Some((photon, _)) = data() else { return };
    let pi_re2 = 0.249_467_3; // π r_e², barn
    for z in [1u32, 6, 8, 20, 82] {
        let el = &photon[&z];
        for e in [0.02, 0.05, 0.08, 0.3, 1.0] {
            let k = e / ELECTRON_MASS;
            let n = 20_000;
            let (mut incoh, mut coh) = (0.0, 0.0);
            for i in 0..n {
                let c = -1.0 + 2.0 * (i as f64 + 0.5) / n as f64;
                let x = e / HC * ((1.0 - c) / 2.0).sqrt();
                let p = 1.0 / (1.0 + k * (1.0 - c));
                incoh += p * p * (p + 1.0 / p - (1.0 - c * c)) * el.scattering_function.eval(x);
                let f = el.form_factor.eval(x);
                coh += (1.0 + c * c) * f * f;
            }
            let incoh = pi_re2 * incoh * 2.0 / n as f64;
            let coh = pi_re2 * coh * 2.0 / n as f64;
            let di = incoh / el.incoherent.eval(e) - 1.0;
            let dc = coh / el.coherent.eval(e) - 1.0;
            eprintln!(
                "Z = {z:2} {:6.0} keV  incoherent {:+.2} %  coherent {:+.2} %",
                e * 1e3,
                di * 100.0,
                dc * 100.0
            );
            assert!(di.abs() < 0.01, "Z = {z}, {e} MeV: incoherent {:+.2} %", di * 100.0);
            // the form factor alone, without anomalous scattering factors,
            // gives the coherent cross section of light elements at low energy
            if z <= 8 && e <= 0.08 {
                assert!(dc.abs() < 0.02, "Z = {z}, {e} MeV: coherent {:+.2} %", dc * 100.0);
            }
        }
    }
}

/// Energy transferred to electrons per unit path in water, from the sampled
/// interactions, against the mass energy-absorption coefficient of NIST
/// (Hubbell and Seltzer; radiative losses are below 0.1 % here). Binding
/// effects in Compton scattering (the scattering function) raise μ_tr by 1 %
/// at 50–100 keV.
#[test]
fn energy_transfer_matches_nist() {
    let Some(p) = problem("[world]\nmaterial = Water\nsize = 10\n[source]\nenergy = 1 MeV\nposition = [0, 0, 0]\n")
    else {
        return;
    };
    assert!(p.compton_sf);
    let m = material(&p, "Water");
    let mut rng = Philox::stream(11, 0);
    let nist = [
        (0.020, 0.5503),
        (0.030, 0.1557),
        (0.050, 0.04223),
        (0.060, 0.03190),
        (0.080, 0.02597),
        (0.100, 0.02546),
        (1.0, 0.03103),
    ];
    for (e, mu_en) in nist {
        let n = 2_000_000;
        let mut transferred = 0.0;
        for _ in 0..n {
            transferred += match interact(m, &p.elements, &p.grid, e, Vec3::new(0.0, 0.0, 1.0), true, &mut rng) {
                Interaction::Photoelectric => e,
                Interaction::Compton { deposit, .. } => deposit,
                _ => 0.0,
            };
        }
        let mu_tr = m.mass_attenuation(&p.grid, e) * transferred / (n as f64 * e);
        let dev = mu_tr / mu_en - 1.0;
        eprintln!(
            "{:6.0} keV  μ_tr/ρ {mu_tr:.5}  NIST μ_en/ρ {mu_en:.5}  {:+.2} %",
            e * 1e3,
            dev * 100.0
        );
        assert!(dev.abs() < 0.005, "{} keV: {:+.2} %", e * 1e3, dev * 100.0);
    }
}

/// Point source at the centre of a water sphere: the uncollided fluence in a
/// thin air shell just outside must be exp(-μR)/(4πR²) per photon.
#[test]
fn uncollided_fluence_through_water_sphere() {
    let text = "[physics]\nrayleigh = off\n\
                [world]\nmaterial = Vacuum\nsize = 40\n\
                [material Vacuum]\ndensity = 1e-20\ncomposition = { H = 1 }\n\
                [volume shell]\nshape = sphere\nradius = 10.5\nmaterial = Vacuum\n\
                [volume ball]\nparent = shell\nshape = sphere\nradius = 10\nmaterial = Water\n\
                [source]\nenergy = 140.5 keV\nposition = [0, 0, 0]\n\
                [probe flu]\ntype = spectrum\nin = shell\nemax = 140.6 keV\nbins = 1406\n";
    let Some(p) = problem(text) else { return };
    let r = run(&p, &options(2_000_000, 0), &AtomicU64::new(0), &AtomicBool::new(false));
    let mu = material(&p, "Water").mass_attenuation(&p.grid, 0.1405);
    let Probe::Spectrum { volume_cm3, .. } = &p.probes[0] else {
        panic!()
    };
    let (m, e) = r.mean_and_error(0, 1405); // 140.5–140.6 keV: only uncollided photons
    let fluence = m / volume_cm3;
    // mean of exp(-μR)/(4πr²) over the shell r ∈ [10, 10.5]: track length / volume
    let expected = (-mu * 10.0f64).exp() * 0.5 / (4.0 / 3.0 * std::f64::consts::PI * (10.5f64.powi(3) - 1000.0));
    let dev = (fluence - expected) / expected;
    let sigma = e / m;
    eprintln!(
        "uncollided fluence {fluence:.5e} vs analytic {expected:.5e}: {:+.3} % (σ {:.3} %)",
        dev * 100.0,
        sigma * 100.0
    );
    assert!(
        dev.abs() < 4.0 * sigma + 0.002,
        "fluence {fluence:.5e} vs {expected:.5e} ({:+.3} %, σ {:.3} %)",
        dev * 100.0,
        sigma * 100.0
    );
}

/// Energy is conserved and results do not depend on the number of threads.
#[test]
fn conservation_and_thread_independence() {
    let text = "[world]\nmaterial = Air\nsize = 30\n\
                [volume body]\nshape = cylinder\nradius = 8\nheight = 20\nmaterial = Tissue_Soft_ICRP\n\
                [volume bone]\nparent = body\nshape = box\nsize = [2, 2, 10]\nmaterial = Bone_Cortical\n\
                [source]\nnuclide = F-18\nin = body\n\
                [probe organs]\ntype = volume_dose\nvolumes = [body, bone]\n";
    let Some(p) = problem(text) else { return };
    let a = run(&p, &options(200_000, 1), &AtomicU64::new(0), &AtomicBool::new(false));
    let b = run(&p, &options(200_000, 4), &AtomicU64::new(0), &AtomicBool::new(false));
    let t = &a.total;
    let rel = (t.emitted - t.deposited - t.escaped).abs() / t.emitted;
    assert!(rel < 1e-10, "energy not conserved: {rel}");
    for k in 0..2 {
        let (x, y) = (a.mean_and_error(0, k).0, b.mean_and_error(0, k).0);
        assert!(
            ((x - y) / x).abs() < 1e-12,
            "thread count changed the result: {x} vs {y}"
        );
    }
    // F-18: 1.93 annihilation photons and ~0.25 MeV of positron energy per decay
    let n = t.histories as f64;
    assert!(
        (t.emitted / n - (1.934 * 0.511 + 0.2498)).abs() < 0.02,
        "{}",
        t.emitted / n
    );
}

/// Reference rows of Stabin & Konijnenberg (2000), Tables 2 and 3.
struct StabinRow {
    mass: f64,
    radius: f64,
    energy: f64,
    egs4: f64,
    mcnp: f64,
    recommended: f64,
}

fn parse_stabin(csv: &str) -> Vec<StabinRow> {
    csv.lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("mass"))
        .map(|l| {
            let v: Vec<f64> = l.split(',').map(|x| x.parse().unwrap()).collect();
            StabinRow {
                mass: v[0],
                radius: v[1],
                energy: v[2],
                egs4: v[3],
                mcnp: v[4],
                recommended: v[5],
            }
        })
        .collect()
}

fn stabin_rows() -> Vec<StabinRow> {
    parse_stabin(include_str!("../../../validation/stabin2000_photons.csv"))
}

fn stabin_electron_rows() -> Vec<StabinRow> {
    parse_stabin(include_str!("../../../validation/stabin2000_electrons.csv"))
}

/// Absorbed fraction for a uniform monoenergetic photon source in a sphere of
/// soft tissue (unit density) inside a 1 m cube of the same tissue
/// (the "infinite medium" of the reference). Returns (fraction, relative σ).
fn absorbed_fraction(radius: f64, energy: f64, histories: u64) -> Option<(f64, f64)> {
    absorbed_fraction_of("photon", radius, energy, histories)
}

fn absorbed_fraction_of(particle: &str, radius: f64, energy: f64, histories: u64) -> Option<(f64, f64)> {
    let text = format!(
        "[world]\nmaterial = Tissue_Soft_ICRP\nsize = 100 cm\n\
         [volume sphere]\nshape = sphere\nradius = {radius} cm\nmaterial = Tissue_Soft_ICRP\n\
         [source]\nparticle = {particle}\nenergy = {energy} MeV\nin = sphere\n\
         [probe af]\ntype = volume_dose\nvolumes = [sphere]\n"
    );
    let p = problem(&text)?;
    let r = run(&p, &options(histories, 0), &AtomicU64::new(0), &AtomicBool::new(false));
    let (m, e) = r.mean_and_error(0, 0);
    Some((m / energy, e / m))
}

/// A few spheres and energies, run with every `cargo test`.
#[test]
fn stabin_spheres_selected() {
    if data().is_none() {
        return;
    }
    let rows = stabin_rows();
    for (mass, energy) in [
        (10.0, 0.14),
        (100.0, 0.364),
        (1000.0, 0.662),
        (100.0, 0.06),
        (3000.0, 0.1),
    ] {
        let row = rows.iter().find(|r| r.mass == mass && r.energy == energy).unwrap();
        let (af, rel) = absorbed_fraction(row.radius, energy, 200_000).unwrap();
        // the two reference codes differ by up to 13 % (100 g, 60 keV), and
        // neither has the binding of the electron in Compton scattering, which
        // raises the absorbed fractions by ~2 % at 50–100 keV: distance from
        // the range of EGS4 and MCNP; the table is rounded to 3 digits
        let (lo, hi) = (row.egs4.min(row.mcnp), row.egs4.max(row.mcnp));
        let dev = if af < lo {
            af / lo - 1.0
        } else if af > hi {
            af / hi - 1.0
        } else {
            0.0
        };
        let tol = 0.03 + 3.0 * rel + 0.0005 / lo;
        eprintln!(
            "{mass:>6} g {:>6.0} keV  Guaraci {af:.4} ± {:.2} %  EGS4 {:.3}  MCNP {:.3}  {:+.1} % from the range",
            energy * 1e3,
            rel * 100.0,
            row.egs4,
            row.mcnp,
            dev * 100.0
        );
        assert!(
            dev.abs() < tol,
            "{mass} g, {energy} MeV: {af:.4} vs EGS4 {} and MCNP {} ({:+.1} %)",
            row.egs4,
            row.mcnp,
            dev * 100.0
        );
    }
}

/// The whole table. Slow: run with
/// `GUARACI_TEST_DATA=... cargo test --release -p guaraci-cpu stabin_spheres_full -- --ignored --nocapture`.
/// Writes validation/stabin2000_comparison.csv.
#[test]
#[ignore]
fn stabin_spheres_full() {
    if data().is_none() {
        return;
    }
    let mut out = String::from("mass_g,energy_MeV,guaraci,guaraci_rel_sigma,egs4,mcnp,recommended,deviation_percent\n");
    let mut devs = Vec::new();
    for row in stabin_rows() {
        let (af, rel) = absorbed_fraction(row.radius, row.energy, 500_000).unwrap();
        let dev = 100.0 * (af - row.recommended) / row.recommended;
        devs.push((row.energy, row.mass, dev));
        eprintln!(
            "{:>6} g {:>6.0} keV  Guaraci {af:.4} ± {:.2} %  EGS4 {:.3}  MCNP {:.3}  rec {:.3}  {dev:+.1} %",
            row.mass,
            row.energy * 1e3,
            rel * 100.0,
            row.egs4,
            row.mcnp,
            row.recommended
        );
        out.push_str(&format!(
            "{},{},{af:.5},{rel:.5},{},{},{},{dev:.2}\n",
            row.mass, row.energy, row.egs4, row.mcnp, row.recommended
        ));
    }
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../validation/stabin2000_comparison.csv"
    );
    std::fs::write(path, out).unwrap();
    let mean = devs.iter().map(|d| d.2).sum::<f64>() / devs.len() as f64;
    let max = devs.iter().map(|d| d.2.abs()).fold(0.0, f64::max);
    eprintln!(
        "{} cases: mean deviation {mean:+.2} %, largest |deviation| {max:.1} %",
        devs.len()
    );
}

/// Electron stopping power and CSDA range in liquid water against NIST ESTAR.
#[test]
fn electron_stopping_and_range_match_estar() {
    if electron_data().is_none() {
        return;
    }
    let text = "[physics]\nelectron_cut = 1 keV\n[world]\nmaterial = Water\nsize = 30\n\
                [source]\nenergy = 12 MeV\nposition = [0, 0, 0]\n";
    let Some(p) = problem(text) else { return };
    let k = p.materials.iter().position(|m| m.name == "Water").unwrap();
    let (m, rho) = (&p.emats[k], p.materials[k].density);
    // total stopping power (MeV cm²/g) and CSDA range (g/cm²), ESTAR
    for (e, s_estar, r_estar) in [
        (0.01, 22.56, None),
        (0.1, 4.121, Some(1.431e-2)),
        (1.0, 1.862, Some(4.367e-1)),
        (10.0, 2.151, Some(4.975)),
    ] {
        let s = m.total_stopping(&p.egrid, e, false) / rho;
        let ds = 100.0 * (s - s_estar) / s_estar;
        eprintln!("water {e:>5} MeV  S {s:.4} (ESTAR {s_estar}, {ds:+.2} %)");
        assert!(ds.abs() < 2.0, "stopping power at {e} MeV: {s} vs {s_estar}");
        if let Some(r_estar) = r_estar {
            let r = m.csda_range(&p.egrid, e) * rho;
            let dr = 100.0 * (r - r_estar) / r_estar;
            eprintln!("water {e:>5} MeV  R {r:.4e} (ESTAR {r_estar:.4e}, {dr:+.2} %)");
            assert!(dr.abs() < 2.0, "CSDA range at {e} MeV: {r} vs {r_estar}");
        }
    }
}

/// Radius (cm) of a unit-density sphere of `mass` grams. The electron table
/// rounds radii to 0.01 cm, too coarse for the smallest spheres.
fn unit_density_radius(mass: f64) -> f64 {
    (3.0 * mass / (4.0 * std::f64::consts::PI)).cbrt()
}

/// Electron absorbed fractions, Stabin & Konijnenberg (2000), Table 1: a few spheres and energies.
#[test]
fn stabin_electron_spheres_selected() {
    if data().is_none() || electron_data().is_none() {
        return;
    }
    let rows = stabin_electron_rows();
    for (mass, energy) in [(0.01, 0.4), (0.1, 1.0), (1.0, 2.0), (10.0, 4.0), (0.01, 2.0)] {
        let row = rows.iter().find(|r| r.mass == mass && r.energy == energy).unwrap();
        let (af, rel) = absorbed_fraction_of("electron", unit_density_radius(mass), energy, 40_000).unwrap();
        let dev = (af - row.recommended) / row.recommended;
        // EGS4 and MCNP differ by up to ~10 % in the smallest spheres (paper)
        let spread = (row.egs4 - row.mcnp).abs() / row.recommended;
        let tol = 0.03 + spread + 3.0 * rel + 0.0005 / row.recommended;
        eprintln!(
            "{mass:>6} g {:>6.0} keV  Guaraci {af:.4} ± {:.2} %  ref {:.3} (EGS4 {:.3}, MCNP {:.3})  {:+.1} %",
            energy * 1e3,
            rel * 100.0,
            row.recommended,
            row.egs4,
            row.mcnp,
            dev * 100.0
        );
        assert!(
            dev.abs() < tol,
            "{mass} g, {energy} MeV: {af:.4} vs {} ({:+.1} %)",
            row.recommended,
            dev * 100.0
        );
    }
}

/// The whole electron table. Writes validation/stabin2000_electrons_comparison.csv.
#[test]
#[ignore]
fn stabin_electron_spheres_full() {
    if data().is_none() || electron_data().is_none() {
        return;
    }
    let mut out = String::from("mass_g,energy_MeV,guaraci,guaraci_rel_sigma,egs4,mcnp,recommended,deviation_percent\n");
    let mut devs = Vec::new();
    for row in stabin_electron_rows() {
        let (af, rel) = absorbed_fraction_of("electron", unit_density_radius(row.mass), row.energy, 100_000).unwrap();
        let dev = 100.0 * (af - row.recommended) / row.recommended;
        eprintln!(
            "{:>6} g {:>5} MeV  {af:.4}  ref {:.3}  {dev:+.1} %",
            row.mass, row.energy, row.recommended
        );
        out += &format!(
            "{},{},{af:.5},{rel:.5},{},{},{},{dev:.2}\n",
            row.mass, row.energy, row.egs4, row.mcnp, row.recommended
        );
        devs.push(dev);
    }
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../validation/stabin2000_electrons_comparison.csv"
    );
    std::fs::write(path, out).unwrap();
    let mean = devs.iter().sum::<f64>() / devs.len() as f64;
    let max = devs.iter().map(|d| d.abs()).fold(0.0, f64::max);
    eprintln!(
        "{} cases: mean deviation {mean:+.2} %, largest |deviation| {max:.1} %",
        devs.len()
    );
}

/// The β spectra of the transport against the library itself: for each
/// emitter, the mean energies of its branches (from the Fermi function) plus
/// its conversion and Auger lines must give the mean electron energy per
/// decay of the ENDF file (which counts β⁻, β⁺ and the discrete electrons),
/// within 1.5 %. Two known exceptions, within 4 %: Cu-67, whose branches
/// are ~3 % below the means of ENSDF (which uses a measured shape, not the
/// allowed one), and Cs-137, where the sum is close to ENSDF (188 keV) and
/// the ENDF value itself (179 keV) is the low one.
#[test]
fn beta_spectra_match_the_library_mean_energy() {
    use guaraci_core::electron::BetaSpectrum;
    use guaraci_data::decay::BetaKind;
    let Some((_, decay)) = data() else { return };
    for name in [
        "Lu-177", "I-131", "Y-90", "Sr-90", "P-32", "Cu-67", "Sm-153", "Re-188", "Ho-166", "Ga-68", "F-18", "Bi-213",
        "Pb-211", "Bi-211", "Tl-209", "Pb-209", "Tl-207", "Cs-137",
    ] {
        let tolerance = if matches!(name, "Cu-67" | "Cs-137") {
            0.04
        } else {
            0.015
        };
        let id = guaraci_data::NuclideId::parse(name).unwrap();
        let n = decay.get(&id).unwrap_or_else(|| panic!("{name}"));
        let betas: f64 = n
            .betas
            .iter()
            .map(|b| {
                let positron = b.kind == BetaKind::Plus;
                let zd = if positron { id.z - 1 } else { id.z + 1 };
                b.intensity * BetaSpectrum::new(b.endpoint, zd, id.a, positron, b.forbiddenness).mean
            })
            .sum();
        let lines: f64 = n.electrons.iter().map(|l| l.energy * l.intensity).sum();
        let dev = (betas + lines) / n.mean_electron_energy - 1.0;
        eprintln!(
            "{name:>7}: β {:.2} keV + lines {:.2} keV vs ENDF {:.2} keV ({:+.2} %)",
            betas * 1e3,
            lines * 1e3,
            n.mean_electron_energy * 1e3,
            dev * 100.0
        );
        assert!(dev.abs() < tolerance, "{name}: {:+.2} %", dev * 100.0);
    }
}
