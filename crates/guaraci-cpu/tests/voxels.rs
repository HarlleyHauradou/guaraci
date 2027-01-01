//! Voxelised geometry against the same geometry built from solids.
//!
//! They need installed data (`GUARACI_TEST_DATA`, as the benchmarks); without
//! it the tests are skipped.

use guaraci_core::problem::{Probe, Problem};
use guaraci_core::vec3::Vec3;
use guaraci_core::voxel::VoxelGrid;
use guaraci_cpu::{run, Options, Results, RngChoice};
use guaraci_data::library::{load_decay, load_electron, load_photon, load_relaxation};
use guaraci_input::{load_str, Builtin, Config};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicU64};

const MATERIALS: Builtin = Builtin {
    name: "materials",
    text: include_str!("../../../data/materials.gci"),
};

fn problem(text: &str) -> Option<Problem> {
    let dir = PathBuf::from(std::env::var_os("GUARACI_TEST_DATA")?);
    let photon = load_photon(&dir, "endfb8").ok()?.1;
    let decay = load_decay(&dir, "endfb8").ok()?.1;
    let electron = load_electron(&dir, "endfb8").ok().map(|d| d.1);
    let relax = load_relaxation(&dir, "endfb8").ok().map(|d| d.1);
    let prog = load_str("voxels.gci", text, &[MATERIALS])
        .map_err(|(_, d)| d)
        .expect("input");
    let c = Config::from_program(&prog).expect("config");
    Some(Problem::build(&c, &photon, Some(&decay), electron.as_ref(), relax.as_ref()).expect("problem"))
}

fn simulate(p: &Problem, histories: u64) -> Results {
    let opts = Options {
        histories,
        batches: 20,
        seed: 7,
        rng: RngChoice::Philox,
        threads: 0,
    };
    run(p, &opts, &AtomicU64::new(0), &AtomicBool::new(false))
}

/// A 4 cm water cube holding a ball of compact bone (radius 1.2 cm) at its
/// centre, in air. `source` is the `[source]` section; the probe is a dose
/// grid over the cube with `voxel` cells.
fn ball_text(voxelised: bool, source: &str, voxel: &str) -> String {
    let ball = if voxelised {
        // keeps the bone in the problem's materials; far from everything
        "[volume spare]\nshape = box\nsize = [1, 1, 1] mm\nmaterial = Bone_Compact\ncenter = [40, 40, 40] cm\n"
    } else {
        "[volume ball]\nparent = cube\nshape = sphere\nradius = 1.2 cm\nmaterial = Bone_Compact\n"
    };
    format!(
        "[world]\nmaterial = Air\nsize = 100 cm\n\
         [volume cube]\nshape = box\nsize = [4, 4, 4] cm\nmaterial = Water\n{ball}\
         [source]\n{source}\n\
         [probe grid]\ntype = dose_grid\nin = cube\nvoxel = {voxel}\n"
    )
}

/// Replace the cube of `p` by voxels of `h` cm: bone where the voxel centre
/// lies in the ball, water elsewhere.
fn voxelise(p: &mut Problem, h: f64) {
    let cube = p.geometry.index("cube").unwrap();
    let mat = |name: &str| p.materials.iter().position(|m| m.name == name).unwrap();
    let (water, bone) = (mat("Water"), mat("Bone_Compact"));
    let n = (4.0 / h).round() as usize;
    let mut cells = vec![0u16; n * n * n];
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let c = |x: usize| (x as f64 + 0.5) * h - 2.0;
                let r2 = c(i).powi(2) + c(j).powi(2) + c(k).powi(2);
                cells[i + n * (j + n * k)] = u16::from(r2 <= 1.2 * 1.2);
            }
        }
    }
    p.set_voxels(
        cube,
        VoxelGrid::new([n, n, n], Vec3::new(h, h, h), cells, vec![water, bone]),
    );
}

fn cells(p: &Problem, r: &Results) -> Vec<(f64, f64)> {
    let n = match &p.probes[0] {
        Probe::DoseGrid { dims, .. } => dims.iter().product(),
        _ => unreachable!(),
    };
    (0..n).map(|c| r.mean_and_error(0, c)).collect()
}

/// Energy deposited per history in each cell of the grid, solids against
/// voxels: within the statistics plus `extra` (relative, for the
/// discretisation of the ball surface).
fn compare(source: &str, voxel: &str, h: f64, histories: u64, extra: f64) {
    let Some(csg) = problem(&ball_text(false, source, voxel)) else {
        return;
    };
    let mut vox = problem(&ball_text(true, source, voxel)).unwrap();
    voxelise(&mut vox, h);
    let a = cells(&csg, &simulate(&csg, histories));
    let b = cells(&vox, &simulate(&vox, histories));
    let total = |v: &[(f64, f64)]| v.iter().map(|c| c.0).sum::<f64>();
    let (ta, tb) = (total(&a), total(&b));
    eprintln!(
        "{}: total {ta:.5} (solids) vs {tb:.5} (voxels)",
        source.replace('\n', "; ")
    );
    assert!((ta - tb).abs() / ta < extra, "total {ta} vs {tb}");
    let biggest = a.iter().map(|c| c.0).fold(0.0, f64::max);
    for (i, (x, y)) in a.iter().zip(&b).enumerate() {
        if x.0 < 0.02 * biggest {
            continue;
        }
        let sigma = (x.1 * x.1 + y.1 * y.1).sqrt();
        let dev = (x.0 - y.0).abs();
        eprintln!("  cell {i:>3}: {:.5} ± {:.5}  vs {:.5} ± {:.5}", x.0, x.1, y.0, y.1);
        assert!(
            dev < 4.0 * sigma + extra * x.0,
            "cell {i}: {} ± {} vs {} ± {}",
            x.0,
            x.1,
            y.0,
            y.1
        );
    }
}

/// Photons from the centre of the ball: delta tracking in the voxels against
/// ordinary tracking through the solids.
#[test]
fn photons_in_voxels_match_solids() {
    compare(
        "particle = photon\nenergy = 140 keV\nposition = [0, 0, 0]",
        "[1, 1, 1] cm",
        0.05,
        200_000,
        0.02,
    );
}

/// Electrons started next to the bone–water interface: steps limited by the
/// voxel material boundaries and the distance map.
#[test]
fn electrons_in_voxels_match_solids() {
    compare(
        "particle = electron\nenergy = 2 MeV\nposition = [1.0, 0, 0] cm",
        "[2.5, 40, 40] mm",
        0.025,
        40_000,
        0.03,
    );
}

/// Alphas in the bone: the alpha steps in a voxelised volume.
#[test]
fn alphas_in_voxels_match_solids() {
    compare(
        "particle = alpha\nenergy = 5 MeV\nposition = [0, 0, 0]",
        "[40, 40, 0.01] mm",
        0.05,
        20_000,
        0.01,
    );
}

/// A label image read into a `shape = voxels` volume: materials by voxel
/// value, the box from the image, and an error for values with no material.
#[test]
fn label_image_volume() {
    use guaraci_core::problem::{VoxelImage, VoxelImages};
    let Some(dir) = std::env::var_os("GUARACI_TEST_DATA").map(PathBuf::from) else {
        return;
    };
    let photon = load_photon(&dir, "endfb8").unwrap().1;
    let text = "[world]\nmaterial = Air\nsize = 1 m\n\
                [volume body]\nshape = voxels\nimage = \"body.mha\"\ncenter = [1, 0, 0] cm\n\
                materials = { 3 = Water, 7 = Bone_Compact }\n\
                [source]\nenergy = 100 keV\nposition = [1, 0, 0] cm\n";
    let prog = load_str("v.gci", text, &[MATERIALS]).map_err(|(_, d)| d).unwrap();
    let c = Config::from_program(&prog).unwrap();
    let image = |values: Vec<f32>| {
        let mut m = VoxelImages::new();
        m.insert(
            "body".to_string(),
            VoxelImage {
                dims: [2, 3, 4],
                spacing: Vec3::new(0.5, 0.25, 0.1),
                values,
                center: Vec3::ZERO,
                phantom: None,
            },
        );
        m
    };
    let values: Vec<f32> = (0..24).map(|i| if i % 2 == 0 { 3.0 } else { 7.0 }).collect();
    let p = Problem::build_with(&c, &photon, None, None, None, &image(values)).unwrap();
    let v = p.geometry.index("body").unwrap();
    let g = p.geometry.volumes[v].grid.as_ref().unwrap();
    assert_eq!(g.dims, [2, 3, 4]);
    assert!((g.half.x - 0.5).abs() < 1e-12 && (g.half.y - 0.375).abs() < 1e-12 && (g.half.z - 0.2).abs() < 1e-12);
    let name = |m: usize| p.materials[m].name.as_str();
    // voxel [0, 0, 0] is value 3, voxel [1, 0, 0] is 7
    let c0 = p.geometry.volumes[v].center + g.center_of([0, 0, 0]);
    let c1 = p.geometry.volumes[v].center + g.center_of([1, 0, 0]);
    assert_eq!(name(p.geometry.material(v, c0)), "Water");
    assert_eq!(name(p.geometry.material(v, c1)), "Bone_Compact");
    assert_eq!(p.geometry.locate(Vec3::new(1.4, 0.0, 0.0)), Some(v));
    assert_eq!(p.geometry.locate(Vec3::new(1.6, 0.0, 0.0)), Some(0));

    let mut bad: Vec<f32> = vec![3.0; 24];
    bad[5] = 4.0;
    bad[6] = 2.5;
    let errs = Problem::build_with(&c, &photon, None, None, None, &image(bad)).unwrap_err();
    let msg = errs[0].message.clone();
    assert!(msg.contains("no material") && msg.contains("4 (1 voxels)"), "{msg}");
}

fn problem_with(text: &str, images: &guaraci_core::problem::VoxelImages) -> Option<Problem> {
    let dir = PathBuf::from(std::env::var_os("GUARACI_TEST_DATA")?);
    let photon = load_photon(&dir, "endfb8").ok()?.1;
    let electron = load_electron(&dir, "endfb8").ok().map(|d| d.1);
    let relax = load_relaxation(&dir, "endfb8").ok().map(|d| d.1);
    let prog = load_str("ct.gci", text, &[MATERIALS])
        .map_err(|(_, d)| d)
        .expect("input");
    let c = Config::from_program(&prog).expect("config");
    Some(Problem::build_with(&c, &photon, None, electron.as_ref(), relax.as_ref(), images).expect("problem"))
}

/// A CT image of `nz` slices of 4 × 4 voxels (5 mm), slice k with `hu[k]`.
fn ct_slices(hu: &[f32], dz: f64) -> guaraci_core::problem::VoxelImages {
    use guaraci_core::problem::{VoxelImage, VoxelImages};
    let values = hu.iter().flat_map(|&h| std::iter::repeat_n(h, 16)).collect();
    let mut m = VoxelImages::new();
    m.insert(
        "body".into(),
        VoxelImage {
            dims: [4, 4, hu.len()],
            spacing: Vec3::new(0.5, 0.5, dz),
            values,
            center: Vec3::ZERO,
            phantom: None,
        },
    );
    m
}

const CT_TEXT: &str = "[world]\nmaterial = Air\nsize = 1 m\n\
                       [volume body]\nshape = voxels\nkind = ct\nimage = \"ct.mha\"\n\
                       [source]\nenergy = 200 keV\nposition = [0, 0, -50] cm\ndirection = [0, 0, 1]\n";

/// HU → tissue and density bin with the calibration of Schneider et al.
/// (2000), and the electron tables of a density bin derived from another
/// bin of the same tissue equal those built from scratch.
#[test]
fn ct_materials_and_densities() {
    let Some(p) = problem_with(CT_TEXT, &ct_slices(&[-1000.0, -700.0, 40.0, 60.0, 1000.0, 5000.0], 0.5)) else {
        return;
    };
    let v = p.geometry.index("body").unwrap();
    let g = p.geometry.volumes[v].grid.as_ref().unwrap();
    let at = |k: usize| {
        let m = &p.materials[g.materials[g.cells[16 * k] as usize]];
        (m.name.clone(), m.density)
    };
    // densities from the curve, in bins of 0.01 g/cm³
    let expect = [
        ("Air@0.0012", 0.0012),
        ("Lung@0.3100", 0.31),
        ("SoftTissue@1.0500", 1.05),
        ("SoftTissue@1.0700", 1.07),
        ("Marrow_Bone10@1.6100", 1.61),
        ("Marrow_Bone15@2.8000", 2.8),
    ];
    for (k, (name, rho)) in expect.iter().enumerate() {
        let (n, d) = at(k);
        assert_eq!(n, *name, "slice {k}");
        assert!((d - rho).abs() < 1e-9, "slice {k}: {d}");
    }
    // 5000 HU is beyond the curve
    assert!(
        p.warnings.iter().any(|w| w.message.contains("outside the calibration")),
        "{:?}",
        p.warnings
    );

    // SoftTissue@1.07 was derived from SoftTissue@1.05; build it alone
    let alone = problem_with(CT_TEXT, &ct_slices(&[60.0], 0.5)).unwrap();
    let mi = |p: &Problem, name: &str| p.materials.iter().position(|m| m.name == name).unwrap();
    let (a, b) = (
        &p.emats[mi(&p, "SoftTissue@1.0700")],
        &alone.emats[mi(&alone, "SoftTissue@1.0700")],
    );
    let close = |x: &[f64], y: &[f64], what: &str| {
        for (k, (u, w)) in x.iter().zip(y).enumerate() {
            assert!((u - w).abs() <= 1e-9 * w.abs().max(1e-30), "{what}[{k}]: {u} vs {w}");
        }
    };
    close(&a.stopping_minus, &b.stopping_minus, "stopping");
    close(&a.range_minus, &b.range_minus, "range");
    close(&a.csda_range_minus, &b.csda_range_minus, "csda range");
    close(&a.sigma_elastic, &b.sigma_elastic, "hard elastic");
    close(&a.inv_transport_soft, &b.inv_transport_soft, "soft transport");
    close(&a.sigma_brem, &b.sigma_brem, "bremsstrahlung");
    close(&a.sigma_delta_minus, &b.sigma_delta_minus, "delta rays");
}

/// A photon beam through CT slices (soft tissue, lung, bone) against the
/// same slices built from solids with the same tissues and densities.
#[test]
fn ct_slices_match_solids() {
    use guaraci_core::ct::{Calibration, Tissue};
    let hu = [40.0f32, -700.0, 1000.0, 40.0];
    let Some(vox) = problem_with(
        &format!("{CT_TEXT}[probe d]\ntype = dose_grid\nin = body\nvoxel = [2, 2, 1] cm\n"),
        &ct_slices(&hu, 1.0),
    ) else {
        return;
    };
    // the same slices as boxes of materials defined in the input
    let cal = Calibration::schneider2000();
    let mut text = String::from(
        "[world]\nmaterial = Air\nsize = 1 m\n[volume body]\nshape = box\nsize = [2, 2, 4] cm\nmaterial = Air\n",
    );
    for (k, &h) in hu.iter().enumerate() {
        let t = &cal.tissues[cal.tissue(h as f64)].1;
        let Tissue::Builtin { name, fractions } = t else {
            unreachable!()
        };
        let rho = guaraci_core::ct::binned_density(cal.density(h as f64), 0.01);
        let comp: Vec<String> = fractions
            .iter()
            .map(|(z, w)| format!("{} = {w}", guaraci_data::elements::symbol(*z)))
            .collect();
        text += &format!(
            "[material T{k}]\ntitle = \"{name}\"\ndensity = {rho} g/cm3\ncomposition = {{ {} }}\n\
             [volume s{k}]\nparent = body\nshape = box\nsize = [2, 2, 1] cm\ncenter = [0, 0, {}] cm\nmaterial = T{k}\n",
            comp.join(", "),
            k as f64 - 1.5
        );
    }
    text += "[source]\nenergy = 200 keV\nposition = [0, 0, -50] cm\ndirection = [0, 0, 1]\n\
             [probe d]\ntype = dose_grid\nin = body\nvoxel = [2, 2, 1] cm\n";
    let csg = problem(&text).unwrap();
    let a = cells(&csg, &simulate(&csg, 400_000));
    let b = cells(&vox, &simulate(&vox, 400_000));
    for (k, (x, y)) in a.iter().zip(&b).enumerate() {
        let sigma = (x.1 * x.1 + y.1 * y.1).sqrt();
        eprintln!(
            "slice {k}: {:.4e} ± {:.1e} (solids)  {:.4e} ± {:.1e} (CT)",
            x.0, x.1, y.0, y.1
        );
        assert!((x.0 - y.0).abs() < 4.0 * sigma + 1e-3 * x.0, "slice {k}");
    }
}

/// A CT calibration given in the input, and organs of a label map.
#[test]
fn own_calibration_and_organs() {
    let text = "[world]\nmaterial = Air\nsize = 1 m\n\
                [volume body]\nshape = voxels\nkind = ct\nimage = \"ct\"\n\
                hu_to_density = [[-1000, 0.0012], [0, 1.0], [2000, 2.0]]\n\
                hu_to_material = [[-1000, Air], [-200, Water], [300, Bone_Cortical]]\n\
                density_step = 0.05 g/cm3\n\
                [source]\nenergy = 100 keV\nposition = [0, 0, 0]\n";
    let Some(p) = problem_with(text, &ct_slices(&[-500.0, 0.0, 1000.0], 0.5)) else {
        return;
    };
    let v = p.geometry.index("body").unwrap();
    let g = p.geometry.volumes[v].grid.as_ref().unwrap();
    let at = |k: usize| {
        let m = &p.materials[g.materials[g.cells[16 * k] as usize]];
        (m.name.as_str(), m.density)
    };
    assert_eq!(at(0), ("Air@0.5000", 0.5));
    assert_eq!(at(1), ("Water@1.0000", 1.0));
    assert_eq!(at(2), ("Bone_Cortical@1.5000", 1.5));

    // organs
    let text = "[world]\nmaterial = Air\nsize = 1 m\n\
                [volume body]\nshape = voxels\nimage = \"b\"\n\
                materials = { 0 = Air, 1 = Water, 2 = Water }\n\
                organs = { 1 = kidneys, 2 = kidneys }\n\
                [source]\nenergy = 100 keV\nposition = [0, 0, 0]\n";
    let images = {
        use guaraci_core::problem::{VoxelImage, VoxelImages};
        let mut m = VoxelImages::new();
        m.insert(
            "body".into(),
            VoxelImage {
                dims: [3, 1, 1],
                spacing: Vec3::new(1.0, 1.0, 1.0),
                values: vec![0.0, 1.0, 2.0],
                center: Vec3::ZERO,
                phantom: None,
            },
        );
        m
    };
    let p = problem_with(text, &images).unwrap();
    let g = p.geometry.volumes[p.geometry.index("body").unwrap()]
        .grid
        .as_ref()
        .unwrap();
    assert_eq!(g.organs, ["kidneys"]);
    assert_eq!(g.labels.as_deref(), Some(&[guaraci_core::voxel::NO_ORGAN, 0, 0][..]));
}

/// A 4 × 3 × 2 label map of 1 cm voxels: value 1 (liver) in the voxels with
/// i ≥ 2, value 0 (body) elsewhere.
fn liver_phantom() -> guaraci_core::problem::VoxelImages {
    use guaraci_core::problem::{VoxelImage, VoxelImages};
    let values = (0..24).map(|i| if i % 4 >= 2 { 1.0 } else { 0.0 }).collect();
    let mut m = VoxelImages::new();
    m.insert(
        "body".into(),
        VoxelImage {
            dims: [4, 3, 2],
            spacing: Vec3::new(1.0, 1.0, 1.0),
            values,
            // where the image sits in its own patient frame
            center: Vec3::new(10.0, 20.0, 30.0),
            phantom: None,
        },
    );
    m
}

const LIVER_TEXT: &str = "[world]\nmaterial = Air\nsize = 1 m\n\
                          [volume body]\nshape = voxels\nimage = \"body.nii\"\ncenter = [1, 0, 0] cm\n\
                          materials = { 0 = Water, 1 = Water }\norgans = { 1 = liver }\n";

/// A source `in = liver` emits only from the liver voxels, uniformly.
#[test]
fn organ_source() {
    use guaraci_core::rng::{Philox, StreamRng};
    use guaraci_core::transport::sample_position;
    let text = format!("{LIVER_TEXT}[source]\nenergy = 100 keV\nin = liver\ncumulated_activity = 2 MBq*h\n");
    let Some(p) = problem_with(&text, &liver_phantom()) else {
        return;
    };
    // the body box spans x from −1 to 3 cm (centre at 1); the liver is x > 1
    let mut rng = Philox::stream(5, 0);
    let mut sum = Vec3::ZERO;
    let n = 100_000;
    for _ in 0..n {
        let q = sample_position(&p, &p.sources[0], &mut rng);
        assert!(q.x > 1.0 && q.x < 3.0 && q.y.abs() < 1.5 && q.z.abs() < 1.0, "{q:?}");
        sum = sum + q;
    }
    let mean = sum * (1.0 / n as f64);
    assert!(
        (mean.x - 2.0).abs() < 0.01 && mean.y.abs() < 0.01 && mean.z.abs() < 0.01,
        "{mean:?}"
    );
    // 2 MBq·h = 7.2e9 decays
    match p.normalization {
        guaraci_core::problem::Normalization::Total { decays } => assert!((decays - 7.2e9).abs() < 1.0),
        ref other => panic!("{other:?}"),
    }
}

/// An activity map is sampled in proportion to its values, placed by its
/// patient coordinates relative to the image of the volume.
#[test]
fn activity_map_source() {
    use guaraci_core::problem::{activity_map_key, VoxelImage};
    use guaraci_core::rng::{Philox, StreamRng};
    use guaraci_core::transport::sample_position;
    let text = format!("{LIVER_TEXT}[source s]\nenergy = 100 keV\nactivity_map = \"spect.nii\"\nin = body\n");
    let mut images = liver_phantom();
    // 2 × 1 × 1 voxels of 0.5 cm, with weights 1 and 3, centred 0.5 cm
    // towards +x from the centre of the CT in the patient frame
    images.insert(
        activity_map_key("s"),
        VoxelImage {
            dims: [2, 1, 1],
            spacing: Vec3::new(0.5, 0.5, 0.5),
            values: vec![1.0, 3.0],
            center: Vec3::new(10.5, 20.0, 30.0),
            phantom: None,
        },
    );
    let Some(p) = problem_with(&text, &images) else {
        return;
    };
    // in the world: the body centre is at x = 1, so the map centre at 1.5,
    // its voxels span x from 1.0 to 1.5 and 1.5 to 2.0
    let mut rng = Philox::stream(6, 0);
    let n = 400_000;
    let mut high = 0;
    for _ in 0..n {
        let q = sample_position(&p, &p.sources[0], &mut rng);
        assert!(
            q.x >= 1.0 && q.x <= 2.0 && q.y.abs() <= 0.25 && q.z.abs() <= 0.25,
            "{q:?}"
        );
        if q.x > 1.5 {
            high += 1;
        }
    }
    let f = high as f64 / n as f64;
    assert!((f - 0.75).abs() < 0.005, "{f}");

    // a map shifted out of the body raises a warning
    images.insert(
        activity_map_key("s"),
        VoxelImage {
            dims: [2, 1, 1],
            spacing: Vec3::new(0.5, 0.5, 0.5),
            values: vec![1.0, 3.0],
            center: Vec3::new(12.5, 20.0, 30.0),
            phantom: None,
        },
    );
    let p = problem_with(&text, &images).unwrap();
    assert!(
        p.warnings.iter().any(|w| w.message.contains("outside `body`")),
        "{:?}",
        p.warnings
    );
}

/// The organ-dose probe scores exactly the energy that a dose grid on the
/// same voxels gets in the organ's voxels.
#[test]
fn organ_dose_matches_the_voxel_grid() {
    let text = format!(
        "{LIVER_TEXT}[source]\nenergy = 300 keV\nin = liver\n\
         [probe grid]\ntype = dose_grid\nin = body\n\
         [probe organs]\ntype = organ_dose\nin = body\n"
    );
    let Some(p) = problem_with(&text, &liver_phantom()) else {
        return;
    };
    let r = simulate(&p, 50_000);
    let Probe::DoseGrid {
        dims,
        mass_kg,
        origin,
        frame_shift,
        ..
    } = &p.probes[0]
    else {
        panic!()
    };
    assert_eq!(*dims, [4, 3, 2]);
    // written in the image's patient frame: its corner is the image's corner
    // (image centre [10, 20, 30] cm, half size [2, 1.5, 1] cm)
    let corner = *origin + *frame_shift;
    assert!((corner - Vec3::new(8.0, 18.5, 29.0)).norm() < 1e-12, "{corner:?}");
    // 1 cm³ of water per voxel
    assert!(mass_kg.iter().all(|&m| (m - 1e-3 * water_density(&p)).abs() < 1e-12));
    let Probe::OrganDose {
        mass_kg: om, voxels, ..
    } = &p.probes[1]
    else {
        panic!()
    };
    assert_eq!(voxels, &[12]);
    assert!((om[0] - 12e-3 * water_density(&p)).abs() < 1e-12);
    let in_liver: f64 = (0..24).filter(|i| i % 4 >= 2).map(|i| r.total.cells[0][i]).sum();
    let organ = r.total.cells[1][0];
    assert!(
        organ > 0.0 && (organ - in_liver).abs() <= 1e-9 * organ,
        "{organ} vs {in_liver}"
    );
}

fn water_density(p: &Problem) -> f64 {
    p.materials.iter().find(|m| m.name == "Water").unwrap().density
}

/// The absorbed fraction of a voxelised sphere (an organ of a label map)
/// against the same sphere built as a solid.
#[test]
fn saf_of_a_voxelised_sphere() {
    use guaraci_core::problem::{VoxelImage, VoxelImages};
    let (r_cm, h, e) = (2.0, 0.1, 0.1);
    let n = 60;
    let c = |x: usize| (x as f64 + 0.5) * h - n as f64 * h / 2.0;
    let mut values = Vec::with_capacity(n * n * n);
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                values.push(if c(i).powi(2) + c(j).powi(2) + c(k).powi(2) <= r_cm * r_cm {
                    1.0
                } else {
                    0.0
                });
            }
        }
    }
    let mut images = VoxelImages::new();
    images.insert(
        "body".into(),
        VoxelImage {
            dims: [n, n, n],
            spacing: Vec3::new(h, h, h),
            values,
            center: Vec3::ZERO,
            phantom: None,
        },
    );
    let text = format!(
        "[world]\nmaterial = Water\nsize = 1 m\n\
         [volume body]\nshape = voxels\nimage = \"b\"\nmaterials = {{ 0 = Water, 1 = Water }}\norgans = {{ 1 = ball }}\n\
         [source]\nenergy = {e} MeV\nin = ball\n\
         [probe saf]\ntype = organ_dose\nin = body\nquantity = saf\n"
    );
    let Some(vox) = problem_with(&text, &images) else {
        return;
    };
    let csg = problem(&format!(
        "[world]\nmaterial = Water\nsize = 1 m\n\
         [volume ball]\nshape = sphere\nradius = {r_cm} cm\nmaterial = Water\n\
         [source]\nenergy = {e} MeV\nin = ball\n\
         [probe af]\ntype = volume_dose\nvolumes = [ball]\n"
    ))
    .unwrap();
    let (a, ea) = simulate(&csg, 200_000).mean_and_error(0, 0);
    let rv = simulate(&vox, 200_000);
    let (b, eb) = rv.mean_and_error(0, 0);
    let emitted = rv.total.emitted / rv.total.histories as f64;
    assert!((emitted - e).abs() < 1e-12);
    let (phi_a, phi_b) = (a / e, b / emitted);
    eprintln!("absorbed fraction: {phi_a:.4} (solid)  {phi_b:.4} (voxels)");
    // the voxelised sphere has the same volume within ~1 %
    assert!((phi_a - phi_b).abs() < 4.0 * (ea * ea + eb * eb).sqrt() / e + 0.01 * phi_a);
    let Probe::OrganDose { mass_kg, .. } = &vox.probes[0] else {
        panic!()
    };
    let m_sphere = 4.0 / 3.0 * std::f64::consts::PI * r_cm.powi(3) * water_density(&vox) * 1e-3;
    assert!(
        (mass_kg[0] - m_sphere).abs() < 0.01 * m_sphere,
        "{} vs {m_sphere}",
        mass_kg[0]
    );
}

/// An ICRP reference phantom as installed by `guaraci data install icrp110`
/// (or `icrp143`), read as the CLI does. `None` when it is not installed.
fn phantom_problem(phantom: &str, extra: &str) -> Option<Problem> {
    use guaraci_core::problem::{VoxelImage, VoxelImages};
    use guaraci_data::library::load_phantom;
    let dir = PathBuf::from(std::env::var_os("GUARACI_TEST_DATA")?);
    let (_, ph) = load_phantom(&dir, phantom).ok()?;
    let spacing = Vec3::new(ph.spacing_mm[0], ph.spacing_mm[1], ph.spacing_mm[2]) * 0.1;
    let mut images = VoxelImages::new();
    images.insert(
        "body".into(),
        VoxelImage {
            dims: ph.dims,
            spacing,
            values: Vec::new(),
            center: Vec3::ZERO,
            phantom: Some(std::sync::Arc::new(ph)),
        },
    );
    let text = format!(
        "[world]\nmaterial = Air\nsize = [80, 50, 200] cm\n\
         [volume body]\nshape = phantom\nphantom = {phantom}\n{extra}"
    );
    problem_with(&text, &images)
}

/// The organ masses of the ICRP phantoms equal those of the publications:
/// the reference masses for the adults (ICRP Publications 89 and 110), the
/// masses of the segmented phantom for the children (Publication 143,
/// Table 4.2).
#[test]
fn icrp_phantom_organ_masses() {
    let extra = "[source]\nenergy = 100 keV\nin = liver\n\
                 [probe m]\ntype = organ_dose\nin = body\norgans = [liver, brain, kidneys, spleen, thyroid, lungs, pancreas]\n";
    for (phantom, reference) in [
        // (g): liver, brain, kidneys, spleen, thyroid, lungs, pancreas
        ("icrp110_male", [1800.0, 1450.0, 310.0, 150.0, 20.0, 1200.0, 140.0]),
        ("icrp110_female", [1400.0, 1300.0, 275.0, 130.0, 17.0, 950.0, 120.0]),
        // lungs: the 97.1 cm³ of Table 4.2 at the density of the revised files
        // (0.591 g/cm³ for the tissue) give 58.1 g; the table says 60.0 g
        ("icrp143_newborn_male", [129.7, 316.7, 26.3, 9.5, 1.3, 58.1, 6.0]),
    ] {
        let Some(p) = phantom_problem(phantom, extra) else {
            eprintln!("{phantom} is not installed: skipped");
            continue;
        };
        let Probe::OrganDose {
            organs,
            mass_kg,
            voxels,
            ..
        } = &p.probes[0]
        else {
            panic!()
        };
        if phantom == "icrp143_newborn_male" {
            let cm3 = voxels[5] as f64 * 0.0663f64.powi(3);
            assert!((cm3 - 97.1).abs() < 0.1, "newborn lungs {cm3} cm3");
        }
        for ((name, _), (m, r)) in organs.iter().zip(mass_kg.iter().zip(reference)) {
            let g = m * 1e3;
            eprintln!("{phantom:>22} {name:<10} {g:9.1} g  (reference {r})");
            assert!((g - r).abs() < 0.01 * r + 0.06, "{phantom} {name}: {g} g vs {r} g");
        }
    }
}

/// A short run in the adult male: the photons emitted in the liver deposit
/// most of their absorbed energy in the liver, and the groups add up.
#[test]
fn icrp_phantom_run() {
    let extra = "[source]\nenergy = 100 keV\nin = liver\n\
                 [probe saf]\ntype = organ_dose\nin = body\nquantity = saf\n\
                 organs = [liver, kidneys, kidney_left_cortex, kidney_left_medulla, kidney_left_pelvis, \
                 kidney_right_cortex, kidney_right_medulla, kidney_right_pelvis]\n";
    let Some(p) = phantom_problem("icrp110_male", extra) else {
        return;
    };
    let r = simulate(&p, 200_000);
    let e: Vec<f64> = (0..8).map(|k| r.mean_and_error(0, k).0).collect();
    // the group is the sum of its members
    let members: f64 = e[2..].iter().sum();
    assert!(
        (e[1] - members).abs() <= 1e-9 * e[1].max(1e-30),
        "{} vs {members}",
        e[1]
    );
    // self-irradiation dominates
    assert!(e[0] > 20.0 * e[1], "liver {} kidneys {}", e[0], e[1]);
    let phi = e[0] / 0.1;
    assert!(phi > 0.1 && phi < 0.6, "absorbed fraction in the liver {phi}");
}

// ---- stage 7b: the specific absorbed fractions of ICRP Publication 133 ----

/// A few SAFs of ICRP Publication 133 (Ann. ICRP 45(2), electronic annex,
/// adult male), with short runs in the ICRP 110 male phantom. The target
/// masses of the annex include the blood of the region (liver 2.360 kg,
/// kidneys 0.422 kg): its self-irradiation SAFs are the absorbed fraction
/// divided by that mass, its cross-fire SAFs the absorbed fraction divided
/// by the mass of the organ of the phantom. The full comparison is
/// `validation/icrp133_saf/`.
#[test]
fn icrp133_specific_absorbed_fractions() {
    /// (target, ICRP 133 SAF kg^-1, self-irradiation, relative tolerance)
    type Target = (&'static str, f64, bool, f64);
    // (particle, MeV, source, histories, targets)
    let cases: [(&str, f64, &str, u64, &[Target]); 4] = [
        (
            "photon",
            1.0,
            "liver",
            200_000,
            &[
                ("liver", 0.06267, true, 0.05),
                ("kidneys", 0.01875, false, 0.10),
                ("pancreas", 0.03206, false, 0.10),
            ],
        ),
        ("photon", 0.1, "liver", 100_000, &[("liver", 0.07825, true, 0.05)]),
        ("photon", 1.0, "kidneys", 100_000, &[("kidneys", 0.1600, true, 0.05)]),
        ("electron", 1.0, "kidneys", 20_000, &[("kidneys", 2.174, true, 0.05)]),
    ];
    let mass_133 = |organ: &str| match organ {
        "liver" => 2.360,
        "kidneys" => 0.4220,
        _ => unreachable!(),
    };
    for (particle, energy, source, histories, targets) in cases {
        let organs: Vec<&str> = targets.iter().map(|t| t.0).collect();
        let extra = format!(
            "[source]\nparticle = {particle}\nenergy = {energy} MeV\nin = {source}\n\
             [probe saf]\ntype = organ_dose\nin = body\nquantity = saf\norgans = [{}]\n",
            organs.join(", ")
        );
        let Some(p) = phantom_problem("icrp110_male", &extra) else {
            eprintln!("icrp110_male is not installed: skipped");
            return;
        };
        let Probe::OrganDose { mass_kg, .. } = &p.probes[0] else {
            panic!()
        };
        let r = simulate(&p, histories);
        for (k, &(target, reference, self_pair, tol)) in targets.iter().enumerate() {
            let (e, s) = r.mean_and_error(0, k);
            let phi = e / energy;
            let saf = if self_pair {
                phi / mass_133(target)
            } else {
                phi / mass_kg[k]
            };
            let dev = saf / reference - 1.0;
            eprintln!(
                "{particle} {energy} MeV {target} <- {source}: SAF {saf:.4e} vs {reference:.4e} ({:+.2} %, σ {:.2} %)",
                100.0 * dev,
                100.0 * s / e
            );
            assert!(
                dev.abs() < tol,
                "{particle} {energy} MeV {target} <- {source}: {saf} vs {reference}"
            );
        }
    }
}

// ---- stage 7a: the spheres of Stabin & Konijnenberg (2000), voxelised ----

/// (mass g, radius cm, energy MeV, recommended absorbed fraction) of
/// `validation/stabin2000_<photons|electrons>.csv`.
fn stabin_row(particle: &str, mass: f64, energy: f64) -> (f64, f64) {
    let csv = if particle == "photon" {
        include_str!("../../../validation/stabin2000_photons.csv")
    } else {
        include_str!("../../../validation/stabin2000_electrons.csv")
    };
    csv.lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("mass"))
        .map(|l| l.split(',').map(|x| x.parse::<f64>().unwrap()).collect::<Vec<_>>())
        .find(|v| v[0] == mass && v[2] == energy)
        .map(|v| (v[1], v[5]))
        .expect("row of the table")
}

/// Absorbed fraction (and its relative σ) of a uniform monoenergetic source
/// in a sphere of soft tissue inside a 1 m cube of the same tissue, as in
/// `benchmarks.rs`. With `h = Some(cm)` the sphere is an organ of a label
/// image of voxels of that size (a voxel belongs to it when its centre
/// does); also returns the mass ratio voxelised / exact sphere.
fn sphere_af(particle: &str, radius: f64, energy: f64, h: Option<f64>, histories: u64) -> Option<(f64, f64, f64)> {
    use guaraci_core::problem::{VoxelImage, VoxelImages};
    let source = format!("[source]\nparticle = {particle}\nenergy = {energy} MeV\nin = ball\n");
    let world = "[world]\nmaterial = Tissue_Soft_ICRP\nsize = 100 cm\n";
    let Some(h) = h else {
        let p = problem(&format!(
            "{world}[volume ball]\nshape = sphere\nradius = {radius} cm\nmaterial = Tissue_Soft_ICRP\n{source}\
             [probe af]\ntype = volume_dose\nvolumes = [ball]\n"
        ))?;
        let (m, e) = simulate(&p, histories).mean_and_error(0, 0);
        return Some((m / energy, e / m, 1.0));
    };
    let n = (2.0 * radius / h).ceil() as usize + 2;
    let c = |x: usize| (x as f64 + 0.5) * h - n as f64 * h / 2.0;
    let mut values = Vec::with_capacity(n * n * n);
    let mut inside = 0usize;
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let v = c(i).powi(2) + c(j).powi(2) + c(k).powi(2) <= radius * radius;
                inside += v as usize;
                values.push(v as u8 as f32);
            }
        }
    }
    let mut images = VoxelImages::new();
    images.insert(
        "body".into(),
        VoxelImage {
            dims: [n, n, n],
            spacing: Vec3::new(h, h, h),
            values,
            center: Vec3::ZERO,
            phantom: None,
        },
    );
    let p = problem_with(
        &format!(
            "{world}[volume body]\nshape = voxels\nimage = \"b\"\n\
             materials = {{ 0 = Tissue_Soft_ICRP, 1 = Tissue_Soft_ICRP }}\norgans = {{ 1 = ball }}\n{source}\
             [probe af]\ntype = organ_dose\nin = body\norgans = [ball]\n"
        ),
        &images,
    )?;
    let r = simulate(&p, histories);
    let (m, e) = r.mean_and_error(0, 0);
    let volume_ratio = inside as f64 * h.powi(3) / (4.0 / 3.0 * std::f64::consts::PI * radius.powi(3));
    Some((m / energy, e / m, volume_ratio))
}

/// One sphere per particle with voxels of 2 and 0.5 mm, with every
/// `cargo test`: the voxelised absorbed fraction approaches the solid one.
#[test]
fn voxelised_stabin_spheres_converge() {
    for (particle, mass, energy) in [("photon", 10.0, 0.14), ("electron", 1.0, 4.0)] {
        let (radius, reference) = stabin_row(particle, mass, energy);
        let Some((solid, s_rel, _)) = sphere_af(particle, radius, energy, None, 200_000) else {
            return;
        };
        let mut devs = Vec::new();
        for h in [0.2, 0.05] {
            let (af, rel, vr) = sphere_af(particle, radius, energy, Some(h), 200_000).unwrap();
            let dev = (af - solid) / solid;
            let sigma = (rel * rel + s_rel * s_rel).sqrt();
            eprintln!(
                "{particle} {mass} g {energy} MeV, {:.1} mm voxels: {af:.4} ± {:.2} % (volume ×{vr:.4}) \
                 solid {solid:.4}, reference {reference:.3}: {:+.2} %",
                h * 10.0,
                rel * 100.0,
                dev * 100.0
            );
            devs.push((dev, sigma));
        }
        // the staircase surface of coarse voxels changes the escape; it
        // fades as the voxels shrink
        let ((coarse, _), (fine, sigma)) = (devs[0], devs[1]);
        assert!(fine.abs() < 0.01 + 4.0 * sigma, "{particle}: 0.5 mm voxels {fine:+.4}");
        assert!(
            fine.abs() < coarse.abs() + 3.0 * sigma,
            "{particle}: {coarse:+.4} → {fine:+.4}"
        );
    }
}

/// Every case of `validation/voxel_spheres/`; writes its `voxel_spheres.csv`.
/// Slow: `GUARACI_TEST_DATA=... cargo test --release -p guaraci-cpu
/// --test voxels voxel_spheres_full -- --ignored --nocapture`.
#[test]
#[ignore]
fn voxel_spheres_full() {
    let cases: Vec<(&str, f64, f64)> = [10.0, 100.0, 1000.0]
        .iter()
        .flat_map(|&m| [0.03, 0.1, 0.662].map(|e| ("photon", m, e)))
        .chain([1.0, 10.0].iter().flat_map(|&m| [1.0, 4.0].map(|e| ("electron", m, e))))
        .collect();
    let mut out = String::from(
        "particle,mass_g,energy_MeV,voxel_mm,af,af_rel_sigma,volume_ratio,solid_af,solid_rel_sigma,\
         reference_af,deviation_from_solid_percent,deviation_from_reference_percent\n",
    );
    for (particle, mass, energy) in cases {
        let (radius, reference) = stabin_row(particle, mass, energy);
        let Some((solid, s_rel, _)) = sphere_af(particle, radius, energy, None, 1_000_000) else {
            return;
        };
        for h in [0.4, 0.2, 0.1, 0.05] {
            let (af, rel, vr) = sphere_af(particle, radius, energy, Some(h), 1_000_000).unwrap();
            let (ds, dr) = (100.0 * (af / solid - 1.0), 100.0 * (af / reference - 1.0));
            eprintln!(
                "{particle:>8} {mass:>6} g {energy:>5} MeV {:>3} mm: {af:.4} ± {:.2} % (volume ×{vr:.4})  \
                 solid {solid:.4} ({ds:+.2} %)  reference {reference:.3} ({dr:+.2} %)",
                h * 10.0,
                rel * 100.0
            );
            out.push_str(&format!(
                "{particle},{mass},{energy},{},{af:.5},{rel:.5},{vr:.5},{solid:.5},{s_rel:.5},{reference},{ds:.3},{dr:.3}\n",
                h * 10.0
            ));
        }
    }
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../validation/voxel_spheres/voxel_spheres.csv"
    );
    std::fs::create_dir_all(std::path::Path::new(path).parent().unwrap()).unwrap();
    std::fs::write(path, out).unwrap();
}
