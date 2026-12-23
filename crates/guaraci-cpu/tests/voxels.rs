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
