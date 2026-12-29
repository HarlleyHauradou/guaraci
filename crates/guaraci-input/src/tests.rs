use super::*;
use crate::ast::ValueKind;
use crate::config::*;

const MATERIALS: Builtin = Builtin {
    name: "materials",
    text: "[material Water]\ndensity = 1 g/cm3\nformula = H2O\n\n[material Air]\ndensity = 0.0012048\ncomposition = { C = 0.000124, N = 0.755268, O = 0.231781, Ar = 0.012827 }\n",
};

const MAIN: &str = r#"
# a lesion inside a water cylinder
[run]
histories = 1e7
seed = 12345

[world]
material = Air
size = [1, 1, 1] m

[volume phantom]
shape = cylinder
radius = 10            # cm by default
height = 20 cm
material = Water

[volume lesion]
parent = phantom
shape = sphere
radius = 15 mm
center = [3, 0, 0]
material = Water

[source]
nuclide = Tc99m
in = lesion
activity = 370 MBq

[probe dose]
type = dose_grid
in = phantom
voxel = [2 mm, 2MM, 0.25 cm]
"#;

fn config(text: &str) -> Result<Config, Vec<Diagnostic>> {
    let prog = load_str("main.gci", text, &[MATERIALS]).map_err(|(_, d)| d)?;
    Config::from_program(&prog)
}

fn first_error(text: &str) -> String {
    let errs = config(text).expect_err("expected an error");
    errs.iter().find(|d| d.is_error()).unwrap().message.clone()
}

#[test]
fn parses_example() {
    let c = config(MAIN).unwrap();
    assert_eq!(c.run.histories, 10_000_000);
    assert_eq!(c.run.seed, 12345);
    assert_eq!(c.world.size, [100.0, 100.0, 100.0]);
    let lesion = c.volume("lesion").unwrap();
    assert_eq!(lesion.shape, Shape::Sphere { radius: 1.5 });
    assert_eq!(lesion.center, [3.0, 0.0, 0.0]);
    assert_eq!(
        c.volume("phantom").unwrap().shape,
        Shape::Cylinder {
            radius: 10.0,
            height: 20.0
        }
    );
    let s = &c.sources[0];
    assert!((s.activity.unwrap() - 370e6).abs() < 1e-3);
    match &c.probes[0].kind {
        ProbeKind::DoseGrid { voxel, .. } => {
            for (a, b) in voxel.unwrap().iter().zip([0.2, 0.2, 0.25]) {
                assert!((a - b).abs() < 1e-12);
            }
        }
        _ => panic!(),
    }
    assert_eq!(c.probes[0].output, "dose.mhd");
    // defaults are recorded for the report
    assert!(c.defaults.iter().any(|d| d.key == "rng" && d.value == "philox"));
    // `radius = 10` and `center = [3, 0, 0]` used the default unit
    assert!(c.implicit_units.len() >= 4);
}

#[test]
fn number_forms() {
    let f = parser::parse(
        0,
        "[x]\na = 10cm\nb = -1.5e3 keV\nc = 10_000\nd = [1, 2, 3] mm\ne = 1.05 g/cm3\nf = 89 %\n",
    )
    .unwrap();
    let Item::Section(s) = &f.items[0] else { panic!() };
    let get = |k: &str| &s.entries.iter().find(|e| e.key.node == k).unwrap().value.kind;
    assert!(matches!(get("a"), ValueKind::Number { value, unit: Some(u) } if *value == 10.0 && u.node == "cm"));
    assert!(matches!(get("b"), ValueKind::Number { value, unit: Some(u) } if *value == -1500.0 && u.node == "keV"));
    assert!(matches!(get("c"), ValueKind::Number { value, unit: None } if *value == 10000.0));
    assert!(matches!(get("d"), ValueKind::Array { items, unit: Some(u) } if items.len() == 3 && u.node == "mm"));
    assert!(matches!(get("e"), ValueKind::Number { unit: Some(u), .. } if u.node == "g/cm3"));
    assert!(matches!(get("f"), ValueKind::Number { unit: Some(u), .. } if u.node == "%"));
}

#[test]
fn multiline_list_and_comments() {
    let f = parser::parse(0, "[x]\na = [\n  1,  # one\n  2,\n] cm\n").unwrap();
    let Item::Section(s) = &f.items[0] else { panic!() };
    assert!(matches!(&s.entries[0].value.kind, ValueKind::Array { items, .. } if items.len() == 2));
}

#[test]
fn wrong_unit_kind() {
    let msg = first_error(&MAIN.replace("radius = 15 mm", "radius = 15 keV"));
    assert!(msg.contains("expected length"), "{msg}");
}

#[test]
fn unknown_key_suggests() {
    let errs = config(&MAIN.replace("radius = 15 mm", "radios = 15 mm")).unwrap_err();
    let d = errs
        .iter()
        .find(|d| d.message.contains("radios"))
        .expect("unknown key reported");
    assert_eq!(d.help.as_deref(), Some("did you mean `radius`?"));
}

#[test]
fn unknown_volume_suggests() {
    let errs = config(&MAIN.replace("in = lesion", "in = lesio")).unwrap_err();
    let d = errs.iter().find(|d| d.message.contains("lesio")).unwrap();
    assert_eq!(d.help.as_deref(), Some("did you mean `lesion`?"));
}

#[test]
fn unknown_material() {
    let msg = first_error(&MAIN.replace(
        "material = Water\n\n[volume lesion]",
        "material = Watr\n\n[volume lesion]",
    ));
    assert!(msg.contains("no material called `Watr`"), "{msg}");
}

#[test]
fn colon_instead_of_equals() {
    let msg = first_error("[run]\nhistories: 10\n");
    assert_eq!(msg, "use `=` instead of `:`");
}

#[test]
fn entry_outside_section() {
    let msg = first_error("histories = 10\n");
    assert!(msg.contains("outside any section"));
}

#[test]
fn reports_many_errors_at_once() {
    let text = MAIN
        .replace("radius = 15 mm", "radius = 15 keV")
        .replace("in = lesion", "in = nowhere");
    let errs = config(&text).unwrap_err();
    assert!(errs.len() >= 2, "{errs:#?}");
}

#[test]
fn user_material_overrides_builtin() {
    let text = format!("{MAIN}\n[material Water]\ndensity = 0.998\nformula = H2O\n");
    let c = config(&text).unwrap();
    assert!((c.material("Water").unwrap().density - 0.998).abs() < 1e-12);
}

#[test]
fn includes_from_disk() {
    let dir = std::env::temp_dir().join(format!("guaraci-inc-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(
        dir.join("geometry.gci"),
        "[volume phantom]\nshape = sphere\nradius = 10\nmaterial = Water\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("main.gci"),
        "include geometry\n[world]\nmaterial = Air\nsize = 1 m\n[source]\nenergy = 140.5 keV\nin = phantom\n",
    )
    .unwrap();
    let prog = load(&dir.join("main"), &[MATERIALS]).map_err(|(_, d)| d).unwrap();
    let c = Config::from_program(&prog).unwrap();
    assert_eq!(c.volumes.len(), 1);
    // include cycle
    std::fs::write(dir.join("a.gci"), "include b\n").unwrap();
    std::fs::write(dir.join("b.gci"), "include a\n").unwrap();
    let (_, d) = load(&dir.join("a"), &[]).unwrap_err();
    assert!(d[0].message.contains("includes itself"));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn error_render_points_at_text() {
    let text = MAIN.replace("radius = 15 mm", "radius = 15 kev2");
    let prog = load_str("main.gci", &text, &[MATERIALS]).unwrap();
    let errs = Config::from_program(&prog).unwrap_err();
    let out = errs[0].render(&prog.sources, false);
    assert!(out.contains("main.gci"), "{out}");
    assert!(out.contains("kev2"), "{out}");
}

const DATABASE: Builtin = Builtin {
    name: "materials",
    text: include_str!("../../../data/materials.gci"),
};

#[test]
fn builtin_database_loads() {
    let text = "[world]\nmaterial = Air\nsize = 1 m\n[source]\nenergy = 140.5 keV\nposition = [0, 0, 0]\n";
    let prog = load_str("main.gci", text, &[DATABASE]).map_err(|(_, d)| d).unwrap();
    let c = Config::from_program(&prog).unwrap();
    assert_eq!(c.materials.len(), 372 + 147);
    let pmma = c.material("PMMA").unwrap();
    assert_eq!(pmma.copied_from.as_deref(), Some("Lucite"));
    assert!((pmma.density - 1.19).abs() < 1e-12);
    assert_eq!(c.material("Water").unwrap().title.as_deref(), Some("Water, Liquid"));
    assert_eq!(c.material("LYSO").unwrap().number, Some(186));
}

#[test]
fn same_as_with_new_density() {
    let text = "[world]\nmaterial = Foam\nsize = 1 m\n[source]\nenergy = 140.5 keV\nposition = [0, 0, 0]\n\
                [material Foam]\nsame_as = Polystyrene\ndensity = 0.05 g/cm3\n";
    let prog = load_str("main.gci", text, &[DATABASE]).map_err(|(_, d)| d).unwrap();
    let c = Config::from_program(&prog).unwrap();
    let foam = c.material("Foam").unwrap();
    assert!((foam.density - 0.05).abs() < 1e-12);
    assert!(matches!(foam.composition, Composition::MassFractions(_)));
    // unknown target
    let bad = text.replace("same_as = Polystyrene", "same_as = Polystyren");
    let prog = load_str("main.gci", &bad, &[DATABASE]).map_err(|(_, d)| d).unwrap();
    let errs = Config::from_program(&prog).unwrap_err();
    assert_eq!(errs[0].help.as_deref(), Some("did you mean `Polystyrene`?"));
}

#[test]
fn nuclide_spellings() {
    for (spelling, expected) in [
        ("I-131", "I-131"),
        ("131I", "I-131"),
        ("99mTc", "Tc-99m"),
        ("Tc99m", "Tc-99m"),
        ("\"Lu-177\"", "Lu-177"),
    ] {
        let c = config(&MAIN.replace("nuclide = Tc99m", &format!("nuclide = {spelling}"))).unwrap();
        match &c.sources[0].emission {
            Emission::Nuclide { id, .. } => assert_eq!(id.to_string(), expected, "{spelling}"),
            other => panic!("{other:?}"),
        }
    }
    let msg = first_error(&MAIN.replace("nuclide = Tc99m", "nuclide = Xy-12"));
    assert!(msg.contains("not a nuclide name"), "{msg}");
}

#[test]
fn no_cascade_from_a_broken_volume() {
    let text = MAIN.replace("height = 20 cm", "height = 20 keV");
    let errs = config(&text).unwrap_err();
    let errors: Vec<_> = errs.iter().filter(|d| d.is_error()).collect();
    assert_eq!(errors.len(), 1, "{errors:#?}");
}

#[test]
fn beam_direction() {
    let beam = MAIN.replace(
        "nuclide = Tc99m\nin = lesion",
        "particle = electron\nenergy = 1 MeV\nposition = [0, 0, -5]\ndirection = [0, 0, 2]",
    );
    let c = config(&beam).unwrap();
    assert_eq!(c.sources[0].direction, Some([0.0, 0.0, 1.0]));
    assert_eq!(config(MAIN).unwrap().sources[0].direction, None);

    let zero = beam.replace("direction = [0, 0, 2]", "direction = [0, 0, 0]");
    assert!(first_error(&zero).contains("must not be zero"));
    let nuclide = MAIN.replace("in = lesion", "in = lesion\ndirection = [1, 0, 0]");
    assert!(first_error(&nuclide).contains("not for a nuclide"));
}

#[test]
fn pulse_height_probe_and_fluorescence() {
    let text = format!(
        "{MAIN}\n[probe det]\ntype = pulse_height\nvolumes = [lesion, phantom]\nemax = 200 keV\nbins = 400\n\n[probe one]\ntype = pulse_height\nin = lesion\n"
    );
    let c = config(&text).unwrap();
    let ph: Vec<_> = c
        .probes
        .iter()
        .filter_map(|p| match &p.kind {
            ProbeKind::PulseHeight { volumes, emax, bins } => Some((volumes.len(), *emax, *bins, p.output.clone())),
            _ => None,
        })
        .collect();
    assert_eq!(
        ph,
        vec![(2, 0.2, 400, "det.csv".into()), (1, 1.0, 1000, "one.csv".into())]
    );
    assert!(c.physics.fluorescence);
    assert!(!c.physics.electron_impact_ionisation);

    let local = MAIN.replace("[world]", "[physics]\nlist = photon_local\n\n[world]");
    assert!(!config(&local).unwrap().physics.fluorescence);
    let eii = MAIN.replace(
        "[world]",
        "[physics]\nfluorescence = off\nelectron_impact_ionisation = on\n\n[world]",
    );
    assert!(first_error(&eii).contains("needs electron transport"));
}

#[test]
fn compton_off() {
    let off = MAIN.replace("[world]", "[physics]\ncompton = off\n\n[world]");
    assert!(config(&off).unwrap().physics.compton.is_none());
    let on = MAIN.replace("[world]", "[physics]\ncompton = on\n\n[world]");
    assert!(first_error(&on).contains("compton"));
}

#[test]
fn alpha_source_and_cut() {
    let text = MAIN.replace("nuclide = Tc99m", "particle = alpha\nenergy = 5.5 MeV");
    let c = config(&text).unwrap();
    assert!(matches!(
        &c.sources[0].emission,
        Emission::Lines {
            particle: SourceParticle::Alpha,
            ..
        }
    ));
    assert!((c.physics.alpha_cut - 0.01).abs() < 1e-12);
    let cut = MAIN.replace("[world]", "[physics]\nalpha_cut = 100 keV\n\n[world]");
    assert!((config(&cut).unwrap().physics.alpha_cut - 0.1).abs() < 1e-12);
    let low = MAIN.replace("[world]", "[physics]\nalpha_cut = 0.5 keV\n\n[world]");
    assert!(first_error(&low).contains("alpha_cut"));
}

#[test]
fn chain_and_alpha_keys() {
    let c = config(MAIN).unwrap();
    assert!(!c.sources[0].chain);
    assert_eq!(c.sources[0].alpha, BetaMode::Transport);
    let text = MAIN.replace(
        "nuclide = Tc99m",
        "nuclide = Ac-225\nchain = equilibrium\nalpha = local",
    );
    let c = config(&text).unwrap();
    assert!(c.sources[0].chain);
    assert_eq!(c.sources[0].alpha, BetaMode::Local);
    // a chain needs a nuclide
    let lines = MAIN.replace("nuclide = Tc99m", "energy = 140 keV\nchain = equilibrium");
    assert!(first_error(&lines).contains("chain"));
}

#[test]
fn atomic_key() {
    assert!(!config(MAIN).unwrap().sources[0].atomic_cascade);
    let text = MAIN.replace("nuclide = Tc99m", "nuclide = Tc99m\natomic = cascade");
    assert!(config(&text).unwrap().sources[0].atomic_cascade);
    let lines = MAIN.replace("nuclide = Tc99m", "energy = 140 keV\natomic = cascade");
    assert!(first_error(&lines).contains("atomic"));
}

#[test]
fn voxelised_volume() {
    let base = "[world]\nmaterial = Air\nsize = 1 m\n[source]\nenergy = 1 MeV\nposition = [0, 0, 0]\n";
    let c = config(&format!(
        "{base}[volume body]\nshape = voxels\nimage = \"body.nii.gz\"\nmaterials = {{ 0 = Air, 1 = Water }}\n"
    ))
    .unwrap();
    let Shape::Voxels {
        image,
        format,
        materials,
        ..
    } = &c.volumes[0].shape
    else {
        panic!("{:?}", c.volumes[0].shape);
    };
    assert_eq!(image.node, "body.nii.gz");
    assert!(format.is_none());
    let m: Vec<(u32, &str)> = materials.iter().map(|(l, n)| (*l, n.node.as_str())).collect();
    assert_eq!(m, [(0, "Air"), (1, "Water")]);
    assert_eq!(c.volumes[0].material.node, "Air");

    let e = first_error(&format!("{base}[volume body]\nshape = voxels\nimage = \"b.mha\"\n"));
    assert!(e.contains("needs `materials`"), "{e}");
    let e = first_error(&format!(
        "{base}[volume body]\nshape = voxels\nimage = \"b.mha\"\nmaterials = {{ 1 = Watr }}\n"
    ));
    assert!(e.contains("no material called `Watr`"), "{e}");
    let e = first_error(&format!(
        "{base}[volume body]\nshape = voxels\nimage = \"b.mha\"\nmaterials = {{ one = Water }}\n"
    ));
    assert!(e.contains("not a voxel value"), "{e}");
    let e = first_error(&format!(
        "{base}[volume body]\nshape = voxels\nimage = \"b.mha\"\nmaterials = {{ 1 = Water, 1 = Air }}\n"
    ));
    assert!(e.contains("given twice"), "{e}");
    let e = first_error(&format!(
        "{base}[volume body]\nshape = voxels\nimage = \"b.mha\"\nformat = png\nmaterials = {{ 1 = Water }}\n"
    ));
    assert!(e.contains("unknown image format"), "{e}");
    let e = first_error(&format!(
        "{base}[volume body]\nshape = voxels\nimage = \"b.mha\"\nmaterials = {{ 1 = Water }}\n\
         [volume inner]\nparent = body\nshape = sphere\nradius = 1\nmaterial = Water\n"
    ));
    assert!(e.contains("cannot hold other volumes"), "{e}");
}

#[test]
fn ct_volume_and_organs() {
    let base = "[world]\nmaterial = Air\nsize = 1 m\n[source]\nenergy = 1 MeV\nposition = [0, 0, 0]\n";
    let c = config(&format!(
        "{base}[volume ct]\nshape = voxels\nkind = ct\nimage = \"ct\"\n\
         hu_to_density = [[-1000, 0.0012], [0, 1.0], [2000, 1.9]]\n\
         hu_to_material = [[-1000, Air], [-200, Water]]\ndensity_step = 0.02 g/cm3\n"
    ))
    .unwrap();
    let Shape::Voxels { kind, ct, .. } = &c.volumes[0].shape else {
        panic!()
    };
    assert_eq!(*kind, VoxelKind::Ct);
    assert_eq!(
        ct.density.as_deref(),
        Some(&[(-1000.0, 0.0012), (0.0, 1.0), (2000.0, 1.9)][..])
    );
    let mats: Vec<(f64, &str)> = ct
        .materials
        .iter()
        .flatten()
        .map(|(h, m)| (*h, m.node.as_str()))
        .collect();
    assert_eq!(mats, [(-1000.0, "Air"), (-200.0, "Water")]);
    assert!((ct.density_step - 0.02).abs() < 1e-12);

    // the default calibration
    let c = config(&format!(
        "{base}[volume ct]\nshape = voxels\nkind = ct\nimage = \"ct\"\n"
    ))
    .unwrap();
    let Shape::Voxels { ct, .. } = &c.volumes[0].shape else {
        panic!()
    };
    assert_eq!(*ct, CtCalibration::default());

    // organs of a label map; two values may share an organ
    let c = config(&format!(
        "{base}[volume body]\nshape = voxels\nimage = \"b.nii\"\nmaterials = {{ 1 = Water, 2 = Water, 3 = Air }}\n\
         organs = {{ 1 = kidneys, 2 = kidneys, 3 = lungs }}\n"
    ))
    .unwrap();
    let Shape::Voxels { organs, .. } = &c.volumes[0].shape else {
        panic!()
    };
    assert_eq!(organs.len(), 3);

    let e = first_error(&format!(
        "{base}[volume ct]\nshape = voxels\nkind = ct\nimage = \"ct\"\nmaterials = {{ 1 = Water }}\n"
    ));
    assert!(e.contains("for label maps"), "{e}");
    let e = first_error(&format!(
        "{base}[volume ct]\nshape = voxels\nkind = ct\nimage = \"ct\"\nhu_to_density = [[0, 1], [-10, 0.9]]\n"
    ));
    assert!(e.contains("must increase"), "{e}");
    let e = first_error(&format!(
        "{base}[volume ct]\nshape = voxels\nkind = ct\nimage = \"ct\"\nhu_to_material = [[0, Watr]]\n"
    ));
    assert!(e.contains("no material called `Watr`"), "{e}");
    let e = first_error(&format!(
        "{base}[volume b]\nshape = voxels\nimage = \"b\"\nmaterials = {{ 1 = Water }}\ndensity_step = 0.01\n"
    ));
    assert!(e.contains("for CT images"), "{e}");
}

#[test]
fn reference_phantom_volume() {
    let base = "[world]\nmaterial = Air\nsize = 2 m\n";
    let c = config(&format!(
        "{base}[volume body]\nshape = phantom\nphantom = ICRP110_Male\n\
         [source]\nenergy = 1 MeV\nin = liver\n\
         [probe d]\ntype = organ_dose\nin = body\norgans = [liver, kidneys]\n\
         [probe g]\ntype = dose_grid\nin = body\n"
    ))
    .unwrap();
    let Shape::Phantom { name, export } = &c.volumes[0].shape else {
        panic!()
    };
    assert_eq!(name.node, "icrp110_male");
    assert!(!export);
    let c = config(&format!(
        "{base}[volume body]\nshape = phantom\nphantom = icrp110_male\nexport = on\n\
         [source]\nenergy = 1 MeV\nin = liver\n"
    ))
    .unwrap();
    assert!(matches!(c.volumes[0].shape, Shape::Phantom { export: true, .. }));
    let e = first_error(&format!(
        "{base}[volume body]\nshape = phantom\nphantom = icrp110_mal\n[source]\nenergy = 1 MeV\nposition = [0, 0, 0]\n"
    ));
    assert!(e.contains("unknown phantom `icrp110_mal`"), "{e}");
}
