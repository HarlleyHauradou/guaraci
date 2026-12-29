//! Typed configuration built from the sections of a [`Program`].
//!
//! Units inside the config are fixed: lengths in cm, energies in MeV,
//! densities in g/cm³, times in s, activities in Bq, angles in rad.

use crate::ast::{Section, Span, Spanned, ValueKind};
use crate::diag::Diagnostic;
use crate::reader::{quantity_of, suggest, DefaultNote, ImplicitUnit, Notes, Reader};
use crate::Program;
use guaraci_units::{Kind, Quantity};
use std::collections::HashMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Backend {
    Cpu,
    Cuda,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RngKind {
    Philox,
    Xoshiro,
    Pcg,
    Mt19937,
}

impl RngKind {
    pub fn name(self) -> &'static str {
        match self {
            RngKind::Philox => "Philox4x32-10",
            RngKind::Xoshiro => "Xoshiro256++",
            RngKind::Pcg => "PCG64",
            RngKind::Mt19937 => "MT19937",
        }
    }
}

#[derive(Debug, Clone)]
pub struct Run {
    pub histories: u64,
    pub seed: u64,
    pub backend: Backend,
    pub rng: RngKind,
    /// 0 = all cores.
    pub threads: usize,
    pub batches: u32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ComptonModel {
    /// Klein-Nishina on a free electron at rest.
    KleinNishina,
    /// Klein-Nishina corrected by the incoherent scattering function S(x,Z).
    KleinNishinaSf,
}

#[derive(Debug, Clone)]
pub struct Physics {
    pub list: String,
    pub data: String,
    pub data_path: Option<String>,
    pub photoelectric: bool,
    pub compton: Option<ComptonModel>,
    pub rayleigh: bool,
    pub pair: bool,
    /// Photons below this energy deposit locally (MeV).
    pub photon_cut: f64,
    /// Electrons and positrons are transported (otherwise they deposit locally).
    pub electrons: bool,
    /// Electrons and positrons below this energy deposit locally (MeV).
    pub electron_cut: f64,
    /// Photoelectric absorption and Compton scattering leave a vacancy in a
    /// subshell, filled by the cascade of X-rays and Auger electrons.
    pub fluorescence: bool,
    /// Hard electron and positron collisions also leave subshell vacancies.
    pub electron_impact_ionisation: bool,
    /// Fluctuations of the energy lost by electrons and positrons in soft collisions.
    pub straggling: bool,
    /// Alpha particles below this energy deposit locally (MeV).
    pub alpha_cut: f64,
}

#[derive(Debug, Clone)]
pub struct World {
    pub material: Spanned<String>,
    /// Full side lengths (cm).
    pub size: [f64; 3],
}

#[derive(Debug, Clone, PartialEq)]
pub enum Shape {
    /// Full side lengths (cm).
    Box {
        size: [f64; 3],
    },
    Sphere {
        radius: f64,
    },
    /// Axis along z; full height (cm).
    Cylinder {
        radius: f64,
        height: f64,
    },
    /// Semi-axes (cm).
    Ellipsoid {
        semi_axes: [f64; 3],
    },
    /// A box filled by the voxels of an image; its size comes from the image.
    Voxels {
        /// Path of the image, relative to the input file.
        image: Spanned<String>,
        /// `metaimage`, `nifti` or `dicom`; guessed from the name when absent.
        format: Option<Spanned<String>>,
        /// What the voxel values are.
        kind: VoxelKind,
        /// Label maps: voxel value → material.
        materials: Vec<(u32, Spanned<String>)>,
        /// Label maps: voxel value → organ name (several values may share one).
        organs: Vec<(u32, Spanned<String>)>,
        /// CT images: Hounsfield units → material and density.
        ct: CtCalibration,
    },
    /// A reference computational phantom of the ICRP (`icrp110_male`...),
    /// with its tissues and organs.
    Phantom {
        name: Spanned<String>,
        /// Write the phantom as images (density, labels, colour table) with
        /// the results.
        export: bool,
    },
}

/// What the values of a voxelised volume's image are.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VoxelKind {
    /// Whole numbers naming materials (and organs).
    Labels,
    /// Hounsfield units of a CT image.
    Ct,
}

/// Conversion of Hounsfield units to materials and densities.
#[derive(Debug, Clone, PartialEq)]
pub struct CtCalibration {
    /// (HU, density in g/cm³) points of a piecewise-linear curve; Schneider
    /// et al. (2000) when absent.
    pub density: Option<Vec<(f64, f64)>>,
    /// (lowest HU, material) of each HU range, in increasing HU; the
    /// tissues of Schneider et al. (2000) when absent.
    pub materials: Option<Vec<(f64, Spanned<String>)>>,
    /// Width of the density bins, g/cm³: voxels of one material whose
    /// densities fall in the same bin share one material of that density.
    pub density_step: f64,
}

impl Default for CtCalibration {
    fn default() -> Self {
        CtCalibration {
            density: None,
            materials: None,
            density_step: 0.01,
        }
    }
}

#[derive(Debug, Clone)]
pub struct Volume {
    pub name: Spanned<String>,
    pub parent: Option<Spanned<String>>,
    pub shape: Shape,
    pub material: Spanned<String>,
    /// Centre relative to the parent's centre (cm).
    pub center: [f64; 3],
}

#[derive(Debug, Clone)]
pub enum Composition {
    /// Element symbol -> mass fraction (normalised later).
    MassFractions(Vec<(Spanned<String>, f64)>),
    /// Element symbol -> number of atoms, e.g. `H2O`.
    Formula(Spanned<String>),
}

/// Where a material's composition comes from.
#[derive(Debug, Clone)]
enum CompSpec {
    Own(Composition),
    SameAs(Spanned<String>),
}

#[derive(Debug, Clone)]
pub struct MaterialDef {
    pub name: Spanned<String>,
    /// g/cm³
    pub density: f64,
    pub composition: Composition,
    pub builtin: bool,
    /// Long descriptive name.
    pub title: Option<String>,
    pub comment: Option<String>,
    pub reference: Option<String>,
    /// Name of the material this one was copied from (`same_as`).
    pub copied_from: Option<String>,
    /// Material number in the source compendium, if any.
    pub number: Option<u64>,
    /// Mean excitation energy given by the user (MeV); otherwise the Bragg rule.
    pub mean_excitation: Option<f64>,
}

/// A material as written, before `same_as` is resolved.
#[derive(Debug, Clone)]
struct RawMaterial {
    mean_excitation: Option<f64>,
    name: Spanned<String>,
    density: Option<f64>,
    comp: CompSpec,
    builtin: bool,
    title: Option<String>,
    comment: Option<String>,
    reference: Option<String>,
    number: Option<u64>,
}

#[derive(Debug, Clone)]
pub enum Emission {
    Nuclide {
        id: guaraci_data::NuclideId,
        span: Span,
    },
    /// Discrete lines of one particle type.
    Lines {
        particle: SourceParticle,
        /// (energy MeV, particles per decay)
        lines: Vec<(f64, f64)>,
    },
}

/// Particle emitted by a source given by `energy`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SourceParticle {
    Photon,
    Electron,
    Positron,
    Alpha,
}

impl SourceParticle {
    pub fn name(self) -> &'static str {
        match self {
            SourceParticle::Photon => "photon",
            SourceParticle::Electron => "electron",
            SourceParticle::Positron => "positron",
            SourceParticle::Alpha => "alpha",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BetaMode {
    /// Emitted and transported (needs electron transport in the physics list).
    Transport,
    /// Mean energy deposited at the decay point.
    Local,
    /// Ignored.
    Off,
}

#[derive(Debug, Clone)]
pub enum Placement {
    /// Uniformly inside a volume, or in the voxels of an organ of a
    /// voxelised volume.
    In(Spanned<String>),
    /// A point (cm, world coordinates).
    Point([f64; 3]),
    /// In proportion to the voxel values of an image (SPECT, PET, a dose
    /// planning map), placed by its patient coordinates relative to the
    /// image of `volume` (or centred on `volume` if it has no image).
    Map {
        image: Spanned<String>,
        format: Option<Spanned<String>>,
        volume: Spanned<String>,
    },
}

#[derive(Debug, Clone)]
pub struct Source {
    pub name: String,
    pub span: Span,
    pub emission: Emission,
    pub placement: Placement,
    /// Bq
    pub activity: Option<f64>,
    /// s; with `activity`, gives the number of decays
    pub duration: Option<f64>,
    /// Number of decays (cumulated activity, e.g. `120 MBq*h`).
    pub decays: Option<f64>,
    /// What to do with β particles and conversion/Auger electrons.
    pub beta: BetaMode,
    /// What to do with the alpha particles of a nuclide.
    pub alpha: BetaMode,
    /// A nuclide source also emits its radioactive daughters, in secular
    /// equilibrium with it (`chain = equilibrium`).
    pub chain: bool,
    /// The X-rays and Auger electrons of the decay come from an atomic
    /// relaxation cascade of the electron-capture and internal-conversion
    /// vacancies (`atomic = cascade`) instead of the mean lines of the library.
    pub atomic_cascade: bool,
    /// Unit vector of a beam (`direction`); isotropic emission when absent.
    pub direction: Option<[f64; 3]>,
}

#[derive(Debug, Clone)]
pub enum ProbeKind {
    /// 3D dose map over the bounding box of a volume; without `voxel`, on
    /// the voxels of a voxelised volume.
    DoseGrid {
        region: Spanned<String>,
        voxel: Option<[f64; 3]>,
    },
    /// Energy and mean dose in the organs of a voxelised volume (or the
    /// specific absorbed fractions, `quantity = saf`).
    OrganDose {
        region: Spanned<String>,
        /// All the organs of the volume when absent.
        organs: Option<Vec<Spanned<String>>>,
        saf: bool,
    },
    /// Cumulative dose-volume histograms of organs, from a dose grid on the
    /// voxels of a voxelised volume.
    Dvh {
        grid: Spanned<String>,
        organs: Option<Vec<Spanned<String>>>,
        bins: usize,
    },
    /// Energy and mean dose in whole volumes.
    VolumeDose { volumes: Vec<Spanned<String>> },
    /// Photon fluence spectrum in a volume (track-length estimator).
    Spectrum {
        region: Spanned<String>,
        emax: f64,
        bins: usize,
    },
    /// Distribution of the energy deposited per history in a detector made of
    /// one or more volumes (pulse-height spectrum).
    PulseHeight {
        volumes: Vec<Spanned<String>>,
        emax: f64,
        bins: usize,
    },
}

#[derive(Debug, Clone)]
pub struct Probe {
    pub name: Spanned<String>,
    pub kind: ProbeKind,
    pub output: String,
}

#[derive(Debug, Clone)]
pub struct Config {
    pub run: Run,
    pub physics: Physics,
    pub world: World,
    pub volumes: Vec<Volume>,
    pub materials: Vec<MaterialDef>,
    pub sources: Vec<Source>,
    pub probes: Vec<Probe>,
    /// Values the user did not write (shown in `check` and the report).
    pub defaults: Vec<DefaultNote>,
    /// Numbers written without a unit that took the default unit.
    pub implicit_units: Vec<ImplicitUnit>,
    pub warnings: Vec<Diagnostic>,
}

const SECTIONS: &[&str] = &["run", "physics", "world", "volume", "material", "source", "probe"];

fn cm(q: Quantity) -> f64 {
    q.to("cm")
}
fn cm3(q: [Quantity; 3]) -> [f64; 3] {
    [cm(q[0]), cm(q[1]), cm(q[2])]
}

impl Config {
    /// Build the typed configuration, reporting every problem found.
    pub fn from_program(prog: &Program) -> Result<Config, Vec<Diagnostic>> {
        let mut n = Notes::default();
        let mut run = None;
        let mut physics = None;
        let mut world = None;
        let mut volumes = Vec::new();
        let mut raw_materials: Vec<RawMaterial> = Vec::new();
        let mut sources = Vec::new();
        let mut probes = Vec::new();
        let mut singles: HashMap<&str, Span> = HashMap::new();

        for s in &prog.sections {
            let kind = s.kind.node.as_str();
            let builtin = prog.is_builtin(s.header_span);
            if matches!(kind, "run" | "physics" | "world") {
                if let Some(first) = singles.get(kind) {
                    n.error(
                        Diagnostic::error(format!("`[{kind}]` appears more than once"))
                            .at(s.header_span)
                            .related(*first, "first one")
                            .help(format!(
                                "merge both into a single `[{kind}]` section (first at {})",
                                prog.sources.location(*first)
                            )),
                    );
                    continue;
                }
                singles.insert(kind, s.header_span);
                if let Some(name) = &s.name {
                    n.error(
                        Diagnostic::error(format!("`[{kind}]` does not take a name"))
                            .at(name.span)
                            .help(format!("write just `[{kind}]`")),
                    );
                }
            } else if SECTIONS.contains(&kind) && s.name.is_none() && kind != "source" {
                n.error(
                    Diagnostic::error(format!("`[{kind}]` needs a name"))
                        .at(s.header_span)
                        .help(format!("for example `[{kind} {}]`", example_name(kind))),
                );
                continue;
            }
            match kind {
                "run" => run = Some(read_run(s, &mut n)),
                "physics" => physics = Some(read_physics(s, &mut n)),
                "world" => world = read_world(s, &mut n),
                "volume" => volumes.extend(read_volume(s, &mut n)),
                "material" => {
                    if let Some(m) = read_material(s, builtin, &mut n) {
                        // user definitions replace built-in ones with the same name
                        if let Some(i) = raw_materials.iter().position(|o| o.name.node == m.name.node) {
                            if raw_materials[i].builtin && !m.builtin {
                                raw_materials[i] = m;
                            } else {
                                n.error(
                                    Diagnostic::error(format!("material `{}` is defined twice", m.name.node))
                                        .at(m.name.span)
                                        .related(raw_materials[i].name.span, "first definition")
                                        .help(format!(
                                            "first defined at {}",
                                            prog.sources.location(raw_materials[i].name.span)
                                        )),
                                );
                            }
                        } else {
                            raw_materials.push(m);
                        }
                    }
                }
                "source" => sources.extend(read_source(s, sources.len(), &mut n)),
                "probe" => probes.extend(read_probe(s, &mut n)),
                other => {
                    let mut d = Diagnostic::error(format!("unknown section `[{other}]`")).at(s.kind.span);
                    d = match suggest(other, SECTIONS.iter().copied()) {
                        Some(sug) => d.help(format!("did you mean `[{sug}]`?")),
                        None => d.help(format!("sections are: {}", SECTIONS.join(", "))),
                    };
                    n.error(d);
                }
            }
        }

        let run = run.unwrap_or_else(|| read_run(&empty("run"), &mut n));
        let physics = physics.unwrap_or_else(|| read_physics(&empty("physics"), &mut n));
        if world.is_none() && !singles.contains_key("world") {
            n.error(
                Diagnostic::error("the simulation has no `[world]`")
                    .help("add the box that contains everything, e.g.\n[world]\nmaterial = Air\nsize = [1, 1, 1] m"),
            );
        }
        if sources.is_empty() {
            n.error(
                Diagnostic::error("the simulation has no `[source]`")
                    .help("add one, e.g.\n[source]\nnuclide = Tc99m\nin = lesion"),
            );
        }

        let materials = resolve_materials(raw_materials, &mut n);
        // Names that were declared, even if their section had errors: references to
        // them are not reported again (the section's own error is enough).
        let declared = |kind: &str| -> Vec<String> {
            prog.sections
                .iter()
                .filter(|s| s.kind.node == kind)
                .filter_map(|s| s.name.as_ref().map(|n| n.node.clone()))
                .collect()
        };
        let (declared_vols, declared_mats) = (declared("volume"), declared("material"));
        check_references(
            &volumes,
            &materials,
            &sources,
            &probes,
            world.as_ref(),
            (&declared_vols, &declared_mats),
            &mut n,
        );

        if n.has_errors() {
            return Err(n.diags);
        }
        let (errors, warnings): (Vec<_>, Vec<_>) = n.diags.into_iter().partition(|d| d.is_error());
        debug_assert!(errors.is_empty());
        Ok(Config {
            run,
            physics,
            world: world.expect("checked above"),
            volumes,
            materials,
            sources,
            probes,
            defaults: n.defaults,
            implicit_units: n.implicit_units,
            warnings,
        })
    }

    pub fn material(&self, name: &str) -> Option<&MaterialDef> {
        self.materials.iter().find(|m| m.name.node == name)
    }
    pub fn volume(&self, name: &str) -> Option<&Volume> {
        self.volumes.iter().find(|v| v.name.node == name)
    }
}

fn example_name(kind: &str) -> &'static str {
    match kind {
        "volume" => "phantom",
        "material" => "MyTissue",
        "probe" => "dose",
        _ => "name",
    }
}

fn empty(kind: &str) -> Section {
    let span = Span {
        file: 0,
        start: 0,
        end: 0,
    };
    Section {
        kind: Spanned {
            node: kind.into(),
            span,
        },
        name: None,
        entries: vec![],
        header_span: span,
    }
}

fn read_run(s: &Section, n: &mut Notes) -> Run {
    let mut r = Reader::new(s);
    let histories = r.count_or("histories", 1_000_000, n);
    let seed = r.count_or("seed", 42, n);
    let backend = match r.choice("backend", &["cpu", "cuda"], "cpu", n) {
        "cuda" => Backend::Cuda,
        _ => Backend::Cpu,
    };
    let rng = match r.choice("rng", &["philox", "xoshiro", "pcg", "mt19937"], "philox", n) {
        "xoshiro" => RngKind::Xoshiro,
        "pcg" => RngKind::Pcg,
        "mt19937" => RngKind::Mt19937,
        _ => RngKind::Philox,
    };
    let threads = r.count_or("threads", 0, n) as usize;
    let batches = r.count_or("batches", 10, n).max(1) as u32;
    if batches < 2 {
        n.diags.push(
            Diagnostic::warning("with fewer than 2 batches no statistical uncertainty can be estimated")
                .at(s.header_span),
        );
    }
    r.finish(n);
    Run {
        histories,
        seed,
        backend,
        rng,
        threads,
        batches,
    }
}

fn read_physics(s: &Section, n: &mut Notes) -> Physics {
    let mut r = Reader::new(s);
    let list = r
        .choice("list", &["photon_electron", "photon_local"], "photon_electron", n)
        .to_string();
    let data = r
        .choice("data", &["endfb8", "epics2017", "epdl97"], "endfb8", n)
        .to_string();
    let data_path = r.text("data_path", n).map(|t| t.node);
    // Process switches: the list sets the defaults, the user may override them.
    let photoelectric = r.bool_or("photoelectric", true, n);
    let rayleigh = r.bool_or("rayleigh", true, n);
    let pair = r.bool_or("pair", true, n);
    let compton = match r.choice(
        "compton",
        &["klein_nishina_sf", "klein_nishina", "off"],
        "klein_nishina_sf",
        n,
    ) {
        "klein_nishina" => Some(ComptonModel::KleinNishina),
        "off" => None,
        _ => Some(ComptonModel::KleinNishinaSf),
    };
    let photon_cut = r.quantity_or("photon_cut", Kind::Energy, 1.0, n).to("MeV");
    let electron_cut = r.quantity_or("electron_cut", Kind::Energy, 10.0, n).to("MeV");
    let mut electrons = list == "photon_electron";
    if let Some(ps) = r.text_list("particles", n) {
        electrons = false;
        for p in ps {
            match p.node.as_str() {
                "photon" | "gamma" => {}
                "electron" | "positron" | "e-" | "e+" | "alpha" => electrons = true,
                other => n.error(
                    Diagnostic::error(format!("particle `{other}` is not transported"))
                        .at(p.span)
                        .help("particles: photon, electron, positron, alpha"),
                ),
            }
        }
    }
    let fluorescence = r.bool_or("fluorescence", list == "photon_electron", n);
    let electron_impact_ionisation = r.bool_or("electron_impact_ionisation", false, n);
    let straggling = r.bool_or("straggling", true, n);
    let alpha_cut = r.quantity_or("alpha_cut", Kind::Energy, 10.0, n).to("MeV");
    if electron_impact_ionisation && !(fluorescence && electrons) {
        n.error(
            Diagnostic::error("`electron_impact_ionisation` needs electron transport and `fluorescence = on`")
                .at(s.header_span)
                .help("use `list = photon_electron` and `fluorescence = on`, or remove the key"),
        );
    }
    if electron_cut < 1e-3 {
        n.error(
            Diagnostic::error("`electron_cut` must be at least 1 keV")
                .at(s.header_span)
                .help("the stopping-power model (Bethe) is not valid below about 1 keV"),
        );
    }
    if alpha_cut < 1e-3 {
        n.error(
            Diagnostic::error("`alpha_cut` must be at least 1 keV")
                .at(s.header_span)
                .help("the alpha stopping powers are tabulated from 1 keV"),
        );
    }
    r.finish(n);
    Physics {
        list,
        data,
        data_path,
        photoelectric,
        compton,
        rayleigh,
        pair,
        photon_cut,
        electrons,
        electron_cut,
        fluorescence,
        electron_impact_ionisation,
        straggling,
        alpha_cut,
    }
}

fn read_world(s: &Section, n: &mut Notes) -> Option<World> {
    let mut r = Reader::new(s);
    let material = r.require_text("material", "Air", n);
    let size = r.require_vec3("size", Kind::Length, n);
    r.finish(n);
    let size = cm3(size?);
    if size.iter().any(|&x| x <= 0.0) {
        n.error(Diagnostic::error("world size must be positive").at(s.header_span));
    }
    Some(World {
        material: material?,
        size,
    })
}

fn read_shape(r: &mut Reader, n: &mut Notes) -> Option<Shape> {
    let shape = r.require_text("shape", "sphere", n)?;
    let shape_name = shape.node.to_lowercase();
    let sec = r.section;
    let positive = |q: Option<Quantity>, key: &str, n: &mut Notes| -> Option<f64> {
        let v = cm(q?);
        if v <= 0.0 {
            let span = sec
                .entries
                .iter()
                .find(|e| e.key.node == key)
                .map(|e| e.value.span)
                .unwrap_or(sec.header_span);
            n.error(Diagnostic::error(format!("`{key}` must be greater than zero")).at(span));
            return None;
        }
        Some(v)
    };
    match shape_name.as_str() {
        "box" | "cube" => {
            let size = r.require_vec3("size", Kind::Length, n);
            Some(Shape::Box { size: cm3(size?) })
        }
        "sphere" => {
            let q = r.require_quantity("radius", Kind::Length, n);
            Some(Shape::Sphere {
                radius: positive(q, "radius", n)?,
            })
        }
        "cylinder" => {
            let rq = r.require_quantity("radius", Kind::Length, n);
            let hq = r.require_quantity("height", Kind::Length, n);
            let radius = positive(rq, "radius", n);
            let height = positive(hq, "height", n);
            Some(Shape::Cylinder {
                radius: radius?,
                height: height?,
            })
        }
        "ellipsoid" => {
            let a = r.require_vec3("semi_axes", Kind::Length, n);
            Some(Shape::Ellipsoid { semi_axes: cm3(a?) })
        }
        "voxels" => {
            let image = r.require_text("image", "\"phantom.nii.gz\"", n);
            let format = r.text("format", n);
            if let Some(f) = &format {
                if !matches!(
                    f.node.to_ascii_lowercase().as_str(),
                    "metaimage" | "mhd" | "mha" | "nifti" | "nii" | "dicom" | "dcm"
                ) {
                    n.error(
                        Diagnostic::error(format!("unknown image format `{}`", f.node))
                            .at(f.span)
                            .label("formats: metaimage, nifti, dicom"),
                    );
                }
            }
            let kind = match r.choice("kind", &["labels", "ct"], "labels", n) {
                "ct" => VoxelKind::Ct,
                _ => VoxelKind::Labels,
            };
            let mut ct = CtCalibration::default();
            let (materials, organs) = match kind {
                VoxelKind::Labels => {
                    for key in ["hu_to_density", "hu_to_material", "density_step"] {
                        if r.has(key) {
                            n.error(
                                Diagnostic::error(format!("`{key}` is for CT images"))
                                    .at(r_span(r, key))
                                    .help("add `kind = ct`, or remove the key"),
                            );
                        }
                    }
                    let materials = read_label_table(r, "materials", n);
                    let organs = if r.has("organs") {
                        read_label_table(r, "organs", n)
                    } else {
                        Some(Vec::new())
                    };
                    (materials, organs)
                }
                VoxelKind::Ct => {
                    for key in ["materials", "organs"] {
                        if r.has(key) {
                            n.error(
                                Diagnostic::error(format!("`{key}` is for label maps, not CT images"))
                                    .at(r_span(r, key))
                                    .help("a CT image takes `hu_to_material` and `hu_to_density`, or the default calibration"),
                            );
                        }
                    }
                    ct.density = read_hu_pairs(r, "hu_to_density", n, |v, n| match &v.kind {
                        ValueKind::Number { value, .. } if *value > 0.0 => Some(*value),
                        _ => {
                            n.error(Diagnostic::error("expected a density (g/cm³) greater than zero").at(v.span));
                            None
                        }
                    });
                    ct.materials = read_hu_pairs(r, "hu_to_material", n, |v, n| match &v.kind {
                        ValueKind::Word(w) | ValueKind::Str(w) => Some(Spanned {
                            node: w.clone(),
                            span: v.span,
                        }),
                        _ => {
                            n.error(Diagnostic::error("expected a material name").at(v.span));
                            None
                        }
                    });
                    if r.has("density_step") {
                        if let Some(q) = r.quantity("density_step", Kind::Density, n) {
                            let v = q.to("g/cm3");
                            if v > 0.0 {
                                ct.density_step = v;
                            } else {
                                n.error(
                                    Diagnostic::error("`density_step` must be greater than zero")
                                        .at(r_span(r, "density_step")),
                                );
                            }
                        }
                    }
                    (Some(Vec::new()), Some(Vec::new()))
                }
            };
            Some(Shape::Voxels {
                image: image?,
                format,
                kind,
                materials: materials?,
                organs: organs?,
                ct,
            })
        }
        "phantom" => {
            let name = r.require_text("phantom", "icrp110_male", n)?;
            if guaraci_data::phantom::phantom_spec(&name.node).is_none() {
                let names = guaraci_data::phantom::PHANTOMS.iter().map(|p| p.name);
                n.error(
                    Diagnostic::error(format!("unknown phantom `{}`", name.node))
                        .at(name.span)
                        .maybe_help(suggest(&name.node, names.clone()).map(|s| format!("did you mean `{s}`?")))
                        .label(format!("phantoms: {}", names.collect::<Vec<_>>().join(", "))),
                );
                return None;
            }
            let export = r.bool_or("export", false, n);
            Some(Shape::Phantom {
                name: Spanned {
                    node: name.node.to_ascii_lowercase(),
                    span: name.span,
                },
                export,
            })
        }
        _ => {
            let opts = ["box", "sphere", "cylinder", "ellipsoid", "voxels", "phantom"];
            n.error(
                Diagnostic::error(format!("unknown shape `{}`", shape.node))
                    .at(shape.span)
                    .label(format!("shapes: {}", opts.join(", ")))
                    .maybe_help(suggest(&shape.node, opts.iter().copied()).map(|s| format!("did you mean `{s}`?"))),
            );
            None
        }
    }
}

/// A list of `[HU, value]` pairs in increasing HU:
/// `hu_to_density = [[-1000, 0.0012], [0, 1.0], [3000, 2.8]]`.
fn read_hu_pairs<T>(
    r: &mut Reader,
    key: &'static str,
    n: &mut Notes,
    item: impl Fn(&crate::ast::Value, &mut Notes) -> Option<T>,
) -> Option<Vec<(f64, T)>> {
    let e = r.entry(key, n)?;
    let example = "write pairs of HU and value, e.g. `[[-1000, ...], [0, ...]]`";
    let ValueKind::Array { items, .. } = &e.value.kind else {
        n.error(
            Diagnostic::error(format!(
                "`{key}` should be a list of pairs, not {}",
                e.value.kind.describe()
            ))
            .at(e.value.span)
            .help(example),
        );
        return None;
    };
    let mut out: Vec<(f64, T)> = Vec::new();
    let mut ok = true;
    for it in items {
        let pair = match &it.kind {
            ValueKind::Array { items: p, .. } if p.len() == 2 => p,
            _ => {
                n.error(
                    Diagnostic::error("expected a pair `[HU, value]`")
                        .at(it.span)
                        .help(example),
                );
                ok = false;
                continue;
            }
        };
        let hu = match &pair[0].kind {
            ValueKind::Number { value, unit: None } => *value,
            _ => {
                n.error(Diagnostic::error("expected a number of Hounsfield units").at(pair[0].span));
                ok = false;
                continue;
            }
        };
        if let Some(prev) = out.last() {
            if hu <= prev.0 {
                n.error(Diagnostic::error("the HU values must increase along the list").at(pair[0].span));
                ok = false;
            }
        }
        match item(&pair[1], n) {
            Some(v) => out.push((hu, v)),
            None => ok = false,
        }
    }
    if out.is_empty() && ok {
        n.error(Diagnostic::error(format!("`{key}` is empty")).at(e.value.span));
        return None;
    }
    ok.then_some(out)
}

/// A table from voxel values (non-negative integers) to names:
/// `materials = { 0 = Air, 1 = Water }`.
fn read_label_table(r: &mut Reader, key: &'static str, n: &mut Notes) -> Option<Vec<(u32, Spanned<String>)>> {
    let Some(e) = r.entry(key, n) else {
        n.error(
            Diagnostic::error(format!("{} needs `{key}`", r.title()))
                .at(r.section.header_span)
                .help(format!(
                    "give the material of each voxel value: `{key} = {{ 0 = Air, 1 = Water }}`"
                )),
        );
        return None;
    };
    let ValueKind::Table(entries) = &e.value.kind else {
        n.error(
            Diagnostic::error(format!("`{key}` should be a table, not {}", e.value.kind.describe()))
                .at(e.value.span)
                .help(format!("write `{key} = {{ 0 = Air, 1 = Water }}`")),
        );
        return None;
    };
    let mut out: Vec<(u32, Spanned<String>)> = Vec::new();
    let mut ok = true;
    for en in entries {
        let Ok(label) = en.key.node.parse::<u32>() else {
            n.error(
                Diagnostic::error(format!("`{}` is not a voxel value", en.key.node))
                    .at(en.key.span)
                    .label("expected a whole number, as stored in the image"),
            );
            ok = false;
            continue;
        };
        let name = match &en.value.kind {
            ValueKind::Word(w) | ValueKind::Str(w) => w.clone(),
            other => {
                n.error(
                    Diagnostic::error(format!("expected a name for value {label}, not {}", other.describe()))
                        .at(en.value.span),
                );
                ok = false;
                continue;
            }
        };
        if let Some(prev) = out.iter().find(|(l, _)| *l == label) {
            n.error(
                Diagnostic::error(format!("voxel value {label} is given twice"))
                    .at(en.key.span)
                    .related(prev.1.span, "first value"),
            );
            ok = false;
            continue;
        }
        out.push((
            label,
            Spanned {
                node: name,
                span: en.value.span,
            },
        ));
    }
    if out.is_empty() && ok {
        n.error(Diagnostic::error(format!("`{key}` is empty")).at(e.value.span));
        return None;
    }
    ok.then_some(out)
}

fn r_span(r: &Reader, key: &str) -> Span {
    r.section
        .entries
        .iter()
        .find(|e| e.key.node == key)
        .map(|e| e.value.span)
        .unwrap_or(r.section.header_span)
}

fn read_volume(s: &Section, n: &mut Notes) -> Option<Volume> {
    let name = s.name.clone()?;
    let mut r = Reader::new(s);
    let parent = r.text("parent", n);
    let shape = read_shape(&mut r, n);
    // a voxelised volume takes its materials from `materials`; the first one
    // stands for the volume where one material is needed
    let material = match &shape {
        Some(Shape::Voxels {
            kind: VoxelKind::Labels,
            materials,
            ..
        }) => materials.first().map(|m| m.1.clone()),
        // a CT image makes its own materials
        Some(Shape::Voxels { image, .. }) => Some(Spanned {
            node: "ct".into(),
            span: image.span,
        }),
        // a phantom brings its own tissues
        Some(Shape::Phantom { name, .. }) => Some(name.clone()),
        _ => r.require_text("material", "Water", n),
    };
    let center = r.vec3("center", Kind::Length, n).map(cm3).unwrap_or([0.0; 3]);
    r.finish(n);
    if name.node.eq_ignore_ascii_case("world") {
        n.error(Diagnostic::error("`world` is reserved for the `[world]` section").at(name.span));
    }
    Some(Volume {
        name,
        parent,
        shape: shape?,
        material: material?,
        center,
    })
}

fn read_material(s: &Section, builtin: bool, n: &mut Notes) -> Option<RawMaterial> {
    let name = s.name.clone()?;
    let mut r = Reader::new(s);
    let title = r.text("title", n).map(|t| t.node);
    let comment = r.text("comment", n).map(|t| t.node);
    let reference = r.text("reference", n).map(|t| t.node);
    let number = r.count("number", n);
    let mean_excitation = r.quantity("mean_excitation", Kind::Energy, n).map(|q| q.to("MeV"));
    let given: Vec<&str> = ["composition", "formula", "same_as"]
        .into_iter()
        .filter(|k| r.has(k))
        .collect();
    let density = if r.has("same_as") {
        r.quantity("density", Kind::Density, n).map(|q| q.to("g/cm3"))
    } else {
        Some(r.require_quantity("density", Kind::Density, n)?.to("g/cm3"))
    };
    let comp = match given.as_slice() {
        [_, _, ..] => {
            n.error(
                Diagnostic::error(format!(
                    "material `{}` has {}",
                    name.node,
                    given.iter().map(|g| format!("`{g}`")).collect::<Vec<_>>().join(" and ")
                ))
                .at(s.header_span)
                .help("use only one: `formula = H2O`, `composition = { H = 0.112, O = 0.888 }` or `same_as = Water`"),
            );
            None
        }
        [] => {
            n.error(
                Diagnostic::error(format!("material `{}` needs `formula`, `composition` or `same_as`", name.node))
                    .at(s.header_span)
                    .help("e.g. `formula = H2O`, `composition = { H = 0.112, O = 0.888 }` (mass fractions) or `same_as = Water`"),
            );
            None
        }
        ["same_as"] => r.text("same_as", n).map(CompSpec::SameAs),
        ["formula"] => r.text("formula", n).map(|f| CompSpec::Own(Composition::Formula(f))),
        _ => {
            let e = r.entry("composition", n)?;
            match &e.value.kind {
                ValueKind::Table(entries) => {
                    let mut out = Vec::new();
                    for en in entries {
                        if let Some(q) = quantity_of(&en.value, None, Kind::Dimensionless, &en.key.node, n) {
                            if q.si <= 0.0 {
                                n.error(
                                    Diagnostic::error("mass fractions must be greater than zero").at(en.value.span),
                                );
                            }
                            out.push((en.key.clone(), q.si));
                        }
                    }
                    Some(CompSpec::Own(Composition::MassFractions(out)))
                }
                other => {
                    n.error(
                        Diagnostic::error(format!("`composition` should be a table, not {}", other.describe()))
                            .at(e.value.span)
                            .help("write `composition = { H = 0.112, O = 0.888 }`"),
                    );
                    None
                }
            }
        }
    };
    r.finish(n);
    if let Some(d) = density {
        if d <= 0.0 {
            n.error(Diagnostic::error("density must be greater than zero").at(s.header_span));
        }
    }
    Some(RawMaterial {
        name,
        density,
        comp: comp?,
        builtin,
        title,
        comment,
        reference,
        number,
        mean_excitation,
    })
}

/// Resolve `same_as` chains into complete material definitions.
fn resolve_materials(raw: Vec<RawMaterial>, n: &mut Notes) -> Vec<MaterialDef> {
    let names: Vec<&str> = raw.iter().map(|m| m.name.node.as_str()).collect();
    let mut out = Vec::with_capacity(raw.len());
    for m in &raw {
        let mut cur = m;
        let mut chain = vec![m.name.node.as_str()];
        let mut density = m.density;
        let mut title = m.title.clone();
        let mut ok = true;
        while let CompSpec::SameAs(target) = &cur.comp {
            let Some(next) = raw.iter().find(|o| o.name.node == target.node) else {
                let d = Diagnostic::error(format!(
                    "`same_as = {}`: there is no material with that name",
                    target.node
                ))
                .at(target.span)
                .maybe_help(suggest(&target.node, names.iter().copied()).map(|s| format!("did you mean `{s}`?")));
                n.error(d);
                ok = false;
                break;
            };
            if chain.contains(&next.name.node.as_str()) {
                n.error(
                    Diagnostic::error(format!("materials {} copy each other in a circle", chain.join(" -> ")))
                        .at(target.span),
                );
                ok = false;
                break;
            }
            chain.push(&next.name.node);
            density = density.or(next.density);
            title = title.or_else(|| next.title.clone());
            cur = next;
        }
        if !ok {
            continue;
        }
        let CompSpec::Own(comp) = &cur.comp else { unreachable!() };
        out.push(MaterialDef {
            name: m.name.clone(),
            density: density.expect("the end of a same_as chain always has a density"),
            composition: comp.clone(),
            builtin: m.builtin,
            title,
            comment: m.comment.clone(),
            reference: m.reference.clone().or_else(|| cur.reference.clone()),
            copied_from: (chain.len() > 1).then(|| chain[1].to_string()),
            number: m.number.or(cur.number),
            mean_excitation: m.mean_excitation.or(cur.mean_excitation),
        });
    }
    out
}

fn read_source(s: &Section, index: usize, n: &mut Notes) -> Option<Source> {
    let mut r = Reader::new(s);
    let name = s
        .name
        .as_ref()
        .map(|n| n.node.clone())
        .unwrap_or_else(|| format!("source{}", index + 1));
    let nuclide = read_nuclide(&mut r, n);
    let energies = r.quantity_list("energy", Kind::Energy, n);
    let intensities = r.quantity_list("intensity", Kind::Dimensionless, n);
    let particle_given = r.has("particle");
    // only `energy` sources have a particle type (and a default for it)
    let particle = if particle_given || nuclide.is_none() {
        match r.choice("particle", &["photon", "electron", "positron", "alpha"], "photon", n) {
            "electron" => SourceParticle::Electron,
            "positron" => SourceParticle::Positron,
            "alpha" => SourceParticle::Alpha,
            _ => SourceParticle::Photon,
        }
    } else {
        SourceParticle::Photon
    };
    let emission = match (nuclide, energies) {
        (Some(nu), None) => {
            if particle_given {
                n.error(
                    Diagnostic::error("`particle` goes with `energy`, not with `nuclide`")
                        .at(r_span(&r, "particle"))
                        .help("a nuclide emits the particles of its decay data"),
                );
            }
            if intensities.is_some() {
                n.error(
                    Diagnostic::error("`intensity` goes with `energy`, not with `nuclide`").at(r_span(&r, "intensity")),
                );
            }
            Some(Emission::Nuclide {
                id: nu.node,
                span: nu.span,
            })
        }
        (None, Some(es)) => {
            let ints = intensities.unwrap_or_else(|| {
                vec![
                    Quantity {
                        si: 1.0,
                        dim: guaraci_units::Dim::NONE
                    };
                    es.len()
                ]
            });
            if ints.len() != es.len() {
                n.error(
                    Diagnostic::error(format!("{} energies but {} intensities", es.len(), ints.len()))
                        .at(r_span(&r, "intensity"))
                        .help("give one intensity (particles per decay) for each energy"),
                );
                None
            } else {
                Some(Emission::Lines {
                    particle,
                    lines: es.iter().zip(&ints).map(|(e, i)| (e.to("MeV"), i.si)).collect(),
                })
            }
        }
        (Some(nu), Some(_)) => {
            n.error(
                Diagnostic::error("give either `nuclide` or `energy`, not both")
                    .at(nu.span)
                    .help("`nuclide = Tc99m` uses the nuclide's emission lines; `energy = 140.5 keV` a single line"),
            );
            None
        }
        (None, None) => {
            n.error(
                Diagnostic::error(format!("{} needs `nuclide` or `energy`", r.title()))
                    .at(s.header_span)
                    .help("e.g. `nuclide = Tc99m` or `energy = 140.5 keV`"),
            );
            None
        }
    };
    let inside = r.text("in", n);
    let position = r.vec3("position", Kind::Length, n);
    let map = r.text("activity_map", n);
    let map_format = r.text("map_format", n);
    if map_format.is_some() && map.is_none() {
        n.error(Diagnostic::error("`map_format` goes with `activity_map`").at(r_span(&r, "map_format")));
    }
    let placement = match (inside, position) {
        (Some(v), None) if map.is_some() => Some(Placement::Map {
            image: map.clone().unwrap(),
            format: map_format,
            volume: v,
        }),
        (None, _) if map.is_some() => {
            n.error(
                Diagnostic::error("`activity_map` needs `in`: the volume whose image it goes with")
                    .at(r_span(&r, "activity_map"))
                    .help("e.g. `in = patient`, the voxelised volume of the CT"),
            );
            None
        }
        (Some(v), None) => Some(Placement::In(v)),
        (None, Some(p)) => Some(Placement::Point(cm3(p))),
        (Some(v), Some(_)) => {
            n.error(Diagnostic::error("give either `in` or `position`, not both").at(v.span));
            None
        }
        (None, None) => {
            n.error(
                Diagnostic::error(format!("where is {}?", r.title()))
                    .at(s.header_span)
                    .help("add `in = <volume>` (spread over a volume) or `position = [x, y, z]` (a point)"),
            );
            None
        }
    };
    let direction = match r.vec3("direction", Kind::Dimensionless, n) {
        Some(q) => {
            let v = [q[0].si, q[1].si, q[2].si];
            let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if norm == 0.0 || !norm.is_finite() {
                n.error(
                    Diagnostic::error("`direction` must not be zero")
                        .at(r_span(&r, "direction"))
                        .help("e.g. `direction = [0, 0, 1]` for a beam along +z"),
                );
                None
            } else if matches!(emission, Some(Emission::Nuclide { .. })) {
                n.error(
                    Diagnostic::error("`direction` is for `energy` sources, not for a nuclide")
                        .at(r_span(&r, "direction"))
                        .help("a nuclide emits in every direction; use `energy = ...` for a beam"),
                );
                None
            } else {
                Some([v[0] / norm, v[1] / norm, v[2] / norm])
            }
        }
        None => None,
    };
    let beta = match r.choice("beta", &["transport", "local", "off"], "transport", n) {
        "local" => BetaMode::Local,
        "off" => BetaMode::Off,
        _ => BetaMode::Transport,
    };
    let alpha = match r.choice("alpha", &["transport", "local", "off"], "transport", n) {
        "local" => BetaMode::Local,
        "off" => BetaMode::Off,
        _ => BetaMode::Transport,
    };
    let chain_given = r.has("chain");
    let chain = r.choice("chain", &["off", "equilibrium"], "off", n) == "equilibrium";
    if chain_given && !matches!(emission, Some(Emission::Nuclide { .. })) {
        n.error(
            Diagnostic::error("`chain` goes with `nuclide`")
                .at(r_span(&r, "chain"))
                .help("the daughters are those of a nuclide; remove `chain` from an `energy` source"),
        );
    }
    let atomic_given = r.has("atomic");
    let atomic_cascade = r.choice("atomic", &["lines", "cascade"], "lines", n) == "cascade";
    if atomic_given && !matches!(emission, Some(Emission::Nuclide { .. })) {
        n.error(
            Diagnostic::error("`atomic` goes with `nuclide`")
                .at(r_span(&r, "atomic"))
                .help("the atomic emissions are those of a nuclide; remove `atomic` from an `energy` source"),
        );
    }
    let activity = r.quantity("activity", Kind::Activity, n).map(|q| q.to("Bq"));
    let duration = r.quantity("duration", Kind::Time, n).map(|q| q.to("s"));
    if duration.is_some() && activity.is_none() {
        n.error(Diagnostic::error("`duration` needs an `activity`").at(r_span(&r, "duration")));
    }
    // activity × time: a number of decays (`120 MBq*h`)
    let decays = r.quantity("cumulated_activity", Kind::Dimensionless, n).map(|q| q.si);
    if let Some(d) = decays {
        if activity.is_some() {
            n.error(
                Diagnostic::error("give either `activity` or `cumulated_activity`, not both")
                    .at(r_span(&r, "cumulated_activity")),
            );
        } else if d <= 0.0 {
            n.error(
                Diagnostic::error("`cumulated_activity` must be greater than zero")
                    .at(r_span(&r, "cumulated_activity"))
                    .help("e.g. `cumulated_activity = 120 MBq*h`"),
            );
        }
    }
    r.finish(n);
    Some(Source {
        name,
        span: s.header_span,
        emission: emission?,
        placement: placement?,
        activity,
        duration,
        decays,
        beta,
        alpha,
        chain,
        atomic_cascade,
        direction,
    })
}

/// `nuclide = I-131` (also `I131`, `131I`, `Tc99m`, `99mTc`).
fn read_nuclide(r: &mut Reader, n: &mut Notes) -> Option<Spanned<guaraci_data::NuclideId>> {
    let e = r.entry("nuclide", n)?;
    let text = match &e.value.kind {
        ValueKind::Word(w) | ValueKind::Str(w) => w.clone(),
        // `131I` and `99mTc` are read by the parser as a number followed by a unit
        ValueKind::Number { value, unit: Some(u) } if value.fract() == 0.0 && *value > 0.0 => {
            format!("{value}{}", u.node)
        }
        other => {
            n.error(
                Diagnostic::error(format!("`nuclide` should be a nuclide name, not {}", other.describe()))
                    .at(e.value.span)
                    .help("e.g. `nuclide = I-131` or `nuclide = Tc-99m`"),
            );
            return None;
        }
    };
    match guaraci_data::NuclideId::parse(&text) {
        Some(id) => Some(Spanned {
            node: id,
            span: e.value.span,
        }),
        None => {
            n.error(
                Diagnostic::error(format!("`{text}` is not a nuclide name"))
                    .at(e.value.span)
                    .help("write the element and the mass number: `I-131`, `Tc-99m`, `F-18`, `Lu-177`"),
            );
            None
        }
    }
}

fn read_probe(s: &Section, n: &mut Notes) -> Option<Probe> {
    let name = s.name.clone()?;
    let mut r = Reader::new(s);
    let kind_word = r.require_text("type", "dose_grid", n)?;
    let types = [
        "dose_grid",
        "volume_dose",
        "organ_dose",
        "dvh",
        "spectrum",
        "pulse_height",
    ];
    let kind = match kind_word.node.as_str() {
        "dose_grid" => {
            let region = r.require_text("in", "phantom", n);
            let voxel = r.vec3("voxel", Kind::Length, n).map(cm3);
            if let Some(v) = voxel {
                if v.iter().any(|&x| x <= 0.0) {
                    n.error(Diagnostic::error("voxel size must be greater than zero").at(r_span(&r, "voxel")));
                }
            }
            Some(ProbeKind::DoseGrid { region: region?, voxel })
        }
        "organ_dose" => {
            let region = r.require_text("in", "patient", n);
            let organs = r.has("organs").then(|| r.text_list("organs", n)).flatten();
            let saf = r.choice("quantity", &["dose", "saf"], "dose", n) == "saf";
            Some(ProbeKind::OrganDose {
                region: region?,
                organs,
                saf,
            })
        }
        "dvh" => {
            let grid = r.require_text("grid", "dose", n);
            let organs = r.has("organs").then(|| r.text_list("organs", n)).flatten();
            let bins = r.count_or("bins", 200, n).max(1) as usize;
            Some(ProbeKind::Dvh {
                grid: grid?,
                organs,
                bins,
            })
        }
        "volume_dose" => {
            let vols = r.text_list("volumes", n);
            if vols.is_none() && !r.has("volumes") {
                n.error(
                    Diagnostic::error(format!("{} needs `volumes`", r.title()))
                        .at(s.header_span)
                        .help("e.g. `volumes = [lesion, phantom]`"),
                );
            }
            Some(ProbeKind::VolumeDose { volumes: vols? })
        }
        "spectrum" => {
            let region = r.require_text("in", "phantom", n);
            let emax = r.quantity_or("emax", Kind::Energy, 1000.0, n).to("MeV");
            let bins = r.count_or("bins", 200, n).max(1) as usize;
            Some(ProbeKind::Spectrum {
                region: region?,
                emax,
                bins,
            })
        }
        "pulse_height" => {
            // `in = crystal` or `volumes = [crystal, cladding]`
            let vols = if r.has("volumes") {
                r.text_list("volumes", n)
            } else {
                r.require_text("in", "crystal", n).map(|v| vec![v])
            };
            let emax = r.quantity_or("emax", Kind::Energy, 1000.0, n).to("MeV");
            let bins = r.count_or("bins", 1000, n).max(1) as usize;
            if emax <= 0.0 {
                n.error(Diagnostic::error("`emax` must be greater than zero").at(r_span(&r, "emax")));
            }
            Some(ProbeKind::PulseHeight {
                volumes: vols?,
                emax,
                bins,
            })
        }
        other => {
            n.error(
                Diagnostic::error(format!("unknown probe type `{other}`"))
                    .at(kind_word.span)
                    .label(format!("types: {}", types.join(", ")))
                    .maybe_help(suggest(other, types.iter().copied()).map(|s| format!("did you mean `{s}`?"))),
            );
            None
        }
    };
    let default_out = match kind {
        Some(ProbeKind::DoseGrid { .. }) => format!("{}.mhd", name.node),
        _ => format!("{}.csv", name.node),
    };
    let output = r.text("output", n).map(|t| t.node).unwrap_or(default_out);
    r.finish(n);
    Some(Probe {
        name,
        kind: kind?,
        output,
    })
}

fn check_references(
    volumes: &[Volume],
    materials: &[MaterialDef],
    sources: &[Source],
    probes: &[Probe],
    world: Option<&World>,
    (declared_vols, declared_mats): (&[String], &[String]),
    n: &mut Notes,
) {
    let vol_names: Vec<&str> = volumes.iter().map(|v| v.name.node.as_str()).collect();
    let mat_names: Vec<&str> = materials.iter().map(|m| m.name.node.as_str()).collect();
    let broken_vol = |name: &str| !vol_names.contains(&name) && declared_vols.iter().any(|d| d == name);
    let broken_mat = |name: &str| !mat_names.contains(&name) && declared_mats.iter().any(|d| d == name);

    let check_vol = |name: &Spanned<String>, n: &mut Notes, allow_world: bool| {
        if (allow_world && name.node == "world") || broken_vol(&name.node) {
            return;
        }
        if !vol_names.contains(&name.node.as_str()) {
            let mut d = Diagnostic::error(format!("there is no volume called `{}`", name.node))
                .at(name.span)
                .label("unknown volume");
            d = match suggest(&name.node, vol_names.iter().copied()) {
                Some(s) => d.help(format!("did you mean `{s}`?")),
                None if vol_names.is_empty() => d.help("define it with a `[volume <name>]` section"),
                None => d.help(format!("volumes: {}", vol_names.join(", "))),
            };
            n.error(d);
        }
    };
    let check_mat = |name: &Spanned<String>, n: &mut Notes| {
        if broken_mat(&name.node) {
            return;
        }
        if !mat_names.contains(&name.node.as_str()) {
            let mut d = Diagnostic::error(format!("there is no material called `{}`", name.node))
                .at(name.span)
                .label("unknown material");
            d = match suggest(&name.node, mat_names.iter().copied()) {
                Some(s) => d.help(format!("did you mean `{s}`?")),
                None => d.help("define it with a `[material <name>]` section, or run `guaraci info materials`"),
            };
            n.error(d);
        }
    };

    if let Some(w) = world {
        check_mat(&w.material, n);
    }
    for (i, v) in volumes.iter().enumerate() {
        if let Some(prev) = volumes[..i].iter().find(|o| o.name.node == v.name.node) {
            n.error(
                Diagnostic::error(format!("volume `{}` is defined twice", v.name.node))
                    .at(v.name.span)
                    .related(prev.name.span, "first definition"),
            );
        }
        match &v.shape {
            Shape::Voxels { .. } | Shape::Phantom { .. } => {
                if let Shape::Voxels { materials, ct, .. } = &v.shape {
                    for (_, m) in materials {
                        check_mat(m, n);
                    }
                    for (_, m) in ct.materials.iter().flatten() {
                        check_mat(m, n);
                    }
                }
                if let Some(child) = volumes
                    .iter()
                    .find(|o| o.parent.as_ref().is_some_and(|p| p.node == v.name.node))
                {
                    n.error(
                        Diagnostic::error(format!("voxelised volume `{}` cannot hold other volumes", v.name.node))
                            .at(child.parent.as_ref().unwrap().span)
                            .help("put the volume next to the voxels instead, or draw it into the image"),
                    );
                }
            }
            _ => check_mat(&v.material, n),
        }
        if let Some(p) = &v.parent {
            check_vol(p, n, true);
            if p.node == v.name.node {
                n.error(Diagnostic::error("a volume cannot be its own parent").at(p.span));
            }
        }
    }
    // parent cycles
    for v in volumes {
        let mut seen = vec![v.name.node.as_str()];
        let mut cur = v;
        while let Some(p) = &cur.parent {
            let Some(next) = volumes.iter().find(|o| o.name.node == p.node) else {
                break;
            };
            if seen.contains(&next.name.node.as_str()) {
                n.error(
                    Diagnostic::error(format!("volumes `{}` are each other's parents", seen.join("`, `")))
                        .at(v.name.span),
                );
                break;
            }
            seen.push(&next.name.node);
            cur = next;
        }
    }
    // organs of the label maps: a source may be `in` one
    let organ_names: Vec<&str> = volumes
        .iter()
        .flat_map(|v| match &v.shape {
            Shape::Voxels { organs, .. } => organs.iter().map(|o| o.1.node.as_str()).collect(),
            _ => Vec::new(),
        })
        .collect();
    // the organs of a phantom are known only once its data is read
    let any_phantom = volumes.iter().any(|v| matches!(v.shape, Shape::Phantom { .. }));
    for s in sources {
        match &s.placement {
            Placement::In(v) if any_phantom && !vol_names.contains(&v.node.as_str()) => {}
            Placement::In(v) => {
                if vol_names.contains(&v.node.as_str()) && organ_names.contains(&v.node.as_str()) {
                    n.error(
                        Diagnostic::error(format!("`{}` is both a volume and an organ", v.node))
                            .at(v.span)
                            .help("rename the volume or the organ"),
                    );
                } else if !organ_names.contains(&v.node.as_str()) {
                    check_vol(v, n, true);
                }
            }
            Placement::Map { volume, format, .. } => {
                check_vol(volume, n, false);
                if let Some(f) = format {
                    if !matches!(
                        f.node.to_ascii_lowercase().as_str(),
                        "metaimage" | "mhd" | "mha" | "nifti" | "nii" | "dicom" | "dcm"
                    ) {
                        n.error(
                            Diagnostic::error(format!("unknown image format `{}`", f.node))
                                .at(f.span)
                                .label("formats: metaimage, nifti, dicom"),
                        );
                    }
                }
            }
            Placement::Point(_) => {}
        }
    }
    for (i, p) in probes.iter().enumerate() {
        if let Some(prev) = probes[..i].iter().find(|o| o.name.node == p.name.node) {
            n.error(
                Diagnostic::error(format!("probe `{}` is defined twice", p.name.node))
                    .at(p.name.span)
                    .related(prev.name.span, "first definition"),
            );
        }
        let voxelised_with_organs = |name: &Spanned<String>, n: &mut Notes, why: &str| {
            let Some(v) = volumes.iter().find(|v| v.name.node == name.node) else {
                check_vol(name, n, false);
                return;
            };
            match &v.shape {
                Shape::Voxels { organs, .. } if !organs.is_empty() => {}
                Shape::Phantom { .. } => {}
                _ => n.error(
                    Diagnostic::error(format!("`{}` has no organs", name.node))
                        .at(name.span)
                        .help(format!(
                            "{why} needs a voxelised volume with `organs = {{ 1 = liver, ... }}`"
                        )),
                ),
            }
        };
        match &p.kind {
            ProbeKind::DoseGrid { region, voxel: None } => {
                check_vol(region, n, false);
                if let Some(v) = volumes.iter().find(|v| v.name.node == region.node) {
                    if !matches!(v.shape, Shape::Voxels { .. } | Shape::Phantom { .. }) {
                        n.error(
                            Diagnostic::error(format!("probe `{}` needs `voxel`", p.name.node))
                                .at(p.name.span)
                                .help("only a voxelised volume gives the voxels of the grid; add e.g. `voxel = [2, 2, 2] mm`"),
                        );
                    }
                }
            }
            ProbeKind::OrganDose { region, .. } => voxelised_with_organs(region, n, "`organ_dose`"),
            ProbeKind::Dvh { grid, .. } => match probes.iter().find(|o| o.name.node == grid.node) {
                Some(Probe {
                    kind: ProbeKind::DoseGrid { region, voxel: None },
                    ..
                }) => voxelised_with_organs(region, n, "a DVH"),
                Some(_) => n.error(
                    Diagnostic::error(format!(
                        "probe `{}` is not a dose grid on the voxels of a volume",
                        grid.node
                    ))
                    .at(grid.span)
                    .help("a DVH reads a `dose_grid` given without `voxel`"),
                ),
                None => n.error(
                    Diagnostic::error(format!("there is no probe called `{}`", grid.node))
                        .at(grid.span)
                        .help("add a `dose_grid` on the voxelised volume, without `voxel`"),
                ),
            },
            ProbeKind::DoseGrid { region, .. } | ProbeKind::Spectrum { region, .. } => check_vol(region, n, true),
            ProbeKind::VolumeDose { volumes } | ProbeKind::PulseHeight { volumes, .. } => {
                volumes.iter().for_each(|v| check_vol(v, n, true))
            }
        }
    }
}
