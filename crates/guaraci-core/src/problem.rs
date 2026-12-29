//! A complete, validated simulation: geometry, materials, physics tables,
//! sources and probes, built from a [`Config`] and the nuclear data.

use crate::alias::AliasTable;
use crate::alpha::AlphaMaterial;
use crate::atom::{Atom, ImpactIonisation};
use crate::ct::{binned_density, Calibration, Tissue};
use crate::electron::{BetaSpectrum, ElectronMaterial};
use crate::geometry::{Geometry, Solid, Volume};
use crate::physics::{Component, ElementSampling, Grid, Material, Processes, AVOGADRO};
use crate::vec3::Vec3;
use crate::voxel::{VoxelGrid, NO_ORGAN};
use guaraci_data::decay::BetaKind;
use guaraci_data::elements::{symbol, z_of};
use guaraci_data::library::{DecayData, ElectronData, PhotonData, RelaxationData};
use guaraci_data::{NuclideDecay, NuclideId, PhotonKind};
use guaraci_input::config::{
    BetaMode, Composition, Config, CtCalibration, Emission, MaterialDef, Placement, ProbeKind, Shape, SourceParticle,
    VoxelKind,
};
use guaraci_input::{Diagnostic, Span, Spanned};
use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;

/// MeV -> J
pub const MEV_TO_J: f64 = 1.602_176_634e-13;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LineKind {
    Single,
    /// Emitted in back-to-back pairs (positron annihilation).
    Annihilation,
    /// A positron line (only in `Source::electron_lines`).
    Positron,
    /// An alpha line (only in `Source::electron_lines`).
    Alpha,
}

#[derive(Debug, Clone)]
pub struct Line {
    pub energy: f64,
    /// Photons per decay.
    pub intensity: f64,
    pub kind: LineKind,
}

#[derive(Debug, Clone)]
pub enum Where {
    Point(Vec3),
    /// Uniform in the region of a volume (its solid minus its daughters).
    Region {
        volume: usize,
    },
    /// Voxels chosen with probability proportional to their weight (an
    /// activity map, or the voxels of an organ), and a uniform point in the
    /// voxel.
    Voxels {
        /// World position of the low corner of voxel [0, 0, 0].
        corner: Vec3,
        spacing: Vec3,
        dims: [usize; 3],
        /// Flat index (x fastest) of each voxel that can emit.
        cells: Vec<u32>,
        alias: Arc<AliasTable>,
    },
}

/// Key of the activity map of source `name` among the images given to
/// [`Problem::build_with`].
pub fn activity_map_key(name: &str) -> String {
    format!("activity map of {name}")
}

/// A β branch ready for sampling.
#[derive(Debug, Clone)]
pub struct BetaEmitter {
    pub spectrum: BetaSpectrum,
    /// Particles per decay.
    pub intensity: f64,
    pub positron: bool,
}

/// An emission of a radioactive decay that leaves a vacancy in the atom
/// (`atomic = cascade`): an electron capture, or the emission of a
/// conversion electron.
#[derive(Debug, Clone)]
pub struct DecayVacancy {
    /// Index into `Problem::decay_atoms`.
    pub atom: usize,
    /// Events per decay.
    pub intensity: f64,
    /// (subshell index in the atom, cumulative probability, kinetic energy of
    /// the electron emitted with the vacancy: the conversion electron, or 0
    /// for a capture).
    pub choices: Vec<(usize, f64, f64)>,
}

#[derive(Debug, Clone)]
pub struct Source {
    pub name: String,
    pub label: String,
    pub lines: Vec<Line>,
    /// β branches emitted as particles (electron transport on).
    pub betas: Vec<BetaEmitter>,
    /// Conversion and Auger electrons, and electron or positron sources,
    /// emitted as particles (`LineKind::Positron` marks positrons).
    pub electron_lines: Vec<Line>,
    /// Energy deposited at the decay point, MeV per decay.
    pub local_energy: f64,
    /// Electron captures and conversion electrons followed by an atomic
    /// relaxation cascade (`atomic = cascade`).
    pub vacancies: Vec<DecayVacancy>,
    pub place: Where,
    /// Beam direction; isotropic emission when `None`.
    pub direction: Option<Vec3>,
    /// Relative weight used to choose the source of each decay.
    pub weight: f64,
}

/// How results per simulated decay are converted to the reported quantity.
#[derive(Debug, Clone, PartialEq)]
pub enum Normalization {
    /// Results per decay.
    PerDecay,
    /// × total activity (Bq): rates per second.
    PerSecond { activity: f64 },
    /// × number of decays.
    Total { decays: f64 },
}

#[derive(Debug, Clone)]
pub enum Probe {
    DoseGrid {
        name: String,
        output: String,
        origin: Vec3,
        spacing: Vec3,
        dims: [usize; 3],
        mass_kg: Vec<f64>,
        /// Added to the world position for the output file: on the voxels of
        /// an image, the map is written in the image's own patient frame, so
        /// it lies on the image in a viewer (zero otherwise).
        frame_shift: Vec3,
    },
    VolumeDose {
        name: String,
        output: String,
        volumes: Vec<usize>,
        mass_kg: Vec<f64>,
    },
    Spectrum {
        name: String,
        output: String,
        region: usize,
        emax: f64,
        bins: usize,
        volume_cm3: f64,
    },
    /// Energy deposited per history in `volumes` (together), in `bins` bins
    /// from 0 to `emax`. The two extra cells count the histories that
    /// deposit nothing and those above `emax`.
    PulseHeight {
        name: String,
        output: String,
        volumes: Vec<usize>,
        emax: f64,
        bins: usize,
    },
    /// Energy in organs (or groups of organs) of the voxelised volume
    /// `volume`: one cell per entry of `organs`.
    OrganDose {
        name: String,
        output: String,
        volume: usize,
        /// Name and member organs (indices into the grid's organ list).
        organs: Vec<(String, Vec<u16>)>,
        /// Cells scored by each organ of the grid (several when it belongs
        /// to several requested groups).
        cell_of: Vec<Vec<usize>>,
        mass_kg: Vec<f64>,
        /// Voxels per organ.
        voxels: Vec<usize>,
        /// Report specific absorbed fractions instead of doses.
        saf: bool,
    },
    /// Cumulative dose-volume histograms of `organs` of `volume`, from the
    /// dose grid probe `grid` (no cells of its own).
    Dvh {
        name: String,
        output: String,
        grid: usize,
        volume: usize,
        organs: Vec<(String, Vec<u16>)>,
        bins: usize,
    },
}

impl Probe {
    pub fn name(&self) -> &str {
        match self {
            Probe::DoseGrid { name, .. }
            | Probe::VolumeDose { name, .. }
            | Probe::Spectrum { name, .. }
            | Probe::PulseHeight { name, .. }
            | Probe::OrganDose { name, .. }
            | Probe::Dvh { name, .. } => name,
        }
    }
    pub fn output(&self) -> &str {
        match self {
            Probe::DoseGrid { output, .. }
            | Probe::VolumeDose { output, .. }
            | Probe::Spectrum { output, .. }
            | Probe::PulseHeight { output, .. }
            | Probe::OrganDose { output, .. }
            | Probe::Dvh { output, .. } => output,
        }
    }
    /// Number of accumulator cells.
    pub fn cells(&self) -> usize {
        match self {
            Probe::DoseGrid { dims, .. } => dims[0] * dims[1] * dims[2],
            Probe::VolumeDose { volumes, .. } => volumes.len(),
            Probe::Spectrum { bins, .. } => *bins,
            Probe::PulseHeight { bins, .. } => bins + 2,
            Probe::OrganDose { organs, .. } => organs.len(),
            Probe::Dvh { .. } => 0,
        }
    }
}

#[derive(Debug, Clone)]
pub struct Problem {
    pub geometry: Geometry,
    pub grid: Grid,
    pub materials: Vec<Material>,
    pub elements: Vec<ElementSampling>,
    pub sources: Vec<Source>,
    /// Cumulative source weights, normalised to 1.
    pub source_cdf: Vec<f64>,
    pub probes: Vec<Probe>,
    pub normalization: Normalization,
    pub photon_cut: f64,
    pub compton_sf: bool,
    /// Per volume: (probe index, cell) of every volume-dose probe that scores it.
    pub volume_slots: Vec<Vec<(usize, usize)>>,
    /// Per volume: spectrum probes scoring track length there.
    pub spectrum_slots: Vec<Vec<usize>>,
    /// Per volume: pulse-height probes adding the energy deposited there.
    pub pulse_slots: Vec<Vec<usize>>,
    /// Per volume: organ-dose probes scoring its voxels.
    pub organ_slots: Vec<Vec<usize>>,
    pub has_pulse_height: bool,
    pub max_energy: f64,
    /// Electrons and positrons are transported.
    pub electrons: bool,
    pub electron_cut: f64,
    /// Energy grid of the electron tables.
    pub egrid: Grid,
    /// Electron tables, one per entry of `materials` (empty without electron transport).
    pub emats: Vec<ElectronMaterial>,
    /// The soft energy loss of electrons and positrons fluctuates (straggling).
    pub straggling: bool,
    /// Subshells and relaxation data, one per entry of `elements`.
    pub atoms: Vec<Atom>,
    /// Subshell vacancies and atomic relaxation are simulated.
    pub fluorescence: bool,
    /// Subshell vacancies of hard electron collisions, one per material
    /// (empty when electron impact ionisation is off).
    pub impact: Vec<ImpactIonisation>,
    /// Vacancies in subshells bound by less than this are not followed: their
    /// binding energy is deposited on the spot (MeV).
    pub relax_cut: f64,
    /// Alphas below this energy deposit locally (MeV).
    pub alpha_cut: f64,
    /// Energy grid of the alpha tables.
    pub agrid: Grid,
    /// Alpha tables, one per entry of `materials` (empty without alpha sources).
    pub amats: Vec<AlphaMaterial>,
    /// Per volume: for voxelised volumes, the largest attenuation coefficient
    /// of their materials at each point of `grid` (cm⁻¹), for delta tracking.
    pub majorants: Vec<Option<Vec<f64>>>,
    /// Notes for the user that do not stop the run (e.g. on decay chains).
    pub warnings: Vec<Diagnostic>,
    /// Atoms of the decay daughters whose vacancies relax (`atomic = cascade`).
    pub decay_atoms: Vec<Atom>,
}

/// EADL designators of the subshells used by the decay cascade.
const SHELL_K: u32 = 1;
const SHELL_L1: u32 = 3;
const SHELL_M1: u32 = 8;
const SHELL_N1: u32 = 16;

fn shell_of(atom: &Atom, designator: u32) -> Option<usize> {
    atom.shells.iter().position(|s| s.designator == designator)
}

/// The vacancies of one nuclide for the cascade (`atomic = cascade`), with
/// `w` decays per source decay:
/// - conversion electrons of the gamma lines, with the K and L conversion
///   coefficients of the library (L vacancies in L1, the rest in M1), in the
///   atom of the daughter of the main decay mode;
/// - electron captures, in the atom Z − 1. The probability of K capture is
///   inferred from the library: the K vacancies given by its K X-rays and the
///   fluorescence yield ω_K of the EADL, minus those of conversion, per
///   capture; the rest goes to L1, M1 and N1 in the ratio 1/n³ (hydrogenic
///   density at the nucleus), only in subshells bound by less than the decay
///   energy of the branch.
fn decay_vacancies(
    m: &NuclideDecay,
    w: f64,
    atoms: &mut Vec<Atom>,
    make: &dyn Fn(u32) -> Option<Atom>,
) -> Vec<DecayVacancy> {
    let mut atom_of = |z: u32| -> Option<usize> {
        if let Some(i) = atoms.iter().position(|a| a.z == z) {
            return Some(i);
        }
        atoms.push(make(z)?);
        Some(atoms.len() - 1)
    };
    let main = m
        .modes
        .iter()
        .max_by(|a, b| a.branching.total_cmp(&b.branching))
        .and_then(|md| md.daughter(m.id))
        .map(|d| d.z)
        .unwrap_or(m.id.z);
    let main_atom = atom_of(main);
    let capture_atom = if m.captures.is_empty() || m.id.z < 2 {
        None
    } else {
        atom_of(m.id.z - 1)
    };
    let atoms: &Vec<Atom> = atoms;
    let mut out = Vec::new();
    let mut k_conversion = 0.0;
    if let Some(ai) = main_atom {
        let atom = &atoms[ai];
        for l in m.photons.iter().filter(|l| l.kind == PhotonKind::Gamma) {
            let [total, k, ll] = l.conversion;
            if total <= 0.0 {
                continue;
            }
            for (designator, alpha) in [(SHELL_K, k), (SHELL_L1, ll), (SHELL_M1, (total - k - ll).max(0.0))] {
                let Some(s) = shell_of(atom, designator) else { continue };
                let e = l.energy - atom.shells[s].binding;
                if alpha > 0.0 && e > 0.0 {
                    out.push(DecayVacancy {
                        atom: ai,
                        intensity: w * l.intensity * alpha,
                        choices: vec![(s, 1.0, e)],
                    });
                    if designator == SHELL_K && main + 1 == m.id.z {
                        k_conversion += l.intensity * alpha;
                    }
                }
            }
        }
    }
    let Some(ai) = capture_atom else { return out };
    let atom = &atoms[ai];
    let Some(k) = shell_of(atom, SHELL_K) else { return out };
    let bk = atom.shells[k].binding;
    let wk = atom.fluorescence_yield(k);
    let kx: f64 = m
        .photons
        .iter()
        .filter(|l| l.kind == PhotonKind::XRay && l.energy > 0.5 * bk)
        .map(|l| l.intensity)
        .sum();
    let k_allowed: f64 = m.captures.iter().filter(|c| c.energy > bk).map(|c| c.intensity).sum();
    let pk = if wk > 0.0 && k_allowed > 0.0 {
        ((kx / wk - k_conversion) / k_allowed).clamp(0.0, 1.0)
    } else {
        0.0
    };
    for c in &m.captures {
        let mut parts: Vec<(usize, f64)> = Vec::new();
        let p_k = if c.energy > bk { pk } else { 0.0 };
        if p_k > 0.0 {
            parts.push((k, p_k));
        }
        let outer: Vec<(usize, f64)> = [(SHELL_L1, 1.0 / 8.0), (SHELL_M1, 1.0 / 27.0), (SHELL_N1, 1.0 / 64.0)]
            .into_iter()
            .filter_map(|(d, r)| shell_of(atom, d).map(|s| (s, r)))
            .filter(|&(s, _)| atom.shells[s].binding < c.energy)
            .collect();
        let norm: f64 = outer.iter().map(|x| x.1).sum();
        if norm > 0.0 {
            parts.extend(outer.iter().map(|&(s, r)| (s, (1.0 - p_k) * r / norm)));
        }
        let total: f64 = parts.iter().map(|x| x.1).sum();
        if total <= 0.0 {
            continue;
        }
        let mut acc = 0.0;
        let choices = parts
            .iter()
            .map(|&(s, p)| {
                acc += p / total;
                (s, acc, 0.0)
            })
            .collect();
        out.push(DecayVacancy {
            atom: ai,
            intensity: w * c.intensity,
            choices,
        });
    }
    out
}

/// Half-life (s) above which a daughter is treated as stable in a chain
/// without a note (about 3×10⁷ years).
const PRACTICALLY_STABLE: f64 = 1e15;

/// Mass of the alpha particle over the atomic mass unit.
const ALPHA_MASS_U: f64 = 4.0015;

/// The members of the decay chain of `parent` in secular equilibrium: every
/// radioactive nuclide reached by its decay modes, with its number of decays
/// per decay of the parent (the products of the branching ratios along every
/// path). The chain stops at stable nuclides and at daughters that live
/// longer than the parent, for which secular equilibrium does not hold. Also
/// returns notes on the daughters where it stopped for that reason or for
/// lack of data.
pub fn decay_chain<'a>(data: &'a DecayData, parent: &'a NuclideDecay) -> (Vec<(&'a NuclideDecay, f64)>, Vec<String>) {
    let mut order: Vec<NuclideId> = Vec::new();
    let mut weight: BTreeMap<NuclideId, f64> = BTreeMap::new();
    let mut notes = std::collections::BTreeSet::new();
    let mut stack = vec![(parent.id, 1.0)];
    let mut steps = 0;
    while let Some((id, w)) = stack.pop() {
        steps += 1;
        if steps > 100_000 || w < 1e-12 {
            continue;
        }
        if !weight.contains_key(&id) {
            order.push(id);
        }
        *weight.entry(id).or_insert(0.0) += w;
        let n = &data[&id];
        for m in &n.modes {
            let Some(d) = m.daughter(id) else { continue };
            match data.get(&d) {
                Some(dn) if dn.is_stable() => {}
                // only daughters that live less than the parent can be in
                // secular equilibrium with it (e.g. Bi-209, 2×10¹⁹ years in
                // the library, ends the chain of Ac-225)
                Some(dn) if dn.half_life > parent.half_life => {
                    // nuclides that live longer than ~30 million years are
                    // stable in practice: no note for them
                    if dn.half_life < PRACTICALLY_STABLE {
                        notes.insert(format!(
                            "the chain stops at {d}, which lives longer than {} (no secular equilibrium)",
                            parent.id
                        ));
                    }
                }
                Some(_) => stack.push((d, w * m.branching)),
                None => {
                    notes.insert(format!("no decay data for {d}: the chain stops there"));
                }
            }
        }
    }
    let members = order.iter().map(|id| (&data[id], weight[id])).collect();
    (members, notes.into_iter().collect())
}

/// Mass fractions by Z from a material definition.
fn composition(m: &MaterialDef, photon: &PhotonData, errs: &mut Vec<Diagnostic>) -> Option<Vec<(u32, f64)>> {
    let mass = |z: u32| photon.get(&z).map(|e| e.atomic_mass);
    let mut by_z: BTreeMap<u32, f64> = BTreeMap::new();
    match &m.composition {
        Composition::MassFractions(list) => {
            for (sym, w) in list {
                let Some(z) = element_of(&sym.node) else {
                    errs.push(
                        Diagnostic::error(format!("`{}` is not a chemical element", sym.node))
                            .at(sym.span)
                            .help(
                                "use element symbols such as `H`, `O`, `Ca` (isotopes like `C-14` are also accepted)",
                            ),
                    );
                    return None;
                };
                *by_z.entry(z).or_default() += w;
            }
        }
        Composition::Formula(f) => {
            let atoms = match parse_formula(&f.node) {
                Ok(a) => a,
                Err(msg) => {
                    errs.push(
                        Diagnostic::error(format!("cannot read formula `{}`: {msg}", f.node))
                            .at(f.span)
                            .help("e.g. `H2O`, `C3H6O`, `Ca(OH)2`"),
                    );
                    return None;
                }
            };
            for (z, count) in atoms {
                let Some(a) = mass(z) else {
                    errs.push(Diagnostic::error(format!("no data for element Z = {z}")).at(f.span));
                    return None;
                };
                *by_z.entry(z).or_default() += count * a;
            }
        }
    }
    let total: f64 = by_z.values().sum();
    if total <= 0.0 {
        errs.push(Diagnostic::error(format!("material `{}` has an empty composition", m.name.node)).at(m.name.span));
        return None;
    }
    Some(by_z.into_iter().map(|(z, w)| (z, w / total)).collect())
}

/// `O`, `Ca`, and isotopes `C-14`, `C14` → Z.
fn element_of(s: &str) -> Option<u32> {
    let sym: String = s.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    let rest = &s[sym.len()..];
    let rest = rest.strip_prefix('-').unwrap_or(rest);
    if !rest.chars().all(|c| c.is_ascii_digit()) {
        return None;
    }
    z_of(&sym)
}

/// Parse a chemical formula into (Z, number of atoms).
pub fn parse_formula(f: &str) -> Result<Vec<(u32, f64)>, String> {
    fn group(chars: &[char], i: &mut usize, out: &mut BTreeMap<u32, f64>, mult: f64) -> Result<(), String> {
        while *i < chars.len() {
            let c = chars[*i];
            if c == ')' {
                return Ok(());
            }
            if c == '(' {
                *i += 1;
                let mut inner = BTreeMap::new();
                group(chars, i, &mut inner, 1.0)?;
                if *i >= chars.len() || chars[*i] != ')' {
                    return Err("missing `)`".into());
                }
                *i += 1;
                let n = number(chars, i).unwrap_or(1.0);
                for (z, k) in inner {
                    *out.entry(z).or_default() += k * n * mult;
                }
                continue;
            }
            if !c.is_ascii_uppercase() {
                return Err(format!("unexpected `{c}`"));
            }
            let mut sym = c.to_string();
            *i += 1;
            while *i < chars.len() && chars[*i].is_ascii_lowercase() {
                sym.push(chars[*i]);
                *i += 1;
            }
            let z = z_of(&sym).ok_or(format!("`{sym}` is not an element"))?;
            let n = number(chars, i).unwrap_or(1.0);
            *out.entry(z).or_default() += n * mult;
        }
        Ok(())
    }
    fn number(chars: &[char], i: &mut usize) -> Option<f64> {
        let start = *i;
        while *i < chars.len() && (chars[*i].is_ascii_digit() || chars[*i] == '.') {
            *i += 1;
        }
        (*i > start)
            .then(|| chars[start..*i].iter().collect::<String>().parse().ok())
            .flatten()
    }
    let chars: Vec<char> = f.chars().collect();
    let mut out = BTreeMap::new();
    let mut i = 0;
    group(&chars, &mut i, &mut out, 1.0)?;
    if i != chars.len() {
        return Err("unbalanced `)`".into());
    }
    if out.is_empty() {
        return Err("no elements".into());
    }
    Ok(out.into_iter().collect())
}

/// The voxel values of the image of a voxelised volume, with the index axes
/// along +x, +y and +z.
#[derive(Debug, Clone)]
pub struct VoxelImage {
    pub dims: [usize; 3],
    /// Voxel size, cm.
    pub spacing: Vec3,
    /// Values, x fastest.
    pub values: Vec<f32>,
    /// Centre of the image in its own (patient) frame, cm.
    pub center: Vec3,
    /// For a reference phantom (`shape = phantom`): its organs and media;
    /// `values` is then empty (the organ IDs are in the phantom).
    pub phantom: Option<Arc<guaraci_data::phantom::Phantom>>,
}

/// Images of the voxelised volumes, by volume name.
pub type VoxelImages = BTreeMap<String, VoxelImage>;

/// The voxel grid of a volume from its label image: each voxel value must
/// be one of `labels`.
fn voxel_grid(
    name: &Spanned<String>,
    labels: &[(u32, Spanned<String>)],
    organs: &[(u32, Spanned<String>)],
    image: Option<&VoxelImage>,
    mat_index: &dyn Fn(&str) -> usize,
) -> Result<VoxelGrid, Box<Diagnostic>> {
    let Some(img) = image else {
        return Err(Box::new(
            Diagnostic::error(format!("the image of volume `{}` was not read", name.node)).at(name.span),
        ));
    };
    let n = img.dims.iter().product::<usize>();
    if n == 0 || img.values.len() != n {
        return Err(Box::new(
            Diagnostic::error(format!("the image of volume `{}` is empty", name.node)).at(name.span),
        ));
    }
    if labels.len() > u16::MAX as usize {
        return Err(Box::new(
            Diagnostic::error("too many voxel values (at most 65535)").at(name.span),
        ));
    }
    // value → local index, through a dense table when the values are small
    let max_label = labels.iter().map(|l| l.0).max().unwrap_or(0) as usize;
    let mut lut = vec![u16::MAX; max_label + 1];
    for (i, (l, _)) in labels.iter().enumerate() {
        lut[*l as usize] = i as u16;
    }
    let mut cells = Vec::with_capacity(n);
    let mut unknown: BTreeMap<i64, usize> = BTreeMap::new();
    for &v in &img.values {
        let local = if v >= 0.0 && v.fract() == 0.0 && (v as usize) <= max_label {
            lut[v as usize]
        } else {
            u16::MAX
        };
        if local == u16::MAX {
            *unknown.entry(v.round() as i64).or_default() += 1;
            cells.push(0);
        } else {
            cells.push(local);
        }
    }
    if !unknown.is_empty() {
        let list: Vec<String> = unknown
            .iter()
            .take(8)
            .map(|(v, c)| format!("{v} ({c} voxels)"))
            .collect();
        let more = if unknown.len() > 8 {
            format!(" and {} more", unknown.len() - 8)
        } else {
            String::new()
        };
        return Err(Box::new(
            Diagnostic::error(format!(
                "the image of volume `{}` has voxel values with no material: {}{more}",
                name.node,
                list.join(", ")
            ))
            .at(name.span)
            .help("add them to `materials`, e.g. `materials = { 0 = Air, 1 = Water }`"),
        ));
    }
    let materials = labels.iter().map(|l| mat_index(&l.1.node)).collect();
    let grid = VoxelGrid::new(img.dims, img.spacing, cells, materials);
    if organs.is_empty() {
        return Ok(grid);
    }
    // organs: several voxel values may share one name
    let mut names: Vec<String> = Vec::new();
    let mut organ_of = BTreeMap::new();
    for (l, o) in organs {
        let i = names.iter().position(|n| *n == o.node).unwrap_or_else(|| {
            names.push(o.node.clone());
            names.len() - 1
        });
        organ_of.insert(*l, i as u16);
    }
    let organ_labels = img
        .values
        .iter()
        .map(|&v| organ_of.get(&(v as u32)).copied().unwrap_or(NO_ORGAN))
        .collect();
    Ok(grid.with_organs(organ_labels, names))
}

/// The organs and groups asked for (all organs, then all groups, when
/// `names` is absent), with their member organs.
fn organ_entries(
    g: &VoxelGrid,
    names: Option<&[Spanned<String>]>,
    volume: &str,
    errs: &mut Vec<Diagnostic>,
) -> Vec<(String, Vec<u16>)> {
    let Some(names) = names else {
        return g
            .organs
            .iter()
            .enumerate()
            .map(|(i, o)| (o.clone(), vec![i as u16]))
            .chain(g.groups.iter().cloned())
            .collect();
    };
    let mut list: Vec<(String, Vec<u16>)> = Vec::new();
    for o in names {
        match g.organ_set(&o.node) {
            Some(set) => {
                if !list.iter().any(|e| e.0 == o.node) {
                    list.push((o.node.clone(), set));
                }
            }
            None => {
                let mut d = Diagnostic::error(format!("`{volume}` has no organ called `{}`", o.node)).at(o.span);
                d = match guaraci_input::reader::suggest(&o.node, g.organ_names()) {
                    Some(s) => d.help(format!("did you mean `{s}`?")),
                    None => d.help(format!("organs: {}", g.organ_names().collect::<Vec<_>>().join(", "))),
                };
                errs.push(d);
            }
        }
    }
    list
}

/// A source spread over the voxels of the organ `name`.
fn organ_source(geometry: &Geometry, name: &str) -> Result<Where, String> {
    let mut found = None;
    for (vi, v) in geometry.volumes.iter().enumerate() {
        let Some(g) = &v.grid else { continue };
        let Some(set) = g.organ_set(name) else { continue };
        if found.is_some() {
            return Err(format!("organ `{name}` is in more than one voxelised volume"));
        }
        found = Some((vi, set));
    }
    let Some((vi, set)) = found else {
        return Err(format!("there is no volume or organ called `{name}`"));
    };
    let v = &geometry.volumes[vi];
    let g = v.grid.as_ref().unwrap();
    let labels = g.labels.as_ref().unwrap();
    let mut member = vec![false; g.organs.len()];
    for &o in &set {
        member[o as usize] = true;
    }
    let cells: Vec<u32> = (0..labels.len() as u32)
        .filter(|&i| {
            let l = labels[i as usize];
            l != NO_ORGAN && member[l as usize]
        })
        .collect();
    if cells.is_empty() {
        return Err(format!("organ `{name}` has no voxels in the image"));
    }
    let alias = AliasTable::new(&vec![1.0; cells.len()]).expect("positive weights");
    Ok(Where::Voxels {
        corner: v.center - g.half,
        spacing: g.spacing,
        dims: g.dims,
        cells,
        alias: Arc::new(alias),
    })
}

/// A source spread over an activity map, placed by its patient
/// coordinates relative to the image of `volume` (or centred on `volume`).
/// Returns the placement and a warning when part of the activity lies
/// outside `volume`.
fn activity_map(
    geometry: &Geometry,
    volume: &str,
    map: Option<&VoxelImage>,
    reference: Option<&VoxelImage>,
) -> Result<(Where, Option<String>), String> {
    let Some(map) = map else {
        return Err("the activity map was not read".into());
    };
    let Some(vi) = geometry.index(volume) else {
        return Err(format!("there is no volume called `{volume}`"));
    };
    let v = &geometry.volumes[vi];
    let half = Vec3::new(
        map.dims[0] as f64 * map.spacing.x,
        map.dims[1] as f64 * map.spacing.y,
        map.dims[2] as f64 * map.spacing.z,
    ) * 0.5;
    // centre of the map in the world: the volume centre, shifted by the offset
    // between the two images in the patient frame
    let center = match (reference, &v.grid) {
        (Some(r), Some(_)) => v.center + (map.center - r.center),
        _ => v.center,
    };
    let corner = center - half;
    let negative = map.values.iter().filter(|&&x| x < 0.0).count();
    if negative > 0 {
        return Err(format!(
            "the activity map has {negative} negative voxels; set them to zero first"
        ));
    }
    let mut cells = Vec::new();
    let mut weights = Vec::new();
    let (mut total, mut outside) = (0.0, 0.0);
    let [nx, ny, _] = map.dims;
    for (i, &x) in map.values.iter().enumerate() {
        if x > 0.0 && x.is_finite() {
            let ijk = [i % nx, i / nx % ny, i / (nx * ny)];
            let c = corner
                + Vec3::new(
                    (ijk[0] as f64 + 0.5) * map.spacing.x,
                    (ijk[1] as f64 + 0.5) * map.spacing.y,
                    (ijk[2] as f64 + 0.5) * map.spacing.z,
                );
            total += x as f64;
            if !v.contains(c) {
                outside += x as f64;
            }
            cells.push(i as u32);
            weights.push(x as f64);
        }
    }
    let Some(alias) = AliasTable::new(&weights) else {
        return Err("the activity map has no voxel with activity".into());
    };
    let warn = (outside > 1e-3 * total).then(|| {
        format!(
            "{:.1} % of the activity map lies outside `{volume}`; check that the two images are registered",
            100.0 * outside / total
        )
    });
    Ok((
        Where::Voxels {
            corner,
            spacing: map.spacing,
            dims: map.dims,
            cells,
            alias: Arc::new(alias),
        },
        warn,
    ))
}

/// A material made for a phantom: name, density (g/cm³), mass fractions by Z.
type NewMaterial = (String, f64, Vec<(u32, f64)>);

/// A reference phantom ready for a voxel grid.
struct PhantomGrid {
    dims: [usize; 3],
    spacing: Vec3,
    /// Local material of each voxel.
    cells: Vec<u16>,
    /// Name of each local material.
    materials: Vec<String>,
    /// Each new material.
    specs: Vec<NewMaterial>,
    labels: Vec<u16>,
    organs: Vec<String>,
    groups: Vec<(String, Vec<u16>)>,
}

/// Materials, organs and groups of a reference phantom. Each organ has a
/// medium and a density of its own, so the materials are the distinct
/// (medium, density) pairs; the voxels outside the body (ID 0) are the
/// phantom's air at 0.001205 g/cm³.
fn phantom_grid(ph: &guaraci_data::phantom::Phantom) -> PhantomGrid {
    use guaraci_data::phantom::{organ_key, ORGAN_GROUPS};
    let mut count = [0usize; 256];
    for &i in &ph.ids {
        count[i as usize] += 1;
    }
    let medium = |m: u16| ph.media.iter().find(|x| x.id == m);
    let air = ph
        .media
        .iter()
        .find(|m| m.name.to_ascii_lowercase().starts_with("air"))
        .or_else(|| ph.media.last())
        .expect("phantoms have media");
    let mut materials: Vec<String> = Vec::new();
    let mut specs = Vec::new();
    let mut local = |name: String, density: f64, fr: &Vec<(u32, f64)>| -> u16 {
        match materials.iter().position(|n| *n == name) {
            Some(i) => i as u16,
            None => {
                materials.push(name.clone());
                specs.push((name, density, fr.clone()));
                (materials.len() - 1) as u16
            }
        }
    };
    let mut lut = [0u16; 256];
    let mut organ_of = [NO_ORGAN; 256];
    let mut organs = Vec::new();
    lut[0] = local(format!("{}: {} (outside)", ph.name, air.name), 0.001205, &air.fractions);
    for o in &ph.organs {
        let (Some(m), Some(d)) = (o.medium.and_then(medium), o.density) else {
            continue;
        };
        if count[o.id as usize] == 0 || o.id == 0 {
            continue;
        }
        lut[o.id as usize] = local(format!("{}: {}@{d:.3}", ph.name, m.name), d, &m.fractions);
        organ_of[o.id as usize] = organs.len() as u16;
        organs.push(organ_key(&o.name));
    }
    let groups = ORGAN_GROUPS
        .iter()
        .filter_map(|(g, member)| {
            let m: Vec<u16> = organs
                .iter()
                .enumerate()
                .filter(|(_, k)| member(k))
                .map(|(i, _)| i as u16)
                .collect();
            (!m.is_empty() && !organs.iter().any(|o| o == g)).then(|| (g.to_string(), m))
        })
        .collect();
    PhantomGrid {
        dims: ph.dims,
        spacing: Vec3::new(ph.spacing_mm[0], ph.spacing_mm[1], ph.spacing_mm[2]) * 0.1,
        cells: ph.ids.iter().map(|&i| lut[i as usize]).collect(),
        materials,
        specs,
        labels: ph.ids.iter().map(|&i| organ_of[i as usize]).collect(),
        organs,
        groups,
    }
}

/// The calibration of a CT volume: Schneider et al. (2000) unless the
/// input gives its own curve or materials.
fn calibration(ct: &CtCalibration) -> Calibration {
    let default = Calibration::schneider2000();
    Calibration {
        density: ct.density.clone().unwrap_or(default.density),
        tissues: match &ct.materials {
            Some(list) => list
                .iter()
                .map(|(hu, m)| (*hu, Tissue::Material(m.node.clone())))
                .collect(),
            None => default.tissues,
        },
    }
}

fn solid(s: &Shape) -> Solid {
    match *s {
        Shape::Box { size } => Solid::Box {
            half: Vec3::from_array(size) * 0.5,
        },
        Shape::Sphere { radius } => Solid::Sphere { r: radius },
        Shape::Cylinder { radius, height } => Solid::Cylinder {
            r: radius,
            half_h: height / 2.0,
        },
        Shape::Ellipsoid { semi_axes } => Solid::Ellipsoid {
            a: Vec3::from_array(semi_axes),
        },
        // replaced by the grid's box once the image is read
        Shape::Voxels { .. } | Shape::Phantom { .. } => Solid::Box {
            half: Vec3::new(1e-3, 1e-3, 1e-3),
        },
    }
}

impl Problem {
    pub fn build(
        c: &Config,
        photon: &PhotonData,
        decay: Option<&DecayData>,
        electron: Option<&ElectronData>,
        relaxation: Option<&RelaxationData>,
    ) -> Result<Problem, Vec<Diagnostic>> {
        Problem::build_with(c, photon, decay, electron, relaxation, &VoxelImages::new())
    }

    /// As [`Problem::build`], with the images of the voxelised volumes
    /// (read by the caller: this crate does no I/O), by volume name.
    pub fn build_with(
        c: &Config,
        photon: &PhotonData,
        decay: Option<&DecayData>,
        electron: Option<&ElectronData>,
        relaxation: Option<&RelaxationData>,
        images: &VoxelImages,
    ) -> Result<Problem, Vec<Diagnostic>> {
        let mut errs = Vec::new();
        let mut warnings = Vec::new();
        let electrons_on = c.physics.electrons && electron.is_some();

        // ---- sources first: they decide the energy range of the tables
        let mut sources = Vec::new();
        let mut decay_atoms: Vec<Atom> = Vec::new();
        let mut source_vacancies: Vec<Vec<DecayVacancy>> = Vec::new();
        for s in &c.sources {
            let transport_e = electrons_on && s.beta == BetaMode::Transport;
            let mut vacs: Vec<DecayVacancy> = Vec::new();
            let (label, lines, local, betas, electron_lines) = match &s.emission {
                Emission::Nuclide { id, span } => match decay.and_then(|d| d.get(id)) {
                    Some(n) => {
                        if n.is_stable() {
                            errs.push(Diagnostic::error(format!("{id} is stable: it does not decay")).at(*span));
                        }
                        let members = if s.chain {
                            let (m, notes) = decay_chain(decay.expect("found above"), n);
                            warnings.extend(notes.into_iter().map(|w| Diagnostic::warning(w).at(*span)));
                            m
                        } else {
                            vec![(n, 1.0)]
                        };
                        let transport_a = electrons_on && s.alpha == BetaMode::Transport;
                        let cascade = s.atomic_cascade && transport_e && relaxation.is_some();
                        if s.atomic_cascade && !cascade {
                            errs.push(
                                Diagnostic::error(
                                    "`atomic = cascade` needs electron transport and atomic relaxation data",
                                )
                                .at(*span)
                                .help("use `list = photon_electron`, `fluorescence = on` and `beta = transport`"),
                            );
                        }
                        let make_atom = |z: u32| -> Option<Atom> {
                            let r = relaxation?.get(&z)?;
                            Some(Atom::new(photon.get(&z)?, Some(r)))
                        };
                        let (mut lines, mut local, mut betas, mut elines) = (Vec::new(), 0.0, Vec::new(), Vec::new());
                        for &(m, w) in &members {
                            let positrons = m.betas.iter().any(|b| b.kind == BetaKind::Plus);
                            lines.extend(
                                m.photons
                                    .iter()
                                    // transported positrons create their own annihilation photons;
                                    // with the cascade, the X-rays come from the relaxation
                                    .filter(|l| !(transport_e && positrons && l.kind == PhotonKind::Annihilation))
                                    .filter(|l| !(cascade && l.kind == PhotonKind::XRay))
                                    .map(|l| Line {
                                        energy: l.energy,
                                        intensity: w * l.intensity,
                                        kind: if l.kind == PhotonKind::Annihilation {
                                            LineKind::Annihilation
                                        } else {
                                            LineKind::Single
                                        },
                                    }),
                            );
                            local += w * match s.beta {
                                BetaMode::Off => 0.0,
                                BetaMode::Local => m.mean_electron_energy,
                                BetaMode::Transport if !electrons_on => m.mean_electron_energy,
                                BetaMode::Transport => 0.0,
                            };
                            if transport_e {
                                betas.extend(m.betas.iter().map(|b| {
                                    let positron = b.kind == BetaKind::Plus;
                                    let zd = if positron { m.id.z.saturating_sub(1) } else { m.id.z + 1 };
                                    BetaEmitter {
                                        spectrum: BetaSpectrum::new(b.endpoint, zd, m.id.a, positron, b.forbiddenness),
                                        intensity: w * b.intensity,
                                        positron,
                                    }
                                }));
                                if cascade {
                                    // conversion and Auger electrons come from the vacancies
                                    vacs.extend(decay_vacancies(m, w, &mut decay_atoms, &make_atom));
                                } else {
                                    elines.extend(m.electrons.iter().map(|e| Line {
                                        energy: e.energy,
                                        intensity: w * e.intensity,
                                        kind: LineKind::Single,
                                    }));
                                }
                            }
                            // alphas, and the recoil of the daughter nucleus (deposited on the spot)
                            let mass_ratio = ALPHA_MASS_U / (m.id.a as f64 - 4.0).max(1.0);
                            for a in &m.alphas {
                                let recoil = a.energy * mass_ratio;
                                match s.alpha {
                                    BetaMode::Off => {}
                                    BetaMode::Transport if transport_a => {
                                        elines.push(Line {
                                            energy: a.energy,
                                            intensity: w * a.intensity,
                                            kind: LineKind::Alpha,
                                        });
                                        local += w * a.intensity * recoil;
                                    }
                                    _ => local += w * a.intensity * (a.energy + recoil),
                                }
                            }
                        }
                        let label = if members.len() > 1 {
                            format!("{id} + {} daughters in equilibrium", members.len() - 1)
                        } else {
                            id.to_string()
                        };
                        (label, lines, local, betas, elines)
                    }
                    None => {
                        errs.push(nuclide_missing(*id, *span, decay.is_some()));
                        continue;
                    }
                },
                Emission::Lines { particle, lines: ls } => {
                    let kind = match particle {
                        SourceParticle::Positron => LineKind::Positron,
                        SourceParticle::Alpha => LineKind::Alpha,
                        _ => LineKind::Single,
                    };
                    let lines: Vec<Line> = ls
                        .iter()
                        .map(|&(e, i)| Line {
                            energy: e,
                            intensity: i,
                            kind,
                        })
                        .collect();
                    let label = format!("{} lines", particle.name());
                    if *particle == SourceParticle::Photon {
                        (label, lines, 0.0, vec![], vec![])
                    } else if electrons_on {
                        (label, vec![], 0.0, vec![], lines)
                    } else if *particle == SourceParticle::Alpha {
                        // without charged-particle transport alphas deposit
                        // their energy where they are emitted
                        let local = lines.iter().map(|l| l.energy * l.intensity).sum();
                        (label, vec![], local, vec![], vec![])
                    } else {
                        errs.push(
                            Diagnostic::error(format!(
                                "{} emits {}s, but electron transport is off",
                                s.name,
                                particle.name()
                            ))
                            .at(s.span)
                            .help("use `list = photon_electron` in [physics], or a photon source"),
                        );
                        continue;
                    }
                }
            };
            sources.push((s, label, lines, local, betas, electron_lines));
            source_vacancies.push(vacs);
        }
        let max_energy = sources
            .iter()
            .flat_map(|(_, _, l, _, b, el)| {
                l.iter()
                    .map(|x| x.energy)
                    .chain(
                        b.iter()
                            .map(|x: &BetaEmitter| *x.spectrum.energies.last().unwrap_or(&0.0)),
                    )
                    .chain(el.iter().map(|x| x.energy))
            })
            .fold(0.0f64, f64::max)
            .max(0.02);
        let emin = c.physics.photon_cut.clamp(1e-6, 1e-3);
        let grid = Grid::new(emin * 0.999, max_energy * 1.01, 1000);

        // ---- elements and materials
        let processes = Processes {
            photoelectric: c.physics.photoelectric,
            compton: c.physics.compton.is_some(),
            compton_sf: matches!(
                c.physics.compton,
                Some(guaraci_input::config::ComptonModel::KleinNishinaSf)
            ),
            rayleigh: c.physics.rayleigh,
            pair: c.physics.pair,
        };
        let mut used_materials: Vec<&str> = vec![c.world.material.node.as_str()];
        for v in &c.volumes {
            let names: Vec<&str> = match &v.shape {
                Shape::Voxels { materials, .. } => materials.iter().map(|m| m.1.node.as_str()).collect(),
                Shape::Phantom { .. } => Vec::new(),
                _ => vec![v.material.node.as_str()],
            };
            for name in names {
                if !used_materials.contains(&name) {
                    used_materials.push(name);
                }
            }
        }
        // (name, density, mass fractions by Z, mean excitation energy in eV, where)
        type Spec = (String, f64, Vec<(u32, f64)>, Option<f64>, Option<Span>);
        let mut specs: Vec<Spec> = Vec::new();
        for name in &used_materials {
            let m = c.material(name).expect("checked by the config");
            if let Some(fracs) = composition(m, photon, &mut errs) {
                specs.push((
                    name.to_string(),
                    m.density,
                    fracs,
                    m.mean_excitation.map(|e| e * 1e6),
                    Some(m.name.span),
                ));
            }
        }
        // CT images: one material per tissue and density bin
        let mut ct_cells: BTreeMap<String, (Vec<u16>, Vec<String>)> = BTreeMap::new();
        for v in &c.volumes {
            let Shape::Voxels {
                kind: VoxelKind::Ct,
                ct,
                image,
                ..
            } = &v.shape
            else {
                continue;
            };
            let Some(img) = images.get(&v.name.node) else {
                errs.push(
                    Diagnostic::error(format!("the image of volume `{}` was not read", v.name.node)).at(v.name.span),
                );
                continue;
            };
            let cal = calibration(ct);
            let (lo, hi) = cal.range();
            let mut by_value: HashMap<u32, u16> = HashMap::new();
            let mut names: Vec<String> = Vec::new();
            let mut outside = 0usize;
            let mut cells = Vec::with_capacity(img.values.len());
            for &hu in &img.values {
                let local = *by_value.entry(hu.to_bits()).or_insert_with(|| {
                    let h = hu as f64;
                    let t = cal.tissue(h);
                    let rho = binned_density(cal.density(h), ct.density_step);
                    let name = format!("{}@{:.4}", cal.tissues[t].1.name(), rho);
                    let idx = names.iter().position(|n| *n == name).unwrap_or_else(|| {
                        names.push(name.clone());
                        if !specs.iter().any(|sp| sp.0 == name) {
                            match &cal.tissues[t].1 {
                                Tissue::Builtin { fractions, .. } => {
                                    specs.push((name, rho, fractions.clone(), None, None));
                                }
                                Tissue::Material(base) => {
                                    let m = c.material(base).expect("checked by the config");
                                    if let Some(fracs) = composition(m, photon, &mut errs) {
                                        specs.push((name, rho, fracs, m.mean_excitation.map(|e| e * 1e6), None));
                                    }
                                }
                            }
                        }
                        names.len() - 1
                    });
                    idx.min(u16::MAX as usize) as u16
                });
                if (hu as f64) < lo || (hu as f64) > hi {
                    outside += 1;
                }
                cells.push(local);
            }
            if names.len() >= u16::MAX as usize {
                errs.push(
                    Diagnostic::error(format!(
                        "the CT image of volume `{}` needs too many materials",
                        v.name.node
                    ))
                    .at(image.span)
                    .help("use a larger `density_step`"),
                );
                continue;
            }
            if outside > 0 {
                let pct = 100.0 * outside as f64 / cells.len() as f64;
                warnings.push(
                    Diagnostic::warning(format!(
                        "{outside} voxels ({pct:.2} %) of `{}` are outside the calibration ({lo} to {hi} HU); \
                         they take the density at the end of the curve",
                        v.name.node
                    ))
                    .at(image.span),
                );
            }
            ct_cells.insert(v.name.node.clone(), (cells, names));
        }
        // reference phantoms: one material per medium and organ density
        let mut phantom_grids: BTreeMap<String, PhantomGrid> = BTreeMap::new();
        for v in &c.volumes {
            let Shape::Phantom { name, .. } = &v.shape else {
                continue;
            };
            let Some(ph) = images.get(&v.name.node).and_then(|im| im.phantom.clone()) else {
                errs.push(Diagnostic::error(format!("the phantom `{}` was not read", name.node)).at(name.span));
                continue;
            };
            let pg = phantom_grid(&ph);
            for (mname, density, fractions) in &pg.specs {
                if !specs.iter().any(|sp| sp.0 == *mname) {
                    specs.push((mname.clone(), *density, fractions.clone(), None, None));
                }
            }
            phantom_grids.insert(v.name.node.clone(), pg);
        }
        let mut element_z: Vec<u32> = Vec::new();
        let mut materials = Vec::new();
        let mut mean_excitation: Vec<Option<f64>> = Vec::new();
        let mut comps_all = Vec::new();
        for (name, density, fracs, i_override, span) in specs {
            let mut comps = Vec::new();
            for (z, w) in fracs {
                let Some(el) = photon.get(&z) else {
                    let mut d = Diagnostic::error(format!("the photon data has no element {} (Z = {z})", symbol(z)));
                    if let Some(sp) = span {
                        d = d.at(sp);
                    }
                    errs.push(d);
                    continue;
                };
                let idx = element_z.iter().position(|&e| e == z).unwrap_or_else(|| {
                    element_z.push(z);
                    element_z.len() - 1
                });
                comps.push(Component {
                    element: idx,
                    z,
                    mass_fraction: w,
                    atom_density: density * w * AVOGADRO / el.atomic_mass,
                });
            }
            mean_excitation.push(i_override);
            comps_all.push((name, density, comps));
        }
        let element_data: Vec<&guaraci_data::ElementPhoton> = element_z.iter().map(|z| &photon[z]).collect();
        for (name, density, comps) in comps_all {
            materials.push(Material::new(name, density, comps, &element_data, &grid, processes));
        }
        let elements: Vec<ElementSampling> = element_data.iter().map(|e| ElementSampling::new(e)).collect();
        let fluorescence = c.physics.fluorescence && relaxation.is_some();
        let atoms: Vec<Atom> = element_data
            .iter()
            .map(|e| Atom::new(e, relaxation.and_then(|r| r.get(&e.z))))
            .collect();

        // ---- electron tables
        let electron_cut = c.physics.electron_cut;
        let egrid = Grid::new(electron_cut * 0.999, max_energy.max(electron_cut * 2.0) * 1.01, 200);
        let mut emats: Vec<ElectronMaterial> = Vec::new();
        if electrons_on {
            let edata = electron.expect("checked");
            // materials of one composition at several densities (CT images)
            // share the density-independent work
            // (composition: Z and mass fraction bits, mean excitation bits, table)
            type Template = (Vec<(u32, u64)>, Option<u64>, usize);
            let mut templates: Vec<Template> = Vec::new();
            for (mi, m) in materials.iter().enumerate() {
                let key: Vec<(u32, u64)> = m.components.iter().map(|c| (c.z, c.mass_fraction.to_bits())).collect();
                let ikey = mean_excitation[mi].map(f64::to_bits);
                if let Some(em) = templates
                    .iter()
                    .filter(|t| t.0 == key && t.1 == ikey)
                    .find_map(|t| emats[t.2].with_density(&egrid, m.density))
                {
                    emats.push(em);
                    continue;
                }
                templates.push((key, ikey, emats.len()));
                let mut comps = Vec::new();
                for comp in &m.components {
                    match edata.get(&comp.z) {
                        Some(el) => comps.push((
                            comp.z,
                            comp.mass_fraction,
                            photon[&comp.z].atomic_mass,
                            comp.atom_density,
                            el,
                        )),
                        None => errs.push(Diagnostic::error(format!(
                            "the electron data has no element {} (Z = {})",
                            symbol(comp.z),
                            comp.z
                        ))),
                    }
                }
                let i_override = mean_excitation[mi];
                // δ-rays above the electron cut-off, bremsstrahlung photons above the photon cut-off
                let brem_cut = c.physics.photon_cut.max(1e-3);
                emats.push(ElectronMaterial::new(
                    &egrid,
                    m.density,
                    &comps,
                    i_override,
                    electron_cut,
                    brem_cut,
                ));
            }
        }
        // ---- alpha tables (only with alpha sources)
        let alpha_cut = c.physics.alpha_cut;
        let max_alpha = sources
            .iter()
            .flat_map(|(_, _, _, _, _, el)| el.iter().filter(|l| l.kind == LineKind::Alpha).map(|l| l.energy))
            .fold(0.0f64, f64::max);
        let agrid = Grid::new(alpha_cut * 0.999, max_alpha.max(alpha_cut * 2.0) * 1.01, 200);
        let mut amats = Vec::new();
        if max_alpha > 0.0 {
            for (mi, m) in materials.iter().enumerate() {
                let comps: Vec<_> = m
                    .components
                    .iter()
                    .map(|comp| {
                        (
                            comp.z,
                            comp.mass_fraction,
                            photon[&comp.z].atomic_mass,
                            comp.atom_density,
                        )
                    })
                    .collect();
                let i_override = mean_excitation[mi];
                amats.push(AlphaMaterial::new(&agrid, m.density, &comps, i_override, electron_cut));
            }
        }
        let relax_cut = if electrons_on {
            c.physics.photon_cut.min(electron_cut)
        } else {
            c.physics.photon_cut
        }
        .max(1e-6);
        let mut impact = Vec::new();
        if electrons_on && fluorescence && c.physics.electron_impact_ionisation {
            let edata = electron.expect("checked");
            for m in &materials {
                let comps: Vec<_> = m
                    .components
                    .iter()
                    .filter_map(|comp| edata.get(&comp.z).map(|el| (comp.element, comp.atom_density, el)))
                    .collect();
                impact.push(ImpactIonisation::new(&egrid, &atoms, &comps, relax_cut));
            }
        }
        let mat_index = |name: &str| materials.iter().position(|m: &Material| m.name == name).unwrap_or(0);

        // ---- geometry
        let mut volumes = vec![Volume {
            name: "world".into(),
            solid: Solid::Box {
                half: Vec3::from_array(c.world.size) * 0.5,
            },
            center: Vec3::ZERO,
            material: mat_index(&c.world.material.node),
            parent: None,
            children: vec![],
            grid: None,
        }];
        // add volumes parents-first
        let mut pending: Vec<&guaraci_input::config::Volume> = c.volumes.iter().collect();
        while !pending.is_empty() {
            let before = pending.len();
            pending.retain(|v| {
                let parent = v.parent.as_ref().map(|p| p.node.as_str()).unwrap_or("world");
                let Some(pi) = (if parent == "world" {
                    Some(0)
                } else {
                    volumes.iter().position(|x| x.name == parent)
                }) else {
                    return true;
                };
                let center = volumes[pi].center + Vec3::from_array(v.center);
                let grid = match &v.shape {
                    Shape::Voxels {
                        kind: VoxelKind::Labels,
                        materials: labels,
                        organs,
                        ..
                    } => match voxel_grid(&v.name, labels, organs, images.get(&v.name.node), &mat_index) {
                        Ok(g) => Some(Arc::new(g)),
                        Err(d) => {
                            errs.push(*d);
                            None
                        }
                    },
                    Shape::Phantom { .. } => phantom_grids.remove(&v.name.node).map(|pg| {
                        let mats = pg.materials.iter().map(|n| mat_index(n)).collect();
                        Arc::new(
                            VoxelGrid::new(pg.dims, pg.spacing, pg.cells, mats)
                                .with_organs(pg.labels, pg.organs)
                                .with_groups(pg.groups),
                        )
                    }),
                    Shape::Voxels {
                        kind: VoxelKind::Ct, ..
                    } => match (ct_cells.remove(&v.name.node), images.get(&v.name.node)) {
                        (Some((cells, names)), Some(img)) => {
                            let mats = names.iter().map(|n| mat_index(n)).collect();
                            Some(Arc::new(VoxelGrid::new(img.dims, img.spacing, cells, mats)))
                        }
                        _ => None,
                    },
                    _ => None,
                };
                let solid = match &grid {
                    Some(g) => Solid::Box { half: g.half },
                    None => solid(&v.shape),
                };
                volumes.push(Volume {
                    name: v.name.node.clone(),
                    solid,
                    center,
                    material: mat_index(&v.material.node),
                    parent: Some(pi),
                    children: vec![],
                    grid,
                });
                let id = volumes.len() - 1;
                volumes[pi].children.push(id);
                false
            });
            if pending.len() == before {
                break; // cycles are reported by the config
            }
        }
        let geometry = Geometry { volumes };
        let majorants = majorants(&geometry, &materials, &grid);
        for (i, msg) in geometry.check_overlaps(5000) {
            let span = c.volume(&geometry.volumes[i].name).map(|v| v.name.span);
            let mut d = Diagnostic::error(msg)
                .help("move or resize the volume; daughters must lie inside their parent and must not overlap");
            if let Some(s) = span {
                d = d.at(s);
            }
            errs.push(d);
        }

        // ---- sources: placement and weights
        // a cumulated activity counts as an activity and a duration
        let all_activity = c.sources.iter().all(|s| s.activity.is_some() || s.decays.is_some());
        let any_activity = c.sources.iter().any(|s| s.activity.is_some() || s.decays.is_some());
        let all_duration = c.sources.iter().all(|s| s.duration.is_some() || s.decays.is_some());
        if any_activity && !all_activity {
            for s in c.sources.iter().filter(|s| s.activity.is_none() && s.decays.is_none()) {
                errs.push(
                    Diagnostic::error("some sources have `activity` and this one does not")
                        .at(s.span)
                        .help("give an activity to every source, or to none (results per decay)"),
                );
            }
        }
        let mut out_sources = Vec::new();
        for ((s, label, lines, local, betas, electron_lines), vacancies) in sources.into_iter().zip(source_vacancies) {
            let place = match &s.placement {
                Placement::Point(p) => {
                    let p = Vec3::from_array(*p);
                    if geometry.locate(p).is_none() {
                        errs.push(Diagnostic::error("the source position is outside the world").at(s.span));
                    }
                    Where::Point(p)
                }
                Placement::Map { volume, .. } => {
                    match activity_map(
                        &geometry,
                        &volume.node,
                        images.get(&activity_map_key(&s.name)),
                        images.get(&volume.node),
                    ) {
                        Ok((w, warn)) => {
                            if let Some(msg) = warn {
                                warnings.push(Diagnostic::warning(msg).at(s.span));
                            }
                            w
                        }
                        Err(msg) => {
                            errs.push(Diagnostic::error(msg).at(s.span));
                            continue;
                        }
                    }
                }
                Placement::In(v) if geometry.index(&v.node).is_none() => match organ_source(&geometry, &v.node) {
                    Ok(w) => w,
                    Err(msg) => {
                        errs.push(Diagnostic::error(msg).at(v.span));
                        continue;
                    }
                },
                Placement::In(v) => match geometry.index(&v.node) {
                    Some(i) => {
                        if geometry.region_volume(i) <= 1e-12 * geometry.volumes[i].solid.volume() {
                            errs.push(
                                Diagnostic::error(format!(
                                    "`{}` is completely filled by its daughters; the source has no room",
                                    v.node
                                ))
                                .at(v.span),
                            );
                        }
                        Where::Region { volume: i }
                    }
                    None => continue,
                },
            };
            let weight = match (s.activity, s.duration, s.decays) {
                (_, _, Some(d)) => d,
                (Some(a), Some(t), _) if all_duration => a * t,
                (Some(a), _, _) => a,
                _ => 1.0,
            };
            out_sources.push(Source {
                name: s.name.clone(),
                label,
                lines,
                betas,
                electron_lines,
                local_energy: local,
                vacancies,
                place,
                direction: s.direction.map(Vec3::from_array),
                weight,
            });
        }
        let wsum: f64 = out_sources.iter().map(|s| s.weight).sum();
        let mut acc = 0.0;
        let source_cdf = out_sources
            .iter()
            .map(|s| {
                acc += s.weight / wsum;
                acc
            })
            .collect();
        if all_activity && !all_duration && c.sources.iter().any(|s| s.decays.is_some()) {
            for s in c.sources.iter().filter(|s| s.decays.is_none() && s.duration.is_none()) {
                errs.push(
                    Diagnostic::error("other sources have a cumulated activity and this one has no duration")
                        .at(s.span)
                        .help("give `duration` with `activity`, or `cumulated_activity`"),
                );
            }
        }
        let normalization = if all_activity && all_duration {
            Normalization::Total { decays: wsum }
        } else if all_activity {
            Normalization::PerSecond { activity: wsum }
        } else {
            Normalization::PerDecay
        };

        // ---- probes
        let nvol = geometry.volumes.len();
        let mut probes = Vec::new();
        let mut volume_slots = vec![Vec::new(); nvol];
        let mut spectrum_slots = vec![Vec::new(); nvol];
        let mut pulse_slots = vec![Vec::new(); nvol];
        let mut organ_slots = vec![Vec::new(); nvol];
        let mut dvh_grids: Vec<(usize, &Spanned<String>)> = Vec::new();
        let mut dvh_organs: Vec<Option<Vec<Spanned<String>>>> = Vec::new();
        for p in &c.probes {
            let pi = probes.len();
            match &p.kind {
                ProbeKind::DoseGrid { region, voxel: None } => {
                    // on the voxels of a voxelised volume
                    let Some(v) = geometry.index(&region.node) else {
                        continue;
                    };
                    let vol = &geometry.volumes[v];
                    let Some(g) = &vol.grid else {
                        errs.push(Diagnostic::error(format!("probe `{}` needs `voxel`", p.name.node)).at(p.name.span));
                        continue;
                    };
                    let vvol = g.voxel_volume();
                    let mass_kg = g
                        .cells
                        .iter()
                        .map(|&c| materials[g.materials[c as usize]].density * vvol * 1e-3)
                        .collect();
                    // world → patient frame of the image
                    let frame_shift = images
                        .get(&region.node)
                        .map(|im| im.center - vol.center)
                        .unwrap_or(Vec3::ZERO);
                    probes.push(Probe::DoseGrid {
                        name: p.name.node.clone(),
                        output: p.output.clone(),
                        origin: vol.center - g.half,
                        spacing: g.spacing,
                        dims: g.dims,
                        mass_kg,
                        frame_shift,
                    });
                }
                ProbeKind::OrganDose { region, organs, saf } => {
                    let Some(v) = geometry.index(&region.node) else {
                        continue;
                    };
                    let Some(g) = geometry.volumes[v].grid.as_ref().filter(|g| !g.organs.is_empty()) else {
                        errs.push(Diagnostic::error(format!("`{}` has no organs", region.node)).at(region.span));
                        continue;
                    };
                    let list = organ_entries(g, organs.as_deref(), &region.node, &mut errs);
                    let marrow = list.iter().any(|(_, members)| {
                        members.iter().any(|&o| {
                            let k = &g.organs[o as usize];
                            k.ends_with("_spongiosa") || k.ends_with("_medullary_cavity")
                        })
                    });
                    if marrow {
                        warnings.push(
                            Diagnostic::warning(format!(
                                "probe `{}`: the dose to spongiosa and medullary cavities is not the dose to the red \
                                 bone marrow or the endosteum (the skeletal response functions of ICRP Publication \
                                 116 are not applied)",
                                p.name.node
                            ))
                            .at(p.name.span),
                        );
                    }
                    let mut cell_of = vec![Vec::new(); g.organs.len()];
                    for (k, (_, members)) in list.iter().enumerate() {
                        for &o in members {
                            cell_of[o as usize].push(k);
                        }
                    }
                    let labels = g.labels.as_ref().expect("organs come with labels");
                    let mut mass_kg = vec![0.0; list.len()];
                    let mut voxels = vec![0usize; list.len()];
                    let vvol = g.voxel_volume();
                    for (i, &l) in labels.iter().enumerate() {
                        if l == NO_ORGAN {
                            continue;
                        }
                        let m = materials[g.materials[g.cells[i] as usize]].density * vvol * 1e-3;
                        for &k in &cell_of[l as usize] {
                            mass_kg[k] += m;
                            voxels[k] += 1;
                        }
                    }
                    organ_slots[v].push(pi);
                    probes.push(Probe::OrganDose {
                        name: p.name.node.clone(),
                        output: p.output.clone(),
                        volume: v,
                        organs: list,
                        cell_of,
                        mass_kg,
                        voxels,
                        saf: *saf,
                    });
                }
                ProbeKind::Dvh { grid, organs, bins } => {
                    // the grid and its volume are resolved once every probe exists
                    dvh_grids.push((pi, grid));
                    probes.push(Probe::Dvh {
                        name: p.name.node.clone(),
                        output: p.output.clone(),
                        grid: usize::MAX,
                        volume: usize::MAX,
                        organs: Vec::new(),
                        bins: *bins,
                    });
                    // organ names are checked below, with the grid's volume
                    dvh_organs.push(organs.clone());
                }
                ProbeKind::DoseGrid {
                    region,
                    voxel: Some(voxel),
                } => {
                    let Some(v) = geometry.index(&region.node) else {
                        continue;
                    };
                    let vol = &geometry.volumes[v];
                    let half = vol.solid.half_extent();
                    let spacing = Vec3::from_array(*voxel);
                    // ceil with a relative tolerance: 2.2 / 0.1 = 22.000000000000004, or a
                    // voxel written with 6 digits (0.005597 for 0.0055967), must not add
                    // an almost empty voxel, which would shift the grid by half a voxel
                    let count = |len: f64, step: f64| (((len / step) * (1.0 - 1e-4)).ceil() as usize).max(1);
                    let dims = [
                        count(2.0 * half.x, spacing.x),
                        count(2.0 * half.y, spacing.y),
                        count(2.0 * half.z, spacing.z),
                    ];
                    let n = dims[0] * dims[1] * dims[2];
                    if n > 200_000_000 {
                        errs.push(
                            Diagnostic::error(format!("probe `{}` would have {n} voxels", p.name.node))
                                .at(p.name.span)
                                .help("use larger voxels"),
                        );
                        continue;
                    }
                    let size = Vec3::new(
                        dims[0] as f64 * spacing.x,
                        dims[1] as f64 * spacing.y,
                        dims[2] as f64 * spacing.z,
                    );
                    let origin = vol.center - size * 0.5;
                    let vvol = spacing.x * spacing.y * spacing.z;
                    // Mass of each voxel from the mean density at SUB³ points, so that
                    // voxels cut by a boundary get the mass they really contain.
                    const SUB: usize = 3;
                    let mut mass_kg = vec![0.0; n];
                    for k in 0..dims[2] {
                        for j in 0..dims[1] {
                            for i in 0..dims[0] {
                                let corner = origin
                                    + Vec3::new(i as f64 * spacing.x, j as f64 * spacing.y, k as f64 * spacing.z);
                                let mut rho = 0.0;
                                for (a, b, cc) in
                                    (0..SUB * SUB * SUB).map(|q| (q % SUB, q / SUB % SUB, q / (SUB * SUB)))
                                {
                                    let f = |x: usize| (x as f64 + 0.5) / SUB as f64;
                                    let pt = corner + Vec3::new(f(a) * spacing.x, f(b) * spacing.y, f(cc) * spacing.z);
                                    rho += geometry
                                        .locate(pt)
                                        .map(|v| materials[geometry.material(v, pt)].density)
                                        .unwrap_or(0.0);
                                }
                                mass_kg[i + dims[0] * (j + dims[1] * k)] = rho / (SUB * SUB * SUB) as f64 * vvol * 1e-3;
                            }
                        }
                    }
                    probes.push(Probe::DoseGrid {
                        name: p.name.node.clone(),
                        output: p.output.clone(),
                        origin,
                        spacing,
                        dims,
                        mass_kg,
                        frame_shift: Vec3::ZERO,
                    });
                }
                ProbeKind::VolumeDose { volumes } => {
                    let mut ids = Vec::new();
                    let mut mass = Vec::new();
                    for v in volumes {
                        let Some(i) = geometry.index(&v.node) else { continue };
                        volume_slots[i].push((pi, ids.len()));
                        ids.push(i);
                        mass.push(geometry.region_mass(i, |m| materials[m].density) * 1e-3);
                    }
                    probes.push(Probe::VolumeDose {
                        name: p.name.node.clone(),
                        output: p.output.clone(),
                        volumes: ids,
                        mass_kg: mass,
                    });
                }
                ProbeKind::Spectrum { region, emax, bins } => {
                    let Some(v) = geometry.index(&region.node) else {
                        continue;
                    };
                    spectrum_slots[v].push(pi);
                    probes.push(Probe::Spectrum {
                        name: p.name.node.clone(),
                        output: p.output.clone(),
                        region: v,
                        emax: *emax,
                        bins: *bins,
                        volume_cm3: geometry.region_volume(v),
                    });
                }
                ProbeKind::PulseHeight { volumes, emax, bins } => {
                    let mut ids = Vec::new();
                    for v in volumes {
                        let Some(i) = geometry.index(&v.node) else { continue };
                        if !ids.contains(&i) {
                            pulse_slots[i].push(pi);
                            ids.push(i);
                        }
                    }
                    probes.push(Probe::PulseHeight {
                        name: p.name.node.clone(),
                        output: p.output.clone(),
                        volumes: ids,
                        emax: *emax,
                        bins: *bins,
                    });
                }
            }
        }

        // DVHs: their dose grid, its volume and the organs
        for ((pi, grid), organs) in dvh_grids.into_iter().zip(dvh_organs) {
            let found = probes.iter().position(|q| q.name() == grid.node);
            let target = found.and_then(|gi| match &probes[gi] {
                Probe::DoseGrid { origin, dims, .. } => geometry
                    .volumes
                    .iter()
                    .position(|v| {
                        v.grid
                            .as_ref()
                            .is_some_and(|g| g.dims == *dims && (v.center - g.half - *origin).norm() < 1e-9)
                    })
                    .map(|v| (gi, v)),
                _ => None,
            });
            let Some((gi, v)) = target else {
                errs.push(
                    Diagnostic::error(format!("`{}` is not a dose grid on the voxels of a volume", grid.node))
                        .at(grid.span),
                );
                continue;
            };
            let g = geometry.volumes[v].grid.as_ref().unwrap();
            let list = organ_entries(g, organs.as_deref(), &geometry.volumes[v].name, &mut errs);
            if let Probe::Dvh {
                grid, volume, organs, ..
            } = &mut probes[pi]
            {
                *grid = gi;
                *volume = v;
                *organs = list;
            }
        }

        if !errs.is_empty() {
            return Err(errs);
        }
        let has_pulse_height = probes.iter().any(|p| matches!(p, Probe::PulseHeight { .. }));
        Ok(Problem {
            geometry,
            grid,
            materials,
            elements,
            sources: out_sources,
            source_cdf,
            probes,
            normalization,
            photon_cut: c.physics.photon_cut.max(1e-6),
            compton_sf: processes.compton_sf,
            volume_slots,
            organ_slots,
            spectrum_slots,
            has_pulse_height,
            pulse_slots,
            max_energy,
            electrons: electrons_on,
            electron_cut,
            egrid,
            emats,
            atoms,
            fluorescence,
            impact,
            relax_cut,
            straggling: c.physics.straggling,
            alpha_cut,
            agrid,
            amats,
            majorants,
            warnings,
            decay_atoms,
        })
    }

    /// Fill volume `v` with a voxel grid: its solid becomes the grid's box.
    /// The grid's materials index `self.materials`. Probe masses computed
    /// before the call are not updated.
    pub fn set_voxels(&mut self, v: usize, grid: VoxelGrid) {
        let vol = &mut self.geometry.volumes[v];
        vol.solid = Solid::Box { half: grid.half };
        vol.material = grid.materials[grid.cells[0] as usize];
        vol.grid = Some(Arc::new(grid));
        self.majorants = majorants(&self.geometry, &self.materials, &self.grid);
    }

    /// Mean photon energy emitted per decay, averaged over sources (MeV).
    pub fn mean_emitted_photon_energy(&self) -> f64 {
        let wsum: f64 = self.sources.iter().map(|s| s.weight).sum();
        self.sources
            .iter()
            .map(|s| s.weight / wsum * s.lines.iter().map(|l| l.energy * l.intensity).sum::<f64>())
            .sum()
    }
}

/// Per volume, for voxelised volumes: the largest μ of the materials of the
/// grid at each energy point. With linear interpolation between the points,
/// the interpolated maximum bounds every interpolated μ.
fn majorants(geometry: &Geometry, materials: &[Material], grid: &Grid) -> Vec<Option<Vec<f64>>> {
    geometry
        .volumes
        .iter()
        .map(|v| {
            v.grid.as_ref().map(|g| {
                let used = g.used_materials();
                (0..grid.energies.len())
                    .map(|i| used.iter().map(|&m| materials[m].mu_total[i]).fold(0.0, f64::max))
                    .collect()
            })
        })
        .collect()
}

fn nuclide_missing(id: NuclideId, span: Span, have_data: bool) -> Diagnostic {
    if have_data {
        Diagnostic::error(format!("{id} is not in the decay data"))
            .at(span)
            .help("check the mass number, or `guaraci info nuclide <name>`")
    } else {
        Diagnostic::error("decay data is not available").at(span)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formulas() {
        assert_eq!(parse_formula("H2O").unwrap(), vec![(1, 2.0), (8, 1.0)]);
        assert_eq!(parse_formula("Ca(OH)2").unwrap(), vec![(1, 2.0), (8, 2.0), (20, 1.0)]);
        assert_eq!(parse_formula("C3H6O").unwrap(), vec![(1, 6.0), (6, 3.0), (8, 1.0)]);
        assert!(parse_formula("H2X").is_err());
        assert!(parse_formula("Ca(OH").is_err());
        assert_eq!(element_of("C-14"), Some(6));
        assert_eq!(element_of("C14"), Some(6));
        assert_eq!(element_of("Ca"), Some(20));
        assert_eq!(element_of("Xx"), None);
    }
}
