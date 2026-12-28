//! The history loop: sample a decay, follow every photon, score the probes.

use crate::alpha::{self, delta_cos};
use crate::atom::{Atom, Emitted};
use crate::electron::{
    brem_photon_direction, compton_electron_direction, delta_directions, sample_annihilation, sample_delta_energy,
    sample_multiple_scattering, sample_sauter, sample_soft_loss, sample_soft_scattering,
};
use crate::geometry::PUSH;
use crate::physics::{interact, lerp, Interaction, ELECTRON_MASS};
use crate::problem::{LineKind, Probe, Problem, Source, Where};
use crate::rng::Rng;
use crate::vec3::Vec3;
use crate::voxel::NO_ORGAN;

/// Accumulated scores (energies in MeV, track lengths in cm), per simulated decay sum.
#[derive(Debug, Clone)]
pub struct Tally {
    /// One array per probe.
    pub cells: Vec<Vec<f64>>,
    /// Energy deposited anywhere in the world.
    pub deposited: f64,
    /// Energy carried out of the world (all particles).
    pub escaped: f64,
    /// Energy and number of particles leaving the world, by kind
    /// (photon, electron, positron, alpha).
    pub escaped_energy: [f64; 4],
    pub escaped_count: [u64; 4],
    /// Energy emitted (photons + local electrons).
    pub emitted: f64,
    pub histories: u64,
    pub photons: u64,
    /// Energy deposited in the current history, per probe (pulse-height
    /// probes only; scratch space, not part of the results).
    event: Vec<f64>,
}

impl Tally {
    pub fn new(p: &Problem) -> Tally {
        Tally {
            cells: p.probes.iter().map(|pr| vec![0.0; pr.cells()]).collect(),
            deposited: 0.0,
            escaped: 0.0,
            escaped_energy: [0.0; 4],
            escaped_count: [0; 4],
            emitted: 0.0,
            histories: 0,
            photons: 0,
            event: vec![0.0; p.probes.len()],
        }
    }

    pub fn add(&mut self, o: &Tally) {
        for (a, b) in self.cells.iter_mut().zip(&o.cells) {
            for (x, y) in a.iter_mut().zip(b) {
                *x += y;
            }
        }
        self.deposited += o.deposited;
        self.escaped += o.escaped;
        for k in 0..4 {
            self.escaped_energy[k] += o.escaped_energy[k];
            self.escaped_count[k] += o.escaped_count[k];
        }
        self.emitted += o.emitted;
        self.histories += o.histories;
        self.photons += o.photons;
    }

    pub fn clear(&mut self) {
        for c in &mut self.cells {
            c.iter_mut().for_each(|x| *x = 0.0);
        }
        self.deposited = 0.0;
        self.escaped = 0.0;
        self.escaped_energy = [0.0; 4];
        self.escaped_count = [0; 4];
        self.emitted = 0.0;
        self.histories = 0;
        self.photons = 0;
    }

    #[inline]
    fn escape(&mut self, kind: Kind, e: f64) {
        let k = kind as usize;
        self.escaped += e;
        self.escaped_energy[k] += e;
        self.escaped_count[k] += 1;
    }

    #[inline]
    fn deposit(&mut self, p: &Problem, pos: Vec3, vol: usize, e: f64) {
        if e <= 0.0 {
            return;
        }
        self.deposited += e;
        for &pi in &p.pulse_slots[vol] {
            self.event[pi] += e;
        }
        for &(pi, cell) in &p.volume_slots[vol] {
            self.cells[pi][cell] += e;
        }
        if !p.organ_slots[vol].is_empty() {
            let v = &p.geometry.volumes[vol];
            if let Some(labels) = v.grid.as_ref().and_then(|g| g.labels.as_ref().map(|l| (g, l))) {
                let (g, labels) = labels;
                let l = labels[g.index(v.local(pos))];
                if l != NO_ORGAN {
                    for &pi in &p.organ_slots[vol] {
                        if let Probe::OrganDose { cell_of, .. } = &p.probes[pi] {
                            let c = cell_of[l as usize];
                            if c != usize::MAX {
                                self.cells[pi][c] += e;
                            }
                        }
                    }
                }
            }
        }
        for (pi, probe) in p.probes.iter().enumerate() {
            if let Probe::DoseGrid {
                origin, spacing, dims, ..
            } = probe
            {
                let r = (pos - *origin).div_elem(*spacing);
                if r.x >= 0.0 && r.y >= 0.0 && r.z >= 0.0 {
                    let (i, j, k) = (r.x as usize, r.y as usize, r.z as usize);
                    if i < dims[0] && j < dims[1] && k < dims[2] {
                        self.cells[pi][i + dims[0] * (j + dims[1] * k)] += e;
                    }
                }
            }
        }
    }

    /// Score the pulse-height probes at the end of a history.
    fn end_history(&mut self, p: &Problem) {
        for (pi, probe) in p.probes.iter().enumerate() {
            if let Probe::PulseHeight { emax, bins, .. } = probe {
                let e = std::mem::take(&mut self.event[pi]);
                let cell = if e < PULSE_ZERO {
                    *bins
                } else {
                    let b = (e / emax * *bins as f64) as usize;
                    if b < *bins {
                        b
                    } else {
                        bins + 1
                    }
                };
                self.cells[pi][cell] += 1.0;
            }
        }
    }

    #[inline]
    fn track(&mut self, p: &Problem, vol: usize, e: f64, len: f64) {
        for &pi in &p.spectrum_slots[vol] {
            if let Probe::Spectrum { emax, bins, .. } = &p.probes[pi] {
                let b = (e / emax * *bins as f64) as usize;
                if b < *bins {
                    self.cells[pi][b] += len;
                }
            }
        }
    }
}

/// Histories that deposit less than this (MeV) in a pulse-height detector
/// count as depositing nothing.
pub const PULSE_ZERO: f64 = 1e-9;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Photon,
    Electron,
    Positron,
    Alpha,
}

#[derive(Clone, Copy, Debug)]
pub struct Particle {
    pub kind: Kind,
    pub pos: Vec3,
    pub dir: Vec3,
    /// Kinetic energy, MeV.
    pub energy: f64,
    pub vol: usize,
}

/// Kept for code that refers to the photon stack by its former name.
pub type Photon = Particle;

fn isotropic(rng: &mut impl Rng) -> Vec3 {
    let c = 2.0 * rng.uniform() - 1.0;
    let s = (1.0 - c * c).sqrt();
    let phi = 2.0 * std::f64::consts::PI * rng.uniform();
    Vec3::new(s * phi.cos(), s * phi.sin(), c)
}

/// Uniform point in the region of volume `v` (rejection sampling in its bounding box).
fn sample_in_region(p: &Problem, v: usize, rng: &mut impl Rng) -> Vec3 {
    let vol = &p.geometry.volumes[v];
    let h = vol.solid.half_extent();
    loop {
        let q = vol.center
            + Vec3::new(
                (2.0 * rng.uniform() - 1.0) * h.x,
                (2.0 * rng.uniform() - 1.0) * h.y,
                (2.0 * rng.uniform() - 1.0) * h.z,
            );
        if vol.contains(q) && !vol.children.iter().any(|&c| p.geometry.volumes[c].contains(q)) {
            return q;
        }
    }
}

/// Number of particles of a line of intensity `i` (per decay) in one decay.
fn count(i: f64, rng: &mut impl Rng) -> u64 {
    let base = i.floor();
    base as u64 + u64::from(rng.uniform() < i - base)
}

/// Emission point of a decay of source `src`.
pub fn sample_position(p: &Problem, src: &Source, rng: &mut impl Rng) -> Vec3 {
    match src.place {
        Where::Point(q) => q,
        Where::Region { volume } => sample_in_region(p, volume, rng),
        Where::Voxels {
            corner,
            spacing,
            dims,
            ref cells,
            ref alias,
        } => {
            let i = cells[alias.sample(rng)] as usize;
            let (nx, ny) = (dims[0], dims[1]);
            let ijk = Vec3::new((i % nx) as f64, (i / nx % ny) as f64, (i / (nx * ny)) as f64);
            corner + (ijk + Vec3::new(rng.uniform(), rng.uniform(), rng.uniform())).mul_elem(spacing)
        }
    }
}

/// Simulate one decay.
pub fn history(p: &Problem, rng: &mut impl Rng, t: &mut Tally, stack: &mut Vec<Particle>) {
    t.histories += 1;
    let u = rng.uniform();
    let si = p.source_cdf.iter().position(|&c| u < c).unwrap_or(p.sources.len() - 1);
    let src = &p.sources[si];
    let pos = sample_position(p, src, rng);
    let Some(vol) = p.geometry.locate(pos) else {
        if p.has_pulse_height {
            t.end_history(p);
        }
        return;
    };
    // a beam source emits along its direction; otherwise isotropically
    let emit_dir = |rng: &mut _| src.direction.unwrap_or_else(|| isotropic(rng));
    let new = |kind, dir, energy| Particle {
        kind,
        pos,
        dir,
        energy,
        vol,
    };

    if src.local_energy > 0.0 {
        t.emitted += src.local_energy;
        t.deposit(p, pos, vol, src.local_energy);
    }
    for line in &src.lines {
        let n = count(line.intensity, rng);
        match line.kind {
            LineKind::Single | LineKind::Alpha => {
                for _ in 0..n {
                    stack.push(new(Kind::Photon, emit_dir(rng), line.energy));
                }
            }
            LineKind::Annihilation | LineKind::Positron => {
                let mut left = n;
                while left > 0 {
                    let d = isotropic(rng);
                    stack.push(new(Kind::Photon, d, line.energy));
                    if left >= 2 {
                        stack.push(new(Kind::Photon, -d, line.energy));
                        left -= 2;
                    } else {
                        left -= 1;
                    }
                }
            }
        }
        t.emitted += n as f64 * line.energy;
    }
    for beta in &src.betas {
        for _ in 0..count(beta.intensity, rng) {
            let e = beta.spectrum.sample(rng);
            t.emitted += e;
            let kind = if beta.positron { Kind::Positron } else { Kind::Electron };
            stack.push(new(kind, emit_dir(rng), e));
        }
    }
    for line in &src.electron_lines {
        let n = count(line.intensity, rng);
        let kind = match line.kind {
            LineKind::Positron => Kind::Positron,
            LineKind::Alpha => Kind::Alpha,
            _ => Kind::Electron,
        };
        for _ in 0..n {
            stack.push(new(kind, emit_dir(rng), line.energy));
        }
        t.emitted += n as f64 * line.energy;
    }

    // electron captures and conversion electrons with their atomic cascade
    // (`atomic = cascade`): the binding energy of the vacancy is part of the
    // decay energy
    for v in &src.vacancies {
        let atom = &p.decay_atoms[v.atom];
        for _ in 0..count(v.intensity, rng) {
            let u = rng.uniform();
            let &(shell, _, e) = v
                .choices
                .iter()
                .find(|c| u < c.1)
                .unwrap_or(&v.choices[v.choices.len() - 1]);
            if e > 0.0 {
                t.emitted += e;
                emit_electron(p, pos, isotropic(rng), e, vol, t, stack);
            }
            t.emitted += atom.shells[shell].binding;
            vacancy(p, atom, shell, pos, vol, rng, t, stack);
        }
    }

    while let Some(part) = stack.pop() {
        match part.kind {
            Kind::Photon => transport_photon(p, part, rng, t, stack),
            Kind::Electron | Kind::Positron => transport_charged(p, part, rng, t, stack),
            Kind::Alpha => transport_alpha(p, part, rng, t, stack),
        }
    }
    if p.has_pulse_height {
        t.end_history(p);
    }
}

fn push_distance(p: &Problem) -> f64 {
    PUSH * p.geometry.world().solid.half_extent().max_elem().max(1.0)
}

/// An electron set in motion by a photon: transported if electron transport
/// is on and it is above the cut-off, otherwise deposited on the spot.
fn emit_electron(p: &Problem, pos: Vec3, dir: Vec3, energy: f64, vol: usize, t: &mut Tally, stack: &mut Vec<Particle>) {
    if p.electrons && energy > p.electron_cut {
        stack.push(Particle {
            kind: Kind::Electron,
            pos,
            dir,
            energy,
            vol,
        });
    } else {
        t.deposit(p, pos, vol, energy);
    }
}

/// The photoelectron of an absorption at the photon's position, with kinetic energy `te`.
fn photoelectron(p: &Problem, ph: &Particle, te: f64, rng: &mut impl Rng, t: &mut Tally, stack: &mut Vec<Particle>) {
    if p.electrons && te > p.electron_cut {
        let cos = sample_sauter(te, rng);
        let dir = ph.dir.rotate(cos, 2.0 * std::f64::consts::PI * rng.uniform());
        stack.push(Particle {
            kind: Kind::Electron,
            pos: ph.pos,
            dir,
            energy: te,
            vol: ph.vol,
        });
    } else {
        t.deposit(p, ph.pos, ph.vol, te);
    }
}

/// Relaxation of an atom with a vacancy in subshell `shell`: X-rays and Auger
/// electrons above the cut-offs are added to the stack, the rest is deposited.
#[allow(clippy::too_many_arguments)]
fn vacancy(
    p: &Problem,
    atom: &Atom,
    shell: usize,
    pos: Vec3,
    vol: usize,
    rng: &mut impl Rng,
    t: &mut Tally,
    stack: &mut Vec<Particle>,
) {
    let mut below_cut = 0.0;
    let (local, created) = atom.relax(shell, p.relax_cut, rng, |em: Emitted| {
        let follow = if em.photon {
            em.energy >= p.photon_cut
        } else {
            p.electrons && em.energy > p.electron_cut
        };
        if follow {
            stack.push(Particle {
                kind: if em.photon { Kind::Photon } else { Kind::Electron },
                pos,
                dir: em.dir,
                energy: em.energy,
                vol,
            });
        } else {
            below_cut += em.energy;
        }
    });
    t.deposit(p, pos, vol, local + below_cut);
    t.emitted += created;
}

/// Inner-shell vacancies created by an electron or positron along a step of
/// length `path`, in which it lost `lost` and kept `after`; the cascades start
/// at `pos`. Their energy (the binding energies) is taken from `lost`, and
/// from `after` when `lost` is not enough (keeping the particle above the
/// cut-off); an ionisation with no room left is not simulated. Returns what is
/// left of `lost` and the energy taken from the particle.
#[allow(clippy::too_many_arguments)]
fn impact_ionisation(
    p: &Problem,
    e: &Particle,
    path: f64,
    lost: f64,
    after: f64,
    pos: Vec3,
    rng: &mut impl Rng,
    t: &mut Tally,
    stack: &mut Vec<Particle>,
) -> (f64, f64) {
    let Some(ii) = p.impact.get(p.geometry.material(e.vol, e.pos)) else {
        return (lost, 0.0);
    };
    if ii.is_empty() || path <= 0.0 {
        return (lost, 0.0);
    }
    let mut left = lost;
    let mut borrowed = 0.0;
    let spare = (after - p.electron_cut).max(0.0);
    let mut vacancies = [(0usize, 0usize); 8];
    let mut n = 0;
    ii.sample(&p.egrid, e.energy, path, rng, |el, s, b| {
        if n < vacancies.len() && b <= left + spare - borrowed {
            let from_lost = b.min(left);
            left -= from_lost;
            borrowed += b - from_lost;
            vacancies[n] = (el, s);
            n += 1;
        }
    });
    for &(el, s) in &vacancies[..n] {
        vacancy(p, &p.atoms[el], s, pos, e.vol, rng, t, stack);
    }
    (left, borrowed)
}

/// Positron at rest: two back-to-back 511 keV photons. Their rest-mass
/// energy enters the energy balance here.
fn annihilate_with(pos: Vec3, vol: usize, t: &mut Tally, stack: &mut Vec<Particle>, rng: &mut impl Rng) {
    let d = isotropic(rng);
    t.emitted += 2.0 * ELECTRON_MASS;
    stack.push(Particle {
        kind: Kind::Photon,
        pos,
        dir: d,
        energy: ELECTRON_MASS,
        vol,
    });
    stack.push(Particle {
        kind: Kind::Photon,
        pos,
        dir: -d,
        energy: ELECTRON_MASS,
        vol,
    });
}

fn transport_photon(p: &Problem, mut ph: Particle, rng: &mut impl Rng, t: &mut Tally, stack: &mut Vec<Particle>) {
    t.photons += 1;
    let push = push_distance(p);
    loop {
        if ph.energy < p.photon_cut {
            t.deposit(p, ph.pos, ph.vol, ph.energy);
            return;
        }
        let at = p.grid.locate(ph.energy);
        let free_path = |mu: f64, rng: &mut _| {
            if mu > 0.0 {
                -Rng::uniform(rng).ln() / mu
            } else {
                f64::INFINITY
            }
        };
        let collision = if let Some(majorant) = &p.majorants[ph.vol] {
            // voxelised volume: delta (Woodcock) tracking with the largest μ
            // of its materials; a collision is real with probability μ/μ_max
            let mu_max = lerp(majorant, at);
            let s = free_path(mu_max, rng);
            let d = p.geometry.exit_distance(ph.vol, ph.pos, ph.dir);
            if s < d {
                t.track(p, ph.vol, ph.energy, s);
                ph.pos = ph.pos + ph.dir * s;
                let mat = &p.materials[p.geometry.material(ph.vol, ph.pos)];
                if rng.uniform() * mu_max >= mat.mu(at) {
                    continue;
                }
                Ok(mat)
            } else {
                Err(d)
            }
        } else {
            let mat = &p.materials[p.geometry.volumes[ph.vol].material];
            let s = free_path(mat.mu(at), rng);
            let d = p.geometry.distance(ph.vol, ph.pos, ph.dir);
            if s < d {
                t.track(p, ph.vol, ph.energy, s);
                ph.pos = ph.pos + ph.dir * s;
                Ok(mat)
            } else {
                Err(d)
            }
        };
        if let Ok(mat) = collision {
            match interact(mat, &p.elements, &p.grid, ph.energy, ph.dir, p.compton_sf, rng) {
                Interaction::Photoelectric => {
                    if p.fluorescence {
                        let atom = &p.atoms[mat.photo_element(at, rng)];
                        if let Some(i) = atom.sample_photo(ph.energy, rng) {
                            let b = atom.photo_binding(i).min(ph.energy);
                            photoelectron(p, &ph, ph.energy - b, rng, t, stack);
                            match atom.photo[i].shell {
                                Some(shell) => vacancy(p, atom, shell, ph.pos, ph.vol, rng, t, stack),
                                None => t.deposit(p, ph.pos, ph.vol, b),
                            }
                            return;
                        }
                    }
                    photoelectron(p, &ph, ph.energy, rng, t, stack);
                    return;
                }
                Interaction::Compton {
                    energy,
                    dir,
                    deposit,
                    element,
                } => {
                    let edir = compton_electron_direction(ph.energy, ph.dir, energy, dir);
                    let atom = &p.atoms[element];
                    // bound electron: only atoms with a vacancy worth following
                    let shell = if p.fluorescence && atom.k_binding() >= p.relax_cut {
                        atom.sample_compton(deposit, rng)
                    } else {
                        None
                    };
                    match shell {
                        Some(s) => {
                            emit_electron(p, ph.pos, edir, deposit - atom.shells[s].binding, ph.vol, t, stack);
                            vacancy(p, atom, s, ph.pos, ph.vol, rng, t, stack);
                        }
                        None => emit_electron(p, ph.pos, edir, deposit, ph.vol, t, stack),
                    }
                    ph.energy = energy;
                    ph.dir = dir;
                }
                Interaction::Rayleigh { dir } => ph.dir = dir,
                Interaction::Pair { electron, positron } => {
                    if p.electrons {
                        let (te, de) = electron;
                        let (tp, dp) = positron;
                        emit_electron(p, ph.pos, de, te, ph.vol, t, stack);
                        if tp > p.electron_cut {
                            stack.push(Particle {
                                kind: Kind::Positron,
                                pos: ph.pos,
                                dir: dp,
                                energy: tp,
                                vol: ph.vol,
                            });
                        } else {
                            t.deposit(p, ph.pos, ph.vol, tp);
                            annihilate_with(ph.pos, ph.vol, t, stack, rng);
                        }
                        // the pair's rest mass leaves the balance until the positron annihilates
                        t.emitted -= 2.0 * ELECTRON_MASS;
                    } else {
                        t.deposit(p, ph.pos, ph.vol, electron.0 + positron.0);
                        let d = isotropic(rng);
                        stack.push(Particle {
                            kind: Kind::Photon,
                            pos: ph.pos,
                            dir: d,
                            energy: ELECTRON_MASS,
                            vol: ph.vol,
                        });
                        stack.push(Particle {
                            kind: Kind::Photon,
                            pos: ph.pos,
                            dir: -d,
                            energy: ELECTRON_MASS,
                            vol: ph.vol,
                        });
                    }
                    return;
                }
            }
        } else if let Err(d) = collision {
            t.track(p, ph.vol, ph.energy, d);
            ph.pos = ph.pos + ph.dir * (d + push);
            match p.geometry.locate(ph.pos) {
                Some(v) => ph.vol = v,
                None => {
                    t.escape(Kind::Photon, ph.energy);
                    return;
                }
            }
        }
    }
}

/// Largest fraction of its energy a charged particle may lose in one step.
const MAX_ENERGY_LOSS: f64 = 0.15;
/// Largest step in units of the elastic transport mean free path λ₁. The
/// angular deflection is carried mostly by the hard elastic collisions (one
/// per λ₁ on average) and the soft part keeps its first two moments, so the
/// results do not depend on this limit (see the backscatter tests).
const MAX_STEP_LAMBDA: f64 = 1.0;
/// Largest step as a fraction of the distance to the nearest boundary.
const SAFETY_FRACTION: f64 = 0.3;
/// The steps near a boundary are not shorter than this, in units of λ₁.
const MIN_STEP_LAMBDA: f64 = 0.01;

/// Condensed-history transport of an electron or positron (mixed, class II).
///
/// Each step of path length `s` uses the random-hinge scheme (as PENELOPE):
/// the particle moves a random fraction `ξ s` along its direction, is deflected
/// by the multiple-scattering angle of the whole step, and moves the rest of the
/// step along the new direction. This reproduces the path-length correction and
/// the lateral displacement of the step without separate models for them. A
/// boundary met on either segment ends the step there; the energy lost along
/// the path actually travelled is deposited at the hinge (or at a uniform point
/// of the segment, if the boundary is met before the hinge).
fn transport_charged(p: &Problem, mut e: Particle, rng: &mut impl Rng, t: &mut Tally, stack: &mut Vec<Particle>) {
    let positron = e.kind == Kind::Positron;
    let push = push_distance(p);
    loop {
        if e.energy <= p.electron_cut {
            t.deposit(p, e.pos, e.vol, e.energy);
            if positron {
                annihilate_with(e.pos, e.vol, t, stack, rng);
            }
            return;
        }
        let em = &p.emats[p.geometry.material(e.vol, e.pos)];
        let g = &p.egrid;
        let r0 = em.range(g, e.energy, positron);
        let r_cut = em.range(g, p.electron_cut, positron);
        let e_low = e.energy * (1.0 - MAX_ENERGY_LOSS);
        let s_energy = r0 - em.range(g, e_low, positron);
        let lambda1 = em.transport_mfp(g, e.energy);
        // distance to the next hard event, with the largest cross section along
        // the step (the energy changes by at most MAX_ENERGY_LOSS); the event is
        // then accepted with probability Σ(E at the end) / Σ_max
        let (d0, b0) = em.hard(g, e.energy, positron);
        let el0 = em.hard_elastic(g, e.energy);
        let e_low_c = e_low.max(p.electron_cut);
        let (d1, b1) = em.hard(g, e_low_c, positron);
        let el1 = em.hard_elastic(g, e_low_c);
        // positrons also annihilate in flight
        let (a0, a1) = if positron {
            (em.annihilation(g, e.energy), em.annihilation(g, e_low_c))
        } else {
            (0.0, 0.0)
        };
        let sigma_max = (d0 + b0 + el0 + a0).max(d1 + b1 + el1 + a1);
        let s_hard = if sigma_max > 0.0 {
            -(1.0 - rng.uniform()).ln() / sigma_max
        } else {
            f64::INFINITY
        };
        // near a boundary the steps shrink with the distance to it (but not
        // below a small fraction of λ₁): the depth of the first collisions and
        // the end of the tracks are then sampled as with very short steps
        let s_geom = (SAFETY_FRACTION * p.geometry.safety(e.vol, e.pos)).max(MIN_STEP_LAMBDA * lambda1);
        let mut s = s_energy
            .min(MAX_STEP_LAMBDA * lambda1)
            .min(s_geom)
            .min(r0 - r_cut)
            .max(1e-12);
        let hard_step = s_hard < s;
        if hard_step {
            s = s_hard;
        }
        let energy_after = |path: f64| {
            if r0 - path <= r_cut {
                p.electron_cut
            } else {
                em.energy_after(g, r0 - path, positron)
            }
        };

        // energy after a path `len` whose mean loss leaves `mean_after`: with
        // straggling, the soft loss is sampled with the variance of the soft
        // collisions at the mean energy of the path
        let straggle = |e0: f64, mean_after: f64, len: f64, rng: &mut _| -> f64 {
            // the step that ends the range (mean energy at the cut-off) is left
            // as it is: sampling it would leave the particle just above the
            // cut-off for many more short steps
            if !p.straggling || len <= 0.0 || mean_after <= p.electron_cut {
                return mean_after;
            }
            let var = em.straggling(g, 0.5 * (e0 + mean_after), positron) * len;
            (e0 - sample_soft_loss(e0 - mean_after, var, rng)).clamp(0.0, e0)
        };

        // first segment, up to the hinge
        let tau = s * rng.uniform();
        let d = p.geometry.distance_within(e.vol, e.pos, e.dir, tau);
        let crosses = if d < tau {
            // boundary before the hinge: no deflection on this step
            let e1 = straggle(e.energy, energy_after(d), d, rng);
            let at = e.pos + e.dir * (d * rng.uniform());
            let lost = (e.energy - e1).max(0.0);
            let (lost, borrowed) = impact_ionisation(p, &e, d, lost, e1, at, rng, t, stack);
            t.deposit(p, at, e.vol, lost);
            e.pos = e.pos + e.dir * d;
            e.energy = e1 - borrowed;
            true
        } else {
            e.pos = e.pos + e.dir * tau;
            let hinge = e.pos;
            // multiple scattering over the whole step, with 1/λ₁ averaged over
            // the energies at its two ends
            let e_end = energy_after(s);
            // soft elastic collisions only: the hard ones are simulated one by one
            let inv_l = 0.5 * (em.inv_transport_soft(g, e.energy) + em.inv_transport_soft(g, e_end));
            let inv_l2 = 0.5 * (em.inv_transport2_soft(g, e.energy) + em.inv_transport2_soft(g, e_end));
            if inv_l > 0.0 {
                let cos = sample_soft_scattering(s * inv_l, s * inv_l2, rng);
                e.dir = e.dir.rotate(cos, 2.0 * std::f64::consts::PI * rng.uniform());
            }
            // second segment, after the hinge
            let rest = s - tau;
            let d2 = p.geometry.distance_within(e.vol, e.pos, e.dir, rest);
            let (path, crosses) = if d2 < rest { (tau + d2, true) } else { (s, false) };
            e.pos = e.pos + e.dir * (path - tau);
            let e1 = straggle(e.energy, if crosses { energy_after(path) } else { e_end }, path, rng);
            let lost = (e.energy - e1).max(0.0);
            let (lost, borrowed) = impact_ionisation(p, &e, path, lost, e1, hinge, rng, t, stack);
            t.deposit(p, hinge, e.vol, lost);
            e.energy = e1 - borrowed;
            crosses
        };
        if crosses {
            e.pos = e.pos + e.dir * push;
            match p.geometry.locate(e.pos) {
                Some(v) => e.vol = v,
                None => {
                    t.escape(e.kind, e.energy);
                    return;
                }
            }
        }
        if hard_step && !crosses && e.energy > p.electron_cut {
            let (sd, sb) = em.hard(g, e.energy, positron);
            let sel = em.hard_elastic(g, e.energy);
            let u = rng.uniform() * sigma_max;
            if u < sel {
                // hard elastic collision
                let x = em.sample_elastic(g, e.energy, rng);
                e.dir = e
                    .dir
                    .rotate((1.0 - x).clamp(-1.0, 1.0), 2.0 * std::f64::consts::PI * rng.uniform());
                continue;
            }
            let u = u - sel;
            if u < sd {
                // knock-on electron (δ-ray)
                let w = sample_delta_energy(e.energy, em.delta_cut, positron, rng);
                let (d_primary, d_delta) = delta_directions(e.energy, w, e.dir, rng);
                stack.push(Particle {
                    kind: Kind::Electron,
                    pos: e.pos,
                    dir: d_delta,
                    energy: w,
                    vol: e.vol,
                });
                e.energy -= w;
                e.dir = d_primary;
            } else if u < sd + sb {
                // bremsstrahlung photon
                let k = em.sample_brem(g, e.energy, rng).min(e.energy);
                let dir = brem_photon_direction(e.energy, e.dir, rng);
                stack.push(Particle {
                    kind: Kind::Photon,
                    pos: e.pos,
                    dir,
                    energy: k,
                    vol: e.vol,
                });
                e.energy -= k;
            } else if positron && u < sd + sb + em.annihilation(g, e.energy) {
                // annihilation in flight: two photons share the kinetic
                // energy and the two rest masses, which enter the balance here
                let ((e1, d1), (e2, d2)) = sample_annihilation(e.energy, e.dir, rng);
                t.emitted += 2.0 * ELECTRON_MASS;
                for (energy, dir) in [(e1, d1), (e2, d2)] {
                    stack.push(Particle {
                        kind: Kind::Photon,
                        pos: e.pos,
                        dir,
                        energy,
                        vol: e.vol,
                    });
                }
                return;
            }
            // otherwise a rejected (virtual) event: nothing happens
        }
    }
}

/// Largest fraction of its energy an alpha loses in one step.
const MAX_ALPHA_LOSS: f64 = 0.1;

/// Parts in which the energy lost along an alpha step is deposited.
const ALPHA_SUBSTEPS: usize = 8;

/// Alpha particles: continuous slowing down with the restricted stopping
/// power (electronic below the δ-ray threshold, plus nuclear), straggling of
/// the soft electronic loss, δ-rays above the electron cut-off, and a Gaussian
/// multiple-scattering deflection at the end of each step. Steps lose at most
/// [`MAX_ALPHA_LOSS`] of the energy and end at volume boundaries; the energy
/// lost is deposited at a uniform point of the step.
fn transport_alpha(p: &Problem, mut a: Particle, rng: &mut impl Rng, t: &mut Tally, stack: &mut Vec<Particle>) {
    let push = push_distance(p);
    let g = &p.agrid;
    loop {
        if a.energy <= p.alpha_cut {
            t.deposit(p, a.pos, a.vol, a.energy);
            return;
        }
        let am = &p.amats[p.geometry.material(a.vol, a.pos)];
        let r0 = am.range_at(g, a.energy);
        let r_cut = am.range_at(g, p.alpha_cut);
        let e_low = (a.energy * (1.0 - MAX_ALPHA_LOSS)).max(p.alpha_cut);
        let s_energy = r0 - am.range_at(g, e_low);
        // δ-rays: the largest cross section along the step, then rejection
        let sigma_max = am.delta_at(g, a.energy).max(am.delta_at(g, e_low));
        let s_hard = if sigma_max > 0.0 {
            -(1.0 - rng.uniform()).ln() / sigma_max
        } else {
            f64::INFINITY
        };
        let mut s = s_energy.min(r0 - r_cut).max(1e-12);
        let hard_step = s_hard < s;
        if hard_step {
            s = s_hard;
        }
        let d = p.geometry.distance_within(a.vol, a.pos, a.dir, s);
        let crosses = d < s;
        let path = if crosses { d } else { s };
        let mean_after = if r0 - path <= r_cut {
            p.alpha_cut
        } else {
            am.energy_after(g, r0 - path)
        };
        let e1 = if p.straggling && path > 0.0 && mean_after > p.alpha_cut {
            let var = am.straggling_at(g, 0.5 * (a.energy + mean_after)) * path;
            (a.energy - sample_soft_loss(a.energy - mean_after, var, rng)).clamp(0.0, a.energy)
        } else {
            mean_after
        };
        // the loss is spread along the step as the mean energy falls (range
        // table), in ALPHA_SUBSTEPS parts, each at a uniform point of its
        // sub-segment; the parts are scaled to the (straggled) loss
        let lost = a.energy - e1;
        let mean_lost = a.energy - mean_after;
        if lost > 0.0 {
            let n = ALPHA_SUBSTEPS as f64;
            let mut e_prev = a.energy;
            for k in 1..=ALPHA_SUBSTEPS {
                let s_k = path * k as f64 / n;
                let e_k = if k == ALPHA_SUBSTEPS {
                    mean_after
                } else if r0 - s_k <= r_cut {
                    p.alpha_cut
                } else {
                    am.energy_after(g, r0 - s_k)
                };
                let part = if mean_lost > 0.0 {
                    (e_prev - e_k).max(0.0) * lost / mean_lost
                } else {
                    lost / n
                };
                let at = path * ((k - 1) as f64 + rng.uniform()) / n;
                t.deposit(p, a.pos + a.dir * at, a.vol, part);
                e_prev = e_k;
            }
        }
        a.pos = a.pos + a.dir * path;
        let e_mid = 0.5 * (a.energy + e1);
        a.energy = e1;
        if crosses {
            a.pos = a.pos + a.dir * push;
            match p.geometry.locate(a.pos) {
                Some(v) => a.vol = v,
                None => {
                    t.escape(Kind::Alpha, a.energy);
                    return;
                }
            }
            continue;
        }
        if a.energy > p.alpha_cut {
            let cos = sample_multiple_scattering(path, am.transport_mfp(g, e_mid), rng);
            a.dir = a.dir.rotate(cos, 2.0 * std::f64::consts::PI * rng.uniform());
        }
        if hard_step && a.energy > p.alpha_cut && rng.uniform() * sigma_max < am.delta_at(g, a.energy) {
            let w = alpha::sample_delta_energy(a.energy, am.delta_cut, rng).min(a.energy);
            let dir = a
                .dir
                .rotate(delta_cos(a.energy, w), 2.0 * std::f64::consts::PI * rng.uniform());
            emit_electron(p, a.pos, dir, w, a.vol, t, stack);
            a.energy -= w;
        }
    }
}

/// Run `count` histories with one random stream and add them to `t`.
pub fn run_block(p: &Problem, rng: &mut impl Rng, count: u64, t: &mut Tally) {
    let mut stack = Vec::with_capacity(32);
    for _ in 0..count {
        history(p, rng, t, &mut stack);
    }
}
