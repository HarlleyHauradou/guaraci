//! Subshell vacancies and atomic relaxation.
//!
//! A photoelectric absorption, a Compton scattering on a bound electron or
//! (optionally) a hard electron collision removes an electron from a subshell.
//! The vacancy is filled by the transitions of the EADL (ENDF/B-VIII.0 atomic
//! relaxation data): a radiative transition emits an X-ray and moves the
//! vacancy to an outer subshell; a non-radiative one (Auger, Coster–Kronig)
//! emits an electron and leaves two vacancies. The cascade goes on until the
//! vacancies are in subshells whose binding energy is below the cut-off; their
//! binding energy is then deposited on the spot.
//!
//! Units: MeV.

use crate::rng::Rng;
use crate::vec3::Vec3;
use guaraci_data::{ElementPhoton, ElementRelaxation, PhotoSubshell};

/// A particle emitted by the relaxation of an atom.
#[derive(Debug, Clone, Copy)]
pub struct Emitted {
    /// X-ray (true) or Auger electron (false).
    pub photon: bool,
    pub energy: f64,
    pub dir: Vec3,
}

pub fn isotropic(rng: &mut impl Rng) -> Vec3 {
    let c = 2.0 * rng.uniform() - 1.0;
    let s = (1.0 - c * c).sqrt();
    let phi = 2.0 * std::f64::consts::PI * rng.uniform();
    Vec3::new(s * phi.cos(), s * phi.sin(), c)
}

/// One transition that fills a vacancy.
#[derive(Debug, Clone)]
pub struct Transition {
    /// Index (in `Atom::shells`) of the subshell the filling electron comes
    /// from; `None` if that subshell is not in the data.
    pub from: Option<usize>,
    /// For a non-radiative transition, the subshell of the emitted electron.
    pub second: Option<usize>,
    pub radiative: bool,
    /// Energy of the X-ray or of the Auger electron, MeV.
    pub energy: f64,
}

#[derive(Debug, Clone)]
pub struct Shell {
    pub designator: u32,
    pub binding: f64,
    pub electrons: f64,
    pub transitions: Vec<Transition>,
    /// Cumulative probabilities of `transitions`, normalised to 1.
    cdf: Vec<f64>,
}

/// Photoelectric cross section of one subshell, linked to its relaxation data.
#[derive(Debug, Clone)]
pub struct PhotoShell {
    /// Index in `Atom::shells`, if the relaxation data has this subshell.
    pub shell: Option<usize>,
    pub data: PhotoSubshell,
}

/// Subshells of one element.
#[derive(Debug, Clone)]
pub struct Atom {
    pub z: u32,
    pub shells: Vec<Shell>,
    pub photo: Vec<PhotoShell>,
}

/// Largest number of vacancies kept at once during a cascade; more is not
/// seen with the EADL, and any excess is deposited on the spot.
const MAX_VACANCIES: usize = 64;

impl Atom {
    pub fn new(photon: &ElementPhoton, relax: Option<&ElementRelaxation>) -> Atom {
        let mut shells: Vec<Shell> = relax
            .map(|r| {
                r.subshells
                    .iter()
                    .map(|s| Shell {
                        designator: s.designator,
                        binding: s.binding,
                        electrons: s.electrons,
                        transitions: Vec::new(),
                        cdf: Vec::new(),
                    })
                    .collect()
            })
            .unwrap_or_default();
        let index = |shells: &[Shell], d: u32| shells.iter().position(|s| s.designator == d);
        if let Some(r) = relax {
            for (i, s) in r.subshells.iter().enumerate() {
                let total: f64 = s.transitions.iter().map(|t| t.probability).sum();
                if total <= 0.0 {
                    continue;
                }
                let mut acc = 0.0;
                let mut transitions = Vec::with_capacity(s.transitions.len());
                let mut cdf = Vec::with_capacity(s.transitions.len());
                for t in &s.transitions {
                    acc += t.probability / total;
                    transitions.push(Transition {
                        from: index(&shells, t.from),
                        second: t.auger.and_then(|k| index(&shells, k)),
                        radiative: t.auger.is_none(),
                        energy: t.energy,
                    });
                    cdf.push(acc);
                }
                shells[i].transitions = transitions;
                shells[i].cdf = cdf;
            }
        }
        let photo = photon
            .photo_subshells
            .iter()
            .map(|p| PhotoShell {
                shell: index(&shells, p.designator),
                data: p.clone(),
            })
            .collect();
        Atom {
            z: photon.z,
            shells,
            photo,
        }
    }

    /// Fluorescence yield of subshell `i`: the probability that its vacancy is
    /// filled by a radiative transition.
    pub fn fluorescence_yield(&self, i: usize) -> f64 {
        let s = &self.shells[i];
        let mut prev = 0.0;
        let mut w = 0.0;
        for (t, &c) in s.transitions.iter().zip(&s.cdf) {
            if t.radiative {
                w += c - prev;
            }
            prev = c;
        }
        w
    }

    /// Binding energy of the innermost subshell (0 without relaxation data).
    pub fn k_binding(&self) -> f64 {
        self.shells.first().map(|s| s.binding).unwrap_or(0.0)
    }

    /// Subshell of a photoelectric absorption at photon energy `e`, with
    /// probability proportional to its cross section. Returns the index in
    /// `photo`, or `None` without subshell data.
    pub fn sample_photo(&self, e: f64, rng: &mut impl Rng) -> Option<usize> {
        let total: f64 = self.photo.iter().map(|p| p.data.eval(e)).sum();
        if total <= 0.0 {
            return None;
        }
        let target = rng.uniform() * total;
        let mut acc = 0.0;
        for (i, p) in self.photo.iter().enumerate() {
            acc += p.data.eval(e);
            if target < acc {
                return Some(i);
            }
        }
        Some(self.photo.len() - 1)
    }

    /// Binding energy of the subshell of photoelectric entry `i`: the EADL
    /// value when available (it fixes the energies of the cascade), else the edge.
    pub fn photo_binding(&self, i: usize) -> f64 {
        let p = &self.photo[i];
        p.shell.map(|s| self.shells[s].binding).unwrap_or(p.data.edge)
    }

    /// Subshell of a Compton scattering that transfers `t` to the electron:
    /// one of the subshells with binding energy below `t`, with probability
    /// proportional to its number of electrons. `None` if there is none.
    pub fn sample_compton(&self, t: f64, rng: &mut impl Rng) -> Option<usize> {
        let total: f64 = self.shells.iter().filter(|s| s.binding < t).map(|s| s.electrons).sum();
        if total <= 0.0 {
            return None;
        }
        let target = rng.uniform() * total;
        let mut acc = 0.0;
        let mut last = None;
        for (i, s) in self.shells.iter().enumerate().filter(|(_, s)| s.binding < t) {
            acc += s.electrons;
            last = Some(i);
            if target < acc {
                return last;
            }
        }
        last
    }

    /// Follow the cascade started by a vacancy in subshell `first`.
    ///
    /// Every X-ray and Auger electron is passed to `emit` with an isotropic
    /// direction. Vacancies in subshells with binding energy below `cut` (or
    /// without transitions) are not followed: their binding energy is
    /// deposited on the spot. Returns (energy deposited on the spot, energy
    /// created). The transition energies of the EADL do not always equal the
    /// differences of its binding energies; the difference is deposited when
    /// positive and reported as created energy (for the energy balance) when
    /// negative.
    pub fn relax(&self, first: usize, cut: f64, rng: &mut impl Rng, mut emit: impl FnMut(Emitted)) -> (f64, f64) {
        let (mut local, mut created) = (0.0, 0.0);
        let mut stack = [0usize; MAX_VACANCIES];
        let mut n = 1;
        stack[0] = first;
        while n > 0 {
            n -= 1;
            let s = &self.shells[stack[n]];
            if s.binding < cut || s.cdf.is_empty() {
                local += s.binding;
                continue;
            }
            let u = rng.uniform();
            let k = s.cdf.partition_point(|&c| c <= u).min(s.cdf.len() - 1);
            let tr = &s.transitions[k];
            let mut left = s.binding - tr.energy;
            for j in [tr.from, tr.second].into_iter().flatten() {
                left -= self.shells[j].binding;
                if n < MAX_VACANCIES {
                    stack[n] = j;
                    n += 1;
                } else {
                    local += self.shells[j].binding;
                }
            }
            if left >= 0.0 {
                local += left;
            } else {
                created -= left;
            }
            emit(Emitted {
                photon: tr.radiative,
                energy: tr.energy,
                dir: isotropic(rng),
            });
        }
        (local, created)
    }
}

/// Inner-shell ionisation by electrons and positrons (electron impact
/// ionisation), for one material.
///
/// Along each condensed-history step of length `s`, the number of vacancies
/// created in a subshell is Poisson-distributed with mean n σ(E) s, where
/// σ(E) is the EEDL ionisation cross section of the subshell (the method of
/// Geant4's atomic de-excitation along the step). Only subshells bound by at
/// least the relaxation cut-off are considered; the energy of the cascade is
/// taken from the energy lost along the step.
#[derive(Debug, Clone, Default)]
pub struct ImpactIonisation {
    /// (element index, subshell index in its `Atom`, binding energy,
    /// macroscopic cross section on the electron grid, 1/cm).
    shells: Vec<(usize, usize, f64, Vec<f64>)>,
}

impl ImpactIonisation {
    /// `components`: (element index, atoms per cm³, electron data) of each
    /// element of the material.
    pub fn new(
        grid: &crate::physics::Grid,
        atoms: &[Atom],
        components: &[(usize, f64, &guaraci_data::electron::ElementElectron)],
        cut: f64,
    ) -> ImpactIonisation {
        let mut shells = Vec::new();
        for &(element, density, data) in components {
            for sub in &data.ionisation {
                let Some(s) = atoms[element]
                    .shells
                    .iter()
                    .position(|s| s.designator == sub.designator)
                else {
                    continue;
                };
                let binding = atoms[element].shells[s].binding;
                if binding < cut {
                    continue;
                }
                let table = guaraci_data::Table {
                    x: data.energy.clone(),
                    y: sub.cross_section.clone(),
                };
                let xs = grid
                    .energies
                    .iter()
                    .map(|&e| {
                        if e > binding {
                            density * 1e-24 * table.eval(e)
                        } else {
                            0.0
                        }
                    })
                    .collect();
                shells.push((element, s, binding, xs));
            }
        }
        ImpactIonisation { shells }
    }

    pub fn is_empty(&self) -> bool {
        self.shells.is_empty()
    }

    /// Vacancies created along a step of length `path` by a projectile of
    /// energy `e`: `f(element index, subshell index, binding energy)` is called
    /// once per vacancy.
    pub fn sample(
        &self,
        grid: &crate::physics::Grid,
        e: f64,
        path: f64,
        rng: &mut impl Rng,
        mut f: impl FnMut(usize, usize, f64),
    ) {
        let (i, frac) = grid.locate(e);
        let mean = |xs: &[f64]| (xs[i] + (xs[i + 1] - xs[i]) * frac) * path;
        let total: f64 = self.shells.iter().map(|(_, _, _, xs)| mean(xs)).sum();
        if total <= 0.0 {
            return;
        }
        // Poisson number of vacancies (inversion); almost always zero
        let limit = (-total).exp();
        let mut prod = rng.uniform();
        while prod > limit {
            let mut target = rng.uniform() * total;
            for (el, s, b, xs) in &self.shells {
                target -= mean(xs);
                if target < 0.0 {
                    f(*el, *s, *b);
                    break;
                }
            }
            prod *= rng.uniform();
        }
    }
}
