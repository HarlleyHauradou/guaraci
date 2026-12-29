//! Electron and positron physics: stopping powers, ranges, multiple
//! scattering, β spectra and photo-electron angular distribution.
//!
//! Mixed (class II) condensed history: knock-on electrons (δ-rays) above the
//! electron cut-off and bremsstrahlung photons above the photon cut-off are
//! produced one by one (Møller/Bhabha cross sections and the bremsstrahlung
//! spectra of the library); softer losses are continuous, with the restricted
//! stopping power. Each step ends with a deflection whose mean cosine matches
//! the elastic transport mean free path.
//!
//! Units: energy MeV, length cm, density g/cm³.

use crate::physics::{Grid, AVOGADRO, BARN, ELECTRON_MASS};
use crate::rng::Rng;
use crate::vec3::Vec3;
use guaraci_data::electron::{BremSpectrum, ElasticAngular, ElementElectron};

/// Mean excitation energies of the elements (eV), Z = 1..100, gas-phase values
/// of ICRU Report 37 (1984), as used by NIST ESTAR.
pub const ICRU37_I: [f64; 100] = [
    19.2, 41.8, 40.0, 63.7, 76.0, 81.0, 82.0, 95.0, 115.0, 137.0, // H..Ne
    149.0, 156.0, 166.0, 173.0, 173.0, 180.0, 174.0, 188.0, 190.0, 191.0, // Na..Ca
    216.0, 233.0, 245.0, 257.0, 272.0, 286.0, 297.0, 311.0, 322.0, 330.0, // Sc..Zn
    334.0, 350.0, 347.0, 348.0, 343.0, 352.0, 363.0, 366.0, 379.0, 393.0, // Ga..Zr
    417.0, 424.0, 428.0, 441.0, 449.0, 470.0, 470.0, 469.0, 488.0, 488.0, // Nb..Sn
    487.0, 485.0, 491.0, 482.0, 488.0, 491.0, 501.0, 523.0, 535.0, 546.0, // Sb..Nd
    560.0, 574.0, 580.0, 591.0, 614.0, 628.0, 650.0, 658.0, 674.0, 684.0, // Pm..Yb
    694.0, 705.0, 718.0, 727.0, 736.0, 746.0, 757.0, 790.0, 790.0, 800.0, // Lu..Hg
    810.0, 823.0, 823.0, 830.0, 825.0, 794.0, 827.0, 826.0, 841.0, 847.0, // Tl..Th
    878.0, 890.0, 902.0, 921.0, 934.0, 939.0, 952.0, 966.0, 980.0, 994.0, // Pa..Fm
];

/// Mean excitation energy (eV) of a mixture by the Bragg rule of ICRU Report 37:
/// in condensed materials H, C, N, O, F and Cl use 19.2, 81, 82, 106, 112 and
/// 180 eV, and the other elements 1.13 × their gas value.
pub fn bragg_mean_excitation(components: &[(u32, f64, f64)], condensed: bool) -> f64 {
    // components: (Z, mass fraction, atomic mass)
    let (mut num, mut den) = (0.0, 0.0);
    for &(z, w, a) in components {
        let i = if condensed {
            match z {
                1 => 19.2,
                6 => 81.0,
                7 => 82.0,
                8 => 106.0,
                9 => 112.0,
                17 => 180.0,
                _ => 1.13 * ICRU37_I[(z - 1) as usize],
            }
        } else {
            ICRU37_I[(z - 1) as usize]
        };
        let ne = w * z as f64 / a;
        num += ne * i.ln();
        den += ne;
    }
    (num / den).exp()
}

/// Sternheimer–Peierls (1971) general parametrisation of the density effect.
#[derive(Debug, Clone, Copy)]
pub struct DensityEffect {
    pub c: f64,
    pub x0: f64,
    pub x1: f64,
    pub a: f64,
    pub m: f64,
}

impl DensityEffect {
    /// `i_ev`: mean excitation energy; `z_over_a`: ⟨Z/A⟩ (mol/g); density g/cm³.
    pub fn new(i_ev: f64, z_over_a: f64, density: f64, condensed: bool) -> DensityEffect {
        let plasma = 28.816 * (density * z_over_a).sqrt(); // eV
        let c = 2.0 * (i_ev / plasma).ln() + 1.0;
        let (x0, x1) = if condensed {
            if i_ev < 100.0 {
                (if c <= 3.681 { 0.2 } else { 0.326 * c - 1.0 }, 2.0)
            } else {
                (if c <= 5.215 { 0.2 } else { 0.326 * c - 1.5 }, 3.0)
            }
        } else if c < 10.0 {
            (1.6, 4.0)
        } else if c < 10.5 {
            (1.7, 4.0)
        } else if c < 11.0 {
            (1.8, 4.0)
        } else if c < 11.5 {
            (1.9, 4.0)
        } else if c < 12.25 {
            (2.0, 4.0)
        } else if c < 13.804 {
            (2.0, 5.0)
        } else {
            (0.326 * c - 2.5, 5.0)
        };
        let m = 3.0;
        let a = (c - 4.606 * x0) / (x1 - x0).powf(m);
        DensityEffect { c, x0, x1, a, m }
    }

    /// δ for a particle with kinetic energy `t` (MeV), electron mass.
    pub fn delta(&self, t: f64) -> f64 {
        let tau = t / ELECTRON_MASS;
        let x = (tau * (tau + 2.0)).sqrt().log10();
        if x < self.x0 {
            0.0
        } else if x < self.x1 {
            4.6052 * x + self.a * (self.x1 - x).powf(self.m) - self.c
        } else {
            4.6052 * x - self.c
        }
    }
}

/// Collision stopping power (MeV/cm) from the Bethe formula with the
/// Rohrlich–Carlson terms for electrons (`positron = false`) or positrons.
pub fn bethe_collision(
    t: f64,
    i_ev: f64,
    electron_density_per_g: f64,
    density: f64,
    de: &DensityEffect,
    positron: bool,
) -> f64 {
    // 2π r_e² m c² N_A = 0.153537 MeV cm²/mol
    const K: f64 = 0.153_537;
    let tau = t / ELECTRON_MASS;
    let gamma = tau + 1.0;
    let beta2 = 1.0 - 1.0 / (gamma * gamma);
    let i = i_ev * 1e-6 / ELECTRON_MASS;
    let f = if positron {
        let y = 1.0 / (tau + 2.0);
        2.0 * std::f64::consts::LN_2 - beta2 / 12.0 * (23.0 + 14.0 * y + 10.0 * y * y + 4.0 * y * y * y)
    } else {
        1.0 - beta2 + (tau * tau / 8.0 - (2.0 * tau + 1.0) * std::f64::consts::LN_2) / (gamma * gamma)
    };
    let bracket = (tau * tau * (tau + 2.0) / (2.0 * i * i)).ln() + f - de.delta(t);
    (K * electron_density_per_g / beta2 * bracket * density).max(0.0)
}

/// 2π r_e² m c² N_A, MeV cm²/mol.
const K_COLLISION: f64 = 0.153_537;

/// Energy-transfer dependent part of the restricted collision stopping power
/// (Møller for electrons, Bhabha for positrons), with the transfer `d` in units of m c².
fn restricted_term(tau: f64, d: f64, positron: bool) -> f64 {
    let gamma = tau + 1.0;
    let beta2 = 1.0 - 1.0 / (gamma * gamma);
    if positron {
        let y = 1.0 / (tau + 2.0);
        let (d2, d3, d4) = (0.5 * d * d, d * d * d / 3.0, 0.25 * d * d * d * d);
        (tau * d).ln() - beta2 / tau * (tau + 2.0 * d - y * (3.0 * d2 + y * (d - d3 + y * (d2 - tau * d3 + d4))))
    } else {
        -1.0 - beta2
            + ((tau - d) * d).ln()
            + tau / (tau - d)
            + (0.5 * d * d + (2.0 * tau + 1.0) * (1.0 - d / tau).ln()) / (gamma * gamma)
    }
}

/// Largest energy a knock-on electron can take (MeV): half the kinetic energy
/// for electrons (the faster one is the primary), all of it for positrons.
pub fn max_delta_energy(t: f64, positron: bool) -> f64 {
    if positron {
        t
    } else {
        0.5 * t
    }
}

/// Collision stopping power restricted to energy transfers below `cut` (MeV/cm):
/// the unrestricted Bethe value minus the share of the hard collisions.
pub fn restricted_collision(
    full: f64,
    t: f64,
    cut: f64,
    electron_density_per_g: f64,
    density: f64,
    positron: bool,
) -> f64 {
    let wmax = max_delta_energy(t, positron);
    if cut >= wmax {
        return full;
    }
    let tau = t / ELECTRON_MASS;
    let gamma = tau + 1.0;
    let beta2 = 1.0 - 1.0 / (gamma * gamma);
    let hard =
        restricted_term(tau, wmax / ELECTRON_MASS, positron) - restricted_term(tau, cut / ELECTRON_MASS, positron);
    (full - K_COLLISION * electron_density_per_g * density / beta2 * hard).max(0.0)
}

/// Energy-loss straggling of the soft collisions: the variance of the energy
/// lost in collisions with transfers below `cut`, per unit path length
/// (MeV²/cm). It is the second moment of the Møller (electrons) or Bhabha
/// (positrons) cross section, ∫₀^W_c W² dΣ/dW dW, in closed form (free
/// electrons; the transfers near the ionisation energies add little to it).
pub fn soft_straggling(t: f64, cut: f64, electron_density_per_g: f64, density: f64, positron: bool) -> f64 {
    let xc = cut.min(max_delta_energy(t, positron)) / t;
    let gamma = t / ELECTRON_MASS + 1.0;
    let gamma2 = gamma * gamma;
    let beta2 = 1.0 - 1.0 / gamma2;
    let n = K_COLLISION * electron_density_per_g * density;
    if positron {
        // x² dσ/dx ∝ 1/β² − b1 x + b2 x² − b3 x³ + b4 x⁴
        let y = 1.0 / (1.0 + gamma);
        let y2 = y * y;
        let y12 = 1.0 - 2.0 * y;
        let b1 = 2.0 - y2;
        let b2 = y12 * (3.0 + y2);
        let y122 = y12 * y12;
        let b4 = y122 * y12;
        let b3 = b4 + y122;
        let i = xc / beta2 - b1 * xc * xc / 2.0 + b2 * xc.powi(3) / 3.0 - b3 * xc.powi(4) / 4.0 + b4 * xc.powi(5) / 5.0;
        (n * t * i).max(0.0)
    } else {
        // x² dσ/dx ∝ 1 + x²/(1−x)² + g² x² − gg x/(1−x)
        let g2 = ((gamma - 1.0) / gamma).powi(2);
        let gg = (2.0 * gamma - 1.0) / gamma2;
        let l = (1.0 - xc).ln();
        let i = xc + (xc / (1.0 - xc) + 2.0 * l + xc) + g2 * xc.powi(3) / 3.0 + gg * (xc + l);
        (n * t / beta2 * i).max(0.0)
    }
}

/// Energy lost along a step in soft events, with mean `mean` and variance
/// `var` (MeV, MeV²), sampled as in PENELOPE: a Gaussian truncated to
/// (0, 2·mean) when the mean is larger than 3σ; a uniform distribution with
/// the same two moments when it is between √3σ and 3σ; otherwise a mixture of
/// no loss and a uniform loss, again with the same two moments.
pub fn sample_soft_loss(mean: f64, var: f64, rng: &mut impl Rng) -> f64 {
    if mean <= 0.0 || var <= 0.0 {
        return mean.max(0.0);
    }
    let m2 = mean * mean;
    if m2 > 9.0 * var {
        let sigma = var.sqrt();
        loop {
            // Box–Muller
            let (u1, u2) = (1.0 - rng.uniform(), rng.uniform());
            let w = mean + sigma * (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
            if w > 0.0 && w < 2.0 * mean {
                return w;
            }
        }
    } else if m2 > 3.0 * var {
        let h = (3.0 * var).sqrt();
        mean - h + 2.0 * h * rng.uniform()
    } else {
        let w2 = 1.5 * (m2 + var) / mean;
        if rng.uniform() < 2.0 * mean / w2 {
            w2 * rng.uniform()
        } else {
            0.0
        }
    }
}

/// Macroscopic cross section (1/cm) for knock-on electrons above `cut`
/// (Møller for electrons, Bhabha for positrons; atomic binding neglected).
pub fn delta_cross_section(t: f64, cut: f64, electron_density_per_g: f64, density: f64, positron: bool) -> f64 {
    let wmax = max_delta_energy(t, positron);
    if cut >= wmax {
        return 0.0;
    }
    let (xmin, xmax) = (cut / t, wmax / t);
    let gamma = t / ELECTRON_MASS + 1.0;
    let gamma2 = gamma * gamma;
    let beta2 = 1.0 - 1.0 / gamma2;
    let bracket = if positron {
        let y = 1.0 / (1.0 + gamma);
        let y2 = y * y;
        let y12 = 1.0 - 2.0 * y;
        let b1 = 2.0 - y2;
        let b2 = y12 * (3.0 + y2);
        let y122 = y12 * y12;
        let b4 = y122 * y12;
        let b3 = b4 + y122;
        (xmax - xmin)
            * (1.0 / (beta2 * xmin * xmax) + b2 - 0.5 * b3 * (xmin + xmax)
                + b4 * (xmin * xmin + xmin * xmax + xmax * xmax) / 3.0)
            - b1 * (xmax / xmin).ln()
    } else {
        let gg = (2.0 * gamma - 1.0) / gamma2;
        ((xmax - xmin) * (1.0 - gg + 1.0 / (xmin * xmax) + 1.0 / ((1.0 - xmin) * (1.0 - xmax)))
            - gg * (xmax * (1.0 - xmin) / (xmin * (1.0 - xmax))).ln())
            / beta2
    };
    (K_COLLISION * electron_density_per_g * density / t * bracket).max(0.0)
}

/// Kinetic energy (MeV) of a knock-on electron above `cut`, sampled from the
/// Møller or Bhabha cross section.
pub fn sample_delta_energy(t: f64, cut: f64, positron: bool, rng: &mut impl Rng) -> f64 {
    let (xmin, xmax) = (cut / t, max_delta_energy(t, positron) / t);
    let gamma = t / ELECTRON_MASS + 1.0;
    let gamma2 = gamma * gamma;
    let beta2 = 1.0 - 1.0 / gamma2;
    // 1/x² is sampled exactly; the rest of the cross section by rejection
    let draw = |rng: &mut dyn FnMut() -> f64| {
        let u = rng();
        xmin * xmax / (xmin * (1.0 - u) + xmax * u)
    };
    let mut uni = || rng.uniform();
    if positron {
        let y = 1.0 / (1.0 + gamma);
        let y2 = y * y;
        let y12 = 1.0 - 2.0 * y;
        let b1 = 2.0 - y2;
        let b2 = y12 * (3.0 + y2);
        let y122 = y12 * y12;
        let b4 = y122 * y12;
        let b3 = b4 + y122;
        let yy = xmax * xmax;
        let grej = 1.0 + (yy * yy * b4 - xmin * xmin * xmin * b3 + yy * b2 - xmin * b1) * beta2;
        loop {
            let x = draw(&mut uni);
            let x2 = x * x;
            let z = 1.0 + (x2 * x2 * b4 - x * x2 * b3 + x2 * b2 - x * b1) * beta2;
            if grej * uni() <= z {
                return x * t;
            }
        }
    } else {
        let gg = (2.0 * gamma - 1.0) / gamma2;
        let y = 1.0 - xmax;
        let grej = 1.0 - gg * xmax + xmax * xmax * (1.0 - gg + (1.0 - gg * y) / (y * y));
        loop {
            let x = draw(&mut uni);
            let y = 1.0 - x;
            let z = 1.0 - gg * x + x * x * (1.0 - gg + (1.0 - gg * y) / (y * y));
            if grej * uni() <= z {
                return x * t;
            }
        }
    }
}

/// Classical electron radius, cm (CODATA 2018).
pub const ELECTRON_RADIUS: f64 = 2.817_940_326_2e-13;

/// Heitler cross section (cm² per electron) for the two-photon annihilation
/// of a positron of kinetic energy `t` (MeV) with a free electron at rest.
pub fn heitler_cross_section(t: f64) -> f64 {
    if t <= 0.0 {
        return 0.0;
    }
    let g = t / ELECTRON_MASS + 1.0;
    let s = (g * g - 1.0).sqrt();
    std::f64::consts::PI * ELECTRON_RADIUS * ELECTRON_RADIUS / (g + 1.0)
        * ((g * g + 4.0 * g + 1.0) / (g * g - 1.0) * (g + s).ln() - (g + 3.0) / s)
}

/// Annihilation in flight of a positron of kinetic energy `t` moving along
/// `dir`, with an electron at rest: the energies and directions of the two
/// photons, ((E₁, d₁), (E₂, d₂)). The energy fraction of the first photon is
/// sampled from the Heitler cross section (method of Geant4's
/// G4eeToTwoGammaModel); its direction follows from the kinematics, and the
/// second photon takes the rest of the energy and momentum.
pub fn sample_annihilation(t: f64, dir: Vec3, rng: &mut impl Rng) -> ((f64, Vec3), (f64, Vec3)) {
    let tau = t / ELECTRON_MASS;
    let gam = tau + 1.0;
    let tau2 = tau + 2.0;
    let sqgrate = 0.5 * (tau / tau2).sqrt();
    let sqg2m1 = (tau * tau2).sqrt();
    let (emin, emax) = (0.5 - sqgrate, 0.5 + sqgrate);
    let ln_ratio = (emax / emin).ln();
    let eps = loop {
        let eps = emin * (ln_ratio * rng.uniform()).exp();
        let reject = 1.0 - eps + (2.0 * gam * eps - 1.0) / (eps * tau2 * tau2);
        if reject >= rng.uniform() {
            break eps;
        }
    };
    let total = t + 2.0 * ELECTRON_MASS;
    let cos = ((eps * tau2 - 1.0) / (eps * sqg2m1)).clamp(-1.0, 1.0);
    let e1 = eps * total;
    let d1 = dir.rotate(cos, 2.0 * std::f64::consts::PI * rng.uniform());
    // momentum conservation: p₂ = p₊ − p₁ (MeV/c)
    let p_pos = (t * (t + 2.0 * ELECTRON_MASS)).sqrt();
    let p2 = dir * p_pos - d1 * e1;
    let d2 = if p2.norm() > 0.0 { p2.normalized() } else { -d1 };
    ((e1, d1), (total - e1, d2))
}

/// Directions after a knock-on collision: (primary, δ-ray), from energy and
/// momentum conservation with the target electron at rest.
pub fn delta_directions(t: f64, w: f64, dir: Vec3, rng: &mut impl Rng) -> (Vec3, Vec3) {
    let m = ELECTRON_MASS;
    let p0 = (t * (t + 2.0 * m)).sqrt();
    let pd = (w * (w + 2.0 * m)).sqrt();
    let cos_d = (w * (t + 2.0 * m) / (pd * p0)).min(1.0);
    let phi = 2.0 * std::f64::consts::PI * rng.uniform();
    let dd = dir.rotate(cos_d, phi);
    let rest = dir * p0 - dd * pd;
    let n = rest.norm();
    (if n > 0.0 { rest * (1.0 / n) } else { dir }, dd)
}

/// One bremsstrahlung spectrum prepared for sampling (reduced photon energy κ = k/E).
#[derive(Debug, Clone)]
struct BremTable {
    ln_e: f64,
    kappa: Vec<f64>,
    density: Vec<f64>,
    /// ∫₀^κ p, and ∫₀^κ κ p, at the points.
    cdf: Vec<f64>,
    moment: Vec<f64>,
}

impl BremTable {
    fn new(s: &BremSpectrum) -> BremTable {
        let n = s.kappa.len();
        let (mut cdf, mut moment) = (vec![0.0; n], vec![0.0; n]);
        for i in 1..n {
            let (a, b, fa, fb) = (s.kappa[i - 1], s.kappa[i], s.density[i - 1], s.density[i]);
            cdf[i] = cdf[i - 1] + 0.5 * (fa + fb) * (b - a);
            moment[i] = moment[i - 1] + (b - a) / 6.0 * (fa * (2.0 * a + b) + fb * (a + 2.0 * b));
        }
        let norm = cdf[n - 1].max(1e-300);
        BremTable {
            ln_e: s.energy.ln(),
            kappa: s.kappa.clone(),
            density: s.density.iter().map(|v| v / norm).collect(),
            cdf: cdf.iter().map(|v| v / norm).collect(),
            moment: moment.iter().map(|v| v / norm).collect(),
        }
    }

    /// (∫₀^x p, ∫₀^x κ p)
    fn integrals(&self, x: f64) -> (f64, f64) {
        let n = self.kappa.len();
        if x <= self.kappa[0] {
            return (0.0, 0.0);
        }
        if x >= self.kappa[n - 1] {
            return (1.0, self.moment[n - 1]);
        }
        let i = self.kappa.partition_point(|&v| v <= x) - 1;
        let (a, fa) = (self.kappa[i], self.density[i]);
        let slope = (self.density[i + 1] - fa) / (self.kappa[i + 1] - a);
        let h = x - a;
        let fx = fa + slope * h;
        let c = self.cdf[i] + 0.5 * (fa + fx) * h;
        let m = self.moment[i] + h / 6.0 * (fa * (2.0 * a + x) + fx * (a + 2.0 * x));
        (c, m)
    }

    /// κ sampled above `x0`.
    fn sample_above(&self, x0: f64, rng: &mut impl Rng) -> f64 {
        let c0 = self.integrals(x0).0;
        let u = c0 + rng.uniform() * (1.0 - c0);
        let n = self.kappa.len();
        let i = (self.cdf.partition_point(|&v| v <= u)).clamp(1, n - 1) - 1;
        let (a, fa) = (self.kappa[i], self.density[i]);
        let h = self.kappa[i + 1] - a;
        let slope = (self.density[i + 1] - fa) / h;
        let r = u - self.cdf[i];
        // fa·x + slope·x²/2 = r
        let x = if slope.abs() * h < 1e-9 * fa.max(1e-300) {
            r / fa.max(1e-300)
        } else {
            let disc = (fa * fa + 2.0 * slope * r).max(0.0);
            2.0 * r / (fa + disc.sqrt()).max(1e-300)
        };
        (a + x.clamp(0.0, h)).max(x0)
    }
}

/// One elastic angular distribution in x = 1 − cos θ, with its cumulative
/// distribution and first moment at the nodes (the density is linear between nodes).
#[derive(Debug, Clone)]
struct XTable {
    ln_e: f64,
    x: Vec<f64>,
    f: Vec<f64>,
    /// P(X ≤ x_i)
    cdf: Vec<f64>,
    /// ∫₀^{x_i} x f(x) dx
    m1: Vec<f64>,
}

impl XTable {
    fn new(a: &ElasticAngular) -> XTable {
        let (x, f) = (a.x.clone(), a.density.clone());
        let n = x.len();
        let (mut cdf, mut m1) = (vec![0.0; n], vec![0.0; n]);
        for i in 1..n {
            let h = x[i] - x[i - 1];
            cdf[i] = cdf[i - 1] + 0.5 * (f[i] + f[i - 1]) * h;
            m1[i] = m1[i - 1] + h / 6.0 * (f[i - 1] * (2.0 * x[i - 1] + x[i]) + f[i] * (x[i - 1] + 2.0 * x[i]));
        }
        let norm = cdf[n - 1].max(1e-300);
        cdf.iter_mut().for_each(|c| *c /= norm);
        m1.iter_mut().for_each(|m| *m /= norm);
        let f = f.iter().map(|v| v / norm).collect();
        XTable {
            ln_e: a.energy.ln(),
            x,
            f,
            cdf,
            m1,
        }
    }

    fn mean(&self) -> f64 {
        *self.m1.last().unwrap()
    }

    /// (P(X ≤ y), ∫₀^y x f dx)
    fn below(&self, y: f64) -> (f64, f64) {
        let n = self.x.len();
        if y <= self.x[0] {
            return (0.0, 0.0);
        }
        if y >= self.x[n - 1] {
            return (1.0, self.mean());
        }
        let i = self.x.partition_point(|&v| v <= y) - 1;
        let (x0, f0) = (self.x[i], self.f[i]);
        let s = (self.f[i + 1] - f0) / (self.x[i + 1] - x0);
        let u = y - x0;
        let p = self.cdf[i] + f0 * u + 0.5 * s * u * u;
        let m = self.m1[i] + x0 * f0 * u + (x0 * s + f0) * u * u / 2.0 + s * u * u * u / 3.0;
        (p, m)
    }

    /// Sample X given X > y.
    fn sample_above(&self, y: f64, rng: &mut impl Rng) -> f64 {
        let (p0, _) = self.below(y);
        let u = p0 + rng.uniform() * (1.0 - p0);
        let n = self.x.len();
        let i = (self.cdf.partition_point(|&c| c <= u).max(1) - 1).min(n - 2);
        let (x0, f0) = (self.x[i], self.f[i]);
        let h = self.x[i + 1] - x0;
        let s = (self.f[i + 1] - f0) / h;
        let r = (u - self.cdf[i]).max(0.0);
        // solve f0 d + s d²/2 = r for d in [0, h]
        let d = if s.abs() * h < 1e-9 * f0.max(1e-300) || s == 0.0 {
            r / f0.max(1e-300)
        } else {
            let disc = (f0 * f0 + 2.0 * s * r).max(0.0);
            (disc.sqrt() - f0) / s
        };
        (x0 + d.clamp(0.0, h)).max(y)
    }
}

/// Screened-Rutherford cumulative distribution in x = 1 − cos θ, F(x) ∈ [0, 1].
#[inline]
fn sr_cdf(eta: f64, x: f64) -> f64 {
    (1.0 + eta) * x / (x + 2.0 * eta)
}

/// Inverse of `sr_cdf`.
#[inline]
fn sr_inv(eta: f64, u: f64) -> f64 {
    (2.0 * eta * u / ((1.0 + eta) - u).max(1e-300)).min(2.0)
}

/// Screening parameter of the screened-Rutherford distribution with mean `mean_x`.
fn screening_of(mean_x: f64) -> f64 {
    if mean_x >= MS_T_MAX {
        1e6
    } else {
        screening_for_mean(mean_x.max(MS_T_MIN))
    }
}

/// Large-angle elastic scattering of one element.
///
/// The library tabulates the angular distribution at sparse energies (none
/// between 256 keV and 10 MeV). Each table is written in the reduced variable
/// u = F_η(x) of the screened-Rutherford distribution with the same mean, so
/// that only its departure from screened Rutherford is interpolated in ln E;
/// at energy E, u is mapped back with the screening parameter of the mean
/// 1 − ⟨cos θ⟩ interpolated log-log (the one that gives λ₁). The tail always
/// reaches x = 2 (backscattering).
#[derive(Debug, Clone)]
pub struct ElasticSampler {
    tables: Vec<XTable>,
    /// Screening parameter of each table.
    eta: Vec<f64>,
}

impl ElasticSampler {
    pub fn new(a: &[ElasticAngular]) -> ElasticSampler {
        let tables: Vec<XTable> = a.iter().filter(|t| t.x.len() >= 2).map(XTable::new).collect();
        let eta = tables.iter().map(|t| screening_of(t.mean())).collect();
        ElasticSampler { tables, eta }
    }

    fn bracket(&self, e: f64) -> (usize, usize, f64) {
        let n = self.tables.len();
        let le = e.ln();
        if n <= 1 || le <= self.tables[0].ln_e {
            return (0, 0, 0.0);
        }
        if le >= self.tables[n - 1].ln_e {
            return (n - 1, n - 1, 0.0);
        }
        let i = self.tables.partition_point(|t| t.ln_e <= le) - 1;
        let f = (le - self.tables[i].ln_e) / (self.tables[i + 1].ln_e - self.tables[i].ln_e);
        (i, i + 1, f)
    }

    /// At energy `e`, with mean `mean_x` of x and cut-off `xc`: (fraction of
    /// collisions with x > xc, ⟨x; x > xc⟩, ⟨x⟩ of the model,
    /// ⟨(3/2) x (2 − x); x ≤ xc⟩, the soft part of 1 − ⟨P₂(cos θ)⟩).
    pub fn split(&self, e: f64, mean_x: f64, xc: f64) -> (f64, f64, f64, f64) {
        if self.tables.is_empty() {
            return (0.0, 0.0, mean_x, 0.0);
        }
        let eta_e = screening_of(mean_x);
        let uc = sr_cdf(eta_e, xc);
        let (i, j, w) = self.bracket(e);
        let (mut hard, mut hard_mean, mut mean, mut soft2) = (0.0, 0.0, 0.0, 0.0);
        for (k, wk) in [(i, 1.0 - w), (j, w)] {
            if wk == 0.0 {
                continue;
            }
            let t = &self.tables[k];
            let eta_t = self.eta[k];
            let map = |y: f64| sr_inv(eta_e, sr_cdf(eta_t, y));
            let yc = sr_inv(eta_t, uc);
            let (p, _) = t.below(yc);
            hard += wk * (1.0 - p);
            // ∫ map(y) f(y) dy over each panel (Simpson), split at yc
            let (mut above, mut all) = (0.0, 0.0);
            let (mut above2, mut all2) = (0.0, 0.0);
            let p2 = |y: f64| {
                let x = map(y);
                1.5 * x * (2.0 - x)
            };
            for n in 1..t.x.len() {
                let (a, b) = (t.x[n - 1], t.x[n]);
                let fa = t.f[n - 1];
                let fb = t.f[n];
                let simpson = |g: &dyn Fn(f64) -> f64, lo: f64, hi: f64| {
                    let fl = fa + (fb - fa) * (lo - a) / (b - a);
                    let fh = fa + (fb - fa) * (hi - a) / (b - a);
                    let m = 0.5 * (lo + hi);
                    let fm = 0.5 * (fl + fh);
                    (hi - lo) / 6.0 * (g(lo) * fl + 4.0 * g(m) * fm + g(hi) * fh)
                };
                let whole = simpson(&map, a, b);
                let whole2 = simpson(&p2, a, b);
                all += whole;
                all2 += whole2;
                if yc <= a {
                    above += whole;
                    above2 += whole2;
                } else if yc < b {
                    above += simpson(&map, yc, b);
                    above2 += simpson(&p2, yc, b);
                }
            }
            hard_mean += wk * above;
            mean += wk * all;
            soft2 += wk * (all2 - above2);
        }
        (hard, hard_mean, mean, soft2.max(0.0))
    }

    /// Sample x = 1 − cos θ of a collision with x > xc.
    pub fn sample(&self, e: f64, mean_x: f64, xc: f64, rng: &mut impl Rng) -> f64 {
        if self.tables.is_empty() {
            return xc;
        }
        let eta_e = screening_of(mean_x);
        let uc = sr_cdf(eta_e, xc);
        let (i, j, w) = self.bracket(e);
        // each table contributes in proportion to its weight × its fraction of
        // collisions above the cut-off
        let above = |k: usize| 1.0 - self.tables[k].below(sr_inv(self.eta[k], uc)).0;
        let (pi, pj) = ((1.0 - w) * above(i), w * above(j));
        let k = if rng.uniform() * (pi + pj) < pj { j } else { i };
        let eta_t = self.eta[k];
        let y = self.tables[k].sample_above(sr_inv(eta_t, uc), rng);
        sr_inv(eta_e, sr_cdf(eta_t, y)).clamp(xc, 2.0)
    }
}

/// Bremsstrahlung spectra of one element.
#[derive(Debug, Clone)]
pub struct BremSampler {
    tables: Vec<BremTable>,
}

impl BremSampler {
    pub fn new(spectra: &[BremSpectrum]) -> BremSampler {
        BremSampler {
            tables: spectra
                .iter()
                .filter(|s| s.kappa.len() >= 2)
                .map(BremTable::new)
                .collect(),
        }
    }

    /// Bracketing tables and the weight of the upper one (interpolation in ln E).
    fn bracket(&self, e: f64) -> (usize, usize, f64) {
        let n = self.tables.len();
        let le = e.ln();
        if n == 1 || le <= self.tables[0].ln_e {
            return (0, 0, 0.0);
        }
        if le >= self.tables[n - 1].ln_e {
            return (n - 1, n - 1, 0.0);
        }
        let i = self.tables.partition_point(|t| t.ln_e <= le) - 1;
        let f = (le - self.tables[i].ln_e) / (self.tables[i + 1].ln_e - self.tables[i].ln_e);
        (i, i + 1, f)
    }

    /// (fraction of the photons above `cut`, fraction of the radiated energy below `cut`) at energy `e`.
    pub fn fractions(&self, e: f64, cut: f64) -> (f64, f64) {
        if self.tables.is_empty() {
            return (0.0, 1.0);
        }
        let x = cut / e;
        let (i, j, f) = self.bracket(e);
        let at = |t: &BremTable| {
            let (c, m) = t.integrals(x);
            (1.0 - c, m / t.moment[t.moment.len() - 1].max(1e-300))
        };
        let (hi, si) = at(&self.tables[i]);
        let (hj, sj) = at(&self.tables[j]);
        if x >= 1.0 {
            return (0.0, 1.0);
        }
        ((1.0 - f) * hi + f * hj, (1.0 - f) * si + f * sj)
    }

    /// Photon energy (MeV) above `cut` for an electron of energy `e`.
    pub fn sample(&self, e: f64, cut: f64, rng: &mut impl Rng) -> f64 {
        let (i, j, f) = self.bracket(e);
        let t = if rng.uniform() < f {
            &self.tables[j]
        } else {
            &self.tables[i]
        };
        (t.sample_above(cut / e, rng) * e).clamp(cut, e)
    }
}

/// Direction of a bremsstrahlung photon: a dipole distribution in the rest
/// frame of the electron, boosted to the laboratory (typical angle m c²/E).
pub fn brem_photon_direction(t: f64, dir: Vec3, rng: &mut impl Rng) -> Vec3 {
    let gamma = t / ELECTRON_MASS + 1.0;
    let beta = (1.0 - 1.0 / (gamma * gamma)).sqrt();
    let c0 = 2.0 * rng.uniform() - 1.0;
    let cos = ((c0 + beta) / (1.0 + beta * c0)).clamp(-1.0, 1.0);
    dir.rotate(cos, 2.0 * std::f64::consts::PI * rng.uniform())
}

/// Electron and positron tables of one material.
#[derive(Debug, Clone)]
pub struct ElectronMaterial {
    pub mean_excitation_ev: f64,
    /// Knock-on electrons above this energy are produced (MeV).
    pub delta_cut: f64,
    /// Bremsstrahlung photons above this energy are produced (MeV).
    pub brem_cut: f64,
    /// Restricted stopping power (soft collisions + soft radiative), MeV/cm.
    pub stopping_minus: Vec<f64>,
    pub stopping_plus: Vec<f64>,
    /// Unrestricted (total) stopping power, MeV/cm, for reports and checks.
    pub stopping_full_minus: Vec<f64>,
    pub stopping_full_plus: Vec<f64>,
    /// 1/λ₁, the inverse elastic transport mean free path, 1/cm.
    pub inv_transport: Vec<f64>,
    /// Variance of the soft collision loss per unit path, MeV²/cm (straggling).
    pub straggling_minus: Vec<f64>,
    pub straggling_plus: Vec<f64>,
    /// Range with the restricted stopping power, from the cut-off energy, cm.
    pub range_minus: Vec<f64>,
    pub range_plus: Vec<f64>,
    /// CSDA range (unrestricted stopping power), cm.
    pub csda_range_minus: Vec<f64>,
    /// Macroscopic cross sections of the hard events, 1/cm.
    pub sigma_delta_minus: Vec<f64>,
    pub sigma_delta_plus: Vec<f64>,
    pub sigma_brem: Vec<f64>,
    /// Macroscopic cross section of positron annihilation in flight, 1/cm.
    pub sigma_annihilation: Vec<f64>,
    /// Hard bremsstrahlung cross section of each element, 1/cm.
    brem_partial: Vec<Vec<f64>>,
    brem: Vec<BremSampler>,
    /// Mixed elastic scattering: collisions with x = 1 − cos θ above the
    /// cut-off `elastic_cut` are simulated one by one (macroscopic cross
    /// section `sigma_elastic`, 1/cm); the softer ones add up to the
    /// multiple-scattering deflection of each step, with transport mean free
    /// path 1/`inv_transport_soft`.
    pub elastic_cut: Vec<f64>,
    pub sigma_elastic: Vec<f64>,
    pub inv_transport_soft: Vec<f64>,
    /// 1/λ₂ of the soft collisions, 1/cm (second transport mean free path).
    pub inv_transport2_soft: Vec<f64>,
    /// Hard elastic cross section of each element (1/cm) and its mean x.
    elastic_partial: Vec<Vec<f64>>,
    elastic_mean: Vec<Vec<f64>>,
    elastic: Vec<ElasticSampler>,
    /// Radiative stopping power, total and soft (below `brem_cut`), MeV/cm.
    rad_full: Vec<f64>,
    rad_soft: Vec<f64>,
    /// Electrons per gram / Avogadro (Σ w Z/A) and density (g/cm³).
    z_over_a: f64,
    density: f64,
    condensed: bool,
}

/// Mean free path between hard elastic collisions, in units of λ₁: the
/// cut-off angle is chosen so that this holds (or every collision is hard).
pub const ELASTIC_HARD_LAMBDA: f64 = 1.0;

#[inline]
fn lerp(v: &[f64], (i, f): (usize, f64)) -> f64 {
    v[i] + (v[i + 1] - v[i]) * f
}

/// Energy for a given range by inverting a monotonic range table.
pub(crate) fn energy_at_range(grid: &Grid, range: &[f64], r: f64) -> f64 {
    if r <= range[0] {
        return grid.energies[0] * (r / range[0].max(1e-300)).max(0.0);
    }
    let n = range.len();
    if r >= range[n - 1] {
        return grid.energies[n - 1];
    }
    let i = range.partition_point(|&v| v <= r) - 1;
    let f = (r - range[i]) / (range[i + 1] - range[i]);
    // interpolate in ln E, consistent with the grid
    (grid.energies[i].ln() + f * (grid.energies[i + 1].ln() - grid.energies[i].ln())).exp()
}

/// Linear interpolation in a table (x, y), constant beyond its ends: the
/// same as `Table::eval`, without building a `Table`.
fn eval_table(x: &[f64], y: &[f64], e: f64) -> f64 {
    let n = x.len();
    if n == 0 {
        return 0.0;
    }
    if e <= x[0] {
        return y[0];
    }
    if e >= x[n - 1] {
        return y[n - 1];
    }
    let i = x.partition_point(|&v| v <= e) - 1;
    let (x0, x1, y0, y1) = (x[i], x[i + 1], y[i], y[i + 1]);
    if x1 == x0 {
        return y1;
    }
    y0 + (y1 - y0) * (e - x0) / (x1 - x0)
}

impl ElectronMaterial {
    /// `components`: (Z, mass fraction, atomic mass, atom density per cm³, electron data).
    /// `delta_cut` and `brem_cut` (MeV) separate continuous from discrete losses.
    pub fn new(
        grid: &Grid,
        density: f64,
        components: &[(u32, f64, f64, f64, &ElementElectron)],
        mean_excitation_override: Option<f64>,
        delta_cut: f64,
        brem_cut: f64,
    ) -> ElectronMaterial {
        let condensed = density > 0.01;
        let bragg: Vec<(u32, f64, f64)> = components.iter().map(|c| (c.0, c.1, c.2)).collect();
        let i_ev = mean_excitation_override.unwrap_or_else(|| bragg_mean_excitation(&bragg, condensed));
        let z_over_a: f64 = components.iter().map(|c| c.1 * c.0 as f64 / c.2).sum();
        let de = DensityEffect::new(i_ev, z_over_a, density, condensed);
        let n = grid.energies.len();
        let mut m = ElectronMaterial {
            mean_excitation_ev: i_ev,
            delta_cut,
            brem_cut,
            stopping_minus: vec![0.0; n],
            stopping_plus: vec![0.0; n],
            stopping_full_minus: vec![0.0; n],
            stopping_full_plus: vec![0.0; n],
            inv_transport: vec![0.0; n],
            straggling_minus: vec![0.0; n],
            straggling_plus: vec![0.0; n],
            range_minus: vec![0.0; n],
            range_plus: vec![0.0; n],
            csda_range_minus: vec![0.0; n],
            sigma_delta_minus: vec![0.0; n],
            sigma_delta_plus: vec![0.0; n],
            sigma_brem: vec![0.0; n],
            sigma_annihilation: vec![0.0; n],
            brem_partial: vec![vec![0.0; n]; components.len()],
            brem: components.iter().map(|c| BremSampler::new(&c.4.brem_spectra)).collect(),
            elastic_cut: vec![0.0; n],
            sigma_elastic: vec![0.0; n],
            inv_transport_soft: vec![0.0; n],
            inv_transport2_soft: vec![0.0; n],
            elastic_partial: vec![vec![0.0; n]; components.len()],
            elastic_mean: vec![vec![0.0; n]; components.len()],
            elastic: components
                .iter()
                .map(|c| ElasticSampler::new(&c.4.elastic_angular))
                .collect(),
            rad_full: vec![0.0; n],
            rad_soft: vec![0.0; n],
            z_over_a,
            density,
            condensed,
        };
        for (k, &e) in grid.energies.iter().enumerate() {
            let (mut s_rad, mut s_rad_soft, mut inv_tr, mut sig_brem) = (0.0, 0.0, 0.0, 0.0);
            for (ci, c) in components.iter().enumerate() {
                let el = c.4;
                let tab = |v: &Vec<f64>| eval_table(&el.energy, v, e);
                let rad = c.3 * BARN * tab(&el.stopping_radiative);
                let (hard, soft) = m.brem[ci].fractions(e, brem_cut);
                let sb = c.3 * BARN * tab(&el.brem_cross_section) * hard;
                s_rad += rad;
                s_rad_soft += rad * soft;
                // the atomic electrons also deflect the projectile: the elastic
                // (nuclear) Z² becomes Z(Z + 1), as in the multiple-scattering
                // theories of Molière and Bethe used by EGSnrc and Geant4
                let electrons = 1.0 + 1.0 / c.0 as f64;
                let tr = c.3 * BARN * tab(&el.elastic_transport) * electrons;
                let large = c.3 * BARN * tab(&el.elastic_large) * electrons;
                inv_tr += tr;
                m.elastic_partial[ci][k] = large;
                m.elastic_mean[ci][k] = if large > 0.0 { (tr / large).min(2.0) } else { 0.0 };
                m.brem_partial[ci][k] = sb;
                sig_brem += sb;
            }
            m.inv_transport[k] = inv_tr.max(1e-30);
            m.split_elastic(e, k);
            m.sigma_brem[k] = sig_brem;
            m.rad_full[k] = s_rad;
            m.rad_soft[k] = s_rad_soft;
        }
        m.fill_collisions(grid, &de);
        m
    }

    /// The same material at another density. Everything but the collision
    /// stopping power (through the density effect) is proportional to the
    /// density, so the tables are scaled and the collision part is computed
    /// again: the result is that of [`ElectronMaterial::new`] at `density`,
    /// at a small fraction of the cost. `None` when the material would change
    /// between gas and condensed phase (another mean excitation energy).
    pub fn with_density(&self, grid: &Grid, density: f64) -> Option<ElectronMaterial> {
        if (density > 0.01) != self.condensed || density <= 0.0 {
            return None;
        }
        let f = density / self.density;
        let mut m = self.clone();
        for v in [
            &mut m.inv_transport,
            &mut m.sigma_elastic,
            &mut m.inv_transport_soft,
            &mut m.inv_transport2_soft,
            &mut m.sigma_brem,
            &mut m.rad_full,
            &mut m.rad_soft,
        ] {
            v.iter_mut().for_each(|x| *x *= f);
        }
        for v in m.elastic_partial.iter_mut().chain(m.brem_partial.iter_mut()) {
            v.iter_mut().for_each(|x| *x *= f);
        }
        m.density = density;
        let de = DensityEffect::new(m.mean_excitation_ev, m.z_over_a, density, m.condensed);
        m.fill_collisions(grid, &de);
        Some(m)
    }

    /// Collision stopping powers, straggling, δ-ray and annihilation cross
    /// sections, and the ranges, from the radiative parts already filled.
    fn fill_collisions(&mut self, grid: &Grid, de: &DensityEffect) {
        let (i_ev, z_over_a, density, delta_cut) =
            (self.mean_excitation_ev, self.z_over_a, self.density, self.delta_cut);
        let m = self;
        for (k, &e) in grid.energies.iter().enumerate() {
            let (s_rad, s_rad_soft) = (m.rad_full[k], m.rad_soft[k]);
            m.sigma_annihilation[k] = AVOGADRO * z_over_a * density * heitler_cross_section(e);
            let col_minus = bethe_collision(e, i_ev, z_over_a, density, de, false);
            let col_plus = bethe_collision(e, i_ev, z_over_a, density, de, true);
            m.stopping_full_minus[k] = col_minus + s_rad;
            m.stopping_full_plus[k] = col_plus + s_rad;
            m.stopping_minus[k] = restricted_collision(col_minus, e, delta_cut, z_over_a, density, false) + s_rad_soft;
            m.stopping_plus[k] = restricted_collision(col_plus, e, delta_cut, z_over_a, density, true) + s_rad_soft;
            m.straggling_minus[k] = soft_straggling(e, delta_cut, z_over_a, density, false);
            m.straggling_plus[k] = soft_straggling(e, delta_cut, z_over_a, density, true);
            m.sigma_delta_minus[k] = delta_cross_section(e, delta_cut, z_over_a, density, false);
            m.sigma_delta_plus[k] = delta_cross_section(e, delta_cut, z_over_a, density, true);
        }
        // ranges: R(E0) assumes S constant below the first point (tiny), then trapezoid in E
        let n = grid.energies.len();
        for (range, s) in [
            (&mut m.range_minus, &m.stopping_minus),
            (&mut m.range_plus, &m.stopping_plus),
            (&mut m.csda_range_minus, &m.stopping_full_minus),
        ] {
            range[0] = grid.energies[0] / s[0].max(1e-30);
            for k in 1..n {
                let de = grid.energies[k] - grid.energies[k - 1];
                range[k] = range[k - 1] + 0.5 * de * (1.0 / s[k].max(1e-30) + 1.0 / s[k - 1].max(1e-30));
            }
        }
    }

    /// Choose the elastic cut-off at grid point `k` (energy `e`): on entry
    /// `elastic_partial` holds the large-angle cross sections; on exit, their
    /// hard parts.
    fn split_elastic(&mut self, e: f64, k: usize) {
        let nel = self.elastic.len();
        let total: f64 = (0..nel).map(|i| self.elastic_partial[i][k]).sum();
        let target = self.inv_transport[k] / ELASTIC_HARD_LAMBDA;
        let eval = |m: &ElectronMaterial, xc: f64| -> (f64, f64, Vec<f64>, f64) {
            let mut hard = 0.0;
            let mut soft = 0.0;
            let mut soft2 = 0.0;
            let mut parts = vec![0.0; nel];
            for (i, part) in parts.iter_mut().enumerate() {
                let sig = m.elastic_partial[i][k];
                if sig <= 0.0 {
                    continue;
                }
                let (h, hm, _, s2) = m.elastic[i].split(e, m.elastic_mean[i][k], xc);
                *part = sig * h;
                hard += sig * h;
                // transport of the hard collisions
                soft += sig * hm;
                soft2 += sig * s2;
            }
            (hard, soft, parts, soft2)
        };
        let xc = if total <= target {
            0.0
        } else {
            // the hard cross section falls as the cut-off rises: bisection in ln x
            let (mut lo, mut hi) = ((1e-12f64).ln(), (2.0f64).ln());
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if eval(self, mid.exp()).0 > target {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            (0.5 * (lo + hi)).exp()
        };
        let (hard, hard_tr, parts, soft2) = eval(self, xc);
        self.inv_transport2_soft[k] = soft2;
        self.elastic_cut[k] = xc;
        self.sigma_elastic[k] = hard;
        // the soft collisions carry the rest of the transport cross section,
        // so that hard + soft give exactly λ₁
        self.inv_transport_soft[k] = (self.inv_transport[k] - hard_tr).max(0.0);
        for (i, v) in parts.into_iter().enumerate() {
            self.elastic_partial[i][k] = v;
        }
    }

    /// 1/λ₁ of the soft elastic collisions (multiple scattering), 1/cm.
    #[inline]
    pub fn inv_transport_soft(&self, grid: &Grid, e: f64) -> f64 {
        lerp(&self.inv_transport_soft, grid.locate(e)).max(0.0)
    }

    /// 1/λ₂ of the soft elastic collisions, 1/cm.
    #[inline]
    pub fn inv_transport2_soft(&self, grid: &Grid, e: f64) -> f64 {
        lerp(&self.inv_transport2_soft, grid.locate(e)).max(0.0)
    }

    /// Hard elastic cross section, 1/cm.
    #[inline]
    pub fn hard_elastic(&self, grid: &Grid, e: f64) -> f64 {
        lerp(&self.sigma_elastic, grid.locate(e)).max(0.0)
    }

    /// x = 1 − cos θ of a hard elastic collision at energy `e`.
    pub fn sample_elastic(&self, grid: &Grid, e: f64, rng: &mut impl Rng) -> f64 {
        let at = grid.locate(e);
        let xc = lerp(&self.elastic_cut, at);
        let total: f64 = self.elastic_partial.iter().map(|v| lerp(v, at)).sum();
        let mut u = rng.uniform() * total;
        let mut pick = self.elastic.len() - 1;
        for (i, v) in self.elastic_partial.iter().enumerate() {
            u -= lerp(v, at);
            if u <= 0.0 {
                pick = i;
                break;
            }
        }
        let mean = lerp(&self.elastic_mean[pick], at);
        self.elastic[pick].sample(e, mean, xc, rng)
    }

    #[inline]
    pub fn range(&self, grid: &Grid, e: f64, positron: bool) -> f64 {
        lerp(
            if positron { &self.range_plus } else { &self.range_minus },
            grid.locate(e),
        )
    }

    #[inline]
    pub fn energy_after(&self, grid: &Grid, range: f64, positron: bool) -> f64 {
        energy_at_range(grid, if positron { &self.range_plus } else { &self.range_minus }, range)
    }

    #[inline]
    pub fn transport_mfp(&self, grid: &Grid, e: f64) -> f64 {
        1.0 / lerp(&self.inv_transport, grid.locate(e))
    }

    /// Variance of the soft collision loss per unit path (MeV²/cm) at energy `e`.
    #[inline]
    pub fn straggling(&self, grid: &Grid, e: f64, positron: bool) -> f64 {
        lerp(
            if positron {
                &self.straggling_plus
            } else {
                &self.straggling_minus
            },
            grid.locate(e),
        )
    }

    /// Restricted stopping power (MeV/cm) at energy `e`.
    pub fn stopping(&self, grid: &Grid, e: f64, positron: bool) -> f64 {
        lerp(
            if positron {
                &self.stopping_plus
            } else {
                &self.stopping_minus
            },
            grid.locate(e),
        )
    }

    /// Unrestricted (total) stopping power (MeV/cm) at energy `e`.
    pub fn total_stopping(&self, grid: &Grid, e: f64, positron: bool) -> f64 {
        lerp(
            if positron {
                &self.stopping_full_plus
            } else {
                &self.stopping_full_minus
            },
            grid.locate(e),
        )
    }

    /// CSDA range (cm) of an electron of energy `e`.
    pub fn csda_range(&self, grid: &Grid, e: f64) -> f64 {
        lerp(&self.csda_range_minus, grid.locate(e))
    }

    /// Macroscopic cross sections (1/cm) of (knock-on, bremsstrahlung) hard events.
    #[inline]
    pub fn hard(&self, grid: &Grid, e: f64, positron: bool) -> (f64, f64) {
        let at = grid.locate(e);
        let d = lerp(
            if positron {
                &self.sigma_delta_plus
            } else {
                &self.sigma_delta_minus
            },
            at,
        );
        (d.max(0.0), lerp(&self.sigma_brem, at).max(0.0))
    }

    /// Macroscopic cross section (1/cm) of annihilation in flight of a positron of energy `e`.
    #[inline]
    pub fn annihilation(&self, grid: &Grid, e: f64) -> f64 {
        lerp(&self.sigma_annihilation, grid.locate(e)).max(0.0)
    }

    /// Bremsstrahlung photon energy (MeV) for an electron of energy `e`.
    pub fn sample_brem(&self, grid: &Grid, e: f64, rng: &mut impl Rng) -> f64 {
        let at = grid.locate(e);
        let total: f64 = self.brem_partial.iter().map(|v| lerp(v, at)).sum();
        let mut u = rng.uniform() * total;
        let mut pick = self.brem.len() - 1;
        for (i, v) in self.brem_partial.iter().enumerate() {
            u -= lerp(v, at);
            if u <= 0.0 {
                pick = i;
                break;
            }
        }
        self.brem[pick].sample(e, self.brem_cut, rng)
    }
}

/// Mass stopping power helper for reporting (MeV cm²/g).
pub fn per_density(s: f64, density: f64) -> f64 {
    s / density
}

/// Sample cos θ for a step: screened-Rutherford shape whose mean cosine is
/// exp(−s/λ₁) (Goudsmit–Saunderson first moment).
pub fn sample_multiple_scattering(step: f64, lambda1: f64, rng: &mut impl Rng) -> f64 {
    let t = 1.0 - (-step / lambda1).exp(); // target ⟨1 − cos θ⟩
    if t >= MS_T_MAX {
        return 2.0 * rng.uniform() - 1.0;
    }
    if t <= MS_T_MIN {
        return 1.0;
    }
    let eta = screening_for_mean(t);
    let xi = rng.uniform();
    (1.0 - 2.0 * eta * xi / (1.0 - xi + eta)).clamp(-1.0, 1.0)
}

/// Sample cos θ of the soft elastic deflection over a step, from a distribution
/// with the first two moments of the Goudsmit–Saunderson solution:
/// ⟨cos θ⟩ = exp(−s/λ₁) and ⟨P₂(cos θ)⟩ = exp(−s/λ₂) (`k1` = s/λ₁, `k2` = s/λ₂).
/// The distribution is a mixture of no deflection and 1 − cos θ uniform in
/// [0, w] (as in PENELOPE's mixed simulation); when the two moments cannot be
/// met that way, the screened-Rutherford shape with the right mean is used.
pub fn sample_soft_scattering(k1: f64, k2: f64, rng: &mut impl Rng) -> f64 {
    let a1 = -(-k1).exp_m1(); // ⟨1 − μ⟩
    if a1 <= 1e-14 {
        return 1.0;
    }
    let e1 = 1.0 - a1;
    let mu2 = (1.0 + 2.0 * (-k2).exp()) / 3.0; // ⟨μ²⟩
    let a2 = 1.0 - 2.0 * e1 + mu2; // ⟨(1 − μ)²⟩
    let a = 4.0 * a1 * a1 / (3.0 * a2);
    let w = 1.5 * a2 / a1;
    if a2 > 0.0 && a <= 1.0 && w <= 2.0 {
        if rng.uniform() < a {
            1.0 - w * rng.uniform()
        } else {
            1.0
        }
    } else {
        sample_multiple_scattering(k1, 1.0, rng)
    }
}

const MS_T_MIN: f64 = 1e-12;
const MS_T_MAX: f64 = 0.999;
const MS_TABLE_POINTS: usize = 4096;

/// ⟨1 − μ⟩ of the screened-Rutherford distribution with screening parameter η.
fn screened_rutherford_mean(eta: f64) -> f64 {
    2.0 * eta * ((1.0 + eta) * ((1.0 + eta) / eta).ln() - 1.0)
}

/// η such that ⟨1 − μ⟩(η) = t, by bisection in ln η (used to build the table).
fn screening_by_bisection(t: f64) -> f64 {
    let (mut lo, mut hi) = ((1e-14f64).ln(), (1e6f64).ln());
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if screened_rutherford_mean(mid.exp()) < t {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (0.5 * (lo + hi)).exp()
}

/// Table variable: logit of t, close to ln t for small t and spread out
/// near t = 1, where η grows quickly.
fn logit(t: f64) -> f64 {
    (t / (1.0 - t)).ln()
}

/// ln η on an even grid of logit(t), from MS_T_MIN to MS_T_MAX.
fn screening_table() -> &'static [f64] {
    static TABLE: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        let (a, b) = (logit(MS_T_MIN), logit(MS_T_MAX));
        (0..MS_TABLE_POINTS)
            .map(|i| {
                let x = a + (b - a) * i as f64 / (MS_TABLE_POINTS - 1) as f64;
                screening_by_bisection(1.0 / (1.0 + (-x).exp())).ln()
            })
            .collect()
    })
}

/// η such that ⟨1 − μ⟩(η) = t, interpolated linearly in the table.
fn screening_for_mean(t: f64) -> f64 {
    let table = screening_table();
    let (a, b) = (logit(MS_T_MIN), logit(MS_T_MAX));
    let u = ((logit(t) - a) / (b - a) * (MS_TABLE_POINTS - 1) as f64).clamp(0.0, (MS_TABLE_POINTS - 1) as f64);
    let i = (u as usize).min(MS_TABLE_POINTS - 2);
    let f = u - i as f64;
    (table[i] + (table[i + 1] - table[i]) * f).exp()
}

/// Photo-electron direction: Sauter–Gavrila K-shell distribution (method of
/// Geant4's G4SauterGavrilaAngularDistribution). Returns cos θ relative to the photon.
pub fn sample_sauter(t: f64, rng: &mut impl Rng) -> f64 {
    let tau = t / ELECTRON_MASS;
    if tau > 50.0 {
        return 1.0;
    }
    let gamma = tau + 1.0;
    let beta = (tau * (tau + 2.0)).sqrt() / gamma;
    let a = (1.0 - beta) / beta;
    let ap2 = a + 2.0;
    let b = 0.5 * beta * gamma * (gamma - 1.0) * (gamma - 2.0);
    let grej = 2.0 * (1.0 + a * b) / a;
    loop {
        let q = rng.uniform();
        let z = 2.0 * a * (2.0 * q + ap2 * q.sqrt()) / (ap2 * ap2 - 4.0 * q);
        let g = (2.0 - z) * (1.0 / (a + z) + b);
        if g >= rng.uniform() * grej {
            return (1.0 - z).clamp(-1.0, 1.0);
        }
    }
}

/// Fine-structure constant.
const ALPHA: f64 = 1.0 / 137.035_999_084;

/// Cumulative β spectrum of one branch, sampled by inversion.
#[derive(Debug, Clone)]
pub struct BetaSpectrum {
    pub energies: Vec<f64>,
    pub cdf: Vec<f64>,
    pub mean: f64,
}

/// ln Γ(z) for complex z (Lanczos, g = 7, 9 terms; |error| < 1e-13).
fn ln_gamma_complex(re: f64, im: f64) -> (f64, f64) {
    const G: f64 = 7.0;
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    // complex helpers on (re, im)
    let ln = |a: f64, b: f64| ((a * a + b * b).sqrt().ln(), b.atan2(a));
    let div = |a: f64, b: f64, c: f64, d: f64| {
        let n = c * c + d * d;
        ((a * c + b * d) / n, (b * c - a * d) / n)
    };
    if re < 0.5 {
        // reflection: ln Γ(z) = ln π − ln sin(πz) − ln Γ(1 − z)
        let (sr, si) = (
            (std::f64::consts::PI * re).sin() * (std::f64::consts::PI * im).cosh(),
            (std::f64::consts::PI * re).cos() * (std::f64::consts::PI * im).sinh(),
        );
        let (lr, li) = ln(sr, si);
        let (gr, gi) = ln_gamma_complex(1.0 - re, -im);
        return (std::f64::consts::PI.ln() - lr - gr, -li - gi);
    }
    let (zr, zi) = (re - 1.0, im);
    let (mut xr, mut xi) = (C[0], 0.0);
    for (k, &c) in C.iter().enumerate().skip(1) {
        let (qr, qi) = div(c, 0.0, zr + k as f64, zi);
        xr += qr;
        xi += qi;
    }
    let (tr, ti) = (zr + G + 0.5, zi);
    let (ltr, lti) = ln(tr, ti);
    let (lxr, lxi) = ln(xr, xi);
    // 0.5 ln 2π + (z + 0.5) ln t − t + ln x
    let (ar, ai) = (zr + 0.5, zi);
    (
        0.5 * (2.0 * std::f64::consts::PI).ln() + ar * ltr - ai * lti - tr + lxr,
        ar * lti + ai * ltr - ti + lxi,
    )
}

/// Generalised Fermi function of a point nucleus of radius `r` (units of
/// ħ/mₑc), for the electron partial wave k (Behrens and Bühring), without
/// the factors that do not depend on the energy:
/// F_(k−1) ∝ (2pR)^(2(γ_k−k)) e^(πη) |Γ(γ_k + iη)|² / Γ(2γ_k + 1)²,
/// γ_k = √(k² − (αZ)²), η = ±αZW/p. F₀ (k = 1) is the usual Fermi function.
fn fermi_k(k: u32, z: f64, w: f64, p: f64, r: f64, positron: bool) -> f64 {
    let k = k as f64;
    let gamma = (k * k - (ALPHA * z).powi(2)).max(0.0).sqrt();
    let eta = if positron { -1.0 } else { 1.0 } * ALPHA * z * w / p;
    let (lg, _) = ln_gamma_complex(gamma, eta);
    let (lg2, _) = ln_gamma_complex(2.0 * gamma + 1.0, 0.0);
    (2.0 * (gamma - k) * (2.0 * p * r).ln() + std::f64::consts::PI * eta + 2.0 * lg - 2.0 * lg2).exp()
}

impl BetaSpectrum {
    /// β spectrum of one branch, with the relativistic Fermi function F₀ of
    /// a point nucleus (`fermi_k`). Allowed transitions have no shape factor;
    /// first-forbidden unique ones (`forbiddenness == 2`) have q² + λ₂p², with
    /// λ₂ = F₁/F₀ normalised to 1 for Z → 0, and the nuclear radius
    /// R = 1.2 A^(1/3) fm. `z_daughter` is the charge of the daughter nucleus,
    /// `mass_number` its A; `positron` selects β⁺.
    pub fn new(endpoint: f64, z_daughter: u32, mass_number: u32, positron: bool, forbiddenness: u8) -> BetaSpectrum {
        let n = 400;
        let w0 = endpoint / ELECTRON_MASS + 1.0;
        let z = z_daughter as f64;
        // nuclear radius in units of the reduced Compton wavelength (386.159 fm)
        let r = 1.2 * (mass_number.max(1) as f64).cbrt() / 386.159_267_96;
        let density = |t: f64| -> f64 {
            let w = t / ELECTRON_MASS + 1.0;
            let p = (w * w - 1.0).max(0.0).sqrt();
            if p <= 0.0 {
                return 0.0;
            }
            let q = (w0 - w).max(0.0);
            let fermi = if z_daughter == 0 {
                1.0
            } else {
                fermi_k(1, z, w, p, r, positron)
            };
            let shape = if forbiddenness == 2 {
                // λ₂ = F₁/F₀; at Z = 0 the ratio is Γ(2)²Γ(3)²/(Γ(1)²Γ(5)²) = 1/144
                let lambda2 = if z_daughter == 0 {
                    1.0
                } else {
                    144.0 * fermi_k(2, z, w, p, r, positron) / fermi
                };
                q * q + lambda2 * p * p
            } else {
                1.0
            };
            fermi * p * w * q * q * shape
        };
        let energies: Vec<f64> = (0..=n).map(|i| endpoint * i as f64 / n as f64).collect();
        let pdf: Vec<f64> = energies.iter().map(|&t| density(t)).collect();
        let mut cdf = vec![0.0; n + 1];
        let mut first = 0.0;
        for i in 1..=n {
            let area = 0.5 * (pdf[i] + pdf[i - 1]) * (energies[i] - energies[i - 1]);
            cdf[i] = cdf[i - 1] + area;
            first += 0.5 * (pdf[i] * energies[i] + pdf[i - 1] * energies[i - 1]) * (energies[i] - energies[i - 1]);
        }
        let total = cdf[n].max(1e-300);
        let mean = first / total;
        cdf.iter_mut().for_each(|c| *c /= total);
        BetaSpectrum { energies, cdf, mean }
    }

    /// Cumulative probability of a kinetic energy below `e` (MeV), consistent
    /// with `sample` (linear between the tabulated points).
    pub fn cdf_at(&self, e: f64) -> f64 {
        let n = self.energies.len();
        if e <= self.energies[0] {
            return 0.0;
        }
        if e >= self.energies[n - 1] {
            return 1.0;
        }
        let i = self.energies.partition_point(|&v| v <= e).clamp(1, n - 1);
        let (e0, e1) = (self.energies[i - 1], self.energies[i]);
        self.cdf[i - 1] + (self.cdf[i] - self.cdf[i - 1]) * (e - e0) / (e1 - e0)
    }

    /// Endpoint energy (MeV).
    pub fn endpoint(&self) -> f64 {
        *self.energies.last().unwrap_or(&0.0)
    }

    pub fn sample(&self, rng: &mut impl Rng) -> f64 {
        let u = rng.uniform();
        let i = self.cdf.partition_point(|&c| c < u).clamp(1, self.cdf.len() - 1);
        let (c0, c1) = (self.cdf[i - 1], self.cdf[i]);
        let f = if c1 > c0 { (u - c0) / (c1 - c0) } else { 0.5 };
        self.energies[i - 1] + f * (self.energies[i] - self.energies[i - 1])
    }
}

/// Direction of the recoil electron in Compton scattering, from momentum conservation.
pub fn compton_electron_direction(e0: f64, dir0: Vec3, e1: f64, dir1: Vec3) -> Vec3 {
    let p = dir0 * e0 - dir1 * e1;
    let n = p.norm();
    if n > 0.0 {
        p / n
    } else {
        dir0
    }
}

/// Atom density helper.
pub fn atom_density(density: f64, mass_fraction: f64, atomic_mass: f64) -> f64 {
    density * mass_fraction * AVOGADRO / atomic_mass
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::{Philox, StreamRng};

    /// Heitler: the closed form equals the integral of the differential cross
    /// section π r_e² / (2(γ+1)(γ²−1)) [S(ζ) + S(1−ζ)] over the energy
    /// fraction ζ of one photon, tends to the Dirac limit π r_e²/β at low
    /// energy, and the sampled photons conserve energy and momentum and follow
    /// the differential cross section.
    #[test]
    fn annihilation_in_flight() {
        let dsdz = |g: f64, z: f64| {
            let s = |z: f64| -(g + 1.0).powi(2) + (g * g + 4.0 * g + 1.0) / z - 1.0 / (z * z);
            std::f64::consts::PI * ELECTRON_RADIUS * ELECTRON_RADIUS / (2.0 * (g + 1.0) * (g * g - 1.0))
                * (s(z) + s(1.0 - z))
        };
        for t in [0.01, 0.1, 0.5, 1.0, 5.0] {
            let g = t / ELECTRON_MASS + 1.0;
            let zmin = 1.0 / (g + 1.0 + (g * g - 1.0).sqrt());
            let n = 200_000;
            let h = (1.0 - 2.0 * zmin) / n as f64;
            let integral: f64 = (0..n).map(|i| dsdz(g, zmin + (i as f64 + 0.5) * h) * h).sum();
            let closed = heitler_cross_section(t);
            assert!((integral / closed - 1.0).abs() < 1e-3, "T {t}: {integral} vs {closed}");
        }
        // Dirac limit
        let t = 1e-5;
        let beta = (1.0 - 1.0 / (t / ELECTRON_MASS + 1.0).powi(2)).sqrt();
        let limit = std::f64::consts::PI * ELECTRON_RADIUS * ELECTRON_RADIUS / beta;
        assert!((heitler_cross_section(t) / limit - 1.0).abs() < 0.01);

        let mut rng = Philox::stream(9, 0);
        let t = 1.0;
        let g = t / ELECTRON_MASS + 1.0;
        let zmin = 1.0 / (g + 1.0 + (g * g - 1.0).sqrt());
        let bins = 10;
        let mut hist = vec![0.0; bins];
        let n = 200_000;
        let dir = Vec3::new(0.0, 0.0, 1.0);
        let p_pos = (t * (t + 2.0 * ELECTRON_MASS)).sqrt();
        for _ in 0..n {
            let ((e1, d1), (e2, d2)) = sample_annihilation(t, dir, &mut rng);
            assert!((e1 + e2 - (t + 2.0 * ELECTRON_MASS)).abs() < 1e-12);
            let p = d1 * e1 + d2 * e2 - dir * p_pos;
            assert!(p.norm() < 1e-9, "momentum not conserved: {}", p.norm());
            // the two photons together follow S(ζ) + S(1 − ζ)
            for e in [e1, e2] {
                let z = e / (t + 2.0 * ELECTRON_MASS);
                let b = (((z - zmin) / (1.0 - 2.0 * zmin)) * bins as f64) as usize;
                hist[b.min(bins - 1)] += 1.0;
            }
        }
        // expected counts from the differential cross section
        let w = (1.0 - 2.0 * zmin) / bins as f64;
        let expected: Vec<f64> = (0..bins)
            .map(|b| {
                let m = 2000;
                (0..m)
                    .map(|i| dsdz(g, zmin + w * (b as f64 + (i as f64 + 0.5) / m as f64)) * w / m as f64)
                    .sum()
            })
            .collect();
        let total: f64 = expected.iter().sum();
        let chi2: f64 = (0..bins)
            .map(|b| {
                let e = expected[b] / total * 2.0 * n as f64;
                (hist[b] - e).powi(2) / e
            })
            .sum();
        assert!(chi2 < 30.0, "chi2 {chi2}, histogram {hist:?}");
    }

    /// The closed-form straggling equals ∫ W² dΣ/dW dW, with dΣ/dW taken
    /// numerically from the cross section above W (Møller and Bhabha).
    #[test]
    fn soft_straggling_is_the_second_moment() {
        for positron in [false, true] {
            for (t, cut) in [
                (0.05, 0.01),
                (1.0, 0.01),
                (1.0, 0.2),
                (10.0, 0.01),
                (0.015_f64, 0.01_f64),
            ] {
                let sigma = |w: f64| delta_cross_section(t, w, 0.555, 1.0, positron);
                let wc = cut.min(max_delta_energy(t, positron));
                let n = 20_000;
                let (lo, hi) = (1e-7_f64.ln(), wc.ln());
                let mut numeric = 0.0;
                for i in 0..n {
                    let (a, b) = (
                        (lo + (hi - lo) * i as f64 / n as f64).exp(),
                        (lo + (hi - lo) * (i + 1) as f64 / n as f64).exp(),
                    );
                    let w = 0.5 * (a + b);
                    numeric += w * w * (sigma(a) - sigma(b));
                }
                let exact = soft_straggling(t, cut, 0.555, 1.0, positron);
                assert!(
                    (numeric / exact - 1.0).abs() < 2e-3,
                    "positron {positron}, T {t}, cut {cut}: {numeric} vs {exact}"
                );
            }
        }
    }

    /// The sampled soft loss has the requested mean and variance in the three
    /// regimes (Gaussian, uniform, mixture with no loss).
    #[test]
    fn soft_loss_moments() {
        let mut rng = Philox::stream(5, 0);
        for (mean, var) in [(1.0, 0.01), (1.0, 0.2), (1.0, 2.0)] {
            let n = 400_000;
            let (mut s1, mut s2) = (0.0, 0.0);
            for _ in 0..n {
                let w = sample_soft_loss(mean, var, &mut rng);
                assert!(w >= 0.0);
                s1 += w;
                s2 += w * w;
            }
            let m = s1 / n as f64;
            let v = s2 / n as f64 - m * m;
            assert!((m / mean - 1.0).abs() < 0.01, "mean {m} for ({mean}, {var})");
            // the Gaussian truncated at 2·mean loses a little of its variance
            let tol = if mean * mean > 9.0 * var { 0.03 } else { 0.02 };
            assert!((v / var - 1.0).abs() < tol, "variance {v} for ({mean}, {var})");
        }
    }

    #[test]
    fn bragg_rule_water_and_air() {
        let water = bragg_mean_excitation(&[(1, 0.111894, 1.008), (8, 0.888106, 15.999)], true);
        assert!((water - 75.3).abs() < 0.5, "{water}");
        let air = bragg_mean_excitation(
            &[
                (6, 0.000124, 12.011),
                (7, 0.755268, 14.007),
                (8, 0.231781, 15.999),
                (18, 0.012827, 39.948),
            ],
            false,
        );
        assert!((air - 85.7).abs() < 0.5, "{air}");
    }

    #[test]
    fn bethe_water_vs_estar() {
        // liquid water, I = 75 eV: ESTAR collision stopping powers (MeV cm²/g)
        let za = 0.111894 / 1.008 + 0.888106 * 8.0 / 15.999;
        let de = DensityEffect::new(75.0, za, 1.0, true);
        for (t, estar) in [(0.01, 22.56), (0.1, 4.115), (1.0, 1.849), (10.0, 1.968)] {
            let s = bethe_collision(t, 75.0, za, 1.0, &de, false);
            assert!(((s - estar) / estar).abs() < 0.015, "{t} MeV: {s} vs {estar}");
        }
    }

    #[test]
    fn multiple_scattering_mean() {
        let mut rng = Philox::stream(3, 0);
        for ratio in [0.01, 0.1, 0.5, 2.0] {
            let n = 200_000;
            let mean: f64 = (0..n)
                .map(|_| sample_multiple_scattering(ratio, 1.0, &mut rng))
                .sum::<f64>()
                / n as f64;
            let expect = (-ratio).exp();
            assert!((mean - expect).abs() < 0.005, "s/λ = {ratio}: {mean} vs {expect}");
        }
    }

    #[test]
    fn soft_scattering_moments() {
        // the soft deflection has ⟨μ⟩ = exp(−k1) and ⟨P₂(μ)⟩ = exp(−k2)
        let mut rng = Philox::stream(5, 0);
        for (k1, k2) in [(0.01, 0.029), (0.1, 0.28), (0.3, 0.8)] {
            let n = 400_000;
            let (mut m1, mut m2) = (0.0, 0.0);
            for _ in 0..n {
                let mu = sample_soft_scattering(k1, k2, &mut rng);
                m1 += mu;
                m2 += 1.5 * mu * mu - 0.5;
            }
            let (m1, m2) = (m1 / n as f64, m2 / n as f64);
            let (e1, e2): (f64, f64) = ((-k1).exp(), (-k2).exp());
            assert!((m1 - e1).abs() < 0.003, "k1 {k1}: ⟨μ⟩ {m1} vs {e1}");
            assert!((m2 - e2).abs() < 0.004, "k2 {k2}: ⟨P2⟩ {m2} vs {e2}");
        }
    }

    /// A screened-Rutherford angular table with screening η, in x = 1 − μ.
    fn sr_table(energy: f64, eta: f64) -> ElasticAngular {
        let x: Vec<f64> = (0..400).map(|i| 2.0 * (i as f64 / 399.0).powi(4)).collect();
        let density = x
            .iter()
            .map(|&x| 2.0 * eta * (1.0 + eta) / (x + 2.0 * eta).powi(2))
            .collect();
        ElasticAngular { energy, x, density }
    }

    #[test]
    fn elastic_split_and_sampling_agree() {
        let s = ElasticSampler::new(&[sr_table(0.1, 1e-2), sr_table(10.0, 1e-4)]);
        let e = 1.0;
        let mean = screened_rutherford_mean(1e-3);
        // without a cut-off every collision is hard and the model keeps the mean
        let (h0, hm0, m0, s20) = s.split(e, mean, 0.0);
        assert!((h0 - 1.0).abs() < 1e-9 && s20 < 1e-12);
        assert!(
            ((hm0 - mean) / mean).abs() < 0.02 && ((m0 - mean) / mean).abs() < 0.02,
            "{hm0} {m0} {mean}"
        );
        // with a cut-off, the sampled hard collisions have the predicted mean
        let xc = 0.05;
        let (h, hm, _, _) = s.split(e, mean, xc);
        let mut rng = Philox::stream(6, 0);
        let n = 200_000;
        let mut sum = 0.0;
        for _ in 0..n {
            let x = s.sample(e, mean, xc, &mut rng);
            assert!(x >= xc && x <= 2.0);
            sum += x;
        }
        let sampled = sum / n as f64;
        let predicted = hm / h;
        assert!(
            ((sampled - predicted) / predicted).abs() < 0.02,
            "{sampled} vs {predicted}"
        );
    }

    #[test]
    fn screening_table_matches_bisection() {
        // the tabulated η reproduces the target ⟨1 − μ⟩ over the whole range
        let mut worst: f64 = 0.0;
        for k in 0..=10_000 {
            let x = logit(MS_T_MIN) + (logit(MS_T_MAX) - logit(MS_T_MIN)) * (k as f64 + 0.37) / 10_001.0;
            let t = 1.0 / (1.0 + (-x).exp());
            let got = screened_rutherford_mean(screening_for_mean(t));
            worst = worst.max(((got - t) / t).abs());
            let exact = screening_by_bisection(t);
            assert!(((screening_for_mean(t) - exact) / exact).abs() < 1e-4, "t = {t}");
        }
        assert!(worst < 1e-5, "largest relative error of ⟨1 − μ⟩: {worst}");
    }

    #[test]
    fn sauter_forward_at_high_energy() {
        let mut rng = Philox::stream(4, 0);
        let lo: f64 = (0..50_000).map(|_| sample_sauter(0.01, &mut rng)).sum::<f64>() / 50_000.0;
        let hi: f64 = (0..50_000).map(|_| sample_sauter(1.0, &mut rng)).sum::<f64>() / 50_000.0;
        assert!(lo < hi && hi > 0.5, "{lo} {hi}");
    }

    #[test]
    fn beta_spectrum_mean_energies() {
        // mean energy of the branch (ENSDF/NNDC): I-131 main branch (606.3 keV,
        // daughter Xe, Z = 54) and the three Lu-177 branches (daughter Hf, Z = 72),
        // where the approximate Fermi function was 6-10 % low
        for (endpoint, z, a, mean) in [
            (0.6063, 54, 131, 0.19158),
            (0.4983, 72, 177, 0.14935),
            (0.3848, 72, 177, 0.11169),
            (0.1764, 72, 177, 0.04766),
        ] {
            let s = BetaSpectrum::new(endpoint, z, a, false, 1);
            assert!(
                (s.mean / mean - 1.0).abs() < 0.005,
                "{endpoint} MeV: {} vs {mean}",
                s.mean
            );
        }
        // first-forbidden unique: Y-90 (2280.1 keV, daughter Zr) and Sr-90
        // (545.9 keV, daughter Y), mean 932.4 and 195.8 keV
        for (endpoint, z, a, mean) in [(2.2801, 40, 90, 0.9324), (0.5459, 39, 90, 0.1958)] {
            let s = BetaSpectrum::new(endpoint, z, a, false, 2);
            assert!(
                (s.mean / mean - 1.0).abs() < 0.006,
                "{endpoint} MeV: {} vs {mean}",
                s.mean
            );
        }
    }

    #[test]
    fn complex_ln_gamma() {
        // real axis: ln Γ(5) = ln 24, ln Γ(0.5) = ln √π
        assert!((ln_gamma_complex(5.0, 0.0).0 - 24f64.ln()).abs() < 1e-12);
        assert!((ln_gamma_complex(0.5, 0.0).0 - 0.5 * std::f64::consts::PI.ln()).abs() < 1e-12);
        // |Γ(1 + iy)|² = πy / sinh(πy)
        for y in [0.3, 2.0, 8.0] {
            let exact = (std::f64::consts::PI * y / (std::f64::consts::PI * y).sinh()).ln();
            assert!((2.0 * ln_gamma_complex(1.0, y).0 - exact).abs() < 1e-11, "{y}");
        }
    }

    #[test]
    fn restricted_stopping_limits() {
        let za = 0.111894 / 1.008 + 0.888106 * 8.0 / 15.999;
        let de = DensityEffect::new(75.0, za, 1.0, true);
        for positron in [false, true] {
            for t in [0.05, 0.5, 5.0] {
                let full = bethe_collision(t, 75.0, za, 1.0, &de, positron);
                // a cut at the largest transfer leaves the full stopping power
                let same = restricted_collision(full, t, max_delta_energy(t, positron), za, 1.0, positron);
                assert!((same - full).abs() < 1e-12 * full);
                // the energy lost in hard collisions, Σ_δ⟨W⟩, closes the balance
                let cut = 0.01;
                let soft = restricted_collision(full, t, cut, za, 1.0, positron);
                let wmax = max_delta_energy(t, positron);
                let n = 20_000;
                let (mut hard, mut prev) = (0.0, cut);
                for k in 1..=n {
                    let w = cut * (wmax / cut).powf(k as f64 / n as f64);
                    let dsig =
                        delta_cross_section(t, prev, za, 1.0, positron) - delta_cross_section(t, w, za, 1.0, positron);
                    hard += dsig * 0.5 * (prev + w);
                    prev = w;
                }
                let rel = (soft + hard) / full - 1.0;
                assert!(
                    rel.abs() < 2e-3,
                    "positron {positron}, {t} MeV: soft {soft} + hard {hard} vs {full} ({rel})"
                );
            }
        }
    }

    #[test]
    fn delta_sampling_matches_cross_section() {
        let mut rng = Philox::stream(5, 0);
        for positron in [false, true] {
            let (t, cut) = (1.0, 0.01);
            let n = 200_000;
            let w_split = 0.05;
            let above = (0..n)
                .filter(|_| sample_delta_energy(t, cut, positron, &mut rng) > w_split)
                .count() as f64
                / n as f64;
            let expect =
                delta_cross_section(t, w_split, 1.0, 1.0, positron) / delta_cross_section(t, cut, 1.0, 1.0, positron);
            assert!(
                (above - expect).abs() < 0.004,
                "positron {positron}: {above} vs {expect}"
            );
        }
    }
}
