//! Alpha particles: stopping powers, ranges and the tables used by the
//! continuous-slowing-down transport with straggling and δ-rays.
//!
//! Electronic stopping:
//! - up to [`ALPHA_HIGH`] (8 MeV), the Ziegler-type parametrisation of ICRU
//!   Report 49 (1993) for helium ions in the elements, with the coefficients
//!   tabulated in Geant4 (`G4BraggIonModel`); compounds by the Bragg rule. In
//!   condensed materials the hydrogen and oxygen terms are scaled by the ratio
//!   of liquid water (ICRU 49 parametrisation for water) to the Bragg sum of
//!   its atoms, which removes most of the phase effect of the gas-phase fits;
//! - above, the Bethe formula with the Bloch and density-effect corrections,
//!   joined to the low-energy value by a factor 1 + c·E_s/E (continuous at
//!   E_s = 8 MeV), which stands for the shell and Barkas corrections.
//!
//! Nuclear stopping: the universal (ZBL) screening of Ziegler, Biersack and
//! Littmark, by the Bragg rule.

use crate::electron::DensityEffect;
use crate::physics::{Grid, ELECTRON_MASS};
use crate::rng::Rng;

/// Rest energy of the alpha particle (⁴He nucleus), MeV.
pub const ALPHA_MASS: f64 = 3_727.379_4;

/// Energy (MeV) above which the electronic stopping follows the Bethe formula.
pub const ALPHA_HIGH: f64 = 8.0;

/// 2π r_e² mₑc² (MeV cm²).
const TWO_PI_RE2_MC2: f64 = 2.549_549e-25;

/// Mass of the ⁴He nucleus (u).
const ALPHA_AMU: f64 = 4.001_506;

/// ICRU Report 49 parametrisation of the electronic stopping of He ions,
/// A1..A5 per element (Z = 1–92), in eV/(10¹⁵ atoms/cm²) with T in MeV.
/// Values as tabulated in Geant4 (Be and Au from Ziegler 1977).
#[rustfmt::skip]
#[allow(clippy::approx_constant)]
const ICRU49_HE: [[f64; 5]; 92] = [
    [0.35485, 0.6456, 6.01525, 20.8933, 4.3515], // H
    [0.58, 0.59, 6.3, 130.0, 44.07], // He
    [1.42, 0.49, 12.25, 32.0, 9.161], // Li
    [2.206, 0.51, 15.32, 0.25, 8.995], // Be
    [3.691, 0.4128, 18.48, 50.72, 9.0], // B
    [3.83523, 0.42993, 12.6125, 227.41, 188.97], // C
    [1.9259, 0.555, 27.1513, 26.0665, 6.2768], // N
    [2.81015, 0.4759, 50.0253, 10.556, 1.0382], // O
    [1.533, 0.531, 40.44, 18.41, 2.718], // F
    [2.303, 0.4861, 37.01, 37.96, 5.092], // Ne
    [9.894, 0.3081, 23.65, 0.384, 92.93], // Na
    [4.3, 0.47, 34.3, 3.3, 12.74], // Mg
    [2.5, 0.625, 45.7, 0.1, 4.359], // Al
    [2.1, 0.65, 49.34, 1.788, 4.133], // Si
    [1.729, 0.6562, 53.41, 2.405, 3.845], // P
    [1.402, 0.6791, 58.98, 3.528, 3.211], // S
    [1.117, 0.7044, 69.69, 3.705, 2.156], // Cl
    [2.291, 0.6284, 73.88, 4.478, 2.066], // Ar
    [8.554, 0.3817, 83.61, 11.84, 1.875], // K
    [6.297, 0.4622, 65.39, 10.14, 5.036], // Ca
    [5.307, 0.4918, 61.74, 12.4, 6.665], // Sc
    [4.71, 0.5087, 65.28, 8.806, 5.948], // Ti
    [6.151, 0.4524, 83.0, 18.31, 2.71], // V
    [6.57, 0.4322, 84.76, 15.53, 2.779], // Cr
    [5.738, 0.4492, 84.6, 14.18, 3.101], // Mn
    [5.013, 0.4707, 85.8, 16.55, 3.211], // Fe
    [4.32, 0.4947, 76.14, 10.85, 5.441], // Co
    [4.652, 0.4571, 80.73, 22.0, 4.952], // Ni
    [3.114, 0.5236, 76.67, 7.62, 6.385], // Cu
    [3.114, 0.5236, 76.67, 7.62, 7.502], // Zn
    [3.114, 0.5236, 76.67, 7.62, 8.514], // Ga
    [5.746, 0.4662, 79.24, 1.185, 7.993], // Ge
    [2.792, 0.6346, 106.1, 0.2986, 2.331], // As
    [4.667, 0.5095, 124.3, 2.102, 1.667], // Se
    [2.44, 0.6346, 105.0, 0.83, 2.851], // Br
    [1.413, 0.7377, 147.9, 1.466, 1.016], // Kr
    [11.72, 0.3826, 102.8, 9.231, 4.371], // Rb
    [7.126, 0.4804, 119.3, 5.784, 2.454], // Sr
    [11.61, 0.3955, 146.7, 7.031, 1.423], // Y
    [10.99, 0.41, 163.9, 7.1, 1.052], // Zr
    [9.241, 0.4275, 163.1, 7.954, 1.102], // Nb
    [9.276, 0.418, 157.1, 8.038, 1.29], // Mo
    [3.999, 0.6152, 97.6, 1.297, 5.792], // Tc
    [4.306, 0.5658, 97.99, 5.514, 5.754], // Ru
    [3.615, 0.6197, 86.26, 0.333, 8.689], // Rh
    [5.8, 0.49, 147.2, 6.903, 1.289], // Pd
    [5.6, 0.49, 130.0, 10.0, 2.844], // Ag
    [3.55, 0.6068, 124.7, 1.112, 3.119], // Cd
    [3.6, 0.62, 105.8, 0.1692, 6.026], // In
    [5.4, 0.53, 103.1, 3.931, 7.767], // Sn
    [3.97, 0.6459, 131.8, 0.2233, 2.723], // Sb
    [3.65, 0.64, 126.8, 0.6834, 3.411], // Te
    [3.118, 0.6519, 164.9, 1.208, 1.51], // I
    [3.949, 0.6209, 200.5, 1.878, 0.9126], // Xe
    [14.4, 0.3923, 152.5, 8.354, 2.597], // Cs
    [10.99, 0.4599, 138.4, 4.811, 3.726], // Ba
    [16.6, 0.3773, 224.1, 6.28, 0.9121], // La
    [10.54, 0.4533, 159.3, 4.832, 2.529], // Ce
    [10.33, 0.4502, 162.0, 5.132, 2.444], // Pr
    [10.15, 0.4471, 165.6, 5.378, 2.328], // Nd
    [9.976, 0.4439, 168.0, 5.721, 2.258], // Pm
    [9.804, 0.4408, 176.2, 5.675, 1.997], // Sm
    [14.22, 0.363, 228.4, 7.024, 1.016], // Eu
    [9.952, 0.4318, 233.5, 5.065, 0.9244], // Gd
    [9.272, 0.4345, 210.0, 4.911, 1.258], // Tb
    [10.13, 0.4146, 225.7, 5.525, 1.055], // Dy
    [8.949, 0.4304, 213.3, 5.071, 1.221], // Ho
    [11.94, 0.3783, 247.2, 6.655, 0.849], // Er
    [8.472, 0.4405, 195.5, 4.051, 1.604], // Tm
    [8.301, 0.4399, 203.7, 3.667, 1.459], // Yb
    [6.567, 0.4858, 193.0, 2.65, 1.66], // Lu
    [5.951, 0.5016, 196.1, 2.662, 1.589], // Hf
    [7.495, 0.4523, 251.4, 3.433, 0.8619], // Ta
    [6.335, 0.4825, 255.1, 2.834, 0.8228], // W
    [4.314, 0.5558, 214.8, 2.354, 1.263], // Re
    [4.02, 0.5681, 219.9, 2.402, 1.191], // Os
    [3.836, 0.5765, 210.2, 2.742, 1.305], // Ir
    [4.68, 0.5247, 244.7, 2.749, 0.8962], // Pt
    [2.892, 0.6204, 208.6, 2.415, 1.416], // Au
    [2.892, 0.6204, 208.6, 2.415, 1.416], // Hg
    [4.728, 0.5522, 217.0, 3.091, 1.386], // Tl
    [6.18, 0.52, 170.0, 4.0, 3.224], // Pb
    [9.0, 0.47, 198.0, 3.8, 2.032], // Bi
    [2.324, 0.6997, 216.0, 1.599, 1.399], // Po
    [1.961, 0.7286, 223.0, 1.621, 1.296], // At
    [1.75, 0.7427, 350.1, 0.9789, 0.5507], // Rn
    [10.31, 0.4613, 261.2, 4.738, 0.9899], // Fr
    [7.962, 0.519, 235.7, 4.347, 1.313], // Ra
    [6.227, 0.5645, 231.9, 3.961, 1.379], // Ac
    [5.246, 0.5947, 228.6, 4.027, 1.432], // Th
    [5.408, 0.5811, 235.7, 3.961, 1.358], // Pa
    [5.218, 0.5828, 245.0, 3.838, 1.25], // U
];

/// ICRU Report 49 parametrisation for liquid water (per molecule).
const ICRU49_WATER: [f64; 5] = [2.959, 0.53255, 34.247, 60.655, 15.153];

/// Ziegler-type formula: eV/(10¹⁵ atoms/cm²) at alpha energy `t` (MeV).
fn ziegler(c: &[f64; 5], t: f64) -> f64 {
    let [a1, a2, a3, a4, a5] = *c;
    let s = if t < 0.001 {
        // free-electron gas: proportional to the velocity
        let high = (1.0 + a4 * 1000.0 + a5 * 0.001).ln() * a3 * 1000.0;
        a1 * high * (t * 1000.0).sqrt() / (a1 + high)
    } else {
        let low = a1 * (t * 1000.0).powf(a2);
        let high = (1.0 + a4 / t + a5 * t).ln() * a3 / t;
        low * high / (low + high)
    };
    s.max(0.0)
}

/// Electronic stopping cross section of element `z` for alphas of energy `t`
/// (MeV), eV/(10¹⁵ atoms/cm²), from the ICRU 49 parametrisation.
pub fn element_stopping_icru49(z: u32, t: f64) -> f64 {
    ziegler(&ICRU49_HE[(z.clamp(1, 92) - 1) as usize], t)
}

/// Ratio of the stopping of liquid water to the Bragg sum of its atoms (ICRU
/// 49 parametrisations) up to 1 MeV, going linearly in ln E to 1 at 4 MeV.
pub fn water_phase_factor(t: f64) -> f64 {
    let ratio =
        |t: f64| ziegler(&ICRU49_WATER, t) / (2.0 * element_stopping_icru49(1, t) + element_stopping_icru49(8, t));
    if t <= 1.0 {
        ratio(t)
    } else if t >= 4.0 {
        1.0
    } else {
        let f = t.ln() / 4.0f64.ln();
        ratio(1.0) * (1.0 - f) + f
    }
}

/// Kinematics of an alpha of energy `t`: (β², γ, maximum energy transfer to a
/// free electron in MeV).
pub fn kinematics(t: f64) -> (f64, f64, f64) {
    let g = 1.0 + t / ALPHA_MASS;
    let b2 = 1.0 - 1.0 / (g * g);
    let r = ELECTRON_MASS / ALPHA_MASS;
    let tmax = 2.0 * ELECTRON_MASS * b2 * g * g / (1.0 + 2.0 * g * r + r * r);
    (b2, g, tmax)
}

/// Bloch correction to the stopping number (charge 2).
fn bloch(b2: f64) -> f64 {
    let y2 = (2.0f64 / 137.035_999).powi(2) / b2;
    -y2 * (1..=100)
        .map(|n| {
            let n = n as f64;
            1.0 / (n * (n * n + y2))
        })
        .sum::<f64>()
}

/// Bethe electronic stopping power (MeV/cm) of alphas with the Bloch and
/// density-effect corrections. `n_el`: electrons per cm³.
pub fn bethe_alpha(t: f64, i_ev: f64, n_el: f64, de: &DensityEffect) -> f64 {
    let (b2, g, tmax) = kinematics(t);
    // δ depends on βγ only: that of an electron with the same γ
    let delta = de.delta(ELECTRON_MASS * (g - 1.0));
    let i = i_ev * 1e-6;
    let l = 0.5 * (2.0 * ELECTRON_MASS * b2 * g * g * tmax / (i * i)).ln() - b2 - 0.5 * delta + bloch(b2);
    2.0 * TWO_PI_RE2_MC2 * 4.0 * n_el / b2 * l
}

/// Nuclear stopping cross section (eV/(10¹⁵ atoms/cm²)) of an atom (Z, A in
/// u) for alphas of energy `t` (MeV): universal ZBL screening.
pub fn nuclear_stopping_zbl(z: u32, a: f64, t: f64) -> f64 {
    let (z1, z2, m1, m2) = (2.0f64, z as f64, ALPHA_AMU, a);
    let s = z1.powf(0.23) + z2.powf(0.23);
    let eps = 32.53 * m2 * t * 1000.0 / (z1 * z2 * (m1 + m2) * s);
    let sn = if eps <= 30.0 {
        (1.0 + 1.1383 * eps).ln() / (2.0 * (eps + 0.01321 * eps.powf(0.21226) + 0.19593 * eps.sqrt()))
    } else {
        eps.ln() / (2.0 * eps)
    };
    8.462 * z1 * z2 * m1 * sn / ((m1 + m2) * s)
}

/// For an alpha of energy `t` on free electrons (density `n_el`), as a spin-0
/// heavy particle of charge 2: the energy lost to δ-rays above `cut` (MeV/cm),
/// their cross section (1/cm), and the variance of the losses below the cut
/// per unit path (MeV²/cm).
pub fn delta_terms(t: f64, cut: f64, n_el: f64) -> (f64, f64, f64) {
    let (b2, _, tmax) = kinematics(t);
    let c = TWO_PI_RE2_MC2 * 4.0 * n_el / b2;
    let up = cut.min(tmax);
    let var = c * (up - b2 * up * up / (2.0 * tmax));
    if cut >= tmax {
        return (0.0, 0.0, var);
    }
    let lr = (tmax / cut).ln();
    let loss = c * (lr - b2 * (1.0 - cut / tmax));
    let sigma = c * (1.0 / cut - 1.0 / tmax - b2 / tmax * lr);
    (loss, sigma.max(0.0), var)
}

/// Sample the energy of a δ-ray above `cut`: density ∝ (1 − β²W/T_max)/W².
pub fn sample_delta_energy(t: f64, cut: f64, rng: &mut impl Rng) -> f64 {
    let (b2, _, tmax) = kinematics(t);
    loop {
        let u = rng.uniform();
        let w = cut * tmax / (tmax - u * (tmax - cut));
        if rng.uniform() <= 1.0 - b2 * w / tmax {
            return w;
        }
    }
}

/// Polar-angle cosine of a δ-ray of energy `w` set in motion by an alpha of
/// energy `t` (two-body kinematics).
pub fn delta_cos(t: f64, w: f64) -> f64 {
    let p = (t * (t + 2.0 * ALPHA_MASS)).sqrt();
    let pe = (w * (w + 2.0 * ELECTRON_MASS)).sqrt();
    (w * (t + ALPHA_MASS + ELECTRON_MASS) / (pe * p)).clamp(-1.0, 1.0)
}

/// Transport cross section (cm²) of the elastic scattering of an alpha of
/// energy `t` (MeV) by an atom of atomic number `z`: screened Rutherford
/// scattering on the nucleus, with the screening parameter of Molière (as for
/// electrons, chapter 7) for a projectile of charge 2. The recoil of the
/// target is neglected, and the atomic electrons, which deflect an alpha very
/// little (by at most mₑ/M), are left out.
pub fn nuclear_transport_cross_section(z: u32, t: f64) -> f64 {
    const HC: f64 = 1.973_269_804e-11; // MeV·cm
    const E2: f64 = 1.439_964_548e-13; // e²/(4πε₀), MeV·cm
    const A0: f64 = 0.529_177_210_903e-8; // cm
    const FINE: f64 = 1.0 / 137.035_999;
    let zf = z as f64;
    let pc = (t * (t + 2.0 * ALPHA_MASS)).sqrt();
    let beta = pc / (t + ALPHA_MASS);
    let a = 0.885 * A0 * zf.powf(-1.0 / 3.0);
    let eta = (HC / (2.0 * pc * a)).powi(2) * (1.13 + 3.76 * (2.0 * FINE * zf / beta).powi(2));
    let r = 2.0 * zf * E2 / (pc * beta);
    2.0 * std::f64::consts::PI * r * r * ((1.0 + 1.0 / eta).ln() - 1.0 / (1.0 + eta))
}

/// Alpha tables of one material.
#[derive(Debug, Clone)]
pub struct AlphaMaterial {
    pub mean_excitation_ev: f64,
    /// δ-rays above this energy are produced (MeV).
    pub delta_cut: f64,
    /// Electronic stopping power (unrestricted), MeV/cm.
    pub electronic: Vec<f64>,
    /// Nuclear stopping power, MeV/cm.
    pub nuclear: Vec<f64>,
    /// Restricted stopping power (soft electronic + nuclear), MeV/cm.
    pub stopping: Vec<f64>,
    /// Variance of the soft electronic loss per unit path, MeV²/cm.
    pub straggling: Vec<f64>,
    /// Cross section of δ-rays above `delta_cut`, 1/cm.
    pub sigma_delta: Vec<f64>,
    /// Range with the restricted stopping power, from zero energy, cm.
    pub range: Vec<f64>,
    /// CSDA range (electronic + nuclear stopping), cm.
    pub csda_range: Vec<f64>,
    /// 1/λ₁, the inverse transport mean free path of the elastic
    /// scattering on the nuclei, 1/cm.
    pub inv_transport: Vec<f64>,
}

#[inline]
fn lerp(v: &[f64], (i, f): (usize, f64)) -> f64 {
    v[i] + (v[i + 1] - v[i]) * f
}

impl AlphaMaterial {
    /// `components`: (Z, mass fraction, atomic mass, atom density per cm³).
    pub fn new(
        grid: &Grid,
        density: f64,
        components: &[(u32, f64, f64, f64)],
        mean_excitation_override: Option<f64>,
        delta_cut: f64,
    ) -> AlphaMaterial {
        let condensed = density > 0.01;
        let bragg: Vec<(u32, f64, f64)> = components.iter().map(|c| (c.0, c.1, c.2)).collect();
        let i_ev =
            mean_excitation_override.unwrap_or_else(|| crate::electron::bragg_mean_excitation(&bragg, condensed));
        let z_over_a: f64 = components.iter().map(|c| c.1 * c.0 as f64 / c.2).sum();
        let n_el: f64 = components.iter().map(|c| c.3 * c.0 as f64).sum();
        let de = DensityEffect::new(i_ev, z_over_a, density, condensed);
        // eV/(10¹⁵ atoms/cm²) × atoms/cm³ → MeV/cm: 1e-21
        let low = |t: f64| -> f64 {
            components
                .iter()
                .map(|c| {
                    let mut s = element_stopping_icru49(c.0, t);
                    if condensed && (c.0 == 1 || c.0 == 8) {
                        s *= water_phase_factor(t);
                    }
                    c.3 * s * 1e-21
                })
                .sum()
        };
        let join = low(ALPHA_HIGH) / bethe_alpha(ALPHA_HIGH, i_ev, n_el, &de) - 1.0;
        let electronic = |t: f64| {
            if t <= ALPHA_HIGH {
                low(t)
            } else {
                bethe_alpha(t, i_ev, n_el, &de) * (1.0 + join * ALPHA_HIGH / t)
            }
        };
        let n = grid.energies.len();
        let mut m = AlphaMaterial {
            mean_excitation_ev: i_ev,
            delta_cut,
            electronic: vec![0.0; n],
            nuclear: vec![0.0; n],
            stopping: vec![0.0; n],
            straggling: vec![0.0; n],
            sigma_delta: vec![0.0; n],
            range: vec![0.0; n],
            csda_range: vec![0.0; n],
            inv_transport: vec![0.0; n],
        };
        for (k, &t) in grid.energies.iter().enumerate() {
            let el = electronic(t);
            let nu: f64 = components
                .iter()
                .map(|c| c.3 * nuclear_stopping_zbl(c.0, c.2, t) * 1e-21)
                .sum();
            let (hard_loss, sigma, var) = delta_terms(t, delta_cut, n_el);
            m.electronic[k] = el;
            m.nuclear[k] = nu;
            m.stopping[k] = (el - hard_loss).max(0.05 * el) + nu;
            m.straggling[k] = var;
            m.sigma_delta[k] = sigma;
            m.inv_transport[k] = components
                .iter()
                .map(|c| c.3 * nuclear_transport_cross_section(c.0, t))
                .sum();
        }
        // S ∝ √E below the grid: R(E₀) = 2 E₀ / S(E₀); trapezoid in E above
        let restricted = m.stopping.clone();
        let full: Vec<f64> = m.electronic.iter().zip(&m.nuclear).map(|(a, b)| a + b).collect();
        for (range, s) in [(&mut m.range, &restricted), (&mut m.csda_range, &full)] {
            range[0] = 2.0 * grid.energies[0] / s[0].max(1e-30);
            for k in 1..n {
                let de = grid.energies[k] - grid.energies[k - 1];
                range[k] = range[k - 1] + 0.5 * de * (1.0 / s[k].max(1e-30) + 1.0 / s[k - 1].max(1e-30));
            }
        }
        m
    }

    /// Range (restricted stopping power) at energy `e`, cm.
    #[inline]
    pub fn range_at(&self, grid: &Grid, e: f64) -> f64 {
        lerp(&self.range, grid.locate(e))
    }

    /// Energy left after the range drops to `range`.
    #[inline]
    pub fn energy_after(&self, grid: &Grid, range: f64) -> f64 {
        crate::electron::energy_at_range(grid, &self.range, range)
    }

    /// Variance of the soft loss per unit path (MeV²/cm).
    #[inline]
    pub fn straggling_at(&self, grid: &Grid, e: f64) -> f64 {
        lerp(&self.straggling, grid.locate(e))
    }

    /// Macroscopic cross section of δ-rays (1/cm).
    #[inline]
    pub fn delta_at(&self, grid: &Grid, e: f64) -> f64 {
        lerp(&self.sigma_delta, grid.locate(e))
    }

    /// Electronic and nuclear stopping powers (MeV/cm).
    pub fn stopping_powers(&self, grid: &Grid, e: f64) -> (f64, f64) {
        let at = grid.locate(e);
        (lerp(&self.electronic, at), lerp(&self.nuclear, at))
    }

    /// CSDA range (cm).
    pub fn csda_range_at(&self, grid: &Grid, e: f64) -> f64 {
        lerp(&self.csda_range, grid.locate(e))
    }

    /// Transport mean free path λ₁ of the elastic scattering (cm).
    #[inline]
    pub fn transport_mfp(&self, grid: &Grid, e: f64) -> f64 {
        1.0 / lerp(&self.inv_transport, grid.locate(e)).max(1e-30)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::AVOGADRO;

    /// (name, density, I (eV), [(Z, mass fraction, A)], ASTAR values:
    /// (T MeV, electronic stopping MeV cm²/g, CSDA range g/cm²)).
    #[allow(clippy::type_complexity)]
    fn materials() -> Vec<(&'static str, f64, f64, Vec<(u32, f64, f64)>, Vec<(f64, f64, f64)>)> {
        vec![
            (
                "water",
                1.0,
                75.0,
                vec![(1, 0.111894, 1.008), (8, 0.888106, 15.999)],
                vec![
                    (0.1, 1131.0, 1.425e-4),
                    (1.0, 2190.0, 5.931e-4),
                    (5.5, 826.9, 4.344e-3),
                    (8.0, 630.1, 7.842e-3),
                    (20.0, 314.4, 3.668e-2),
                ],
            ),
            (
                "muscle",
                1.04,
                75.3,
                vec![
                    (1, 0.100637, 1.008),
                    (6, 0.10783, 12.011),
                    (7, 0.02768, 14.007),
                    (8, 0.754773, 15.999),
                    (11, 0.00075, 22.99),
                    (12, 0.00019, 24.305),
                    (15, 0.0018, 30.974),
                    (16, 0.00241, 32.06),
                    (17, 0.00079, 35.45),
                    (19, 0.00302, 39.098),
                    (20, 0.00003, 40.078),
                    (26, 0.00004, 55.845),
                    (30, 0.00005, 65.38),
                ],
                vec![
                    (0.1, 1165.0, 1.390e-4),
                    (1.0, 2218.0, 5.800e-4),
                    (5.5, 817.0, 4.373e-3),
                    (8.0, 622.9, 7.912e-3),
                    (20.0, 310.9, 3.708e-2),
                ],
            ),
            (
                "aluminium",
                2.6989,
                166.0,
                vec![(13, 1.0, 26.9815)],
                vec![
                    (0.1, 894.5, 2.059e-4),
                    (1.0, 1225.0, 9.343e-4),
                    (5.5, 567.8, 6.678e-3),
                    (8.0, 439.8, 1.173e-2),
                    (20.0, 227.1, 5.216e-2),
                ],
            ),
            (
                "gold",
                19.32,
                790.0,
                vec![(79, 1.0, 196.9666)],
                // above 8 MeV the missing shell correction leaves gold ~7 % high
                vec![(1.0, 388.7, 3.974e-3), (5.5, 223.1, 1.971e-2), (8.0, 185.5, 3.207e-2)],
            ),
            (
                "air",
                1.20479e-3,
                85.7,
                vec![
                    (6, 0.000124, 12.011),
                    (7, 0.755267, 14.007),
                    (8, 0.231781, 15.999),
                    (18, 0.012827, 39.948),
                ],
                vec![
                    (0.1, 1018.0, 1.665e-4),
                    (1.0, 1922.0, 6.698e-4),
                    (5.5, 711.7, 5.048e-3),
                    (8.0, 545.3, 9.100e-3),
                    (20.0, 274.7, 4.222e-2),
                ],
            ),
        ]
    }

    fn build(density: f64, i: f64, comps: &[(u32, f64, f64)]) -> (Grid, AlphaMaterial) {
        let grid = Grid::new(1e-3, 30.0, 200);
        let c: Vec<_> = comps
            .iter()
            .map(|&(z, w, a)| (z, w, a, density * w * AVOGADRO / a))
            .collect();
        (grid.clone(), AlphaMaterial::new(&grid, density, &c, Some(i), 1.0))
    }

    /// Electronic stopping powers and CSDA ranges against ASTAR (ICRU 49).
    #[test]
    fn stopping_and_range_vs_astar() {
        for (name, density, i, comps, refs) in materials() {
            let (g, m) = build(density, i, &comps);
            for (t, s_ref, r_ref) in refs {
                let (el, _) = m.stopping_powers(&g, t);
                let s = el / density;
                // the parametrisation is a fit to the data: 3 % from 1 MeV on,
                // 5 % at 100 keV (phase effects in compounds)
                let tol = if t < 1.0 { 0.05 } else { 0.03 };
                assert!(
                    (s / s_ref - 1.0).abs() < tol,
                    "{name} at {t} MeV: S = {s}, ASTAR {s_ref}"
                );
                if t >= 1.0 {
                    // the range at 1 MeV carries the low-energy differences
                    // (gold: the fit is 7–15 % below the data under 100 keV)
                    let tol = if t < 5.0 { 0.06 } else { 0.02 };
                    let r = m.csda_range_at(&g, t) * density;
                    assert!(
                        (r / r_ref - 1.0).abs() < tol,
                        "{name} at {t} MeV: range {r}, ASTAR {r_ref}"
                    );
                }
            }
        }
    }

    /// The ICRU 49 parametrisation of liquid water and the phase factor.
    #[test]
    fn water_phase() {
        // the factor leaves the Bragg sum equal to the water parametrisation
        for t in [0.01, 0.1, 0.5, 1.0] {
            let bragg = 2.0 * element_stopping_icru49(1, t) + element_stopping_icru49(8, t);
            let water = ziegler(&ICRU49_WATER, t);
            assert!((bragg * water_phase_factor(t) / water - 1.0).abs() < 1e-12);
        }
        assert_eq!(water_phase_factor(5.0), 1.0);
        assert!(water_phase_factor(0.1) < 0.9);
    }

    /// δ-ray terms: no δ-rays when the cut is above T_max; the energy loss
    /// above the cut is the integral of W dσ.
    #[test]
    fn delta_rays() {
        let n_el = 3.343e23; // water
        let (_, _, tmax) = kinematics(5.0);
        // non-relativistic limit: 2mₑv² = 4 mₑ T / M
        assert!((tmax - 4.0 * ELECTRON_MASS * 5.0 / ALPHA_MASS).abs() / tmax < 0.01);
        assert_eq!(delta_terms(5.0, 0.01, n_el).1, 0.0);
        let t = 100.0;
        let cut = 1e-3;
        let (loss, sigma, _) = delta_terms(t, cut, n_el);
        let (b2, _, tmax) = kinematics(t);
        let c = TWO_PI_RE2_MC2 * 4.0 * n_el / b2;
        let steps = 20_000;
        let (lo, hi) = (cut.ln(), tmax.ln());
        let (mut il, mut is) = (0.0, 0.0);
        for k in 0..steps {
            let w = (lo + (hi - lo) * (k as f64 + 0.5) / steps as f64).exp();
            let dw = w * (hi - lo) / steps as f64;
            let ds = c * (1.0 - b2 * w / tmax) / (w * w) * dw;
            il += w * ds;
            is += ds;
        }
        assert!((loss / il - 1.0).abs() < 1e-4 && (sigma / is - 1.0).abs() < 1e-4);
        // sampled δ-rays have the mean of the distribution
        use crate::rng::{Philox, StreamRng};
        let mut rng = Philox::stream(9, 0);
        let n = 200_000;
        let mean: f64 = (0..n).map(|_| sample_delta_energy(t, cut, &mut rng)).sum::<f64>() / n as f64;
        assert!((mean / (il / is) - 1.0).abs() < 0.02, "mean {mean} vs {}", il / is);
    }
}
