//! Conversion of CT numbers (Hounsfield units) to materials and densities.
//!
//! The default calibration is that of Schneider, Bortfeld and Schlegel,
//! "Correlation between CT numbers and tissue parameters needed for Monte
//! Carlo simulations of clinical dose distributions", Phys. Med. Biol. 45
//! (2000) 459–478: 24 tissues by HU range (elemental compositions of their
//! table 6) and a piecewise-linear density curve, as used by GATE and Geant4.

/// Elements of the tissue compositions, by atomic number:
/// H, C, N, O, Na, Mg, P, S, Cl, Ar, K, Ca.
const ELEMENTS: [u32; 12] = [1, 6, 7, 8, 11, 12, 15, 16, 17, 18, 19, 20];

/// (lowest HU, name, mass fractions in % of the elements of [`ELEMENTS`]).
#[rustfmt::skip]
const SCHNEIDER_TISSUES: [(f64, &str, [f64; 12]); 24] = [
    (-1050.0, "Air",              [ 0.0,  0.0, 75.5, 23.2, 0.0, 0.0,  0.0, 0.0, 0.0, 1.3, 0.0,  0.0]),
    ( -950.0, "Lung",             [10.3, 10.5,  3.1, 74.9, 0.2, 0.0,  0.2, 0.3, 0.3, 0.0, 0.2,  0.0]),
    ( -120.0, "AT_AG_SI1",        [11.6, 68.1,  0.2, 19.8, 0.1, 0.0,  0.0, 0.1, 0.1, 0.0, 0.0,  0.0]),
    (  -82.0, "AT_AG_SI2",        [11.3, 56.7,  0.9, 30.8, 0.1, 0.0,  0.0, 0.1, 0.1, 0.0, 0.0,  0.0]),
    (  -52.0, "AT_AG_SI3",        [11.0, 45.8,  1.5, 41.1, 0.1, 0.0,  0.1, 0.2, 0.2, 0.0, 0.0,  0.0]),
    (  -22.0, "AT_AG_SI4",        [10.8, 35.6,  2.2, 50.9, 0.0, 0.0,  0.1, 0.2, 0.2, 0.0, 0.0,  0.0]),
    (    8.0, "AT_AG_SI5",        [10.6, 28.4,  2.6, 57.8, 0.0, 0.0,  0.1, 0.2, 0.2, 0.0, 0.1,  0.0]),
    (   19.0, "SoftTissue",       [10.3, 13.4,  3.0, 72.3, 0.2, 0.0,  0.2, 0.2, 0.2, 0.0, 0.2,  0.0]),
    (   80.0, "ConnectiveTissue", [ 9.4, 20.7,  6.2, 62.2, 0.6, 0.0,  0.0, 0.6, 0.3, 0.0, 0.0,  0.0]),
    (  120.0, "Marrow_Bone01",    [ 9.5, 45.5,  2.5, 35.5, 0.1, 0.0,  2.1, 0.1, 0.1, 0.0, 0.1,  4.5]),
    (  200.0, "Marrow_Bone02",    [ 8.9, 42.3,  2.7, 36.3, 0.1, 0.0,  3.0, 0.1, 0.1, 0.0, 0.1,  6.4]),
    (  300.0, "Marrow_Bone03",    [ 8.2, 39.1,  2.9, 37.2, 0.1, 0.0,  3.9, 0.1, 0.1, 0.0, 0.1,  8.3]),
    (  400.0, "Marrow_Bone04",    [ 7.6, 36.1,  3.0, 38.0, 0.1, 0.1,  4.7, 0.2, 0.1, 0.0, 0.0, 10.1]),
    (  500.0, "Marrow_Bone05",    [ 7.1, 33.5,  3.2, 38.7, 0.1, 0.1,  5.4, 0.2, 0.0, 0.0, 0.0, 11.7]),
    (  600.0, "Marrow_Bone06",    [ 6.6, 31.0,  3.3, 39.4, 0.1, 0.1,  6.1, 0.2, 0.0, 0.0, 0.0, 13.2]),
    (  700.0, "Marrow_Bone07",    [ 6.1, 28.7,  3.5, 40.0, 0.1, 0.1,  6.7, 0.2, 0.0, 0.0, 0.0, 14.6]),
    (  800.0, "Marrow_Bone08",    [ 5.6, 26.5,  3.6, 40.5, 0.1, 0.2,  7.3, 0.3, 0.0, 0.0, 0.0, 15.9]),
    (  900.0, "Marrow_Bone09",    [ 5.2, 24.6,  3.7, 41.1, 0.1, 0.2,  7.8, 0.3, 0.0, 0.0, 0.0, 17.0]),
    ( 1000.0, "Marrow_Bone10",    [ 4.9, 22.7,  3.8, 41.6, 0.1, 0.2,  8.3, 0.3, 0.0, 0.0, 0.0, 18.1]),
    ( 1100.0, "Marrow_Bone11",    [ 4.5, 21.0,  3.9, 42.0, 0.1, 0.2,  8.8, 0.3, 0.0, 0.0, 0.0, 19.2]),
    ( 1200.0, "Marrow_Bone12",    [ 4.2, 19.4,  4.0, 42.5, 0.1, 0.2,  9.2, 0.3, 0.0, 0.0, 0.0, 20.1]),
    ( 1300.0, "Marrow_Bone13",    [ 3.9, 17.9,  4.1, 42.9, 0.1, 0.2,  9.6, 0.3, 0.0, 0.0, 0.0, 21.0]),
    ( 1400.0, "Marrow_Bone14",    [ 3.6, 16.5,  4.2, 43.2, 0.1, 0.2, 10.0, 0.3, 0.0, 0.0, 0.0, 21.9]),
    ( 1500.0, "Marrow_Bone15",    [ 3.4, 15.5,  4.2, 43.5, 0.1, 0.2, 10.3, 0.3, 0.0, 0.0, 0.0, 22.5]),
];

/// (HU, density g/cm³) of the density curve of Schneider et al. (2000).
const SCHNEIDER_DENSITY: [(f64, f64); 9] = [
    (-1000.0, 1.21e-3),
    (-98.0, 0.93),
    (-97.0, 0.930486),
    (14.0, 1.03),
    (23.0, 1.031),
    (100.0, 1.1199),
    (101.0, 1.0762),
    (1600.0, 1.9642),
    (3000.0, 2.8),
];

/// The composition of an HU range.
#[derive(Debug, Clone, PartialEq)]
pub enum Tissue {
    /// A built-in tissue: name and mass fractions by atomic number.
    Builtin { name: String, fractions: Vec<(u32, f64)> },
    /// A material of the input, by name (its density is replaced by the curve).
    Material(String),
}

impl Tissue {
    pub fn name(&self) -> &str {
        match self {
            Tissue::Builtin { name, .. } | Tissue::Material(name) => name,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Calibration {
    /// (HU, density) points, in increasing HU.
    pub density: Vec<(f64, f64)>,
    /// (lowest HU, tissue) of each range, in increasing HU.
    pub tissues: Vec<(f64, Tissue)>,
}

impl Calibration {
    /// Densities and tissues of Schneider et al. (2000).
    pub fn schneider2000() -> Calibration {
        Calibration {
            density: SCHNEIDER_DENSITY.to_vec(),
            tissues: schneider_tissues(),
        }
    }

    /// Density (g/cm³) at `hu`, linear between the points and constant
    /// beyond the ends.
    pub fn density(&self, hu: f64) -> f64 {
        let d = &self.density;
        if hu <= d[0].0 {
            return d[0].1;
        }
        for w in d.windows(2) {
            let ((h0, r0), (h1, r1)) = (w[0], w[1]);
            if hu <= h1 {
                return r0 + (r1 - r0) * (hu - h0) / (h1 - h0);
            }
        }
        d[d.len() - 1].1
    }

    /// Index of the tissue of `hu` (the first range below the lowest bound).
    pub fn tissue(&self, hu: f64) -> usize {
        self.tissues.iter().rposition(|t| t.0 <= hu).unwrap_or(0)
    }

    /// The HU range covered by the density curve.
    pub fn range(&self) -> (f64, f64) {
        (self.density[0].0, self.density[self.density.len() - 1].0)
    }
}

/// The tissues of Schneider et al. (2000), with normalised mass fractions.
pub fn schneider_tissues() -> Vec<(f64, Tissue)> {
    SCHNEIDER_TISSUES
        .iter()
        .map(|(hu, name, w)| {
            let total: f64 = w.iter().sum();
            let fractions = ELEMENTS
                .iter()
                .zip(w)
                .filter(|(_, &x)| x > 0.0)
                .map(|(&z, &x)| (z, x / total))
                .collect();
            (
                *hu,
                Tissue::Builtin {
                    name: name.to_string(),
                    fractions,
                },
            )
        })
        .collect()
}

/// The density used for the voxels whose density falls in the bin of
/// `rho`: bins of width `step` centred on multiples of `step`; densities
/// below half a step keep their value rounded to 10⁻⁴ g/cm³ (air).
pub fn binned_density(rho: f64, step: f64) -> f64 {
    let q = (rho / step).round();
    if q >= 1.0 {
        q * step
    } else {
        ((rho * 1e4).round() / 1e4).max(1e-4)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn schneider_curve_and_ranges() {
        let c = Calibration::schneider2000();
        assert!((c.density(-1000.0) - 1.21e-3).abs() < 1e-12);
        assert!((c.density(-2000.0) - 1.21e-3).abs() < 1e-12);
        assert!((c.density(14.0) - 1.03).abs() < 1e-12);
        assert!((c.density(1600.0) - 1.9642).abs() < 1e-12);
        assert!((c.density(5000.0) - 2.8).abs() < 1e-12);
        // halfway between −98 and −1000
        let mid = 0.5 * (-1000.0 - 98.0);
        assert!((c.density(mid) - 0.5 * (1.21e-3 + 0.93)).abs() < 1e-9);
        let name = |hu: f64| c.tissues[c.tissue(hu)].1.name().to_string();
        assert_eq!(name(-1000.0), "Air");
        assert_eq!(name(-2000.0), "Air");
        assert_eq!(name(-500.0), "Lung");
        assert_eq!(name(0.0), "AT_AG_SI4");
        assert_eq!(name(40.0), "SoftTissue");
        assert_eq!(name(1000.0), "Marrow_Bone10");
        assert_eq!(name(3000.0), "Marrow_Bone15");
        // every composition adds up to 1 and the bone holds calcium
        for (_, t) in &c.tissues {
            let Tissue::Builtin { fractions, .. } = t else {
                unreachable!()
            };
            let s: f64 = fractions.iter().map(|f| f.1).sum();
            assert!((s - 1.0).abs() < 1e-12);
        }
        let Tissue::Builtin { fractions, .. } = &c.tissues[c.tissue(1000.0)].1 else {
            unreachable!()
        };
        let ca = fractions.iter().find(|f| f.0 == 20).unwrap().1;
        assert!((ca - 0.181).abs() < 1e-3, "{ca}");
    }

    #[test]
    fn density_bins() {
        assert!((binned_density(1.034, 0.01) - 1.03).abs() < 1e-12);
        assert!((binned_density(1.036, 0.01) - 1.04).abs() < 1e-12);
        assert!((binned_density(0.00121, 0.01) - 0.0012).abs() < 1e-12);
        assert!((binned_density(1.0, 0.05) - 1.0).abs() < 1e-12);
    }
}
