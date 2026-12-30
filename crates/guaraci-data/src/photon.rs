//! Photo-atomic data per element (ENDF-6 MF23 cross sections, MF27 form factors).

use crate::endf::{self, EndfError, Tab1};
use serde::{Deserialize, Serialize};

/// Neutron mass in atomic mass units (CODATA 2018); converts ENDF AWR to u.
pub const NEUTRON_MASS_U: f64 = 1.008_664_915_95;

/// A tabulated function. Interpolation is linear in both x and y, which is the
/// law used by every MF23/MF27 table of the supported libraries (checked when
/// converting).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Table {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

impl Table {
    /// Linear interpolation; values outside the table are clamped to the ends.
    pub fn eval(&self, x: f64) -> f64 {
        let n = self.x.len();
        if n == 0 {
            return 0.0;
        }
        if x <= self.x[0] {
            return self.y[0];
        }
        if x >= self.x[n - 1] {
            return self.y[n - 1];
        }
        // last index with self.x[i] <= x
        let i = self.x.partition_point(|&v| v <= x) - 1;
        let (x0, x1, y0, y1) = (self.x[i], self.x[i + 1], self.y[i], self.y[i + 1]);
        if x1 == x0 {
            return y1;
        }
        y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    }
}

/// Photon interaction data of one element.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ElementPhoton {
    pub z: u32,
    /// Atomic mass (u), from the ENDF AWR.
    pub atomic_mass: f64,
    /// Coherent (Rayleigh) cross section: energy (MeV) -> barn.
    pub coherent: Table,
    /// Incoherent (Compton) cross section: MeV -> barn.
    pub incoherent: Table,
    /// Pair production, nuclear + electron field: MeV -> barn.
    pub pair: Table,
    /// Photoelectric absorption, all shells: MeV -> barn.
    pub photoelectric: Table,
    /// Coherent form factor F(x, Z); x = sin(θ/2)/λ in 1/cm.
    pub form_factor: Table,
    /// Incoherent scattering function S(x, Z); x in 1/cm.
    pub scattering_function: Table,
    /// Photoelectric cross section of each subshell (MT 534 and up); empty
    /// when the library has no subshell data.
    pub photo_subshells: Vec<PhotoSubshell>,
}

/// Photoelectric cross section of one subshell.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhotoSubshell {
    /// ENDF subshell designator (1 = K, 2 = L1, 3 = L2, 4 = L3, 5 = M1, ...).
    pub designator: u32,
    /// Absorption edge (binding energy), MeV.
    pub edge: f64,
    /// MeV -> barn; zero below the edge.
    pub cross_section: Table,
}

impl PhotoSubshell {
    pub fn eval(&self, e: f64) -> f64 {
        if e < self.edge {
            0.0
        } else {
            self.cross_section.eval(e)
        }
    }
}

fn tab(
    secs: &std::collections::BTreeMap<(u32, u32), endf::Section>,
    mf: u32,
    mt: u32,
    file: &str,
) -> Result<Tab1, EndfError> {
    let s = secs.get(&(mf, mt)).ok_or_else(|| EndfError {
        file: file.to_string(),
        line: 0,
        msg: format!("section MF{mf} MT{mt} is missing"),
    })?;
    let mut r = s.reader();
    r.cont()?; // HEAD
    let t = r.tab1()?;
    if let Some(&(_, law)) = t.ranges.iter().find(|(_, law)| *law != 2) {
        return Err(EndfError {
            file: file.to_string(),
            line: 0,
            msg: format!("MF{mf} MT{mt} uses interpolation law {law}; only linear-linear (2) is supported"),
        });
    }
    Ok(t)
}

/// Read an ENDF-6 photo-atomic file.
pub fn read_photoatomic(file: &str, text: &str) -> Result<ElementPhoton, EndfError> {
    let secs = endf::sections(file, text);
    let head = secs
        .get(&(23, 502))
        .ok_or_else(|| EndfError {
            file: file.to_string(),
            line: 0,
            msg: "not a photo-atomic file (no MF23)".into(),
        })?
        .reader()
        .cont()?;
    let z = (head.c1 / 1000.0).round() as u32;
    let ev_to_mev = |t: Tab1| Table {
        x: t.x.iter().map(|e| e * 1e-6).collect(),
        y: t.y,
    };
    // MF27 gives x = sin(θ/2)/λ in 1/Å; Guaraci uses 1/cm (x = E/hc · sin(θ/2))
    let per_angstrom = |t: Tab1| Table {
        x: t.x.iter().map(|x| x * 1e8).collect(),
        y: t.y,
    };
    // subshell photoelectric cross sections: MT = 533 + designator
    let mut photo_subshells = Vec::new();
    for mt in 534..=599 {
        if !secs.contains_key(&(23, mt)) {
            continue;
        }
        let t = tab(&secs, 23, mt, file)?;
        photo_subshells.push(PhotoSubshell {
            designator: mt - 533,
            edge: t.cont.c1 * 1e-6,
            cross_section: ev_to_mev(t),
        });
    }
    Ok(ElementPhoton {
        z,
        atomic_mass: head.c2 * NEUTRON_MASS_U,
        coherent: ev_to_mev(tab(&secs, 23, 502, file)?),
        incoherent: ev_to_mev(tab(&secs, 23, 504, file)?),
        pair: ev_to_mev(tab(&secs, 23, 516, file)?),
        photoelectric: ev_to_mev(tab(&secs, 23, 522, file)?),
        form_factor: per_angstrom(tab(&secs, 27, 502, file)?),
        scattering_function: per_angstrom(tab(&secs, 27, 504, file)?),
        photo_subshells,
    })
}
