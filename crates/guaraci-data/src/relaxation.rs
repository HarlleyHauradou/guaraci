//! Atomic relaxation data per element (ENDF-6 MF28, the EADL of the
//! ENDF/B-VIII.0 atomic relaxation sublibrary): subshell binding energies,
//! occupation numbers and the radiative (X-ray) and non-radiative (Auger,
//! Coster-Kronig) transitions that fill a vacancy.
//!
//! Units in the converted data: energy MeV.

use crate::endf::{self, EndfError};
use serde::{Deserialize, Serialize};

/// Relaxation data of one element.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ElementRelaxation {
    pub z: u32,
    /// Subshells, in the order of the file (innermost first).
    pub subshells: Vec<Subshell>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Subshell {
    /// ENDF subshell designator (1 = K, 2 = L1, 3 = L2, 4 = L3, 5 = M1, ...).
    pub designator: u32,
    /// Binding energy, MeV.
    pub binding: f64,
    /// Number of electrons in the subshell of the neutral ground-state atom.
    pub electrons: f64,
    /// Transitions that fill a vacancy in this subshell; empty for the
    /// outermost subshells.
    pub transitions: Vec<Transition>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Transition {
    /// Subshell the electron that fills the vacancy comes from.
    pub from: u32,
    /// Subshell of the emitted (Auger) electron; `None` for a radiative
    /// transition (an X-ray is emitted).
    pub auger: Option<u32>,
    /// Energy of the emitted photon or electron, MeV.
    pub energy: f64,
    /// Probability of the transition, given a vacancy in this subshell.
    pub probability: f64,
}

impl Subshell {
    /// Fluorescence yield: probability that a vacancy here is filled by a
    /// radiative transition.
    pub fn fluorescence_yield(&self) -> f64 {
        let total: f64 = self.transitions.iter().map(|t| t.probability).sum();
        if total <= 0.0 {
            return 0.0;
        }
        self.transitions
            .iter()
            .filter(|t| t.auger.is_none())
            .map(|t| t.probability)
            .sum::<f64>()
            / total
    }
}

impl ElementRelaxation {
    pub fn subshell(&self, designator: u32) -> Option<&Subshell> {
        self.subshells.iter().find(|s| s.designator == designator)
    }
}

/// Read an ENDF-6 atomic relaxation file (MF28 MT533).
pub fn read_relaxation(file: &str, text: &str) -> Result<ElementRelaxation, EndfError> {
    let secs = endf::sections(file, text);
    let sec = secs.get(&(28, 533)).ok_or_else(|| EndfError {
        file: file.to_string(),
        line: 0,
        msg: "not an atomic relaxation file (no MF28 MT533)".into(),
    })?;
    let mut r = sec.reader();
    let head = r.cont()?;
    let z = (head.c1 / 1000.0).round() as u32;
    let nss = head.n1.max(0) as usize;
    let mut subshells = Vec::with_capacity(nss);
    for _ in 0..nss {
        // LIST: C1 = SUBI, N2 = NTR; values: EBI, ELN, 0, 0, 0, 0, then
        // NTR × (SUBJ, SUBK, ETR, FTR, 0, 0)
        let (c, v) = r.list()?;
        let ntr = c.n2.max(0) as usize;
        if v.len() < 6 * (ntr + 1) {
            return Err(EndfError {
                file: file.to_string(),
                line: 0,
                msg: format!("MF28: subshell {} has {} values for {ntr} transitions", c.c1, v.len()),
            });
        }
        let transitions = (0..ntr)
            .map(|i| {
                let t = &v[6 * (i + 1)..6 * (i + 2)];
                let k = t[1].round() as u32;
                Transition {
                    from: t[0].round() as u32,
                    auger: (k > 0).then_some(k),
                    energy: t[2] * 1e-6,
                    probability: t[3],
                }
            })
            .collect();
        subshells.push(Subshell {
            designator: c.c1.round() as u32,
            binding: v[0] * 1e-6,
            electrons: v[1],
            transitions,
        });
    }
    Ok(ElementRelaxation { z, subshells })
}
