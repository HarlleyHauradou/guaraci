# 4. Atomic and nuclear data

Crate `guaraci-data`.

## Policy

Data files are not redistributed. Each library of the catalogue
(`library.rs`) records:

- the official URL and the download page;
- the expected SHA-256 and the size.

The installation process:

1. downloads the file (through `HTTPS_PROXY`, if set) or uses the file given with `--from`;
2. checks the SHA-256 (for automatic downloads only; a `--from` file that
   differs from the catalogue gives a warning, not an error);
3. converts the ENDF-6 files to serialised Rust structures (bincode);
4. writes `<GUARACI_DATA>/<library>/<kind>.bin`, with a provenance header
   (source, SHA-256, date, format version, number of entries);
5. deletes the downloaded file.

The format version of each kind (photo-atomic 2, decay 5, electron 6, atomic
relaxation 1) changes when the stored structures change; data of an older
format is converted again on first use.

| Library | File | SHA-256 |
|---|---|---|
| ENDF/B-VIII.0 photoat | `ENDF-B-VIII.0_photoat.zip` (35 776 679 B) | `61aee2b8…0248e835d`[^sha] |
| ENDF/B-VIII.0 decay | `ENDF-B-VIII.0_decay.zip` (14 173 710 B) | `9087395f…f8d03d5e`[^sha] |
| ENDF/B-VIII.0 electrons | `ENDF-B-VIII.0_electrons.zip` (9 060 819 B) | `98f5ce1e…e694c5d4`[^sha] |
| ENDF/B-VIII.0 atomic relaxation | `ENDF-B-VIII.0_atomic_relax.zip` (2 851 827 B) | `e8a30b41…388b86fc6`[^sha] |
| ICRP Publication 110 phantoms | `V1.2.zip` (2 089 019 B) | `91956c95…f77808eb`[^sha] |
| ICRP Publication 143 phantoms | `sj-zip-1-ani-49-1.zip` (51 224 836 B) | `a0a88dad…dd549ccc1`[^sha] |

The reference phantoms of the ICRP (© ICRP) are downloaded from
www.icrp.org like the ENDF libraries. Each phantom is written to a file of
its own, `<GUARACI_DATA>/icrp110/icrp110_male.bin` for example (format
version 1); see [chapter 10](10-voxels.md).

[^sha]: The full values are in `crates/guaraci-data/src/library.rs`.

## ENDF-6 reader

`endf.rs` implements the CONT/HEAD, LIST, TAB1 and TAB2 records of the 80-column format:

- Real numbers accept the compact form without `E` (`1.234567+5`), the
  Fortran exponent `D` (`3.82558D-4`, in the EADL files) and blank fields (= 0).
- The file is split into `(MF, MT)` sections by columns 71–75.

## Photo-atomic data (MF23, MF27)

| Section | Quantity | Unit in Guaraci |
|---|---|---|
| MF23 MT502 | coherent (Rayleigh) cross section | barn vs MeV |
| MF23 MT504 | incoherent (Compton) cross section | barn vs MeV |
| MF23 MT516 | pair production (nuclear + electron field) | barn vs MeV |
| MF23 MT522 | photoelectric, all shells | barn vs MeV |
| MF23 MT534+ | photoelectric of each subshell (MT = 533 + subshell designator: 1 K, 2 L1, 3 L2, 4 L3, 5 M1…), with its edge (C1 of the TAB1) | barn vs MeV, zero below the edge |
| MF27 MT502 | form factor F(x, Z) | x = sin(θ/2)/λ in cm⁻¹ |
| MF27 MT504 | incoherent scattering function S(x, Z) | same |

- Energies are converted from eV to MeV.
- The momentum transfer x of MF27 is given in Å⁻¹ and is converted to cm⁻¹
  (× 10⁸), the unit of x = (E/hc) sin(θ/2) in the samplers.
- The atomic mass comes from the AWR of the file: m = AWR × mₙ, with
  mₙ = 1.00866491595 u (CODATA 2018). No table of atomic masses is embedded.
- Every table of ENDF/B-VIII.0 uses linear-linear interpolation (INT = 2). The
  converter rejects other laws rather than interpolating them wrongly.

## Decay data (MF8 MT457)

For each nuclide, Guaraci keeps:

- the half-life and the decay modes (RTYP, branching ratio, isomeric state
  of the daughter RFS). The daughter follows from the digits of RTYP: 1 β⁻
  (Z + 1), 2 β⁺ or electron capture (Z − 1), 3 isomeric transition, 4 α
  (Z − 2, A − 4), 5 neutron (A − 1), 7 proton (Z − 1, A − 1); 6
  (spontaneous fission) has no single daughter;
- the mean energies per decay: light particles ⟨E_LP⟩ (β⁻, β⁺, Auger and
  conversion electrons), electromagnetic ⟨E_EM⟩ and heavy particles ⟨E_HP⟩;
- the discrete photon lines, with absolute intensity = FD × RI:
  - STYP 0 becomes **gamma**, with its internal conversion coefficients:
    total, K shell and L shell (RICC, RICK, RICL);
  - STYP 9 becomes **X-ray**, or **annihilation** when the energy is within 50 eV of 510.999 keV.
- the β branches:
  - STYP 1 (β⁻): endpoint = ER, intensity = FD × RI;
  - STYP 2 (β⁺): endpoint = ER − 2mₑc², because for this type ER is the decay
    energy of the branch; intensity = FD × RIS (RI counts β⁺ and electron capture together);
  - the electron-capture branches: decay energy ER and FD × (RI − RIS) captures
    per decay. The library does not give the probability of capture in each
    shell;
  - the transition type (allowed, first-forbidden unique...) for the spectrum shape;
- the discrete electrons (STYP 8: conversion and Auger) and the mean β energy per decay;
- the alpha lines (STYP 4): energy ER and intensity FD × RI.

Continuous photon spectra (rare) are flagged but not used yet.

## Electro-atomic data (MF23, MF26)

The ENDF/B-VIII.0 electron sublibrary is EEDL (EPICS2017). For each element,
Guaraci derives on a grid from 100 eV to 100 MeV (40 points per decade):

| Section | Use |
|---|---|
| MF23 MT525, MF26 MT525 | large-angle elastic cross section and angular distribution → transport cross section σ_el (1 − ⟨cos θ⟩) |
| MF23 MT526 | total elastic cross section |
| MF23/MF26 MT527 | bremsstrahlung: cross section, mean photon energy (LAW = 8) and photon spectra (LAW = 1) |
| MF23/MF26 MT528, MT534+ | excitation and subshell ionisation: a collision stopping power, converted but not used for transport (the Bethe formula is used, see chapter 7) |
| MF23 MT534+ | ionisation cross section of each subshell, kept on the grid for electron impact ionisation (chapter 7) |

Between close tabulated energies, 1 − ⟨cos θ⟩ is interpolated log-log; across
the gap of the angular tables (256 keV to 10 MeV), the ratio of the transport
cross section to the screened Rutherford one is interpolated instead (chapter 7).

## Atomic relaxation data (MF28 MT533)

The atomic relaxation sublibrary of ENDF/B-VIII.0 is the EADL (Evaluated Atomic
Data Library). For each element and each subshell, Guaraci keeps:

- the subshell designator (1 = K, 2 = L1, 3 = L2, 4 = L3, 5 = M1…);
- the binding energy and the number of electrons of the neutral atom;
- the transitions that fill a vacancy in the subshell: the subshell the
  electron comes from, the subshell of the emitted electron (non-radiative
  transitions: Auger and Coster–Kronig; none for radiative ones, which emit an
  X-ray), the energy of the emitted particle and the probability.

The fluorescence yield of a subshell is the sum of the probabilities of its
radiative transitions. The outermost subshells have no transitions.

## Reference tests

With `GUARACI_TEST_ENDF` pointing to the unpacked files, the tests check:

| Case | Expected value |
|---|---|
| μ/ρ of water at 140 keV | 0.1538 cm²/g (NIST XCOM), 1 % tolerance |
| I-131 | T½ = 8.025 d; 364.49 keV with 81.5 % |
| Tc-99m | T½ = 6.007 h; 140.51 keV with 88.5 % |
| F-18 | 1.934 annihilation photons per decay |
| C-14 | no photons; ⟨E_LP⟩ = 49.5 keV |
| I-131 β⁻ | main branch: endpoint 606.3 keV, 89.6 %; mean β energy 181.9 keV per decay |
| F-18 β⁺ | 96.7 % positrons, endpoint 633.5 keV |
| Ac-225 α | 1 alpha per decay, mean energy 5.776 MeV; alphas + recoil = ⟨E_HP⟩ within 1 %; daughter Fr-221 |
| Bi-213 | daughters Po-213 (β⁻, 97.8 %) and Tl-209 (α, 2.2 %) |
| water, EEDL | radiative stopping power vs ESTAR (printed); bremsstrahlung spectra normalised, σ_b⟨k⟩ = S_rad within 3 % |

With the installed data (`GUARACI_TEST_DATA`), the test `atomic_relaxation_data` checks:

| Case | Expected value |
|---|---|
| K binding energy of Ca, Cu, I, Pb | 4.04, 8.98, 33.17, 88.0 keV, 1 % tolerance |
| K fluorescence yield of Ca, Cu, I, Pb | 0.163, 0.441, 0.884, 0.963 (Hubbell et al., 1994), within 0.02 |
| electrons per atom | the sum over the subshells equals Z |
| transition probabilities | add up to 1 for every subshell with transitions |
| subshell photoelectric cross sections | add up to MT522 within 0.1 % (H, O, Na, I, Pb; 30 keV to 1 MeV) |
