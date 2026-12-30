# Changelog

All notable changes to Guaraci. The release notes on GitHub have the full text of each version.

## [Unreleased]

### Fixed

- **Units of the scattering functions:** ENDF MF27 gives the momentum
  transfer x = sin(θ/2)/λ in Å⁻¹, and the samplers compute it in cm⁻¹, so
  every angle was read 10⁸ times too far out in the tables: S(x, Z) was
  always Z and F(x, Z) always 0. Compton scattering therefore had no binding
  correction (`klein_nishina_sf` behaved as `klein_nishina`), and Rayleigh
  scattering left the photon in its direction. This has been wrong since
  0.1.0. The converter now multiplies x by 10⁸. The photo-atomic data format
  goes to version 3: run `guaraci data install endfb8` again (and the same for
  the other photo-atomic libraries).
  - The energy transferred to electrons in water now agrees with the NIST
    μ_en/ρ within 0.2 % from 20 keV to 1 MeV. It was 1.0–1.2 % low at
    50–100 keV (test `energy_transfer_matches_nist`).
  - Absorbed fractions of 50–80 keV photons in the ICRP adult male go up
    about 2 % (liver ← liver: +2.3 % at 50 keV, +2.2 % at 80 keV; −0.1 % at
    1 MeV). This was the 1.2–2.3 % that Guaraci was below GATE 10, EGSnrc and
    FLUKA in the same phantom: Guaraci now agrees with them within 0.9 % in
    the liver at 50 keV–1 MeV (`validation/voxel_phantom`). Against ICRP 133,
    180 of the 194 points of the criterion pass, against 171 before
    (`validation/icrp133_saf`).
  - The absorbed fractions of the Stabin and Konijnenberg spheres go up
    1–2.5 % at 20–100 keV, 0–5 % above the EGS4 of the paper, which has no
    binding effects. `stabin_spheres_selected` now compares with the range
    of EGS4 and MCNP (3 % + 3σ) instead of their mean.
  - Every result with photons below a few hundred keV changes slightly.

- **β spectra:** the relativistic Fermi function of a point nucleus,
  e^(πη)|Γ(γ₀ + iη)|², replaces the approximation 2πη/(1 − e^(−2πη)), which
  counted the low-energy Coulomb enhancement twice for heavy daughters.
  First-forbidden unique branches get the shape factor q² + λ₂p².
  - Mean β energies were 6–10 % low for Lu-177 and 1–3 % low for I-131, and
    1.6 % high for Y-90. They now agree with ENSDF within 0.6 %.
  - The mean electron energy per decay agrees with ENDF/B-VIII.0 within 1 %
    for 16 of 18 emitters (Cu-67 −3.2 %, Cs-137 +3.7 %).
  - Every result with β emitters changes. The absorbed dose to the liver of
    the ICRP adult male from Lu-177 in the liver goes up 6 %, to within
    0.7 % of GATE.

## [0.3.0] — 2026-12-23

Version 0.3.0 completes the physics of photons, electrons and positrons, adds alpha particles, and follows radioactive decay chains. Every stage was cross-validated against GATE 10, EGSnrc and FLUKA, or against the subset that simulates the physics in question.

### New

#### Photons
- **Photoelectric effect per subshell**, with the subshell cross sections of ENDF/B-VIII.0.
- **Compton scattering on bound electrons.**
- **Atomic relaxation:** fluorescence X-rays and Auger/Coster–Kronig electrons from the EADL (ENDF/B-VIII.0 atomic relaxation sublibrary, downloaded on first use). New key `fluorescence`.
- **Pair production with Bethe–Heitler energy sharing:** screening, plus the Coulomb correction above 50 MeV, and angles from the modified Tsai distribution.

#### Electrons and positrons
- **Electron step with a random hinge** (PENELOPE), and steps limited by the distance to the nearest boundary.
- **Mixed elastic scattering:**
  - hard collisions with the EEDL angular distributions;
  - soft deflection from the first two Goudsmit–Saunderson moments;
  - the elastic transport cross section across the EEDL gap (256 keV–10 MeV) from the Mott ratio to screened Rutherford scattering;
  - the deflection by the atomic electrons, Z(Z + 1).
- **Energy-loss straggling** below the δ-ray cut-off (key `straggling`).
- **Electron impact ionisation** (key `electron_impact_ionisation`, off by default).
- **Positron annihilation in flight** (Heitler).

#### Alpha particles
- **Alpha transport:**
  - continuous slowing down with the ICRU Report 49 electronic stopping, with a condensed-phase correction for H and O, and Bethe above 8 MeV;
  - ZBL nuclear stopping;
  - Bohr straggling and δ-rays;
  - multiple scattering from screened Rutherford scattering on the nuclei.
- **Alpha sources** (`particle = alpha`) and the key `alpha_cut`.

#### Radionuclides
- **Alpha lines of the decay library** (key `alpha`). The recoil nucleus deposits its energy on the spot.
- **Decay chains in secular equilibrium** (`chain = equilibrium`): Ac-225, Ra-223, Pb-212 and any other chain of the library. `guaraci check` lists the members.
- **Atomic cascade of the decay** (`atomic = cascade`): the electron-capture and internal-conversion vacancies relax with the EADL, and the X-rays and Auger electrons of each decay come out correlated (Auger emitters, microdosimetry).

#### Other
- **`pulse_height` probe:** distribution of the energy deposited per history in a detector, like the F8 tally of MCNP.
- **Beam sources:** `direction = [x, y, z]`.
- In the report, escaped particles are listed by kind: photons, electrons, positrons and alphas.

### Validation

- **Electron slab, 1 MeV** (Guaraci × GATE × EGSnrc × FLUKA): rms of the depth-dose curve is 1.0 % in water and 2.3 % in aluminium against the mean of the other codes, and 4.8 % in gold against EGSnrc and GATE.
- **NaI pulse-height spectra** (140.5 keV, 364.5 keV, behind lead): photopeak and efficiency within 1 % of the other three codes.
- **Alpha Bragg curves, 5.5 MeV** (Guaraci × GATE × FLUKA): Guaraci and GATE agree within 0.4 % (aluminium), 1.3 % (gold) and 2.9 % (water) up to the peak. The distal 50 % points agree within 0.7 %.
- **Radionuclides in water spheres, 10 µm to 1 cm** (Guaraci × GATE with Geant4 radioactive decay):
  - Ac-225 and Ra-223 with their chains: within 1.2 %;
  - I-125 with the atomic cascade: within 3 %.
- **Data checks:**
  - stopping powers and CSDA ranges against NIST ESTAR and ASTAR;
  - elastic transport cross sections against ELSEPA;
  - K fluorescence yields against the EADL;
  - the Heitler and Bethe–Heitler distributions (χ² tests);
  - the chain energies against the library.
- **No regression:** vial with I-131 and Y-90 (four codes), and the Stabin & Konijnenberg spheres.

### Changed

- **Data formats** (photo-atomic 2, decay 5, electron 6, new relaxation 1): data installed by 0.2.x is converted again on first use, or with `guaraci data install endfb8 --force`.
- **Speed:** with the hard elastic collisions and the boundary-limited steps, Y-90 electrons are about 1.9× slower than in 0.2.1. Guaraci is still faster than EGSnrc per core.
- **Documentation:** Volume I chapter 7 is now "Electron, positron and alpha physics". Chapter 9 has the new benchmarks, and Volume II the new keys. All in English, Portuguese and Spanish.

### Known limitations

- No Doppler broadening in Compton scattering: ENDF/B-VIII.1 has no Compton profiles.
- No recoil electron in triplet production, and no three-photon annihilation.
- **Alphas:**
  - no charge exchange and no nuclear reactions;
  - above 8 MeV, no shell correction for heavy elements (gold +7 % at 20 MeV).
- **Decay chains:** the daughters are emitted where the parent decays (no recoil out of small targets, no Rn-219 diffusion).
- **Cascade:** the electron-capture shell probabilities beyond K are hydrogenic.
- No voxelised phantoms yet (next: 0.4.0). CPU only.

## [0.2.1] — 2026-12-01

- Electron and positron transport about 9× faster with the same results (the multiple-scattering screening parameter is tabulated).
- Documentation in Portuguese and Spanish on Read the Docs fixed; the compiled `.mo` catalogues are no longer kept in the repository.

## [0.2.0] — 2026-12-01

- Electron and positron transport (mixed condensed history), now the default physics list `photon_electron`.
- β spectra from Fermi theory, conversion and Auger electrons; electron and positron sources.
- Vial benchmark with Guaraci, GATE 10, EGSnrc and FLUKA.

## [0.1.0] — 2026-11-26

- First public version: photon transport on CPU, radionuclide sources from ENDF/B-VIII.0, the `.gci` input language, 372 materials, dose maps, volume doses and fluence spectra.

[0.3.0]: https://github.com/HarlleyHauradou/guaraci/releases/tag/v0.3.0
[0.2.1]: https://github.com/HarlleyHauradou/guaraci/releases/tag/v0.2.1
[0.2.0]: https://github.com/HarlleyHauradou/guaraci/releases/tag/v0.2.0
[0.1.0]: https://github.com/HarlleyHauradou/guaraci/releases/tag/v0.1.0
