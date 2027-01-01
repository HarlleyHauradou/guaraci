# Changelog

All notable changes to Guaraci. The release notes on GitHub have the full text of each version.

## [0.4.0] — 2027-01-01

Version 0.4.0 brings voxelised geometry: medical images (CT, label maps, SPECT and PET), the ICRP reference phantoms, sources in organs and activity maps, and organ doses, SAFs and dose-volume histograms. It was validated against the analytical spheres of Stabin and Konijnenberg, against GATE 10, EGSnrc and FLUKA in the ICRP adult male, and against the specific absorbed fractions of ICRP Publication 133. These benchmarks found two errors in the physics of earlier versions, both fixed here.

### New

#### Voxelised geometry
- **Voxel grids:** a box volume can hold a regular grid with one material per voxel.
  - Photons cross it with delta (Woodcock) tracking and stop only at the surface of the box.
  - Electrons, positrons and alphas step up to the next voxel of another material, with a safety from a distance map built once.
  - Volumes without voxels follow the same random sequence as before.
- **Images** (new crate `guaraci-image`):
  - MetaImage (`.mhd`/`.raw`, `.mha`, compressed or not);
  - NIfTI-1 (`.nii`, `.nii.gz`, `.hdr`/`.img`);
  - uncompressed DICOM series: CT in HU, PET in the units of the file, multi-frame NM.
  - Every image is put in the LPS frame.
  - New command `guaraci image info`.
- **`shape = voxels`** takes an image and a material for each voxel value; `kind = ct` turns Hounsfield units into tissues and densities.
- **CT calibration:**
  - Schneider, Bortfeld and Schlegel (2000) by default: 24 tissues and a density curve;
  - or your own (`hu_to_density`, `hu_to_material`).
  - Voxels of one tissue share a material per density bin (`density_step`, 0.01 g/cm³). The electron tables of the other densities are derived from the first one, so a CT prepares in seconds.
- **Organs:** label maps take `organs = { 1 = kidneys, … }`.

#### ICRP reference phantoms
- **`guaraci data install icrp110`, `icrp143` or `phantoms`:**
  - downloads the official archives from www.icrp.org, checks their SHA-256 and converts them;
  - the phantoms are © ICRP and are not redistributed.
- **`shape = phantom` with `phantom = icrp110_male` … `icrp143_15y_female`:**
  - the 2 adult and 10 paediatric phantoms of Publications 110 and 143;
  - one material per medium and organ density;
  - organs named after the ICRP list, and groups (`kidneys`, `lungs`, `colon_wall`, `skeleton`…) whose dose is the mass-weighted mean of their members.
- **Export:** `export = on` in the phantom's section, or `guaraci data export <phantom>`, writes the density and label images, a 3D Slicer colour table and the organ and media lists. They are in the frame of the dose maps.

#### Sources
- **`in = <organ>`:** uniform over the voxels of an organ or a group.
- **`activity_map = "spect.nii.gz"`:**
  - voxels drawn in proportion to their values (Walker alias table);
  - the map is placed by its patient coordinates, with no resampling.
- **`cumulated_activity = 120 MBq*h`:** results in Gy, and several sources weighted by their cumulated activities. The report says where the number of decays came from.

#### Probes and results
- **`dose_grid` without `voxel`:** scores on the voxels of the image and writes the map in its patient coordinates, so it lies on the CT in a viewer. Maps are written as NIfTI when the name ends in `.nii` or `.nii.gz`.
- **`organ_dose`:** mass, energy and mean dose for each organ or group. With `quantity = saf`, the absorbed fraction and the specific absorbed fraction in kg⁻¹.
- **`dvh`:** cumulative dose-volume histograms per organ.

#### Other
- `guaraci info nuclide --electron-csv` prints the conversion and Auger electron lines.
- The default seed is 42 (it was 1).
- `examples/voxels/`: a synthetic patient (CT, label map, SPECT) and inputs for CT beams, organ sources, activity maps, SAFs and the ICRP adult male.

### Validation

- **Voxels against solids:** a water cube with a bone ball gives the same totals as the solid geometry (photons within 0.2 %, electrons within 0.1 %, alphas identical).
- **Voxelised spheres** (Stabin and Konijnenberg, 2000): within 0.7 % of the solid spheres with 0.5 mm voxels.
- **ICRP adult male in four codes** (Guaraci × GATE 10 × EGSnrc × FLUKA, same phantom and activity images):
  - Lu-177 in the liver and the kidneys: Guaraci within 0.7 % of GATE and 0.2 % of FLUKA in the source organs;
  - I-131 in the thyroid: within 1.6 % of GATE;
  - organs without activity: within 1–3 %;
  - photons of 50 keV, 80 keV and 1 MeV in the liver: the four codes agree within 0.9 %.
  - EGSnrc is 4–5 % high wherever Lu-177 decays: its β spectra are set to zero below the screening potential and renormalised.
  - Guaraci is 2.6–2.9× faster than FLUKA, 3.3–6.8× faster than EGSnrc and 22–38× faster than GATE (decays per second, 16 threads).
- **ICRP Publication 133 SAFs:**
  - photons of 10 keV–4 MeV and electrons of 0.1–4 MeV, in six source organs of the adult male and female;
  - 180 of the 194 points of the criterion pass (5 % for self-irradiation, 10 % or 2σ for cross-fire);
  - the 14 that do not are photon self-irradiation pairs at 50 and 80 keV (−5 to −7 %), where GATE, EGSnrc and FLUKA are also 3–6 % below the reference.
- **No regression:** the decay spheres and the Y-90 vial were run again with the corrected β spectra. The agreement between the codes is unchanged.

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

### Changed

- **Data formats:** photo-atomic 3, and the new phantom format 1. Run `guaraci data install endfb8` again.
- **Minimum Rust version:** 1.85 (needed by the `dicom-object` crate).
- **Documentation:** Volume I has a new chapter 10 (voxelised geometry, medical images and the ICRP phantoms). Volume II covers the new sections, keys and commands, and how to view doses on a CT or a phantom in 3D Slicer. All in English, Portuguese and Spanish.

### Known limitations

- **Skeleton of the phantoms:** the dose to spongiosa and medullary cavities is not the dose to the red bone marrow or to the endosteum. The skeletal dose response functions of ICRP Publication 116 are not applied, and `organ_dose` warns when it scores those regions.
- **Images:** oblique orientations, gantry tilt, irregular slice spacing and compressed DICOM are refused with an error.
- Voxelised volumes cannot hold other volumes.
- A DVH counts the voxels of an organ with equal volume: it is a volume histogram, not a mass histogram.
- No Doppler broadening in Compton scattering. CPU only.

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
