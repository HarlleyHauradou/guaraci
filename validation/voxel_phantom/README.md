# ICRP adult male voxel phantom: Guaraci × GATE 10 × EGSnrc × FLUKA 4

The four codes transport the decays of a radionuclide in the same voxel
phantom, the ICRP Publication 110 adult male (254 × 127 × 222 voxels of
2.137 × 2.137 × 8 mm). Each writes the energy deposited in every voxel, and
`compare.py` turns the four maps into organ doses, dose profiles and
dose-volume histograms in the same way.

| Case | Source | What it tests |
|---|---|---|
| `lu177_organs` | Lu-177 uniform in the liver and the kidneys | organ sources, self- and cross-irradiation, DVH |
| `i131_thyroid` | I-131 uniform in the thyroid | a small organ; photons reaching distant organs |
| `lu177_map` | Lu-177 from a synthetic SPECT-like map: kidneys 1.5, spleen 0.8, liver 0.5 with a 3 cm "tumour" of 10, body 0.05 | `activity_map` |
| `photon50_liver`, `photon80_liver`, `photon1000_liver` | photons of 50 keV, 80 keV and 1 MeV uniform in the liver | photon transport in the whole phantom at low energy; a cross-check of the [ICRP 133 SAFs](../icrp133_saf/) |

**What is the same in every code:**
- the phantom: the organ IDs of the ICRP files, one material per ICRP medium
  (53 media, with their elemental mass fractions and densities), centred at
  the origin, in vacuum;
- the source: the activity image `activity.mha` on the phantom grid, uniform
  inside each voxel;
- the doses: energy deposited in the voxel ÷ (voxel volume × density of the
  phantom), and organ doses as mass-weighted means over the ICRP organ IDs.

**What differs:**

| Code | Decay | Transport cuts |
|---|---|---|
| Guaraci | ENDF/B-VIII.0 decay data, atomic cascade of the vacancies | electrons 10 keV, photons 1 keV |
| GATE 10 | Geant4 radioactive decay (ENSDF), parent only; fluorescence and Auger electrons | production cut 0.1 mm, option4 |
| EGSnrc (`egs_app`) | `egs_radionuclide_source` with the ENSDF files of EGSnrc, EADL relaxation; `ncase` counts emitted particles, and the doses are per decay (the source "fluence") | ECUT 1 keV (kinetic), PCUT 1 keV |
| FLUKA 4 | the photon lines, conversion and Auger electron lines and β⁻ spectrum of the Guaraci library (`guaraci info nuclide --csv`, `--electron-csv`, `--beta-csv`), sampled by `source.f` | electrons 10 keV, photons 1 keV |

So FLUKA tests the transport with the same emission data, while GATE and
EGSnrc also test the decay data.

**The β spectra of EGSnrc:** `EGS_RadionuclideBetaSpectrum::bsp`
(`egs_radionuclide_source.h`) applies the atomic screening as W → W − V₀,
with V₀ = 1.13 α² Z^(4/3) mₑc² (9.2 keV for Hf, the daughter of Lu-177;
6.2 keV for Xe, the daughter of I-131), sets the spectrum to zero where
W − V₀ < 1 and renormalises it. The probability below V₀ goes to higher
energies: the main Lu-177 branch has a mean of 155.1 keV, against 149.4 keV in
ENSDF, and EGSnrc emits 4.6 % more electron energy per decay of Lu-177. The
spectra written with `output beta spectra = yes`, extended down to zero,
give back the ENSDF means (149.6 keV). This is a property of the EGSnrc
spectra, not of the transport cut.

**The phantom files:** `make_inputs.py` writes them from your own ICRP
installation (`guaraci data export`, which downloads the phantom from
www.icrp.org). They stay in `inputs/` on your computer: the phantom data are
© ICRP and must not be redistributed. `inputs/` and `results/` are ignored
by git.

## 1. Generate the inputs

```bash
cd validation/voxel_phantom
```

```bash
python3 make_inputs.py
```

The default is 10⁷ decays per case; `--histories 2e6` for a quicker look.
About 300 MB per case (the EGSnrc phantom is text; the FLUKA voxel list of
`lu177_map` has 2 million voxels).

## 2. Run the codes

GATE needs the Python of the opengate environment, EGSnrc needs `EGS_HOME`,
and FLUKA needs `FLUPRO`. EGSnrc runs `egs_app`, the generic egs++
application, which has to be compiled once in your `EGS_HOME`:

```bash
cp -r $HEN_HOUSE/user_codes/egs_app $EGS_HOME/
```

```bash
cd $EGS_HOME/egs_app && make
```

Then one command per case:

```bash
python3 run_all.py --case lu177_organs --gate-python ~/Gate/opengate_env/bin/python
```

```bash
python3 run_all.py --case i131_thyroid --gate-python ~/Gate/opengate_env/bin/python
```

```bash
python3 run_all.py --case lu177_map --gate-python ~/Gate/opengate_env/bin/python
```

`--codes guaraci,gate` runs only some codes; `--threads 1,16` measures the
speed with 1 and 16 threads (or processes for EGSnrc and FLUKA);
`--skip-done` does not run again what already ran successfully (from
`timing.csv`). A code whose program is missing (e.g. `egs_app` not compiled)
is skipped with a message, and the others still run.

## 3. Compare

```bash
python3 compare.py --case lu177_organs
```

and the same for the other cases. `compare.py` prints the organ doses (Gy per
decay) of each code, the deviation of Guaraci from each code and the speed.
It writes `results/<case>/comparison.csv` and `comparison.png`:
- the organ doses relative to Guaraci;
- the dose profiles along x and z through the source organ;
- the dose-volume histograms of the liver and the kidneys.

For the photon cases it also prints the absorbed fraction of each organ,
φ = D · m / E.

## Results (10⁷ decays per case)

These were run on a laptop (Intel Core i5-13450HX, 16 threads) with the
Guaraci of the `voxel-phantoms` branch, GATE 10.1.1 (Geant4 11.4), EGSnrc
(`egs_app`) and FLUKA 4-5.2.

**Deviation of Guaraci from each code** (organ doses in Gy per decay; the
numbers are in `results/<case>/comparison.csv`):

| Case | Organ | GATE | EGSnrc | FLUKA |
|---|---|---|---|---|
| `lu177_organs` | liver | −0.7 % | −4.3 % | −0.1 % |
| | kidneys | −0.6 % | −4.2 % | −0.2 % |
| | spleen, lungs, pancreas, stomach wall, heart wall, brain | −2.1 to +0.6 % | −2.9 to +2.6 % | −2.6 to +1.3 % |
| `i131_thyroid` | thyroid | −1.6 % | −2.5 % | 0.0 % |
| | liver, kidneys, spleen, lungs, heart wall, brain | −1.8 to +0.2 % | −1.2 to +0.2 % | −3.0 to +0.6 % |
| | pancreas, stomach wall | −0.6 to −0.5 % | −0.3 to +4.4 % | −1.9 to 0.0 % |
| `lu177_map` | liver, kidneys, spleen, lungs, pancreas, heart wall, brain | −1.5 to −0.6 % | −4.8 to −3.7 % | −0.6 to +0.9 % |
| | stomach wall | −2.7 % | −6.8 % | −4.0 % |

Statistical uncertainties of the organ doses: 0.02–0.3 % for the source
organs; 0.3–1.5 % for the others, up to 3–7 % for the thyroid when it is not
a source.

- **Guaraci and GATE agree within 0.7 % in the Lu-177 source organs**, with
  independent decay data (ENDF/B-VIII.0 against ENSDF) and transport. In the
  I-131 thyroid the difference is 1.6 %.
- **FLUKA**, with the same emission data as Guaraci, agrees within 0.2 % in the
  source organs: the transport in the voxels is the same.
- **EGSnrc is 4–5 % high wherever Lu-177 decays** (the source organs, and every
  organ of `lu177_map`, which has activity in the whole body), and 2.5 % in
  the I-131 thyroid: its β spectra are cut below the screening potential and
  renormalised (see above).
- **The organs without activity** receive the photons, and agree within 1–3 %
  or within the statistics.
- **The thyroid of `lu177_map`** receives about 2 × 10⁻⁴ of the decays. With
  3 × 10⁷ decays Guaraci gives 2.44 × 10⁻¹⁶ Gy per decay (±2 %), within 1.6σ
  of the others.
- **This benchmark found an error in Guaraci:** the approximate Fermi function
  of 0.3.0 made the Lu-177 β spectrum 6 % too soft, and Guaraci was 6.5 %
  below GATE in the liver. The relativistic Fermi function closed the gap
  (CHANGELOG, Volume I chapter 7).

**Speed** (decays per second, wall clock, 16 threads or processes):

| Case | Guaraci | GATE | EGSnrc | FLUKA |
|---|---|---|---|---|
| `lu177_organs` | 3.41 × 10⁵ | 1.57 × 10⁴ | 5.04 × 10⁴ | 1.29 × 10⁵ |
| `i131_thyroid` | 1.99 × 10⁵ | 5.28 × 10³ | 5.96 × 10⁴ | 6.98 × 10⁴ |
| `lu177_map` | 3.04 × 10⁵ | 9.30 × 10³ | 5.34 × 10⁴ | 1.22 × 10⁵ |

- EGSnrc with ECUT = 1 keV; FLUKA counted in decays (its primaries are
  emissions: 1.54 per decay of Lu-177 and 2.33 per decay of I-131).
- Guaraci is 2.6–2.9× faster than FLUKA, 3.3–6.8× faster than EGSnrc and
  22–38× faster than GATE.

![Lu-177 in the liver and the kidneys](../../docs/_static/validation/voxel_phantom.png)

### Photons in the liver (2 × 10⁶ photons per case)

These cases check the self-irradiation SAFs of ICRP Publication 133 (see
[`validation/icrp133_saf`](../icrp133_saf/)). Deviation of Guaraci from each
code, **before the fix of the scattering functions** (see below):

| Case | Organ | GATE | EGSnrc | FLUKA |
|---|---|---|---|---|
| `photon50_liver` | liver | −1.4 % | −2.3 % | −2.2 % |
| | kidneys, lungs, pancreas, stomach wall, heart wall | −1.5 to 0.0 % | −1.2 to −0.7 % | −2.8 to +0.1 % |
| `photon80_liver` | liver | −1.2 % | −1.9 % | −1.9 % |
| | kidneys, lungs, pancreas, stomach wall, heart wall | −3.2 to −0.9 % | −3.2 to −0.6 % | −3.1 to −1.4 % |
| `photon1000_liver` | liver | +0.3 % | +0.1 % | −0.3 % |
| | kidneys, lungs, pancreas, stomach wall, heart wall | −0.3 to +1.2 % | −1.3 to +1.1 % | −0.7 to +1.8 % |

The statistical uncertainty is 0.1 % in the liver and 0.3–0.9 % in the
other organs.

- **At 1 MeV the four codes agree within 0.3 % in the liver.**
- **These cases found a second error in Guaraci:** at 50–80 keV Guaraci was 1–3 %
  below the other three codes, which agree with each other within 1 %. The
  momentum transfer x of the scattering functions S(x, Z) and F(x, Z) was
  read in the wrong unit (the Å⁻¹ of the ENDF files taken as cm⁻¹), so
  Compton scattering had no binding correction and Rayleigh scattering did
  not change the direction of the photon (CHANGELOG, Volume I chapter 4).
  Run again with the same inputs and seed, the fix changes the doses by:

  | Case | liver | kidneys, lungs, pancreas, stomach wall, heart wall |
  |---|---|---|
  | `photon50_liver` | +2.31 % | 0.0 to +2.3 % |
  | `photon80_liver` | +2.12 % | +1.3 to +2.7 % |
  | `photon1000_liver` | −0.04 % | −0.8 to +0.6 % |

  with the statistical uncertainties of the table above. In the liver,
  Guaraci is then 0.0 to +0.9 % from the other codes at 50 keV and +0.2 to
  +0.9 % at 80 keV. Run `run_all.py --codes guaraci` and `compare.py` again
  to update the table.
- **ICRP 133:** the three other codes are themselves 3–6 % below the
  self-irradiation SAFs of ICRP 133 at 50–80 keV.

## If something does not run

The inputs of the external codes were written from their manuals, before
the first runs:
- **GATE:** the `ImageVolume` with `voxel_materials`, the materials in
  `inputs/phantom/gate_materials.db` and the `VoxelSource`;
- **EGSnrc:** `EGS_XYZGeometry` from `phantom.egsphant`, media defined
  without PEGS (pegsless), `egs_voxelized_shape` for the source and
  `egs_dose_scoring` writing a `.3ddose`;
- **FLUKA:** the `VOXELS` card with `phantom.vxl` (the format of the manual's
  `writegolem.f`), and `source.f`.

If a code stops with an error, send its log (`results/<case>/<code>_t*/`).
