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

**Expected:**
- the organs with activity (self-irradiation, dominated by the β⁻): within
  1–2 % of every code;
- the other organs (photons only): within a few %, or within the statistics
  for distant organs;
- the decay data differ a little (ENDF against ENSDF), mostly in the
  low-energy X-rays and Auger electrons.

## If something does not run

The inputs of the external codes were written from their manuals, without
running them here:
- **GATE:** the `ImageVolume` with `voxel_materials`, the materials in
  `inputs/phantom/gate_materials.db` and the `VoxelSource`;
- **EGSnrc:** `EGS_XYZGeometry` from `phantom.egsphant`, media defined
  without PEGS (pegsless), `egs_voxelized_shape` for the source and
  `egs_dose_scoring` writing a `.3ddose`;
- **FLUKA:** the `VOXELS` card with `phantom.vxl` (the format of the manual's
  `writegolem.f`), and `source.f`.

If a code stops with an error, send its log (`results/<case>/<code>_t*/`).
