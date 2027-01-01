# Examples

The files are in the
[`examples/`](https://github.com/HarlleyHauradou/guaraci/tree/main/examples) folder of the repository.

## I-131 in the thyroid

[`examples/thyroid_i131.gci`](https://github.com/HarlleyHauradou/guaraci/blob/main/examples/thyroid_i131.gci):
an ellipsoidal thyroid inside a cylindrical neck of soft tissue, with 3.7 GBq of I-131.

```bash
guaraci run examples/thyroid_i131
```

Result with 2×10⁶ decays: mean dose rate in the thyroid of 7.43×10⁻³ Gy/s.
If all the β energy and part of the photon energy stayed in the thyroid, the
hand calculation would give 3.7 GBq × 0.2055 MeV per decay ÷ 15.7 g =
7.76×10⁻³ Gy/s, which is also what Guaraci gives with `list = photon_local`.
With electron transport, the β particles emitted near the surface leave the
thyroid and the result is about 4 % lower.

## Y-90 microspheres in a liver tumour

[`examples/y90_microspheres.gci`](https://github.com/HarlleyHauradou/guaraci/blob/main/examples/y90_microspheres.gci):
1 GBq of Y-90, a pure β⁻ emitter, for 1 h in a tumour of 15 mm radius inside
the liver, as in radioembolisation. The dose comes almost entirely from
electrons with a range of up to 11 mm, so electron transport is essential.
Result with 10⁵ decays: 33.2 Gy in the tumour, 91 % of the 36.6 Gy that full
absorption would give.

## Tc-99m lesion in a water phantom

[`examples/tc99m_lesion.gci`](https://github.com/HarlleyHauradou/guaraci/blob/main/examples/tc99m_lesion.gci):
a sphere of 15 mm radius in a water cylinder, with results per decay. It
includes a fluence spectrum showing the 140.5 keV peak and the Compton continuum.

## Voxelised phantoms and medical images

[`examples/voxels/`](https://github.com/HarlleyHauradou/guaraci/tree/main/examples/voxels):
a small synthetic patient (a CT in HU, a label map with lungs, spine, liver
and kidneys, and a SPECT-like activity map), written by `make_images.py`, and
inputs that use it:

- `ct_beam.gci`: the CT turned into tissues and densities, and a dose map
  written on its voxels, which lies on the CT in 3D Slicer;
- `organs_lu177.gci`: Lu-177 in the liver with a cumulated activity, organ
  doses and dose-volume histograms;
- `spect_lu177.gci`: the activity map as the source;
- `saf.gci`: specific absorbed fractions of 100 keV photons in the liver;
- `icrp_am_lu177.gci`: Lu-177 in the liver and the kidneys of the ICRP adult
  male, downloaded from www.icrp.org on first use.

```bash
cd examples/voxels
python3 make_images.py
guaraci run organs_lu177.gci
guaraci run icrp_am_lu177.gci
```

The validation of the voxelised geometry (spheres, the ICRP adult male in
Guaraci, GATE 10, EGSnrc and FLUKA, and the SAFs of ICRP Publication 133) is in
[chapter 9 of Volume I](volume-1/09-validation.md).

## I-131 vial: Guaraci vs GATE 10 vs EGSnrc vs FLUKA

[`validation/vial_i131/`](https://github.com/HarlleyHauradou/guaraci/tree/main/validation/vial_i131):
a 10 mL vial of water with I-131, photon transport only. A generator writes
equivalent inputs for Guaraci, GATE 10, EGSnrc and FLUKA, a script runs and
times them all on the same machine, and another one compares the results and
draws the plots. With `--beta`, the same vial holds a β⁻ emitter such as Y-90
and the four codes transport the electrons:
`python3 make_inputs.py --nuclide Y-90 --beta --out inputs_y90`.

```bash
cd validation/vial_i131
python3 make_inputs.py
python3 run_all.py
python3 compare.py
```

The four codes agree within 0.4 % (I-131) and 0.7 % (Y-90) in the energy
deposited in the water and in the glass; the results and the timing are in
[chapter 9 of Volume I](volume-1/09-validation.md#comparison-with-other-codes).
