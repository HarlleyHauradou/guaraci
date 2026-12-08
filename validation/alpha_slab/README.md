# Alpha beam on a thick slab: Guaraci × GATE 10 × FLUKA

A pencil beam of alpha particles hits a slab thicker than their range at
normal incidence, in vacuum. The energy deposited in 60 thin slices across the
slab gives the Bragg curve, which tests the stopping powers (position of the
peak and of the end of the range), the energy-loss straggling and the multiple
scattering (shape of the fall-off).

- **Cases:** 5.5 MeV alphas (as from ²⁴¹Am) on water, aluminium and gold.
- **Same problem in every code:** materials, beam, cut-offs of 10 keV for alphas
  and δ-rays, and no fluorescence.
- **EGSnrc** does not transport alphas, so it is not part of this benchmark.

## 1. Generate the inputs

```bash
cd validation/alpha_slab
python3 make_inputs.py                     # water, aluminium and gold at 5.5 MeV, 10^5 alphas
python3 make_inputs.py --energy 8          # other energy
```

Each case goes to its own folder, e.g. `inputs/gold_5.5MeV/`, with
`slab.gci`, `gate10_slab.py`, `fluka_slab.inp` and `case.json`. The slab is
1.25 × the CSDA range of ASTAR thick, in 60 slices: 0.9 µm in water, 0.5 µm in
aluminium and 0.2 µm in gold.

## 2. Run every code

With the `run_all.py` of the vial benchmark, one case at a time:

```bash
for c in inputs/*/; do
  python3 ../vial_i131/run_all.py --inputs $c --results results/$(basename $c) --name slab \
      --codes guaraci,gate,fluka --gate-python ~/Gate/opengate_env/bin/python
done
```

- **GATE:** uses `G4EmStandardPhysics_option4`, which has the ICRU 49 and
  ICRU 90 stopping powers for alphas and nuclear stopping, with production cuts
  of 1 µm. The alpha step is limited to half a slice in the slab. The default
  step function for light ions allows steps of up to 20 µm near the end of the
  range, and with them the Bragg peak is smeared (in gold, the curve came out
  flat). Water is `G4_WATER`, for which Geant4 takes the ICRU data of liquid
  water. A water built from the elements would use the Bragg sum of the
  elemental fits, which are for gases, and comes out about 10 % too high near
  the Bragg peak.
- **FLUKA:** uses `DEFAULTS HADROTHE`, a `4-HELIUM` beam (total kinetic
  energy), alphas followed down to 10 keV (`PART-THR`), δ-rays above 10 keV
  (`DELTARAY`) and at most 2 % energy loss per step (`FLUKAFIX`).
  `DEFAULTS PRECISIO` would need the pointwise neutron library, which is a
  separate download. Water gets the mean excitation energy of ASTAR, 75 eV
  (`MAT-PROP`).

## 3. Compare

```bash
~/Gate/opengate_env/bin/python compare.py
```

For each case, `compare.py` prints:
- the fraction of the beam energy deposited;
- the depth of the Bragg peak and of the distal 50 % point, per code, with the
  deviation from the mean of the others and the CSDA and projected ranges of
  ASTAR;
- the root-mean-square deviation of each Bragg curve from the mean of the
  others.

It also writes `comparison.csv` and `comparison.png`.

## Results (5.5 MeV, 10⁵ alphas)

These were run on the same laptop as the other benchmarks (Intel Core
i5-13450HX). The versions were the Guaraci of the `transport-physics` branch
(stage 6), GATE 10.1.1 (Geant4 11.4, option4) and FLUKA 4.5.2.

**Distal 50 % point of the Bragg curve (µm):**

| Slab | Guaraci | GATE 10 | FLUKA | ASTAR projected range |
|---|---|---|---|---|
| water | 42.25 | 42.53 | 45.40 | 43.18 |
| aluminium | 24.26 | 24.27 | 24.30 | 24.45 |
| gold | 9.32 | 9.30 | 9.60 | 9.38 |

**Guaraci against GATE:**

| Slab | Largest deviation, from the entrance to the peak | Distal 50 % point |
|---|---|---|
| water | 2.9 % | −0.7 % |
| aluminium | 0.4 % | −0.05 % |
| gold | 1.3 % | +0.3 % |

- **Aluminium:** the three codes agree within 1.1 % up to the peak and within
  0.2 % in the distal 50 % point.
- **Gold:** Guaraci and GATE agree within 1.3 %. FLUKA's peak is 7 % lower and
  its fall-off wider, so its distal point is 3 % deeper.
- **Water:** Guaraci uses ICRU 49 and GATE (`G4_WATER`) uses ICRU 90. They are
  within 2.9 % up to the peak. FLUKA deposits 3–4 % less at the entrance and
  its range is 7 % longer, even with the mean excitation energy of ASTAR
  (75 eV, `MAT-PROP`). This is FLUKA's stopping power for alphas in water, and
  the other two codes agree with each other and with ASTAR.
- **Distal 50 % point:** for alphas it lies about 1 µm before the end of the
  range. The stopping power halves below 0.1 MeV, and the residual range at
  that energy is 1.4 µm in water.

**Changes in Guaraci from this benchmark:**
- **Deflection.** It started as a Gaussian of Rossi width. Now it uses the
  transport mean free path of screened Rutherford scattering on the nuclei.
  The Gaussian made the end of the Bragg curve in gold 8 % too sharp against
  GATE.
- **Deposition.** The energy lost in a step was put at one point of the step.
  Now it is spread along the step, which removed a staircase pattern in the
  thin slices.

**Changes to the inputs of the other codes:**
- **GATE:** the step is limited to half a slice. The default step function of
  option4 smeared the Bragg peak, and in gold the curve came out flat. Water
  is `G4_WATER`: a water built from the elements comes out 10 % high near the
  peak.
- **FLUKA:** `DEFAULTS HADROTHE`, because `PRECISIO` needs the pointwise
  neutron library.

![Bragg curves of 5.5 MeV alphas](../../docs/_static/validation/alpha_slab.png)
