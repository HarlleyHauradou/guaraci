# Radionuclides in water spheres: Guaraci × GATE 10

A source is distributed uniformly in a water sphere inside a large water
world. The benchmark scores the energy absorbed in the sphere per decay of
the parent nuclide, for radii of 10 µm (cell), 100 µm, 1 mm and 1 cm.

It tests stage 7 of the transport physics:

| Case | What it tests |
|---|---|
| Ac-225 + chain | alpha lines of the decay, daughters in secular equilibrium (Fr-221, At-217, Bi-213, Po-213, Tl-209, Pb-209), recoil energy |
| Ra-223 + chain | idem (Rn-219, Po-215, Pb-211, Bi-211, Tl-207, Po-211) |
| I-125, `atomic = cascade` | the atomic cascade of the electron-capture and conversion vacancies (Auger electrons) |
| I-125, `atomic = lines` | the mean X-ray and electron lines of the library, for reference |

**Why GATE:** Geant4's radioactive decay (`G4RadioactiveDecay`) follows the
whole chain inside each event. It relaxes the vacancies with its own data
(ENSDF decay data, Livermore relaxation), so it is independent of the
ENDF/B-VIII.0 data of Guaraci. EGSnrc does not simulate decay chains or
alphas.

## 1. Generate the inputs

```bash
cd validation/decay_spheres
python3 make_inputs.py                 # 4 cases × 4 radii, 10^5 decays each
```

## 2. Run both codes

```bash
for c in inputs/*/; do
  python3 ../vial_i131/run_all.py --inputs $c --results results/$(basename $c) --name sphere \
      --codes guaraci,gate --gate-python ~/Gate/opengate_env/bin/python
done
```

## 3. Compare

```bash
~/Gate/opengate_env/bin/python compare.py
```

`compare.py` prints the energy absorbed per decay in each sphere, per code,
with the deviation of Guaraci from GATE. It writes `comparison.csv` and
`comparison.png`.

**Expected:** a few % of difference, which comes from the decay data (ENSDF
against ENDF) and from the relaxation data.

## Results (10⁵ decays per case)

These were run on the same laptop as the other benchmarks (Intel Core
i5-13450HX). The versions were the Guaraci of the `transport-physics` branch
(stage 7) and GATE 10.1.1 (Geant4 11.4, option4 with radioactive decay and
atomic deexcitation).

**Energy absorbed in the sphere per decay of the parent (keV), Guaraci / GATE
(deviation of Guaraci):**

| Case | 10 µm | 100 µm | 1 mm | 1 cm |
|---|---|---|---|---|
| Ac-225 + chain | 2774 / 2743 (+1.2 %) | 20410 / 20320 (+0.4 %) | 27590 / 27570 (+0.1 %) | 28530 / 28570 (−0.1 %) |
| Ra-223 + chain | 2801 / 2782 (+0.7 %) | 20190 / 20150 (+0.2 %) | 26580 / 26580 (0.0 %) | 27720 / 27570 (+0.5 %) |
| I-125, cascade | 14.36 / 14.54 (−1.2 %) | 18.91 / 19.43 (−2.7 %) | 20.11 / 20.71 (−2.9 %) | 25.51 / 26.04 (−2.1 %) |
| I-125, lines | 13.76 / 14.54 (−5.4 %) | 18.21 / 19.43 (−6.3 %) | 19.48 / 20.71 (−6.0 %) | 24.90 / 26.04 (−4.4 %) |

- **Chains:** within 1.2 % of Geant4's radioactive decay at every radius.
  This tests, together:
  - the alphas of the decay and the recoil;
  - the daughters in secular equilibrium;
  - the transport of alphas and electrons, from a cell up to 1 cm.

  The comparison is independent in its data (ENSDF against ENDF/B-VIII.0)
  and in its method (Geant4 follows each daughter inside the event).
- **I-125:** the atomic cascade is within 3 % of GATE, which also relaxes the
  decay vacancies.
  - The mean lines of the library are 4–6 % low. The cascade adds about
    0.6 keV per decay, mostly Auger electrons below 1 keV that the library
    does not list.
  - The rest is within the difference between the decay and relaxation data
    (ENSDF + Livermore against ENDF + EADL). With the cascade, the energy
    balance closes and the mean emissions agree with the library within 1 %.

![Energy absorbed per decay in water spheres](../../docs/_static/validation/decay_spheres.png)
