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
