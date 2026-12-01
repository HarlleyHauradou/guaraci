# Electron beam on a thick slab: Guaraci × GATE 10 × EGSnrc × FLUKA

A pencil beam of electrons hits a slab, thicker than the electron range, at
normal incidence and in vacuum. This is the most sensitive simple test of
electron transport:

- the **energy absorbed in the slab**: what is not absorbed leaves the slab
  again, mostly with the backscattered electrons (about 4 % of the electrons in
  water, 11 % in aluminium and 45 % in gold at 1 MeV);
- the **depth-dose curve**: the energy deposited in 60 thin slices across the
  slab, which tests the multiple scattering and the energy loss.

The four codes describe exactly the same problem (materials, beam, cut-offs of
10 keV for electrons and 1 keV for photons, no fluorescence).

## 1. Generate the inputs

```bash
cd validation/electron_slab
python3 make_inputs.py                     # water, aluminium and gold at 1 MeV, 10^6 electrons
python3 make_inputs.py --energy 0.5        # other energy
```

Each case goes to its own folder, e.g. `inputs/gold_1MeV/`:
`slab.gci`, `gate10_slab.py`, `egsnrc_slab.egsinp`, `fluka_slab.inp` and
`case.json`.

## 2. Run every code

With the `run_all.py` of the vial benchmark, one case at a time (it times every
run, as for the vial):

```bash
for c in inputs/*/; do
  python3 ../vial_i131/run_all.py --inputs $c --results results/$(basename $c) --name slab \
      --gate-python ~/Gate/opengate_env/bin/python
done
```

The FLUKA beam needs no user routine: the standard executable is used.

## 3. Compare

```bash
~/Gate/opengate_env/bin/python compare.py
```

For each case: the absorbed fraction of the beam energy per code (with the
deviation from the mean of the others), the depth-dose curve and Guaraci's
number of backscattered electrons; `comparison.csv` and `comparison.png`.

## Results (1 MeV, 10⁶ electrons)

Run on the same laptop as the vial benchmark (Intel Core i5-13450HX), with
Guaraci 0.2.1 + the electron transport of the `transport-physics` branch,
GATE 10.1.1 (Geant4 11.4, option4), EGSnrc (DOSRZnrc) and FLUKA 4.5.2.

**Fraction of the beam energy absorbed in the slab** (deviation from the mean
of the other three codes):

| Slab | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| water | 0.983 (+0.05 %) | 0.987 (+0.61 %) | 0.979 (−0.51 %) | 0.981 (−0.15 %) |
| aluminium | 0.944 (−0.40 %) | 0.952 (+0.67 %) | 0.948 (+0.14 %) | 0.944 (−0.41 %) |
| gold | 0.657 (−0.17 %) | 0.642 (−3.3 %) | 0.645 (−2.7 %) | 0.689 (+6.3 %) |

**Depth-dose curve:** root-mean-square deviation of each code from the mean of
the other three, over the slices above 10 % of the maximum:

| Slab | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| water | 3.0 % | 6.7 % | 5.2 % | 1.7 % |
| aluminium | 2.2 % | 2.9 % | 2.6 % | 3.3 % |
| gold | 1.6 % | 9.5 % | 9.5 % | 21 % |

- In the three slabs, Guaraci is the closest or among the closest to the other
  codes.
- In gold, the reference codes themselves differ by up to 50 % beyond the
  maximum: FLUKA puts more energy deeper, GATE and EGSnrc less; Guaraci is
  between them.
- Backscattered electrons per incident electron (Guaraci): water 0.037,
  aluminium 0.111, gold 0.452.
- The last slice of EGSnrc reads 0 (the listing does not give it); its energy
  is negligible (10⁻⁵ of the beam).
