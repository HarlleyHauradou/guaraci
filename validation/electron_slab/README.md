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
Guaraci 0.2.1 + the electron transport of the `transport-physics` branch
(stage 3: straggling, elastic transport cross section, atomic electrons),
GATE 10.1.1 (Geant4 11.4, option4), EGSnrc (DOSRZnrc) and FLUKA 4.5.2.

**Fraction of the beam energy absorbed in the slab** (deviation from the mean
of the other three codes):

| Slab | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| water | 0.983 (+0.07 %) | 0.987 (+0.60 %) | 0.979 (−0.52 %) | 0.981 (−0.15 %) |
| aluminium | 0.945 (−0.28 %) | 0.952 (+0.63 %) | 0.948 (+0.10 %) | 0.944 (−0.45 %) |
| gold | 0.626 (−5.0 %) | 0.642 (−1.8 %) | 0.645 (−1.1 %) | 0.689 (+8.1 %) |

**Depth-dose curve:** root-mean-square deviation of each code from the mean of
the other three, over the slices above 10 % of the maximum:

| Slab | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| water | 1.0 % | 5.8 % | 6.4 % | 1.7 % |
| aluminium | 2.3 % | 3.0 % | 2.6 % | 3.2 % |
| gold | 11 % | 6.1 % | 6.2 % | 23 % |

- **Water and aluminium:** Guaraci is the closest code to the others (1.0 %
  and 2.3 %).
- **Gold:** EGSnrc and GATE agree with each other within 0.6 %, and FLUKA puts
  much more energy at depth (25 % from them). Guaraci is 4.8 % from the mean of
  EGSnrc and GATE, with a little more backscattering: it absorbs 0.626 of the
  beam energy, against 0.642 and 0.645. The rest comes from the EEDL data, whose
  transport cross section of gold is 5 to 8 % above ELSEPA between 1 and 2 MeV.
- **Version 0.3 (stage 3):** the elastic transport cross section between the
  EEDL angular tables (256 keV to 10 MeV) and the deflection by the atomic
  electrons, Z(Z + 1) (chapter 7 of Volume I). Before them, Guaraci was 8.9 %
  from EGSnrc and GATE in gold (it penetrated too deep, with too little
  backscattering), and its good agreement in water (3.0 %) came from two errors
  that compensated each other. Energy-loss straggling changes these curves by
  less than 2 %.
- Backscattered electrons per incident electron (Guaraci): water 0.036,
  aluminium 0.109, gold 0.489.

![Depth-dose curves](../../docs/_static/validation/electron_slab.png)
- The last slice of EGSnrc reads 0 (the listing does not give it); its energy
  is negligible (10⁻⁵ of the beam).
