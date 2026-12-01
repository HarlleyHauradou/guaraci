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

## Guaraci results (10⁵ electrons, 1 MeV)

| Slab | Energy absorbed | Backscattered electrons |
|---|---|---|
| water | 0.983 | 0.037 |
| aluminium | 0.950 | 0.114 |
| gold | 0.658 | 0.454 |
