# Pulse-height spectra in a NaI crystal: Guaraci × GATE 10 × EGSnrc × FLUKA

A pencil beam of photons hits, at normal incidence and in vacuum, the centre of
the front face of a 3 in × 3 in NaI crystal (radius 3.81 cm, height 7.62 cm).
Every code scores the distribution of the energy deposited per photon in the
crystal: the pulse-height spectrum, without detector resolution. This tests
the photoelectric effect per subshell and the atomic relaxation (X-rays and
Auger electrons):

| Case | Beam | In front of the crystal | What it shows |
|---|---|---|---|
| `nai_140` | 140.5 keV (Tc-99m) | nothing | photopeak; iodine K escape peak (108–112 keV) |
| `nai_364` | 364.5 keV (I-131) | nothing | photopeak; escape peak; Compton edge |
| `pb_nai_140` | 140.5 keV | 0.5 mm of lead | lead K X-rays absorbed in the crystal (Kα 73–75 keV, Kβ 85–88 keV) |

The four codes describe exactly the same problem: materials (NaI 3.667 g/cm³,
lead 11.35 g/cm³), beam, cut-offs of 10 keV for electrons and 1 keV for
photons, fluorescence and Auger electrons on, electron impact ionisation off.

- **Guaraci:** probe `pulse_height`, 1 keV bins.
- **GATE 10:** option4 with `fluo`, `auger` and `auger_cascade`; hits in the crystal summed per event by the adder (`singles.root`).
- **EGSnrc:** DOSRZnrc with `IFULL= pulse height distribution`, `Atomic relaxations= On`, `Bound Compton scattering= Simple` (S(x) without Doppler broadening, as in Guaraci); the spectrum is read from the `.egseff` file.
- **FLUKA:** `DETECT` (1024 channels, unit 17), `EMFFLUO` on, fully analogue (`GLOBAL`).

## 1. Generate the inputs

```bash
cd validation/nai_pulse_height
python3 make_inputs.py                     # the three cases, 10^6 photons each
```

Each case goes to its own folder, e.g. `inputs/nai_140/`: `phd.gci`,
`gate10_phd.py`, `egsnrc_phd.egsinp`, `fluka_phd.inp` and `case.json`.

## 2. Run every code

With the `run_all.py` of the vial benchmark, one case at a time:

```bash
for c in inputs/*/; do
  python3 ../vial_i131/run_all.py --inputs $c --results results/$(basename $c) --name phd \
      --gate-python ~/Gate/opengate_env/bin/python
done
```

The FLUKA beam needs no user routine: the standard executable is used.

## 3. Compare

```bash
~/Gate/opengate_env/bin/python compare.py
```

For each case, per incident photon: total efficiency, photopeak, iodine K
escape peak, lead K X-ray peaks (with lead) and the Compton continuum, with the
deviation of each code from the mean of the others; `comparison.csv` and
`comparison.png` (log scale, 1 keV bins). `--fwhm 10` also applies a Gaussian
resolution of 10 % FWHM at the beam energy (∝ √E) to the plotted spectra, the
same for every code.

## Results

To be filled in after the runs.
