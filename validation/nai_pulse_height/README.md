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

## Results (10⁶ photons per case)

Run on the same laptop as the other benchmarks (Intel Core i5-13450HX), with
Guaraci 0.2.1 + the photon physics of the `transport-physics` branch,
GATE 10.1.1 (Geant4 11.4, option4), EGSnrc (DOSRZnrc) and FLUKA 4.5.2.

Counts per incident photon (deviation from the mean of the other three codes).
Windows: photopeak = beam energy ± 1.5 keV; iodine K escape = beam energy
minus 27 to 35 keV; lead Kα 72–77 keV, Kβ 84–89 keV; the Compton continuum is
everything else.

| Case | Quantity | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|---|
| 140.5 keV | total | 1.0000 (+0.1 %) | 0.9992 (0.0 %) | 0.9992 (0.0 %) | 0.9993 (0.0 %) |
| | photopeak | 0.9725 (+0.2 %) | 0.9707 (−0.1 %) | 0.9712 (0.0 %) | 0.9708 (−0.1 %) |
| | iodine K escape | 0.01481 (+0.7 %) | 0.01487 (+1.3 %) | 0.01452 (−1.9 %) | 0.01472 (−0.1 %) |
| | Compton continuum | 0.01273 (−6.7 %) | 0.01360 (+1.9 %) | 0.01353 (+1.1 %) | 0.01380 (+3.9 %) |
| 364.5 keV | total | 0.9659 (0.0 %) | 0.9661 (0.0 %) | 0.9663 (0.0 %) | 0.9659 (0.0 %) |
| | photopeak | 0.8732 (−0.1 %) | 0.8745 (+0.1 %) | 0.8751 (+0.2 %) | 0.8725 (−0.2 %) |
| | iodine K escape | 0.00172 (−2.0 %) | 0.00178 (+2.3 %) | 0.00168 (−5.4 %) | 0.00182 (+5.2 %) |
| | Compton continuum | 0.0910 (+0.8 %) | 0.0898 (−1.0 %) | 0.0895 (−1.4 %) | 0.0915 (+1.6 %) |
| 140.5 keV, 0.5 mm Pb | total | 0.3570 (+0.6 %) | 0.3542 (−0.4 %) | 0.3540 (−0.5 %) | 0.3562 (+0.3 %) |
| | photopeak | 0.2712 (+0.9 %) | 0.2681 (−0.7 %) | 0.2688 (−0.3 %) | 0.2698 (+0.2 %) |
| | lead Kα | 0.04591 (+0.6 %) | 0.04578 (+0.3 %) | 0.04490 (−2.3 %) | 0.04616 (+1.4 %) |
| | lead Kβ | 0.01710 (−2.2 %) | 0.01754 (+1.1 %) | 0.01753 (+1.0 %) | 0.01741 (+0.1 %) |
| | iodine K escape | 0.00418 (−3.0 %) | 0.00432 (+1.4 %) | 0.00423 (−1.4 %) | 0.00437 (+3.0 %) |

![Pulse-height spectra](../../docs/_static/validation/nai_pulse_height.png)

- **Photopeak and total efficiency:** the four codes agree within 1 %.
- **Iodine K escape and lead K X-rays:** within 2–5 %, the size of the
  statistical uncertainty of these peaks with 10⁶ photons (about 2 % for the
  escape peak at 364.5 keV). The fluorescence data of the codes differ (EADL in
  Guaraci, GATE and EGSnrc; FLUKA's own).
- **Compton continuum at 140.5 keV:** Guaraci and EGSnrc have fewer counts than
  GATE and FLUKA just above the Compton edge (50–100 keV): GATE (option4) and
  FLUKA include the Doppler broadening of Compton scattering, which spreads the
  edge; Guaraci and EGSnrc (`Bound Compton scattering= Simple`) do not. It is
  about 1 % of the counts.
- **Behind lead,** Guaraci transmits 0.6 % more photons; this is consistent
  with the differences between the photon cross-section libraries of the codes
  for lead at 140.5 keV (ENDF/B-VIII.0, Livermore, XCOM, FLUKA's own).

Two lessons from setting up the inputs: in DOSRZnrc, `SOURCE NUMBER= 0` with a
beam radius of 0 irradiates the whole front face (the radius is replaced by
that of the geometry), so the input uses 1 µm; and FLUKA has no pre-defined
iodine, which is defined with a `MATERIAL` card.
