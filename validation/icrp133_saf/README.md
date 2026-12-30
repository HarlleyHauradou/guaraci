# Specific absorbed fractions of ICRP Publication 133

This benchmark compares the specific absorbed fractions (SAFs) computed by
Guaraci in the ICRP 110 reference phantoms with the reference SAFs of ICRP
Publication 133, *The ICRP computational framework for internal dose
assessment for reference adults: specific absorbed fractions*
(Ann. ICRP 45(2), 2016).

Each run puts a uniform, monoenergetic source of photons or electrons in one
organ of the phantom, `phantom = icrp110_male` or `icrp110_female`. It scores
the absorbed fraction in every target organ with an `organ_dose` probe set to
`quantity = saf`.

| | |
|---|---|
| Phantoms | ICRP 110 adult male and adult female |
| Sources | liver, kidneys, spleen, pancreas, thyroid, brain |
| Targets | the sources and the heart wall |
| Photons | 10, 30, 50, 80, 100 and 300 keV, 1 and 4 MeV |
| Electrons | 100 keV and 1 MeV, plus 4 MeV in the liver |
| Histories | 5 × 10⁵ per run, 110 runs |

## The reference data

The SAFs come from the electronic annex of the publication,
`safs_and_masses_for_icrp_133.zip`, which is © ICRP. It is **not** part of
this repository. Download it from the supplementary material of the
publication (doi:10.1177/0146645316661077, at journals.sagepub.com) and pass
its path to `compare.py`. `icrp133.py` reads the zip directly. Its layout is
described in the `readme.txt` inside the zip.

## How the two are compared

The target masses of the annex include the blood of the region. For the
liver of the adult male this is 2.360 kg, while the organ of the voxel
phantom (and of Publication 89) is 1.800 kg. The values of the annex follow
two rules:

- **Self-irradiation** (target = source): the SAF is the absorbed fraction
  in the organ divided by the target mass of the annex. For example, the
  electron SAF liver ← liver at low energy is 0.4238 kg⁻¹ = 1/2.360 kg.
- **Cross-fire:** the SAF is the absorbed dose in the organ per unit of
  emitted energy, so the absorbed fraction divided by the mass of the organ
  in the phantom.

The self pairs are therefore compared through the absorbed fraction
(SAF × target mass of the annex), and the cross-fire pairs through the SAF.
Comparing the SAFs of the self pairs directly would give a spurious
deviation of 31 % in the liver.

**Criterion:**
- self-irradiation: within 5 %;
- the cross-fire pairs kidneys ← liver, liver ← kidneys, spleen ← kidneys,
  pancreas ← liver and heart wall ← liver, for photons from 30 keV: within
  10 % or 2σ. The same applies to electrons at 4 MeV for kidneys ← liver.

At 10 keV the cross-fire SAFs are of order 10⁻⁶ kg⁻¹ or zero, and they are
left out, as are the cross-fire pairs of electrons at 1 MeV and below (only
bremsstrahlung reaches the target). They are still in `icrp133_saf.csv`.

## Running

```bash
python3 run.py
```

```bash
python3 compare.py --zip /path/to/safs_and_masses_for_icrp_133.zip
```

`run.py` writes `results/<phantom>/<particle>_<source>_<keV>keV/` and skips
the runs already done. `compare.py` writes `icrp133_saf.csv`, prints the pairs
of the criterion and draws `icrp133_saf.png`. With the results of the photon
cases of `validation/voxel_phantom` (option `--voxel-phantom`, by default
`../voxel_phantom/results`), it also shows the other codes against ICRP 133.

## Results

Guaraci 0.4.0 (development version), 5 × 10⁵ histories per run, both
phantoms. Deviation of Guaraci from ICRP 133: absorbed fraction for the
self-irradiation pairs, SAF for the cross-fire pairs. The range covers the
six organs (self) or the five pairs of the criterion (cross-fire), adult male
and female.

| Energy | Photons, self | Photons, cross-fire | Electrons, self |
|---|---|---|---|
| 10 keV | −0.1 to +0.1 % | | |
| 30 keV | −3.2 to −0.1 % | −1.0 to +2.2 % | |
| 50 keV | **−8.1 to −4.7 %** | −4.4 to +0.8 % | |
| 80 keV | **−8.3 to −6.1 %** | −8.1 to −2.7 % | |
| 100 keV | −4.5 to −3.1 % | −3.0 to −0.3 % | 0.0 to +0.2 % |
| 300 keV | −0.2 to +0.9 % | −1.7 to +2.7 % | |
| 1 MeV | +1.7 to +4.4 % | −1.4 to +3.7 % | +0.4 to +2.6 % |
| 4 MeV | −2.5 to +0.2 % | −2.7 to +3.8 % | 0.0 to +0.1 % (liver) |

The electrons of 4 MeV in the liver give +1.8 % (male) and +3.2 % (female)
for kidneys ← liver. 171 of the 194 points of the criterion pass. The 23 that
do not are the photon self-irradiation pairs at 50 and 80 keV.

**These numbers predate the fix of the scattering functions** (below). Run
again before and after the fix, with the same seed, the photon
self-irradiation absorbed fractions go up by +0.2 to +2.0 % at 30 keV, +1.5 to
+2.9 % at 50 keV, +1.0 to +2.3 % at 80 keV and +0.5 to +1.9 % at 100 keV; from
300 keV, and for electrons, they change within the statistics, and so do the
cross-fire SAFs. Run `compare.py` with the annex again to update this table and
the figure.

**The other codes in the same phantom.** To see where the difference at 50–80
keV lies, the cases `photon50_liver`, `photon80_liver` and `photon1000_liver`
of [`validation/voxel_phantom`](../voxel_phantom/) put photons uniform in the
liver of the adult male, in GATE 10, EGSnrc and FLUKA as well (2 × 10⁶ per
code). The absorbed fraction liver ← liver:

| Energy | GATE / ICRP 133 | EGSnrc / ICRP 133 | FLUKA / ICRP 133 | Guaraci / the other codes |
|---|---|---|---|---|
| 50 keV | −4.1 % | −3.2 % | −3.4 % | 0.0 to +0.9 % |
| 80 keV | −5.9 % | −5.3 % | −5.3 % | +0.2 to +0.9 % |
| 1 MeV | +1.6 % | +1.8 % | +2.2 % | −0.3 to +0.3 % |

The last column is the deviation measured before the fix of the scattering
functions, corrected by the change that the fix makes in the same input
(liver dose +2.31 % at 50 keV, +2.12 % at 80 keV, −0.04 % at 1 MeV; 2 × 10⁶
photons, same seed).

- **At 50–80 keV, the three independent codes are also 3–6 % below ICRP 133.**
  At 1 MeV they are 2 % above it. Most of the difference therefore lies in
  the reference values, or in how they were derived, and not in Guaraci.
- **Guaraci agrees with the other three codes within 0.9 % at 50–80 keV.**
  Before the fix it was 1.2–2.3 % below them, in the liver and in the
  neighbouring organs. The cause was the unit of the momentum transfer x of
  the scattering functions S(x, Z) and F(x, Z): the ENDF files give it in Å⁻¹
  and the samplers compute it in cm⁻¹. S was therefore always Z and F always
  0: Compton scattering had no binding correction, and Rayleigh scattering
  left the photon in its direction (which is why turning either off changed
  nothing). The binding correction removes the small-angle scatterings that
  give the electron little energy, and raises the energy absorbed per unit
  path in water by 1.0–1.2 % at 50–100 keV, to within 0.2 % of the μ_en/ρ of
  NIST (test `energy_transfer_matches_nist`).
- **Electrons:** self-irradiation agrees within 2.6 %. The largest deviation
  is the thyroid at 1 MeV, a small organ where some of the electrons escape.

![Guaraci and the other codes against ICRP 133](../../docs/_static/validation/icrp133_saf.png)
