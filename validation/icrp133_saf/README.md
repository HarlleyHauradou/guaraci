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
of the criterion and draws `icrp133_saf.png`.

## Results

In progress: the photon points at 50 and 80 keV are being cross-checked with
GATE, EGSnrc and FLUKA (`validation/voxel_phantom`, cases `photon*_liver`).
