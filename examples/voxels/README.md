# Voxel examples

A small synthetic patient to try the voxelised geometry without a real CT:
a body with lungs, spine, liver and kidneys, as a CT image, a label map and a
SPECT-like activity map.

```bash
python3 make_images.py          # writes ct.mha, labels.nii.gz, spect.mha
guaraci image info ct.mha
guaraci image info labels.nii.gz
guaraci image info spect.mha
```

| Input | What it shows | What to look at |
|---|---|---|
| `ct_beam.gci` | CT in HU → tissues and densities (Schneider et al. 2000); a 200 keV point source | `ct_beam_results/dose.nii.gz` opened over `ct.mha` (3D Slicer, ITK-SNAP): it lies on the CT without moving; less dose beyond the spine, more reach through the lungs |
| `organs_lu177.gci` | label map with organs; Lu-177 in the liver; `cumulated_activity` | `organs.csv`: the liver gets by far the largest dose (about 210 Gy, since the whole 7.4 GBq is placed in the liver and never leaves it); `dvh.csv`: every column starts at 1 and falls |
| `spect_lu177.gci` | activity map on 8 mm voxels over the 4 mm CT | no warning about activity outside the patient; in `dose.nii.gz` the kidneys (activity 30) are about 3 times hotter than the liver (activity 10) |
| `icrp_am_lu177.gci` | the ICRP adult male reference phantom (downloaded from www.icrp.org on first use); Lu-177 in the liver and the kidneys | `organs.csv`: kidneys and liver far above the other organs; the masses equal the ICRP reference masses (liver 1.80 kg, kidneys 0.31 kg); a warning reminds that spongiosa is not red marrow |
| `saf.gci` | specific absorbed fractions, 100 keV photons in the liver | `saf.csv`: liver ← liver is the largest SAF |

```bash
guaraci run ct_beam.gci
guaraci run organs_lu177.gci
guaraci run spect_lu177.gci
guaraci run saf.gci
```

Each run takes a few seconds with 10⁶ histories.

Notes:

- The voxels of air around the body have almost no mass, so their dose is
  large and noisy; leave them out when you look at the maps.
- The 8 mm SPECT voxels at the skin are half in air, as in a real SPECT: part
  of their activity is emitted in the air next to the body.
- `icrp_am_lu177.gci` has `export = on`: the results folder also holds the
  phantom's anatomy (`body_density.nii.gz`, `body_labels.nii.gz`,
  `body_labels.ctbl`), to see the dose over it in 3D Slicer as in
  "Dose over an ICRP phantom in 3D Slicer", chapter 10 of the user guide.
- With a CT of your own, put its DICOM folder (or a `.nii.gz`) in
  `image = "..."` of `ct_beam.gci` and check it first with
  `guaraci image info`.
