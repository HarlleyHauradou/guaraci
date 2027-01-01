# 10. Results

`guaraci run thyroid` creates the folder `thyroid_results/` with:

| File | Contents |
|---|---|
| `report.txt` | complete report of the simulation |
| `input/` | copy of every input file used |
| `<probe>.mhd` + `.raw` (or `.nii.gz`) | dose map (`dose_grid`) |
| `<probe>_uncertainty.mhd` + `.raw` (or `.nii.gz`) | relative uncertainty (1σ) of every voxel |
| `<probe>.csv` | `volume_dose`, `organ_dose`, `dvh`, `spectrum` and `pulse_height` |
| `<volume>_density.nii.gz`, `<volume>_labels.nii.gz`, `<volume>_labels.ctbl`, `<volume>_organs.csv`, `<volume>_media.csv` | the anatomy of a reference phantom with `export = on` (see below) |

## Units of the results

The unit depends on what the input says about the activity:

| Sources | Result | Dose unit |
|---|---|---|
| no `activity` | per decay | Gy per decay |
| with `activity` | rate | Gy/s |
| with `activity` and `duration` | total | Gy |
| with `cumulated_activity` | total | Gy |

With several sources, each simulated decay comes from a source chosen in
proportion to its activity (or activity × duration). Either every source has
an `activity`, or none has.

## Uncertainty

The histories are split into `batches` batches (default 10). The uncertainty is
the standard deviation of the mean between batches (1σ).

- **Values above ~5 % call for more histories.** The uncertainty falls as
  1/√N: 4× more histories halve it.
- **For dose maps, the summary shows the maximum only among the voxels with an
  uncertainty ≤ 10 %.** The raw maximum is almost always a voxel with very
  little mass and a single deposit.

## The report

`report.txt` is meant to be read as a lab notebook:

- the whole simulation as Guaraci understood it (the same output as `check`);
- the origin of the data, with SHA-256 and installation date;
- the normalisation used;
- the **energy balance**: emitted = deposited + escaped; the difference should
  be of the order of 10⁻¹⁰ % or less. The escaped energy is also split by particle
  (photons, electrons, positrons), with the number of particles leaving the world
  per decay: with a thick target in vacuum, the electrons that leave are the
  backscattered ones;
- the results, the performance (histories/s) and the limitations of the version.

## Opening the `.mhd` maps

- **3D Slicer:** *File → Add Data*, choose the `.mhd`.
- **ImageJ/Fiji:** *File → Import → MHD/MHA* (or the *MetaImage* plugin).
- **Amide:** *File → Import File (generic)*.
- **Python:**

```python
import SimpleITK as sitk
dose = sitk.GetArrayFromImage(sitk.ReadImage("thyroid_results/dose.mhd"))  # [z, y, x]
```

Distances in the `.mhd` are in **mm**, as these programs expect, and the
`Offset` is the centre of the first voxel.

## Dose over an ICRP phantom in 3D Slicer

A dose map over a reference phantom (`shape = phantom`) is written in the
phantom's own frame. To see it over the anatomy, add `export = on` to the
phantom's section:

```gci
[volume body]
shape = phantom
phantom = icrp110_male
export = on
```

The run then writes, next to the dose map and in the same frame,
`body_density.nii.gz` (density, g/cm³), `body_labels.nii.gz` (ICRP organ
IDs) and `body_labels.ctbl` (3D Slicer colour table with the organ names).
The same files can be written once, outside a run, with
`guaraci data export icrp110_male` (named `icrp110_male_...`).

The files stay on your computer: the phantom data are © ICRP and must not be
redistributed. Then, in 3D Slicer:

1. *File → Add Data*: choose `body_density.nii.gz` and `dose.nii.gz` from the
   results folder. They overlap without moving anything.
2. *Volumes* module, dose selected: pick a colour map (e.g. *Rainbow* or
   *Inferno*) and the window. In the slice views, set the density as
   *Background* and the dose as *Foreground*, and move the opacity slider.
3. Organs: *File → Add Data* with `body_labels.ctbl` first (it loads
   as a colour table), then `body_labels.nii.gz` with *Show Options →
   LabelMap* ticked. In *Volumes → Display → Lookup Table*, choose
   `body_labels`: hovering over a voxel shows the organ name used in
   Guaraci input. To see the organs in 3D, right-click the label map in the
   *Data* module, *Convert labelmap to segmentation node*, then *Show 3D* in
   *Segment Editor*.

