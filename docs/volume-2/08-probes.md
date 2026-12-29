# 8. Probes

A **probe** measures something during the simulation. It is the equivalent of
the MCNP *tally* and the GATE *actor*.

```gci
[probe dose]
type = dose_grid
in = neck
voxel = [2, 2, 2] mm
```

| `type` | Keys | Result |
|---|---|---|
| `dose_grid` | `in`*, `voxel` | 3D dose map over the bounding box of the volume (`.mhd` + `.raw`, or NIfTI) and a map of the relative uncertainty; without `voxel`, on the voxels of a voxelised volume |
| `volume_dose` | `volumes`* | energy and mean dose in each volume (`.csv`) |
| `organ_dose` | `in`*, `organs`, `quantity` (`dose` or `saf`) | mass, energy and mean dose of each organ of a voxelised volume (default: all organs); with `quantity = saf`, the absorbed fraction and the specific absorbed fraction (`.csv`) |
| `dvh` | `grid`*, `organs`, `bins` (200) | cumulative dose-volume histogram of each organ, from a `dose_grid` on the voxels of a voxelised volume (`.csv`) |
| `spectrum` | `in`*, `emax` (1000 keV), `bins` (200) | photon fluence spectrum in the volume (`.csv`) |
| `pulse_height` | `in`* or `volumes`*, `emax` (1000 keV), `bins` (1000) | distribution of the energy deposited per history in a detector: the pulse-height spectrum (`.csv`) |

`output` changes the name of the output file (default: `<name>.mhd` or `<name>.csv`).

## Details

- **Region of a volume:** its solid **minus** its daughter volumes. The dose in
  `neck` does not include the thyroid, which is its daughter; to include it,
  list both.
- **`dose_grid`:**
  - the grid covers the bounding box of the volume, including what lies outside the volume;
  - the mass of each voxel is computed from 27 points inside it, so a voxel cut
    by a boundary gets the mass it really contains;
  - the dose of a voxel is the mean over the materials inside it.
- **Voxelised volumes:**
  - `dose_grid` without `voxel` scores on the image's own voxels, with the
    mass of each voxel from its material. The map is written in the
    image's own patient coordinates, so it lies on the CT in a viewer
    (3D Slicer, ITK-SNAP) with no moving;
  - a dose grid whose `output` ends in `.nii` or `.nii.gz` is written as
    NIfTI-1, with the orientation of the image;
  - `organ_dose` divides the energy of each organ by the mass of its voxels;
  - `quantity = saf` gives φ = energy deposited ÷ energy emitted and
    SAF = φ / m (kg⁻¹), as tabulated in ICRP Publication 133. It is meant
    for sources of one energy;
  - `dvh` reads a dose grid: `grid = dose` names it. Each row gives a dose
    D and, for each organ, the fraction of its voxels with at least D.

```gci
[probe dose]
type = dose_grid
in = patient
output = dose.nii.gz

[probe organs]
type = organ_dose
in = patient
organs = [liver, kidneys]

[probe dvh]
type = dvh
grid = dose
```

- **`spectrum`:**
  - uses the track-length estimator (fluence = sum of track lengths ÷ volume);
  - the `fluence_per_keV` column divides by the bin width.
- **`pulse_height`:**
  - the energy deposited in the detector (one volume with `in`, or the sum of
    several with `volumes = [crystal, window]`) is added up over each history
    and counted in one bin at the end of the history, like the F8 tally of MCNP;
  - the columns `pulses` and `pulses_per_keV` give the counts per history (per
    second, or in total, with `activity`); there is no detector resolution, which
    can be applied afterwards;
  - the report gives the fraction of histories that deposit nothing in the
    detector and the fraction above `emax`.

```gci
[probe detector]
type = pulse_height
in = crystal
emax = 400 keV
bins = 400
```
