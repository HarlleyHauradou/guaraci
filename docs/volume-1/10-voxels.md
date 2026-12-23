# 10. Voxelised geometry and medical images

Patient images and reference phantoms describe the body as a regular grid of
voxels. Guaraci places such a grid in a box volume of the geometry tree (a
phantom in a room of air, for example) and transports particles through it
without stopping at every voxel face.

## The grid

Module `voxel.rs`. A `VoxelGrid` holds:

- the number of voxels along x, y and z and their size;
- one material index per voxel (16 bits, x fastest), into the list of
  materials of the grid;
- a **distance map**: for every voxel, the largest radius `m` (in voxels,
  up to 255) such that every voxel within Chebyshev distance `m` has its
  material.

The grid coordinates are local to the centre of its box. A voxelised volume
has no daughters (the input and the overlap check refuse them). Its material
at a point is that of the voxel holding the point, so the transport asks the
geometry for the material at the particle's position instead of using one
material per volume.

The distance map is built once, by a breadth-first sweep over the 26
neighbours of each voxel. The seeds, at 0, are the voxels next to a voxel of
another material. The Chebyshev distance to the nearest seed is exactly the
radius `m`: a voxel of another material at distance `m′` would put a seed at
distance `m′ − 1` on the straight path to it.

## Photons: delta tracking

Inside a grid, photons use **delta (Woodcock) tracking**:

1. at each point of the energy grid, the largest attenuation coefficient
   of the materials present, μ_max, is stored once;
2. the free path is sampled with μ_max;
3. at the collision point, the collision is real with probability
   μ(voxel)/μ_max; otherwise it is a virtual collision, and the photon goes on
   with the same energy and direction.

The photon leaves the grid by the distance to the surface of its box only.
The cost no longer depends on the number of voxels crossed, but on how much
μ_max exceeds the local μ. Since the attenuation tables are interpolated
linearly between grid points, the interpolated maximum bounds every
interpolated μ, so the sampling is exact.

## Charged particles: steps up to the next material

Electrons, positrons and alphas keep their condensed-history steps (chapter
7). Inside a grid:

- **Distance to the boundary:** the distance to the first voxel of another
  material along the direction. The voxels are walked one by one (Amanatides
  & Woo, 1987) up to that voxel, up to the grid surface, or up to the length
  of the step being tried, whichever comes first.
- **Safety:** the distance from the point to the faces of the cube of
  `2m + 1` voxels around its voxel, all of one material, with `m` read from
  the distance map. It is never larger than the true distance to another
  material, and it is exact when the nearest boundary is along an axis.

Neighbouring voxels of the same material therefore form one region: they do
not shorten the steps.

## Masses

The `volume_dose` probe takes the mass of a voxelised volume as the sum of
voxel volume × density over its voxels; the `dose_grid` probe takes the
density at each of its 27 points per cell from the voxel holding the point.

## Images

Crate `guaraci-image`. The readers return one image type:

- the number of voxels and their size along each index axis (mm);
- the centre of the first voxel and the direction of each index axis in
  the patient frame LPS (x towards the patient's left, y towards the back, z
  towards the head), as DICOM and ITK use;
- the values in their stored type, and their units when the file gives them.

| Format | Files | Notes |
|---|---|---|
| MetaImage | `.mhd` + `.raw`, `.mha` | own reader; zlib compression; `TransformMatrix` (row *a* = direction of axis *a*) |
| NIfTI-1 | `.nii`, `.nii.gz`, `.hdr` + `.img` | own reader (348-byte header); orientation from the sform, else the qform, else the voxel sizes; RAS turned into LPS; `scl_slope`/`scl_inter` applied |
| DICOM | a folder, or one file of the series | crate `dicom-object` (dicom-rs); uncompressed transfer syntaxes; slices sorted along the normal; CT in HU (rescale slope and intercept), PET in the `Units` of the file, multi-frame NM |

Before the voxels go into a grid, the image is reordered so that its index
axes run along +x, +y and +z (permutations and flips only). Oblique images,
DICOM series with irregular slice spacing or gantry tilt, and compressed
DICOM files are refused with a message on how to convert them.

## Limitations

- One material per voxel value; CT calibration (Hounsfield units to
  materials and densities) comes in a later stage of version 0.4.0.
- Voxelised volumes cannot hold other volumes.
