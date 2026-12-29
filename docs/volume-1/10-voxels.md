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

## CT images

Module `ct.rs`. In a CT image (`kind = ct`), each voxel value is a CT number
in Hounsfield units (HU). It becomes a tissue and a density:

- **Density:** a piecewise-linear curve of HU, constant beyond its ends.
- **Tissue:** the HU range the value falls in. Each range has an elemental
  composition.

The default is the calibration of Schneider, Bortfeld and Schlegel (2000),
as used by GATE and Geant4:

- the density curve goes from 0.00121 g/cm³ at −1000 HU to 2.8 g/cm³ at
  3000 HU;
- 24 tissues: air, lung, five adipose and soft-tissue mixtures, soft
  tissue, connective tissue and 15 marrow–bone mixtures, from their
  table 6 (H, C, N, O, Na, Mg, P, S, Cl, Ar, K, Ca).

The input can give the scanner's own curve and HU ranges of input
materials instead (Volume II, chapter 5). Voxels outside the curve raise a
warning and take the density at its nearest end.

### Density bins

Each voxel could have its own density. Guaraci instead groups the voxels of
one tissue into density bins (0.01 g/cm³ wide by default). All the voxels in
a bin share one material, with the density of the bin centre. A whole-body
CT needs about 270 such materials.

### Materials at several densities

Every material has photon, electron (and alpha) tables. Most of a material's
electron tables are proportional to its density at a fixed composition:

- the elastic and bremsstrahlung cross sections;
- the radiative stopping power;
- the δ-ray and annihilation cross sections;
- the straggling.

Only the collision stopping power is not, through the density-effect
correction.

So the first density bin of a tissue is built in full. The others are
copies with those tables scaled and the collision part computed again. The
result equals a full build to 10⁻⁹. Preparing a CT with 270 materials takes
about 6 s instead of 50 s.

## Organs

A label map can name organs: `organs = { 1 = liver, 7 = kidneys, 8 = kidneys }`.

- Several values may belong to one organ.
- The grid keeps, per voxel, the index of its organ, or none.
- Organs serve as source regions and for organ doses.

## Sources in voxels

- **Organ (`in = liver`):** the voxels of the organ are chosen with equal
  probability, and the decay is placed at a uniform point in the voxel.
- **Activity map (`activity_map`):** an image of activity (SPECT, PET, or
  a planned distribution). Its voxels are chosen in proportion to their
  values with Walker's alias method (Vose's construction), which costs
  the same for any number of voxels. The point is uniform in the voxel.

**Placement of the map:** the map is placed by its patient coordinates
relative to the image of the volume named in `in`. A SPECT and its CT,
already registered by the scanner, therefore stay registered with no
resampling: the map keeps its own voxels. If part of the activity falls
outside the volume, a warning gives the fraction.

## Organ doses, SAFs and DVHs

- **Dose grid on the voxels:** a `dose_grid` without `voxel` on a
  voxelised volume uses the image's own voxels. The mass of each voxel
  comes from its material.
- **Organ dose (`organ_dose`):** scores the energy deposited in the voxels
  of each organ, and divides by the organ's mass (the sum over its
  voxels).
- **Specific absorbed fractions (`quantity = saf`):** the same probe gives
  the absorbed fraction φ (energy deposited ÷ energy emitted) and the
  specific absorbed fraction Φ = φ / m (kg⁻¹), the quantity tabulated in
  ICRP Publication 133.
- **DVH (`dvh`):** the cumulative dose-volume histogram of each organ,
  from such a dose grid. For each dose D it gives the fraction of the
  organ's voxels with a dose of at least D.

## ICRP reference phantoms

Module `phantom.rs` of `guaraci-data`. Twelve reference computational
phantoms:

| Name | Phantom | Voxels | Voxel size (mm) |
|---|---|---|---|
| `icrp110_male`, `icrp110_female` | adult male and female (Publication 110) | 254 × 127 × 222, 299 × 137 × 348 | 2.137 × 2.137 × 8.0, 1.775 × 1.775 × 4.84 |
| `icrp143_newborn_male`, `_female` | newborn (Publication 143) | 345 × 211 × 716 | 0.663 × 0.663 × 0.663 |
| `icrp143_1y_male`, `_female` | 1 year | 393 × 248 × 546 | 0.663 × 0.663 × 1.400 |
| `icrp143_5y_male`, `_female` | 5 years | 419 × 230 × 572 | 0.850 × 0.850 × 1.928 |
| `icrp143_10y_male`, `_female` | 10 years | 419 × 226 × 576 | 0.990 × 0.990 × 2.425 |
| `icrp143_15y_male` | 15 years, male | 407 × 225 × 586 | 1.250 × 1.250 × 2.832 |
| `icrp143_15y_female` | 15 years, female | 401 × 236 × 571 | 1.200 × 1.200 × 2.828 |

The sizes come from Publication 110 (Table 3) and Publication 143
(Table 4.1): the archives do not carry them.

**Files.** Each phantom has:

- an array of organ identification numbers (text in Publication 110, one
  byte per voxel in 143);
- the list of organs, with the medium and density of each;
- the list of media, with their elemental mass fractions.

The array runs column by column (right to left of the body), then row by
row (front to back), then slice by slice (toes to vertex). This is the
patient frame LPS already, so no reordering is needed.

**Materials.** Each organ has a medium and a density of its own. The
materials of a phantom are the distinct (medium, density) pairs, about 50
for an adult. The air outside the body is the phantom's air medium at
0.001205 g/cm³. Since many pairs share a medium, the electron tables are
mostly derived from one another (see *Materials at several densities*).

**Organs and groups.** Each organ is named after the ICRP list, in lower
case with words joined by `_`: `liver`, `kidney_left_cortex`,
`lung_right_tissue`. Groups gather several organs, and their dose is the
mean over the mass of their members:

- `kidneys`, `lungs`, `adrenals`, `breasts`, `eyes`, `eye_lenses`,
  `salivary_glands`, `testes`, `ovaries`, `ureters`;
- `skin`, `muscle`, `lymphatic_nodes`, `blood_vessels`, `cartilage`,
  `residual_tissue`, `colon_wall`;
- `cortical_bone`, `spongiosa`, `medullary_cavities` and `skeleton`
  (the three together).

**End slices of Publication 110.** The arrays carry skin with an ID of
its own (141) on the first and last slices, "to be used or neglected". It is
kept as the organ `skin_top_and_bottom_slices`, with the medium and density
of the skin, and it is part of the group `skin`.

**Check.** The organ masses of the adult phantoms equal the reference
masses (liver 1800 g and 1400 g, brain 1450 g and 1300 g, kidneys 310 g and
275 g...). Those of the children equal the masses of the segmented phantoms
in Table 4.2 of Publication 143.

## Limitations

- Voxelised volumes cannot hold other volumes.
- **Skeleton of the phantoms:** the dose to spongiosa and medullary cavities
  is not the dose to the red bone marrow or to the endosteum. The skeletal
  dose response functions of ICRP Publication 116 are not applied, and
  `organ_dose` warns when it scores those regions.
- The voxels of an organ count with equal volume in a DVH, which is a
  volume histogram, not a mass histogram.
