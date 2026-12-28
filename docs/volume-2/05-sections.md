# 5. Section reference

Keys marked with * are required. The default value applies when the key is omitted.

## `[run]` — the run

| Key | Type | Default | Description |
|---|---|---|---|
| `histories` | whole number | 1000000 | histories (simulated decays) |
| `seed` | whole number | 1 | seed of the random number generator |
| `rng` | `philox`, `xoshiro`, `pcg`, `mt19937` | `philox` | random number generator |
| `backend` | `cpu`, `cuda` | `cpu` | where to compute |
| `threads` | whole number | 0 (all cores) | CPU threads |
| `batches` | whole number | 10 | batches used to estimate the uncertainty |

## `[physics]` — physics

| Key | Type | Default | Description |
|---|---|---|---|
| `list` | `photon_electron`, `photon_local` | `photon_electron` | ready-made physics list (see below) |
| `data` | `endfb8`, `epics2017`, `epdl97` | `endfb8` | photon interaction library |
| `photoelectric` | on/off | on | photoelectric effect |
| `compton` | `klein_nishina_sf`, `klein_nishina`, `off` | `klein_nishina_sf` | Compton model |
| `rayleigh` | on/off | on | coherent scattering |
| `pair` | on/off | on | pair production |
| `photon_cut` | energy | 1 keV | below this, a photon deposits its energy on the spot; bremsstrahlung photons are produced above it (at least 1 keV) |
| `electron_cut` | energy | 10 keV | below this, an electron or positron deposits its energy on the spot; knock-on electrons (δ-rays) are produced above it. Minimum 1 keV |
| `particles` | list | from the list | transported particles: `photon`, `electron`, `positron`, `alpha` (like the MODE card of MCNP); charged particles are transported together |
| `fluorescence` | on/off | on with `photon_electron`, off with `photon_local` | photoelectric absorption per subshell and Compton scattering on bound electrons; the vacancies relax by X-rays and Auger electrons (atomic relaxation data of ENDF/B-VIII.0, downloaded on first use). With `off`, the photo-electron takes the whole photon energy |
| `alpha_cut` | energy | 10 keV | below this, an alpha deposits its energy on the spot. Minimum 1 keV |
| `straggling` | on/off | on | the energy lost by electrons and positrons in soft collisions fluctuates around its mean (energy-loss straggling); with `off`, it is the mean value |
| `electron_impact_ionisation` | on/off | off | electrons and positrons also leave inner-shell vacancies, which relax in the same way. Needs `fluorescence = on` and electron transport |

| List | What it does |
|---|---|
| `photon_electron` | photons, electrons and positrons are transported. Use it whenever the electron range matters at the scale of your voxels or volumes: β emitters, small volumes, interfaces |
| `photon_local` | only photons are transported. Electrons deposit their energy where they are created. Faster; good when the voxels are much larger than the electron range |

The list sets the defaults, and any key written replaces them. `check` shows
the physics actually used.

## `[world]` — the world

| Key | Type | Description |
|---|---|---|
| `material`* | name | material filling the world |
| `size`* | length or list of 3 | sides of the box (centred at the origin) |

## `[volume <name>]` — volumes

| Key | Type | Description |
|---|---|---|
| `shape`* | `box`, `sphere`, `cylinder`, `ellipsoid`, `voxels` | shape |
| `material`* | name | material (not for `voxels`) |
| `parent` | name | the volume that contains this one (default: the world) |
| `center` | list of 3 lengths | centre relative to the centre of the parent (default `[0, 0, 0]`) |

Dimensions of each shape:

| Shape | Keys |
|---|---|
| `box` | `size` (sides) |
| `sphere` | `radius` |
| `cylinder` | `radius`, `height` (axis along z) |
| `ellipsoid` | `semi_axes` (semi-axes along x, y, z) |
| `voxels` | `image`, `materials`, `format` (see below) |

### Voxelised volumes

A volume with `shape = voxels` is a box filled by the voxels of an image
(a label map: each voxel value is a whole number naming a material):

```gci
[volume body]
shape = voxels
image = "body.nii.gz"
materials = { 0 = Air, 1 = Tissue_Soft_ICRP, 2 = Bone_Cortical }
```

| Key | Type | Description |
|---|---|---|
| `image`* | text | image file (MetaImage `.mhd`/`.mha`, NIfTI `.nii`/`.nii.gz`) or DICOM folder, relative to the input file |
| `materials`* | table | material of each voxel value; every value in the image must be listed |
| `format` | `metaimage`, `nifti`, `dicom` | when the file name does not tell |
| `center` | list of 3 lengths | centre of the image box (default `[0, 0, 0]`) |

- The size of the box comes from the image; the image's own position in the
  patient frame is not used.
- The image must be aligned with the patient axes (any order and sign);
  oblique images must be resampled first.
- A voxelised volume cannot hold other volumes.
- `guaraci check` reads the image and shows its size; `guaraci image info`
  describes any image.

## `[material <name>]`

See [chapter 6](06-materials.md).

## `[source]` or `[source <name>]`

See [chapter 7](07-sources.md).

## `[probe <name>]`

See [chapter 8](08-probes.md).
