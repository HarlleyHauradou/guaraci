# 9. Commands

| Command | What it does |
|---|---|
| `guaraci check <input>` | reads, checks and describes the simulation, without running it |
| `guaraci run <input>` | runs the simulation |
| `guaraci run <input> -o folder` | writes the results in `folder` (default: `<input>_results`) |
| `guaraci run <input> --histories 1e6` | changes the number of histories without editing the file |
| `guaraci run <input> --threads 8` | number of threads (default: all cores) |
| `guaraci run <input> --offline` | never downloads data; fails if something is missing |
| `guaraci data list` | available and installed libraries |
| `guaraci data install <library>` | downloads, checks and converts a library (`endfb8`, `icrp110`, `icrp143`) |
| `guaraci data install phantoms` | both ICRP phantom libraries |
| `guaraci data install <lib> --kind <photoatomic\|decay\|electron\|relaxation> --from <file>` | installs one part, from a file already downloaded |
| `guaraci data path` | folder where the data is stored |
| `guaraci data export <phantom> [-o folder]` | writes an ICRP phantom as images, in the frame of its dose maps: `<phantom>_density.nii.gz` (g/cm³), `<phantom>_labels.nii.gz` (ICRP organ IDs), the 3D Slicer colour table `<phantom>_labels.ctbl` (see chapter 10) and the tables `<phantom>_organs.csv` (ID, name, medium, density, voxels) and `<phantom>_media.csv` (elemental mass fractions) |
| `guaraci image info <file> [--format f]` | size, voxel spacing, extent, orientation and value range of a MetaImage, NIfTI or DICOM image |
| `guaraci info units` | every unit |
| `guaraci info materials [filter]` | materials of the database |
| `guaraci info nuclide <name> [--csv \| --beta-csv \| --electron-csv]` | decay data of a nuclide; `--csv` prints the photon lines, `--beta-csv` the β⁻ spectrum as a histogram (`--bins`, default 200) and `--electron-csv` the conversion and Auger electron lines, e.g. for the source of another Monte Carlo code |

## Environment variables

| Variable | Effect |
|---|---|
| `GUARACI_DATA` | folder of the nuclear data |
| `GUARACI_OFFLINE` | same as `--offline` |
| `NO_COLOR` | turns off colours in messages |

During a simulation, **Ctrl-C** finishes the current batch and writes the
partial results. A second Ctrl-C quits immediately.
