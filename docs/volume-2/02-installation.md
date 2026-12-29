# 2. Installation and nuclear data

## Building

You need [Rust](https://www.rust-lang.org/tools/install) (1.85 or newer).

```bash
git clone https://github.com/HarlleyHauradou/guaraci
cd guaraci
cargo install --path crates/guaraci-cli
```

The `guaraci` command is then available in the terminal.

## Nuclear data

Guaraci **does not redistribute** third-party data libraries. They are
downloaded from the official sources on your machine, checked by SHA-256 and
converted to an internal format.

In practice there is nothing to do: the first simulation that needs a library
that is not installed yet says so and downloads it. To download in advance
(for example, on a machine that will later be offline):

```bash
guaraci data install endfb8
```

| Library | Contents | Source | Download |
|---|---|---|---|
| `endfb8` (default) | photon interactions, radioactive decay, electron interactions and atomic relaxation | NNDC/BNL, ENDF/B-VIII.0 | automatic (36 MB + 14 MB + 9 MB + 3 MB) |
| `epics2017` | photon interactions | IAEA | manual |
| `epdl97` | photon interactions | IAEA | manual |
| `icrp110` | adult reference phantoms (ICRP Publication 110) | ICRP | automatic (2 MB) |
| `icrp143` | paediatric reference phantoms (ICRP Publication 143) | ICRP | automatic (51 MB; 530 MB once converted) |

`guaraci data install phantoms` installs both phantom libraries. The first
simulation with `shape = phantom` downloads the one it needs. The phantoms
are © ICRP and are not redistributed: Guaraci downloads them on your machine.

The IAEA website blocks automatic downloads. For EPICS2017 and EPDL97,
download the file with a web browser and install it with:

```bash
guaraci data install epics2017 --kind photoatomic --from path/to/file.zip
```

`--from` accepts a `.zip` file or a folder with the ENDF files.

### Where the data is stored

```bash
guaraci data path
```

By default in `~/.local/share/guaraci` (Linux). To use another place, such as a
shared disk of a cluster, set the `GUARACI_DATA` variable.

### What is installed

```bash
guaraci data list
```
