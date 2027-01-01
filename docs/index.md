---
html_theme.sidebar_secondary.remove: true
---

{.hero-title}
# Guaraci

```{image} _static/brand/guaraci-assinatura.svg
:alt: guaraci
:class: only-light hero-logo
```

```{image} _static/brand/guaraci-assinatura-sobre-escuro.svg
:alt: guaraci
:class: only-dark hero-logo
```

**Monte Carlo radiation transport on CPU and GPU**, focused initially on
medical physics and nuclear medicine.

*Guaraci is the Sun in Tupi mythology — the source of the radiation that gives life to everything.*

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {octicon}`download` Install
:link: volume-2/02-installation
:link-type: doc

Build with Cargo. The nuclear data (ENDF/B-VIII.0) is downloaded from the
official sources on the first simulation.
:::

:::{grid-item-card} {octicon}`play` First simulation
:link: volume-2/03-first-simulation
:link-type: doc

I-131 in the thyroid in 30 readable lines, from the input file to the dose map.
:::

:::{grid-item-card} {octicon}`book` Volume II — User Manual
:link: volume-2/index
:link-type: doc

The `.gci` language, materials, sources, probes, commands and results.
:::

:::{grid-item-card} {octicon}`beaker` Volume I — Technical Manual
:link: volume-1/index
:link-type: doc

Physics, nuclear data, transport engine, statistics and validation.
:::

::::

## An input file

```gci
[world]
material = Air
size = [50, 50, 50] cm

[volume neck]
shape = cylinder
radius = 6 cm
height = 15 cm
material = Tissue_Soft_ICRP

[volume thyroid]
parent = neck
shape = ellipsoid
semi_axes = [1, 1.5, 2.5] cm
center = [0, 2, 0]                # no unit = cm
material = Tissue_Soft_ICRP

[source]
nuclide = I-131
in = thyroid
activity = 3.7 GBq

[probe dose]
type = dose_grid
in = neck
voxel = [2, 2, 2] mm
```

```bash
guaraci check thyroid     # what Guaraci understood, without running
guaraci run thyroid       # runs and writes dose, uncertainties and a report
```

## What works today

| | |
|---|---|
| **Physics** | photons: photoelectric effect, Compton (Klein-Nishina with S(x,Z)), Rayleigh (form factors), pair production; electrons and positrons: mixed condensed history with δ-rays, bremsstrahlung, multiple scattering and annihilation; alphas: continuous slowing down with the ICRU 49 stopping powers and straggling |
| **Sources** | 3821 nuclides of ENDF/B-VIII.0 (γ, X, β⁻, β⁺, conversion and Auger electrons), user-defined photon, electron and positron lines, activity and duration; sources in organs or from SPECT/PET activity maps, with cumulated activities |
| **Geometry** | nested boxes, spheres, cylinders and ellipsoids, with overlap checks; voxelised volumes from CT, label maps (MetaImage, NIfTI, DICOM) and the ICRP reference phantoms |
| **Materials** | 372 materials of PNNL-15870 Rev. 1, chemical formulas and custom compositions |
| **Probes** | 3D dose maps (`.mhd`, `.nii.gz`), dose in volumes and organs, specific absorbed fractions, dose-volume histograms and fluence spectra, all with uncertainties |
| **Performance** | millions of histories per second on multi-core CPUs; identical results with any number of threads |
| **Validation** | μ/ρ within 0.4 % of NIST XCOM; stopping powers and ranges within 1.1 % of NIST ESTAR; photon and electron absorbed fractions in spheres compared with Stabin & Konijnenberg (2000); cross-validated against GATE 10, EGSnrc and FLUKA, including the ICRP adult male phantom; specific absorbed fractions compared with ICRP Publication 133 |

In development: the CUDA backend and the graphical interface
([Volume III](volume-3/index.md)).

## The three volumes

| Volume | For whom |
|---|---|
| [**I — Technical Manual**](volume-1/index.md) | those who want to know *how* Guaraci computes: theory, data, methods and validation |
| [**II — User Manual**](volume-2/index.md) | those who set up and run simulations; this is where to learn |
| [**III — Graphical Interface**](volume-3/index.md) | users of the desktop program (editor, geometry and results viewers) |

## Author, citation and license

**Harlley Hauradou** · [ORCID 0000-0003-3560-9708](https://orcid.org/0000-0003-3560-9708) · <hhauradou@gmail.com>

If you use Guaraci in your work, please cite it: the [`CITATION.cff`](https://github.com/HarlleyHauradou/guaraci/blob/main/CITATION.cff)
file gives the reference, and GitHub shows it in APA and BibTeX with the
**Cite this repository** button.

Guaraci is licensed under either of the [Apache License 2.0](https://github.com/HarlleyHauradou/guaraci/blob/main/LICENSE-APACHE)
or the [MIT license](https://github.com/HarlleyHauradou/guaraci/blob/main/LICENSE-MIT), at your option. The name, logos and sun
symbol are not covered by these licenses ([brand terms](https://github.com/HarlleyHauradou/guaraci/blob/main/docs/_static/brand/LICENSE.md)).

```{toctree}
:hidden:
:maxdepth: 2

Vol. I · Technical <volume-1/index>
Vol. II · User <volume-2/index>
Vol. III · Interface <volume-3/index>
Examples <examples>
Development <development>
Philosophy <philosophy>
```
