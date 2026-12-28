# 7. Sources and radionuclides

```gci
[source]
nuclide = I-131
in = thyroid
activity = 3.7 GBq
```

## What it emits

Choose **one** of:

| Key | Example | Description |
|---|---|---|
| `nuclide` | `I-131` | emissions of the nuclide, from the ENDF/B-VIII.0 decay library |
| `energy` (+ `intensity`, `particle`) | `energy = [140.5, 364.5] keV`, `intensity = [0.89, 0.81]` | lines of your own (intensity = particles per decay; default 1) |

With `energy`, the key `particle` chooses what is emitted: `photon` (the
default), `electron`, `positron` or `alpha`. Electron and positron sources need
the list `photon_electron`. Alpha sources are transported with
`photon_electron`, and with `photon_local` deposit their energy at the
emission point:

```gci
[source beam]
particle = electron
energy = 1 MeV
position = [0, 0, 0]
```

The nuclide name can be written in several equivalent ways: `I-131`, `I131`,
`131I`, `i-131`; for isomers, `Tc-99m`, `Tc99m`, `99mTc`. To see the data of a
nuclide:

```bash
guaraci info nuclide Tc-99m
guaraci info nuclide Tc-99m --csv     # photon lines as CSV, e.g. for other codes
```

Any nuclide of the decay library can be used (3821 in ENDF/B-VIII.0).

## Where it is

| Key | Description |
|---|---|
| `in = <volume>` | spread uniformly over the volume (its region: the solid minus its daughters) |
| `in = <organ>` | spread uniformly over the voxels of an organ of a label map (`organs` of a voxelised volume) |
| `activity_map = "<image>"` with `in = <volume>` | spread in proportion to the voxel values of an image (SPECT, PET...) |
| `map_format` | format of the activity map, when the file name does not tell |
| `position = [x, y, z]` | point source |
| `direction = [x, y, z]` | beam: every particle leaves along this direction (normalised; only with `energy`); without it, emission is isotropic |

The material of the volume and the nuclide are independent: the volume says
where the activity is, and the material says what the medium is made of.

### Activity maps

```gci
[source]
nuclide = Lu-177
activity_map = "spect.nii.gz"
in = patient                  # the voxelised volume of the CT
cumulated_activity = 2500 MBq*h
```

- **Placement:** the map is placed by its coordinates in the patient frame,
  relative to the image of `in`. A SPECT or PET registered to its CT by the
  scanner stays registered; the map keeps its own voxel size.
- **Negative values** are an error; voxels at zero emit nothing.
- **Outside the volume:** a warning gives the share of the activity that
  falls outside `in`, often the sign of two images that are not registered.

## How much

| Key | Description |
|---|---|
| `activity` | activity (default unit: MBq) |
| `duration` | acquisition/exposure time; with `activity`, it gives the number of decays |
| `cumulated_activity` | number of decays, written as activity × time: `120 MBq*h`; instead of `activity` and `duration` |

With a cumulated activity for each source (the time-integrated activity of
each organ, for example), the results are totals in Gy, and the decays are
shared among the sources in proportion to their cumulated activities.

Without `activity`, results are per decay.

## Electrons

| Key | Default | Description |
|---|---|---|
| `beta` | `transport` | `transport`: β⁻ and β⁺ particles (spectra from Fermi theory) and conversion and Auger electrons are emitted and transported; `local`: their mean energy is deposited at the decay point; `off`: ignored (to separate the photon contribution) |

With the list `photon_local`, `beta = transport` falls back to `local`.

## Atomic cascade

| Key | Default | Description |
|---|---|---|
| `atomic` | `lines` | `lines`: the X-rays and Auger electrons are the mean lines of the decay library; `cascade`: they come from the atomic relaxation (EADL) of the vacancies of each decay (electron capture and internal conversion), correlated within the decay |

- **Requirements:** `atomic = cascade` needs the list `photon_electron`,
  `beta = transport` and `fluorescence = on`.
- **Same means:** both settings give the same mean energies (within 3 %).
- **Difference:** with the cascade, each decay emits its own set of X-rays and
  Auger electrons, as in nature. This is what matters for the energy
  deposited per decay in small targets: cells, nuclei.

## Alphas and decay chains

| Key | Default | Description |
|---|---|---|
| `alpha` | `transport` | `transport`: the alpha lines of the nuclide are emitted and transported (chapter 7 of Volume I); `local`: their energy is deposited at the decay point; `off`: ignored |
| `chain` | `off` | `equilibrium`: the source also emits every radioactive daughter in secular equilibrium with the nuclide; `off`: only the nuclide |

- **Recoil:** the recoil nucleus of an alpha decay always deposits its energy
  at the decay point, E_R = E_α · M_α / M_daughter (about 100 keV).
- **`photon_local`:** with this list, `alpha = transport` falls back to
  `local`.
- **How a chain is built:** each daughter is emitted with its number of
  decays per decay of the parent: the product of the branching ratios along
  every path that reaches it.
- **Activity:** `activity` is that of the parent, and the results are per
  decay of the parent.
- **Where the chain stops:** at stable nuclides, and at daughters that live
  longer than the parent, because secular equilibrium does not hold for
  them. The second case gets a note. `guaraci check` lists the members.

```gci
[source]
nuclide = Ac-225
chain = equilibrium      # Fr-221, At-217, Bi-213, Po-213, Tl-209, Pb-209
in = tumour
```

- **Ac-225:** about 28.8 MeV per decay of the parent, with four alphas.
- **Ra-223:** 28.2 MeV, four alphas.
- **Pb-212:** 10.3 MeV, one alpha.

The daughters are emitted where the parent decays. The recoil of the
daughters (which can take them out of a cell) and the diffusion of Rn-219
are not simulated.

## How emissions are treated

| Emission | Example | `photon_electron` (default) | `photon_local` |
|---|---|---|---|
| gamma and X-rays | I-131 364 keV, Tc-99m 140 keV | transported | transported |
| β⁻, Auger and conversion electrons | I-131, Lu-177, Y-90 | transported | energy deposited at the decay point |
| β⁺ | F-18, Ga-68 | positrons transported; they annihilate in flight or where they stop | positron energy deposited at the decay point; 511 keV pairs from the decay point |
| α | Ac-225, Ra-223, Am-241 | alphas transported; recoil energy at the decay point | alpha and recoil energy deposited at the decay point |

Local deposition is a good approximation when the voxel is much larger than
the electron range: about 0.3 mm for C-14, 2–3 mm for I-131 and up to 11 mm
for Y-90 in tissue. Below that, use electron transport.
