# Voxelised spheres: voxels × solids × Stabin & Konijnenberg (2000)

A uniform monoenergetic source in a sphere of soft tissue (unit density),
inside a 1 m cube of the same tissue: the spheres of Stabin & Konijnenberg
(2000), already validated with solids (`../stabin2000_comparison.csv` and
`../stabin2000_electrons_comparison.csv`). Here each sphere is also built as
an organ of a label image, with voxels of 4, 2, 1 and 0.5 mm (a voxel
belongs to the sphere when its centre does), and the source is `in = ball`.

It tests the voxel geometry on its own: delta tracking of the photons, the
steps of the electrons across voxels of the same material, the organ source
and the organ dose. The physics and the materials are the same as with the
solid sphere, so the only difference left is the staircase surface of the
voxels.

| Particle | Spheres | Energies |
|---|---|---|
| photons | 10, 100 and 1000 g | 30 keV, 100 keV, 662 keV |
| electrons | 1 and 10 g | 1 and 4 MeV |

## Run

```bash
GUARACI_TEST_DATA=$(guaraci data path) cargo test --release -p guaraci-cpu --test voxels voxel_spheres_full -- --ignored --nocapture
```

It writes `voxel_spheres.csv` (about 12 minutes with 4 threads; 10⁶ decays
per case). Then:

```bash
python3 validation/voxel_spheres/plot.py
```

writes `docs/_static/validation/voxel_spheres.png`. A short version (one
photon and one electron case, 2 and 0.5 mm) runs with every `cargo test`
(`voxelised_stabin_spheres_converge`).

## Results

Absorbed fraction of the voxelised sphere against the solid one (columns of
`voxel_spheres.csv`: `deviation_from_solid_percent`; the statistical
uncertainty is 0.03–0.4 %):

| Case | 4 mm | 2 mm | 1 mm | 0.5 mm |
|---|---|---|---|---|
| photons, 10 g (3 energies) | +0.4 to +1.4 % | −1.8 to −2.3 % | −0.8 to +0.4 % | −0.3 to +0.7 % |
| photons, 100 g | −1.1 to −1.3 % | −0.3 to +0.1 % | −0.3 to +0.2 % | −0.1 to +0.6 % |
| photons, 1000 g | −0.4 to −0.6 % | −0.1 to −0.2 % | 0.0 to +0.1 % | −0.1 to +0.1 % |
| electrons, 1 g, 1 MeV | −12.1 % | −4.6 % | −1.2 % | −0.3 % |
| electrons, 1 g, 4 MeV | −24.3 % | −3.6 % | −0.1 % | −0.2 % |
| electrons, 10 g, 1 MeV | −3.0 % | −1.5 % | −0.6 % | −0.2 % |
| electrons, 10 g, 4 MeV | −0.4 % | +0.6 % | −0.2 % | +0.1 % |

- **Photons:** the deviation follows the volume of the voxelised sphere
  (×1.093 at 4 mm and ×0.965 at 2 mm for the 10 g sphere) and is within
  0.7 % with 0.5 mm voxels.
- **Electrons:** the staircase surface lets more electrons escape than the
  volume error alone suggests (the 1 g sphere, radius 6.2 mm, has only a few
  voxels of 4 mm). It fades as the voxels shrink: within 0.4 % at 0.5 mm.
- Against the reference table, the voxelised spheres inherit the deviations
  of the solid ones (e.g. +5 % at 30 keV, where EGS4 and MCNP themselves
  differ by up to 6 %).
