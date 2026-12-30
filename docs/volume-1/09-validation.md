# 9. Validation

The tests of `crates/guaraci-cpu/tests/benchmarks.rs` run with
`GUARACI_TEST_DATA` pointing to a data folder where ENDF/B-VIII.0 is installed:

```bash
GUARACI_TEST_DATA=~/.local/share/guaraci cargo test --release -p guaraci-cpu -- --nocapture
```

## Attenuation coefficients vs NIST XCOM

Total μ/ρ with coherent scattering (cm²/g), computed from the material tables
(ENDF/B-VIII.0 and PNNL-15870 Rev. 1 compositions):

| Material | Energy | Guaraci | XCOM | Deviation |
|---|---|---|---|---|
| Water | 10 keV | 5.3312 | 5.329 | +0.04 % |
| Water | 20 keV | 0.81073 | 0.8096 | +0.14 % |
| Water | 30 keV | 0.37609 | 0.3756 | +0.13 % |
| Water | 60 keV | 0.20583 | 0.2059 | −0.03 % |
| Water | 100 keV | 0.17064 | 0.1707 | −0.04 % |
| Water | 200 keV | 0.13698 | 0.1370 | −0.02 % |
| Water | 500 keV | 0.09681 | 0.09687 | −0.06 % |
| Water | 1 MeV | 0.07064 | 0.07072 | −0.12 % |
| Water | 2 MeV | 0.04933 | 0.04942 | −0.19 % |
| Water | 10 MeV | 0.02214 | 0.02219 | −0.25 % |
| Lead | 100 keV | 5.5500 | 5.549 | +0.02 % |
| Lead | 500 keV | 0.16119 | 0.1614 | −0.13 % |
| Lead | 1 MeV | 0.07076 | 0.07102 | −0.36 % |
| Cortical bone (ICRU-44) | 30 keV | 1.3341 | 1.331 | +0.23 % |
| Cortical bone (ICRU-44) | 50 keV | 0.42529 | 0.4242 | +0.26 % |
| Cortical bone (ICRU-44) | 80 keV | 0.22319 | 0.2229 | +0.13 % |
| Cortical bone (ICRU-44) | 100 keV | 0.18569 | 0.1855 | +0.10 % |
| Cortical bone (ICRU-44) | 1 MeV | 0.06559 | 0.06566 | −0.10 % |

Test tolerances: 2 % (water and bone) and 3 % (lead).

## Uncollided fluence

A 140.5 keV point source at the centre of a water sphere of 10 cm radius, with
Rayleigh scattering off, surrounded by a vacuum shell from 10 to 10.5 cm. The
fluence of photons between 140.5 and 140.6 keV in the shell must be
e^(−μR) · ΔR / V_shell per emitted photon.

| Guaraci | Analytic | Deviation | Statistical σ |
|---|---|---|---|
| 1.68266×10⁻⁴ cm⁻² | 1.67848×10⁻⁴ cm⁻² | +0.25 % | 0.16 % |

This test exercises the geometry, the tables, the sampling of the free path and
the track-length estimator.

The bin must be narrow: a 140–141 keV bin also receives forward Compton-scattered
photons (θ < 9°) and overestimates the fluence by ~2 %.

## Electron stopping power and range vs NIST ESTAR

Liquid water (I = 75 eV from the Bragg rule), total stopping power in MeV cm²/g
and CSDA range in g/cm²:

| Energy | S (Guaraci) | S (ESTAR) | Deviation | R (Guaraci) | R (ESTAR) | Deviation |
|---|---|---|---|---|---|---|
| 10 keV | 22.546 | 22.56 | −0.06 % | — | — | — |
| 100 keV | 4.1171 | 4.121 | −0.10 % | 1.4322×10⁻² | 1.431×10⁻² | +0.08 % |
| 1 MeV | 1.8645 | 1.862 | +0.13 % | 0.43691 | 0.4367 | +0.05 % |
| 10 MeV | 2.1753 | 2.151 | +1.13 % | 4.9220 | 4.975 | −1.07 % |

The collision part is the Bethe formula, so the agreement checks the mean
excitation energy and the density effect. At 10 MeV, the small excess comes
from the radiative stopping power of EEDL. Tolerance of the test: 2 %.

## Electron elastic transport cross sections vs ELSEPA

In the gap of the EEDL angular tables, the transport cross sections of the
converted data (without the (Z + 1)/Z factor of chapter 7) are compared with
ELSEPA (Salvat, Jablonski and Powell, Comput. Phys. Commun. 165 (2005) 157;
Dirac partial waves, Dirac–Fock density, Furness–McCarthy exchange), test
`elastic_transport_in_the_table_gap`:

| Element | 0.5 MeV | 1 MeV | 2 MeV | 5 MeV |
|---|---|---|---|---|
| O | +2.7 % | +2.1 % | +0.8 % | −1.4 % |
| Al | +3.7 % | +3.3 % | +2.2 % | +0.3 % |
| Au | +2.6 % | +5.3 % | +8.3 % | within 15 % |

Tolerances: 5 % for O and Al, 15 % for Au, whose EEDL value at 10 MeV is
itself 18 % above ELSEPA. With the earlier log-log interpolation of
1 − ⟨cos θ⟩, O was +20 % and Au −10 % at 1 MeV.

## Energy-loss straggling

- **Variance:** the closed-form second moment of the Møller and Bhabha cross
  sections below the cut-off equals the numerical integral within 0.2 %
  (electrons and positrons, 15 keV to 10 MeV).
- **Sampling:** the sampled soft loss has the requested mean (1 %) and
  variance (2–3 %) in its three regimes.
- **Independence of the cut-off** (test `straggling_restores_the_fall_off`):
  for a 1 MeV beam on water, the fall-off of the depth-dose computed with
  `electron_cut = 100 keV` differs from the 10 keV curve by 3.5 % (rms) with
  straggling and by 10.6 % without it.

## Pair production

- **Energy sharing** (test `pair_sharing_follows_bethe_heitler`): χ² test of
  the sampled ε against the Bethe–Heitler cross section written in its usual
  form, at 5 MeV (Pb), 20 MeV (O), 100 MeV (Pb) and 1 GeV (Al).
- **Angles** (test `pair_angles_and_energy`): energy conservation, opposite
  azimuths and ⟨θ E±/mₑc²⟩ = 1.6 within 5 %.

## Positron annihilation in flight

- **Cross section** (test `annihilation_in_flight`): the closed-form Heitler
  cross section equals the integral of its differential within 0.1 % from
  10 keV to 5 MeV, and σβ tends to π r_e² at low energy (Dirac limit).
- **Photons:** energy and momentum are conserved for each annihilation, and
  the energies of both photons follow S(ζ) + S(1 − ζ) (χ² test).
- **Fraction in flight** (test `positron_annihilation_in_flight`): 1 MeV
  positrons in water, with the 511 keV photons counted far away. 3.35 % of
  the positrons annihilate in flight, against 3.55 % from the CSDA estimate
  1 − exp(−∫ Σ_an/S dE). The simulation is a little lower, as expected: the
  δ-rays shorten the path of the positron.

## Alpha particles

- **Stopping power and range** (test `stopping_and_range_vs_astar`), against
  NIST ASTAR (ICRU Report 49):
  - electronic stopping powers within 3 % from 1 to 20 MeV (gold to 8 MeV),
    and within 5 % at 100 keV, in water, muscle (ICRP), aluminium, gold and
    air;
  - CSDA ranges at 5.5 and 8 MeV within 2 %, and at 1 MeV within 6 %.
- **δ-rays** (test `delta_rays`): the energy lost above the cut-off and the
  cross section equal the integrals of the spin-0 cross section, and the
  sampled δ-ray energies have its mean.
- **Bragg curve** (test `alpha_bragg_curve_in_water`): 5.5 MeV alphas in water.
  - The energy balance closes to 10⁻⁹.
  - The distal 50 % point is within 3 % of the ASTAR projected range
    (43.18 µm). It lies about 1 µm before it, because the stopping power halves
    below 0.1 MeV, whose residual range is 1.4 µm.
  - The peak is at 38–39 µm.
- **Benchmark** `validation/alpha_slab/`: 5.5 MeV alphas on water, aluminium
  and gold, against GATE 10 (option4) and FLUKA 4.5. The table gives the
  distal 50 % point of the Bragg curve (µm).

  | Slab | Guaraci | GATE 10 | FLUKA | ASTAR projected range |
  |---|---|---|---|---|
  | water | 42.25 | 42.53 | 45.40 | 43.18 |
  | aluminium | 24.26 | 24.27 | 24.30 | 24.45 |
  | gold | 9.32 | 9.30 | 9.60 | 9.38 |

  - Guaraci and GATE agree within 0.4 % (aluminium), 1.3 % (gold) and 2.9 %
    (water: ICRU 49 against ICRU 90) from the entrance to the peak.
  - FLUKA agrees in aluminium. In water it deposits 3–4 % less at the
    entrance and its range is 7 % longer.

  ![Bragg curves of 5.5 MeV alphas](../_static/validation/alpha_slab.png)

## Compton sampling vs Klein-Nishina

For S(x) = Z (free electrons), the distribution of cos θ in 20 bins is compared
with the numerically integrated Klein-Nishina formula. The χ² test (19 degrees
of freedom) must stay below 43.8 (99.9 %) at 30 keV, 140.5 keV, 511 keV and 2 MeV.

## Energy conservation and thread independence

With an F-18 source in tissue containing cortical bone:

- emitted − deposited − escaped < 10⁻¹⁰ of the emitted energy;
- the results with 1 and with 4 threads are identical (relative difference < 10⁻¹²).

## Voxelised geometry against solids

A 4 cm water cube holding a ball of compact bone (radius 1.2 cm) is built
twice: from solids, and as a grid of voxels (bone where the voxel centre lies
in the ball). The energy deposited in the cells of a dose grid must agree
within 4 σ plus a small allowance for the voxelised ball surface:

| Source | Voxels | Probe | Agreement |
|---|---|---|---|
| 140 keV photons at the centre | 0.5 mm | 1 cm cells | total within 0.2 % (delta tracking vs ordinary tracking) |
| 2 MeV electrons 2 mm inside the interface | 0.25 mm | 2.5 mm slabs across the interface | total within 0.1 % |
| 5 MeV alphas in the bone | 0.5 mm | 0.1 mm slabs | identical |

Separate tests check the voxel walk against a fine march along random rays,
and that the safety never exceeds the distance to another material.

**CT images:**

- slices of soft tissue, lung and bone from Hounsfield units give the same
  dose to a 200 keV photon beam as the same slices built from solids with
  the tissues and densities of the calibration (within 4 σ);
- the electron tables of a density bin derived from another bin of the
  same tissue equal those built from scratch to 10⁻⁹.

**ICRP reference phantoms:**

- **Adult male and female:** the masses of liver, brain, kidneys, spleen,
  thyroid, lungs and pancreas equal the reference masses within 1 %.
- **Newborn male:** they equal the segmented masses of Publication 143,
  Table 4.2. The lungs have the 97.1 cm³ of the table; at the density of the
  revised files (0.591 g/cm³ for the tissue) that is 58.1 g, where the table
  says 60.0 g.
- **A group** (`kidneys`) gets exactly the sum of its members.

**Organs and sources in voxels:**

- a source in an organ emits only from its voxels, uniformly;
- an activity map is sampled in proportion to its values and placed by its
  patient coordinates;
- the organ dose equals the sum of the voxel dose grid over the organ's
  voxels;
- the absorbed fraction of a voxelised water sphere (radius 2 cm, 1 mm
  voxels, 100 keV photons) is 0.0436, against 0.0435 for the solid sphere.

## Atomic relaxation

- **K-shell cascade** (test `k_vacancy_cascade`): 2 × 10⁵ K vacancies of Cu, I
  and Pb relaxed with the EADL. The fraction that emits a K X-ray equals the
  K fluorescence yield of the EADL within 4σ (0.434, 0.886, 0.961), and in
  every cascade the emitted energy plus the energy deposited on the spot,
  minus the energy created (see chapter 6), equals the K binding energy within
  10⁻¹² MeV.
- **Pulse-height spectrum in NaI** (test `pulse_height_in_nai`): a 140.5 keV
  beam on a 2 in × 2 in NaI crystal gives exactly one pulse per history, a mean
  pulse height equal to the energy deposited in the crystal, and an iodine K
  escape peak (above 0.5 % of the photons) that disappears with
  `fluorescence = off`.

## Decay data

See [chapter 4](04-data.md#reference-tests).

**Atomic cascade of the decay** (test `decay_cascade_matches_the_library_lines`):
I-125, In-111 and Tc-99m in a vacuum world, with cut-offs of 1 keV. The test
checks the energy and the number of photons and of electrons that leave the
world per decay, with `atomic = cascade` against the library lines
(`atomic = lines`). All agree within 3 %; most within 1 %.

| Nuclide | Photons (keV / number) | Electrons (keV / number) |
|---|---|---|
| I-125 | 42.0 / 1.61 (both) | 16.7 / 2.70 (lines), 16.7 / 2.67 (cascade) |
| In-111 | 405.4 / 2.75 (both) | 33.4 / 1.32 (lines), 33.3 / 1.32 (cascade) |
| Tc-99m | 126.6 / 0.969 (lines), 126.4 / 0.967 (cascade) | 15.6 / 1.224 (lines), 15.8 / 1.224 (cascade) |

**Decay chains** (test `decay_chains_in_equilibrium`):

| Parent | Alphas per decay | Daughters checked | Where the chain stops |
|---|---|---|---|
| Ac-225 | 4 | Fr-221, At-217, Bi-213, Po-213, Pb-209 | before Bi-209 (2 × 10¹⁹ years in the library) |
| Ra-223 | 4 | Rn-219, Po-215, Pb-211, Bi-211, Tl-207 | Pb-207 is stable |
| Pb-212 | 1 | Bi-212, Po-212, Tl-208 | Pb-208 is stable |

- No member lives longer than the parent.
- A Ra-223 source with its chain emits, per decay, the sum of the mean
  energies of the members in the library weighted by their decays (28.2 MeV)
  within 1 %, and the energy balance closes.

## Radionuclides in water spheres (Guaraci × GATE)

Benchmark `validation/decay_spheres/`: a source uniform in a water sphere
inside a large water world. The quantity is the energy absorbed in the sphere
per decay of the parent. GATE 10 uses Geant4's radioactive decay: it follows
the whole chain inside each event and relaxes the vacancies with ENSDF and
Livermore data, independent of the data of Guaraci.

| Case | 10 µm | 100 µm | 1 mm | 1 cm |
|---|---|---|---|---|
| Ac-225 + chain | +1.2 % | +0.4 % | +0.1 % | +0.1 % |
| Ra-223 + chain | +0.9 % | +0.2 % | 0.0 % | +0.6 % |
| I-125, `atomic = cascade` | −1.2 % | −2.7 % | −2.9 % | −2.1 % |
| I-125, `atomic = lines` | −5.4 % | −6.3 % | −6.0 % | −4.4 % |

The table gives the deviation of Guaraci from GATE.

- **Chains:** alphas, daughters, recoil and the transport from a cell to 1 cm
  agree within 1.2 %.
- **I-125:** the atomic cascade is within 3 %. The mean lines of the library
  are 4–6 % low: they carry about 0.6 keV per decay less in Auger electrons
  below 1 keV.

![Energy absorbed per decay in water spheres](../_static/validation/decay_spheres.png)

## Absorbed fractions in spheres (Stabin and Konijnenberg, 2000)

**Reference:** M.G. Stabin and M.W. Konijnenberg, *Re-evaluation of absorbed
fractions for photons and electrons in spheres of various sizes*, J Nucl Med
2000;41:149–160, Tables 2 and 3. Unit-density spheres with a uniform
monoenergetic photon source, inside an infinite unit-density medium. The
recommended values are the mean of EGS4 and MCNP4B.

The 231 values (21 masses from 1 to 6000 g; 12 energies from 20 keV to
2.75 MeV) are in `validation/stabin2000_photons.csv`. Rows garbled by the text
extraction of the PDF were transcribed from the page images, and every row was
checked in two ways: the radius matches unit density, and the recommended
value is the EGS4/MCNP mean.

**Model in Guaraci:**

- the sphere and the medium are `Tissue_Soft_ICRP` (density 1);
- the infinite medium is a 1 m cube;
- absorbed fraction = energy deposited in the sphere ÷ energy emitted;
- physics list `photon_electron` (the default): Compton, photo- and pair
  electrons are transported;
- 5×10⁵ histories per case; the statistical uncertainty is typically below 1 %.

The case-by-case results are in `validation/stabin2000_comparison.csv`. To reproduce:

```bash
GUARACI_TEST_DATA=~/.local/share/guaraci cargo test --release -p guaraci-cpu stabin_spheres_full -- --ignored --nocapture
```

Deviation from the recommended value (selected masses; over the 231 cases, the
mean deviation is +3.0 %, and 102 values lie between EGS4 and MCNP within the
rounding of the table):

| Energy | 1 g | 10 g | 100 g | 1000 g | 6000 g |
|---|---|---|---|---|---|
| 20 keV | +8.1 % | +6.4 % | +4.1 % | +2.3 % | +1.0 % |
| 30 keV | +8.9 % | +7.9 % | +7.2 % | +4.5 % | +2.1 % |
| 40 keV | +8.7 % | +9.0 % | +9.1 % | +5.0 % | +3.0 % |
| 60 keV | +4.7 % | +5.7 % | +8.2 % | +4.3 % | +2.4 % |
| 80 keV | +6.4 % | +4.3 % | +6.2 % | +2.9 % | +1.9 % |
| 100 keV | +2.6 % | +3.9 % | +5.5 % | +2.2 % | +1.7 % |
| 140 keV | −2.0 % | +1.7 % | +4.8 % | — | — |
| 160 keV | — | — | — | +1.4 % | +0.8 % |
| 364 keV | −1.6 % | +0.7 % | +2.4 % | +1.1 % | −0.1 % |
| 662 keV | −0.3 % | +1.0 % | +2.0 % | +0.4 % | 0.0 % |
| 1460 keV | +1.6 % | +0.6 % | +2.1 % | +1.3 % | +0.7 % |
| 2750 keV | +12.8 % | −3.1 % | +1.2 % | −0.5 % | +0.2 % |

### Reading the results

1. **From 140 keV to 2.75 MeV:** agreement within 0–5 %. The two reference
   codes differ from each other by up to about 6 % (as the paper points out,
   Table 3). The one exception, +12.8 % at 1 g and 2.75 MeV, is a value the
   paper gives with a single significant figure (0.004; EGS4 gives 0.005).
2. **Above 1 MeV, in small spheres: the effect of electron transport.** With
   the previous version, in which Compton electrons (up to ~2.5 MeV, with a
   range of ~1 cm in tissue) were deposited on the spot, Guaraci overestimated
   by +49 % at 1 g and 1460 keV and by +171 % at 1 g and 2.75 MeV. With the
   electrons transported, they escape from small spheres as in the reference
   codes, and the deviations fall to +1.6 % and +12.8 %. At 662 keV and 1 g, the
   deviation goes from +8.2 % to −0.3 %. With `list = photon_local`, the
   previous behaviour returns.
3. **From 20 to 100 keV:** a systematic deviation of +2 to +9 % in spheres up
   to 100 g. Two causes add up. Guaraci includes the binding of the electron in
   Compton scattering, which the EGS4 of the paper does not: it raises these
   absorbed fractions by 1–2.5 %, and Guaraci is 0–5 % above EGS4 here (with
   `compton = klein_nishina`, the 100 g sphere at 60 keV gives 0.0890, EGS4
   0.089). And the photoelectric effect, which dominates below 40 keV, is very
   sensitive to the composition: the paper uses the tissue of MIRD Pamphlets 3
   and 8, whose composition is not given in the text. For a 10 g sphere at
   30 keV:

| Material | Absorbed fraction | Deviation |
|---|---|---|
| Tissue_Soft_ICRP | 0.1552 | +8.5 % |
| Tissue_Soft_ICRUFourComponent | 0.1535 | +7.3 % |
| Water | 0.1638 | +14.5 % |
| EGS4 (paper) | 0.149 | +4.2 % |
| MCNP (paper) | 0.137 | −4.2 % |

   Changing the material moves the result as much as the observed deviation.
   (These values were computed with `photon_local`; at 30 keV, electron
   transport changes them by less than 0.5 %.)

The `stabin_spheres_selected` test, run with every `cargo test`, uses five cases
of region 1: Guaraci must lie within 3 % + 3σ of the range spanned by EGS4 and
MCNP.

## Electron absorbed fractions in spheres (Stabin and Konijnenberg, 2000)

Table 1 of the same paper: uniform monoenergetic electron sources in the same
spheres, from 0.01 to 1000 g and from 0.1 to 4 MeV (133 values, in
`validation/stabin2000_electrons.csv`). The rows at 4 MeV came out scrambled
in the text extraction of the PDF and were reassembled by hand; every row was
checked against the EGS4/MCNP mean. The model is the one used for photons,
with `particle = electron` and 10⁵ histories per case. The radius comes from
the mass, since the table rounds it to 0.01 cm.

```bash
GUARACI_TEST_DATA=~/.local/share/guaraci cargo test --release -p guaraci-cpu stabin_electron_spheres_full -- --ignored --nocapture
```

Deviation from the recommended value (selected masses; all cases in
`validation/stabin2000_electrons_comparison.csv`):

| Energy | 0.01 g | 0.1 g | 1 g | 10 g | 100 g | 1000 g |
|---|---|---|---|---|---|---|
| 0.1 MeV | −0.5 % | −0.2 % | −0.2 % | −0.1 % | −0.1 % | 0.0 % |
| 0.2 MeV | +0.5 % | +0.1 % | +0.1 % | −0.1 % | 0.0 % | +0.1 % |
| 0.4 MeV | −0.1 % | −0.4 % | −0.1 % | +0.1 % | 0.0 % | 0.0 % |
| 0.7 MeV | +2.1 % | −0.8 % | +0.1 % | 0.0 % | +0.1 % | +0.2 % |
| 1 MeV | +5.4 % | +0.1 % | +0.2 % | +0.2 % | 0.0 % | +0.1 % |
| 2 MeV | +5.0 % | +5.3 % | +2.6 % | +0.6 % | +0.5 % | +0.2 % |
| 4 MeV | +4.7 % | +4.3 % | +6.3 % | +3.2 % | +1.2 % | +0.8 % |

Over the 133 cases, the mean deviation is +0.7 % and the largest is 6.6 %.

- **Up to 0.7 MeV, and above 10 g at any energy:** agreement within 1 %, except
  one case at 2.1 %.
- **Where the electron range is comparable to the sphere** (1–4 MeV, below 10 g):
  the two reference codes differ from each other by 5 to 15 %, and the
  recommended value is their mean. 123 of the 133 Guaraci values lie between
  EGS4 and MCNP, within the rounding of the table. The other 10 are 1 to 2 % above EGS4, with the largest
  deviations at 4 MeV.

Two corrections of this version came from this benchmark:

1. The interpolation of the elastic angular data (chapter 7): with linear
   interpolation, λ₁ was 2.5 times too short at 1 MeV, and the 0.1 g sphere at
   1 MeV absorbed 12 % too much.
2. The δ-rays and bremsstrahlung photons as discrete events: with the
   continuous loss alone, the 0.01 g sphere at 2 MeV absorbed 11 % too much,
   because these secondaries carry energy out of small spheres.

The `stabin_electron_spheres_selected` test, run with every `cargo test`, uses
five cases with a tolerance of 3 % + the EGS4–MCNP difference + 3σ.

## Voxelised spheres (Stabin and Konijnenberg, 2000)

The same spheres, built as an organ of a label image with voxels of 4, 2, 1
and 0.5 mm (a voxel belongs to the sphere when its centre does), with the
source `in = ball`. Physics and materials are those of the solid sphere, so
the only difference left is the staircase surface of the voxels. Photons:
10, 100 and 1000 g at 30, 100 and 662 keV; electrons: 1 and 10 g at 1 and
4 MeV; 10⁶ histories per case (`validation/voxel_spheres/`).

```bash
GUARACI_TEST_DATA=~/.local/share/guaraci cargo test --release -p guaraci-cpu --test voxels voxel_spheres_full -- --ignored --nocapture
```

Absorbed fraction of the voxelised sphere against the solid one:

| Case | 4 mm | 2 mm | 1 mm | 0.5 mm |
|---|---|---|---|---|
| photons, 10 g | +0.4 to +1.4 % | −1.8 to −2.3 % | −0.8 to +0.4 % | −0.3 to +0.7 % |
| photons, 100 g | −1.1 to −1.3 % | −0.3 to +0.1 % | −0.3 to +0.2 % | −0.1 to +0.6 % |
| photons, 1000 g | −0.4 to −0.6 % | −0.1 to −0.2 % | 0.0 to +0.1 % | −0.1 to +0.1 % |
| electrons, 1 g, 1 MeV | −12.1 % | −4.6 % | −1.2 % | −0.3 % |
| electrons, 1 g, 4 MeV | −24.3 % | −3.6 % | −0.1 % | −0.2 % |
| electrons, 10 g, 1 MeV | −3.0 % | −1.5 % | −0.6 % | −0.2 % |
| electrons, 10 g, 4 MeV | −0.4 % | +0.6 % | −0.2 % | +0.1 % |

- **Photons:** the deviation follows the volume of the voxelised sphere
  (×1.093 with 4 mm voxels and ×0.965 with 2 mm for the 10 g sphere), and is
  within 0.7 % with 0.5 mm voxels.
- **Electrons:** the staircase surface lets more electrons escape than the
  volume error alone suggests; the 1 g sphere (radius 6.2 mm) holds only a
  few voxels of 4 mm. The difference fades as the voxels shrink, to within
  0.4 % at 0.5 mm.

The `voxelised_stabin_spheres_converge` test, run with every `cargo test`,
checks one photon and one electron case: with 0.5 mm voxels within 1 % + 4σ
of the solid sphere, and closer than with 2 mm voxels.

![Voxelised spheres against solid spheres](../_static/validation/voxel_spheres.png)

## ICRP adult male voxel phantom (Guaraci × GATE × EGSnrc × FLUKA)

The ICRP Publication 110 adult male (254 × 127 × 222 voxels of
2.137 × 2.137 × 8 mm), with its 53 media, in the four codes
(`validation/voxel_phantom/`). Each source is an activity image on the
phantom grid, the same for every code:

- **`lu177_organs`:** Lu-177 uniform in the liver and the kidneys;
- **`i131_thyroid`:** I-131 uniform in the thyroid;
- **`lu177_map`:** Lu-177 from a synthetic SPECT-like map (kidneys, liver
  with a 3 cm tumour, spleen, body background), through `activity_map`.

GATE (Geant4 radioactive decay, ENSDF) and EGSnrc (`egs_radionuclide_source`,
ENSDF) emit their own decays; FLUKA emits the lines and β spectra of the
Guaraci library. The four energy maps are turned into organ doses (mass-weighted
over the ICRP organ IDs), profiles and dose-volume histograms in the same way.
10⁷ decays per case.

Deviation of Guaraci from each code:

| Case | Organ | GATE | EGSnrc | FLUKA |
|---|---|---|---|---|
| Lu-177, liver and kidneys | liver / kidneys | −0.7 / −0.6 % | −4.3 / −4.2 % | −0.1 / −0.2 % |
| | six other organs | −2.1 to +0.6 % | −2.9 to +2.6 % | −2.6 to +1.3 % |
| I-131, thyroid | thyroid | −1.6 % | −2.5 % | 0.0 % |
| | eight other organs | −1.8 to +0.2 % | −1.2 to +4.4 % | −3.0 to +0.6 % |
| Lu-177, activity map | seven organs | −1.5 to −0.6 % | −4.8 to −3.7 % | −0.6 to +0.9 % |

- **Source organs:** Guaraci and GATE agree within 0.7 % for Lu-177 and
  1.6 % for the I-131 thyroid, with independent decay data and transport.
  FLUKA, with the same emissions as Guaraci, agrees within 0.2 %.
- **EGSnrc is 4–5 % high wherever Lu-177 decays.** Its β spectra
  (`EGS_RadionuclideBetaSpectrum`) apply the screening as W → W − V₀, with
  V₀ = 1.13 α² Z^(4/3) mₑc² (9.2 keV for Hf). The spectrum is set to zero
  below V₀ and renormalised, so the main Lu-177 branch has a mean of
  155.1 keV, against 149.4 keV in ENSDF, and 4.6 % more electron energy is
  emitted per decay. For I-131 (V₀ = 6.2 keV) the effect is smaller.
- **Organs without activity** (photons): within 1–3 %, or within the
  statistics of small distant organs.
- **This benchmark found the error of the β spectra in version 0.3.0**
  (chapter 7): with the approximate Fermi function, Guaraci was 6.5 % below
  GATE in the liver.

Speed (decays per second, 16 threads or processes, Intel Core i5-13450HX):

| Case | Guaraci | GATE | EGSnrc | FLUKA |
|---|---|---|---|---|
| Lu-177, liver and kidneys | 3.41 × 10⁵ | 1.57 × 10⁴ | 5.04 × 10⁴ | 1.29 × 10⁵ |
| I-131, thyroid | 1.99 × 10⁵ | 5.28 × 10³ | 5.96 × 10⁴ | 6.98 × 10⁴ |
| Lu-177, activity map | 3.04 × 10⁵ | 9.30 × 10³ | 5.34 × 10⁴ | 1.22 × 10⁵ |

![Lu-177 in the liver and the kidneys of the ICRP adult male: organ doses relative to Guaraci, dose profiles and dose-volume histograms](../_static/validation/voxel_phantom.png)

## Specific absorbed fractions of ICRP Publication 133

Benchmark `validation/icrp133_saf/`. Monoenergetic photons (10 keV to
4 MeV) and electrons (100 keV to 4 MeV) are emitted uniformly in six organs
(liver, kidneys, spleen, pancreas, thyroid, brain) of the ICRP 110 adult male
and female, with 5 × 10⁵ histories per run. The results are compared with the
reference SAFs of ICRP Publication 133, read from the electronic annex of the
publication, which is not redistributed.

The target masses of ICRP 133 include the blood of the region: 2.360 kg for
the liver of the male, against 1.800 kg for the organ of the phantom. Its
self-irradiation SAFs are the absorbed fraction divided by that mass (for
low-energy electrons, 1/m_T). Its cross-fire SAFs are the absorbed dose in
the organ per emitted energy. The self pairs are therefore compared through
the absorbed fraction, and the cross-fire pairs through the SAF.

Deviation of Guaraci from ICRP 133, both phantoms:

| Energy | Photons, self | Photons, cross-fire | Electrons, self |
|---|---|---|---|
| 10 keV | −0.1 to +0.1 % | | |
| 30 keV | −3.2 to −0.1 % | −1.0 to +2.2 % | |
| 50 keV | −8.1 to −4.7 % | −4.4 to +0.8 % | |
| 80 keV | −8.3 to −6.1 % | −8.1 to −2.7 % | |
| 100 keV | −4.5 to −3.1 % | −3.0 to −0.3 % | 0.0 to +0.2 % |
| 300 keV | −0.2 to +0.9 % | −1.7 to +2.7 % | |
| 1 MeV | +1.7 to +4.4 % | −1.4 to +3.7 % | +0.4 to +2.6 % |
| 4 MeV | −2.5 to +0.2 % | −2.7 to +3.8 % | 0.0 to +0.1 % |

The cross-fire pairs are kidneys ← liver, liver ← kidneys, spleen ← kidneys,
pancreas ← liver and heart wall ← liver. The criterion is 5 % for
self-irradiation and 10 % or 2σ for cross-fire. 171 of the 194 points meet
it; the 23 that do not are the photon self-irradiation pairs at 50 and
80 keV.

These numbers predate the fix of the scattering functions (below). Run again
before and after the fix with the same seed, the photon self-irradiation
absorbed fractions go up by +0.2 to +2.0 % at 30 keV, +1.5 to +2.9 % at
50 keV, +1.0 to +2.3 % at 80 keV and +0.5 to +1.9 % at 100 keV. From 300 keV,
for electrons and for the cross-fire SAFs, the changes are within the
statistics.
The table and the figure are still to be updated with the annex.

The same phantom in GATE 10, EGSnrc and FLUKA, with photons uniform in the
liver of the male (`validation/voxel_phantom/`, 2 × 10⁶ photons per code),
shows where this difference lies. Absorbed fraction liver ← liver:

| Energy | GATE / ICRP 133 | EGSnrc / ICRP 133 | FLUKA / ICRP 133 | Guaraci / the other codes |
|---|---|---|---|---|
| 50 keV | −4.1 % | −3.2 % | −3.4 % | 0.0 to +0.9 % |
| 80 keV | −5.9 % | −5.3 % | −5.3 % | +0.2 to +0.9 % |
| 1 MeV | +1.6 % | +1.8 % | +2.2 % | −0.3 to +0.3 % |

The last column is the deviation measured before the fix of the scattering
functions, corrected by the change that the fix makes in the same input:
+2.31 % at 50 keV, +2.12 % at 80 keV and −0.04 % at 1 MeV in the liver
(2 × 10⁶ photons, same seed).

- **Most of the difference is in the reference values.** At 50–80 keV the
  three independent codes are also 3–6 % below ICRP 133, and at 1 MeV they
  are 2 % above it.
- **Guaraci agrees with the other codes within 0.9 % at 50–80 keV.** Before
  the fix it was 1.2–2.3 % below them, in the liver and in its neighbours. The
  momentum transfer x of the scattering functions S(x, Z) and F(x, Z) was read
  in Å⁻¹, the unit of the ENDF files, as if it were cm⁻¹: S was always Z and F
  always 0, so Compton scattering had no binding correction and Rayleigh
  scattering did not deflect the photon. The binding correction removes
  small-angle scatterings that give the electron little energy. It raises the
  energy absorbed per unit path in water by 1.0–1.2 % at 50–100 keV, to within
  0.2 % of the NIST μ_en/ρ (test `energy_transfer_matches_nist`).
- **Electrons** agree within 2.6 %. The largest deviation is the thyroid at
  1 MeV, a small organ that some of the electrons leave.

![Specific absorbed fractions against ICRP Publication 133: photon self-irradiation, photon cross-fire and electrons, with GATE, EGSnrc and FLUKA in the liver](../_static/validation/icrp133_saf.png)

## Comparison with other codes

The [vial benchmark](../examples.md) provides equivalent inputs for Guaraci,
GATE 10, EGSnrc (DOSRZnrc) and FLUKA, and times every run on the same machine
(1 thread, and every logical CPU). It has two modes:

- **photons:** the photon lines of I-131 (or any nuclide), photons only in the four codes;
- **beta:** the β⁻ spectrum of Y-90 (or any β⁻ emitter), electrons and photons
  transported in the four codes. The same histogram, exported by
  `guaraci info nuclide Y-90 --beta-csv`, is the source of the other codes.

### Results

The runs used 10⁷ histories each. Versions: Guaraci 0.2.1, GATE 10.1.1
(Geant4 11.4), EGSnrc (DOSRZnrc) and FLUKA 4.5.2. The machine was a laptop with
an Intel Core i5-13450HX (10 cores, 16 logical CPUs) and 16 GB of memory,
running Linux. The Y-90 rows come from the development version of 0.4.0: the
four codes were run again with the histogram of the corrected β spectrum
(chapter 7), whose mean is 931.7 keV, 0.1 % below the ENDF value (933 keV).

Energy deposited per emitted particle. Δ is the deviation from the mean of the
other three codes; the statistical uncertainty is below 0.2 % in every code.

| | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| I-131, water (keV per photon) | 11.227 (−0.16 %) | 11.242 (+0.02 %) | 11.252 (+0.14 %) | 11.240 (0.00 %) |
| I-131, glass | 3.818 (−0.22 %) | 3.835 (+0.38 %) | 3.813 (−0.38 %) | 3.830 (+0.22 %) |
| Y-90, water (keV per electron) | 779.60 (+0.12 %) | 778.66 (−0.04 %) | 777.65 (−0.21 %) | 779.59 (+0.12 %) |
| Y-90, glass | 110.39 (−0.45 %) | 110.71 (−0.07 %) | 111.40 (+0.76 %) | 110.57 (−0.23 %) |

**Agreement:**
- The four codes agree within 0.4 % for photons and 0.9 % for electrons.
- **Photon fluence in the water:** Guaraci and FLUKA agree within 0.11 %.
- **Axial dose profile:**
  - Y-90: the four codes agree within about 1 %;
  - I-131: the slices scatter by a few per cent in every code, which is statistical noise.

Histories per second (wall clock, initialisation included). With 16, Guaraci
and GATE run 16 threads, and EGSnrc and FLUKA run 16 independent processes.

| | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| I-131, 1 thread | 1.88 × 10⁶ | 2.8 × 10⁵ | 1.78 × 10⁶ | 5.4 × 10⁵ |
| I-131, 16 | 1.20 × 10⁷ | 3.3 × 10⁵ | 6.1 × 10⁶ | 1.44 × 10⁶ |
| Y-90, 1 thread | 4.75 × 10⁴ | 2.16 × 10⁴ | 4.27 × 10⁴ | 1.17 × 10⁴ |
| Y-90, 16 | 4.08 × 10⁵ | 2.45 × 10⁴ | 3.65 × 10⁵ | 8.7 × 10⁴ |

- **Guaraci is the fastest code, for photons and for electrons.** For Y-90 it is 1.1× faster than EGSnrc, per core and with 16 threads.
- **Electrons in 0.2.0:**
  - each condensed-history step solved the multiple-scattering distribution by bisection, and Guaraci was the slowest code per core (9.9 × 10³ histories per second);
  - version 0.2.1 tabulates this distribution, which makes electron transport 9× faster with the same results.
- **Electrons in 0.3.0:** the hard elastic collisions and the steps limited by the distance to the nearest boundary make Y-90 1.9× slower than in 0.2.1 (8.97 × 10⁴ histories per second per core), and the energy in the water moves closer to the other codes (from −0.33 % to +0.11 %).
- **GATE barely gains from threads:** its dose actor adds every deposit under one lock shared by all threads.

![Vial with I-131: energy, axial dose profile, photon fluence and speed](../_static/validation/vial_i131.png)

![Vial with Y-90: energy, axial dose profile and speed](../_static/validation/vial_y90.png)

## Electron beam on thick slabs

The [slab benchmark](https://github.com/HarlleyHauradou/guaraci/tree/main/validation/electron_slab)
sends a pencil beam of electrons, at normal incidence and in vacuum, onto a slab
thicker than their range. It provides equivalent inputs for Guaraci, GATE 10,
EGSnrc and FLUKA, and compares the energy absorbed in the slab and the
depth-dose curve. What the slab does not absorb is carried back out, mostly by
backscattered electrons, so this is the most sensitive simple test of electron
transport.

At 1 MeV (10⁶ electrons), the fraction of the beam energy absorbed in the slab
(deviation from the mean of the other three codes) is:

| Slab | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| water | 0.983 (+0.07 %) | 0.987 (+0.60 %) | 0.979 (−0.52 %) | 0.981 (−0.15 %) |
| aluminium | 0.945 (−0.28 %) | 0.952 (+0.63 %) | 0.948 (+0.10 %) | 0.944 (−0.45 %) |
| gold | 0.626 (−5.0 %) | 0.642 (−1.8 %) | 0.645 (−1.1 %) | 0.689 (+8.1 %) |

Root-mean-square deviation of each depth-dose curve from the mean of the other
three codes, over the slices above 10 % of the maximum:

| Slab | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| water | 1.0 % | 5.8 % | 6.4 % | 1.7 % |
| aluminium | 2.3 % | 3.0 % | 2.6 % | 3.2 % |
| gold | 11 % | 6.1 % | 6.2 % | 23 % |

- **Water and aluminium:** Guaraci is the closest code to the others (1.0 %
  and 2.3 %).
- **Gold:** EGSnrc and GATE agree with each other within 0.6 %, and FLUKA puts
  much more energy at depth (25 % from them). Guaraci is 4.8 % from the mean of
  EGSnrc and GATE, with a little more backscattering: it absorbs 0.626 of the
  beam energy, against 0.642 and 0.645. The rest comes from the EEDL data, whose
  transport cross section of gold is 5 to 8 % above ELSEPA between 1 and 2 MeV.
- **Version 0.3 (stage 3):** the elastic transport cross section between the
  EEDL angular tables (256 keV to 10 MeV) and the deflection by the atomic
  electrons, Z(Z + 1) (chapter 7 of Volume I). Before them, Guaraci was 8.9 %
  from EGSnrc and GATE in gold (it penetrated too deep, with too little
  backscattering), and its good agreement in water (3.0 %) came from two errors
  that compensated each other. Energy-loss straggling changes these curves by
  less than 2 %.

![Electron beam on thick slabs: depth-dose curves](../_static/validation/electron_slab.png)

## Pulse-height spectra in a NaI crystal

The [NaI benchmark](https://github.com/HarlleyHauradou/guaraci/tree/main/validation/nai_pulse_height)
sends a pencil beam of photons, at normal incidence and in vacuum, onto the
centre of a 3 in × 3 in NaI crystal, bare or behind 0.5 mm of lead, and scores
the energy deposited per photon in the crystal (probe `pulse_height`; the
DETECT card of FLUKA; the pulse-height distribution of DOSRZnrc; the hits of
the crystal summed per event in GATE). It tests the photoelectric effect per
subshell and the atomic relaxation: the iodine K X-rays that escape make the
escape peak, and the lead K X-rays reach the crystal. Fluorescence and Auger
electrons are on, electron impact ionisation off, in every code.

Counts per incident photon (10⁶ photons per case; deviation from the mean of
the other three codes):

| Case | Quantity | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|---|
| 140.5 keV | total | 1.0000 (+0.1 %) | 0.9992 (0.0 %) | 0.9992 (0.0 %) | 0.9993 (0.0 %) |
| | photopeak | 0.9725 (+0.2 %) | 0.9707 (−0.1 %) | 0.9712 (0.0 %) | 0.9708 (−0.1 %) |
| | iodine K escape | 0.01481 (+0.7 %) | 0.01487 (+1.3 %) | 0.01452 (−1.9 %) | 0.01472 (−0.1 %) |
| | Compton continuum | 0.01273 (−6.7 %) | 0.01360 (+1.9 %) | 0.01353 (+1.1 %) | 0.01380 (+3.9 %) |
| 364.5 keV | total | 0.9659 (0.0 %) | 0.9661 (0.0 %) | 0.9663 (0.0 %) | 0.9659 (0.0 %) |
| | photopeak | 0.8732 (−0.1 %) | 0.8745 (+0.1 %) | 0.8751 (+0.2 %) | 0.8725 (−0.2 %) |
| | iodine K escape | 0.00172 (−2.0 %) | 0.00178 (+2.3 %) | 0.00168 (−5.4 %) | 0.00182 (+5.2 %) |
| | Compton continuum | 0.0910 (+0.8 %) | 0.0898 (−1.0 %) | 0.0895 (−1.4 %) | 0.0915 (+1.6 %) |
| 140.5 keV, 0.5 mm Pb | total | 0.3570 (+0.6 %) | 0.3542 (−0.4 %) | 0.3540 (−0.5 %) | 0.3562 (+0.3 %) |
| | photopeak | 0.2712 (+0.9 %) | 0.2681 (−0.7 %) | 0.2688 (−0.3 %) | 0.2698 (+0.2 %) |
| | lead Kα | 0.04591 (+0.6 %) | 0.04578 (+0.3 %) | 0.04490 (−2.3 %) | 0.04616 (+1.4 %) |
| | lead Kβ | 0.01710 (−2.2 %) | 0.01754 (+1.1 %) | 0.01753 (+1.0 %) | 0.01741 (+0.1 %) |
| | iodine K escape | 0.00418 (−3.0 %) | 0.00432 (+1.4 %) | 0.00423 (−1.4 %) | 0.00437 (+3.0 %) |

- The photopeak and the total efficiency agree within 1 %.
- The escape peak and the lead K X-rays agree within 2–5 %, the size of their
  statistical uncertainty.
- Just above the Compton edge at 140.5 keV, GATE and FLUKA have more counts
  than Guaraci and EGSnrc: they include the Doppler broadening of Compton
  scattering, which Guaraci does not simulate yet (about 1 % of the counts).

![Pulse-height spectra in a NaI crystal](../_static/validation/nai_pulse_height.png)

