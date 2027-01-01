# 7. Electron, positron and alpha physics

Module `guaraci-core/src/electron.rs`, used by `transport.rs`. Units: MeV, cm,
g/cm³. Electrons and positrons are transported with the physics list
`photon_electron` (the default); with `photon_local` they deposit their energy
where they are created.

## Mixed condensed history

A charged particle undergoes thousands of collisions per millimetre. As in
EGS, PENELOPE and Geant4, Guaraci groups them into steps (a *condensed
history*) and separates two kinds of events:

- **Soft events** (energy transfer below a threshold): their total effect is
  continuous, with the *restricted* stopping power L(E), and its fluctuation
  (straggling) is sampled along each step.
- **Hard events** (above the threshold): simulated one by one, with their
  secondaries:
  - knock-on electrons (δ-rays) above `electron_cut`;
  - bremsstrahlung photons above the photon threshold k_c = max(`photon_cut`, 1 keV);
  - elastic collisions with a deflection above a cut-off angle (one per transport
    mean free path, on average);
  - for positrons, annihilation in flight.

Elastic scattering is mixed in the same way: the large deflections are
simulated one by one, and the many small ones add up to one deflection per
step.

## Tables per material

For each material, a logarithmic grid with 200 points per decade, from the
cut-off up to the highest energy of the problem, holds:

- the restricted stopping power L(E) for electrons and for positrons;
- the unrestricted stopping power S(E) and the CSDA range (for reports and checks);
- the range R(E) = ∫ dE / L(E), from the cut-off;
- the macroscopic cross sections of the hard events, Σ_δ(E) and Σ_b(E), and
  of annihilation in flight, Σ_an(E);
- the inverse transport mean free path, 1/λ₁(E);
- the variance of the soft collision loss per unit path, Ω²(E) (straggling).

## Collision stopping power

The Bethe formula, with the Rohrlich–Carlson terms for electrons and positrons
(ICRU Report 37):

  S_col/ρ = K (Z/A) / β² · [ ln(τ²(τ + 2) / (2 (I/mₑc²)²)) + F^±(τ) − δ ]

with K = 2π r_e² mₑc² N_A = 0.153537 MeV cm²/mol and τ = T/mₑc².

- **Mean excitation energy I:**
  - Bragg rule over the elements, ln I = Σ wᵢ (Zᵢ/Aᵢ) ln Iᵢ / Σ wᵢ (Zᵢ/Aᵢ);
  - Iᵢ from ICRU Report 37 (the values used by NIST ESTAR);
  - in condensed media, H, C, N, O, F and Cl take 19.2, 81, 82, 106, 112 and
    180 eV, and the other elements 1.13 × their gas value;
  - `mean_excitation` in a `[material]` replaces the Bragg rule (water: 75 eV).
- **Density effect δ:** the parametrisation of Sternheimer and Peierls (1971),
  with its constants computed from I and the plasma energy of the material.

The collision stopping power derived from the library (EEDL) is not used: in
water it is about 7 % above ESTAR at 1 MeV.

## Radiative stopping power and bremsstrahlung spectra

From the electro-atomic library (EEDL, ENDF-6 MF23/MF26 MT527):

- the cross section σ_b(E) and the mean photon energy ⟨k⟩(E) give
  S_rad = Σᵢ nᵢ σ_b,i ⟨k⟩ᵢ;
- the photon spectra p(k | E), tabulated at a few incident energies, are kept
  in the reduced variable κ = k/E and interpolated in ln E between them.

Photons below k_c are part of L(E): their share of S_rad is
∫₀^κc κ p dκ / ∫₀¹ κ p dκ. Above k_c, the number of photons per unit length is
Σ_b = Σᵢ nᵢ σ_b,i ∫_κc¹ p dκ.

## Knock-on electrons (δ-rays)

The Møller (electrons) and Bhabha (positrons) cross sections for free electrons
at rest, as in Geant4's `G4MollerBhabhaModel`:

- largest energy transfer: T/2 for electrons (the faster electron is called the
  primary) and T for positrons;
- Σ_δ(E) is the integral of the cross section from `electron_cut` up to that maximum;
- the restricted collision stopping power subtracts the energy carried by the
  hard collisions:

  L_col = S_col − K (Z/A) ρ / β² · [ G(τ, W_max) − G(τ, W_cut) ]

  with G the transfer-dependent part of the restricted Bethe formula
  (Seltzer and Berger). A unit test checks that L_col + Σ_δ⟨W⟩ = S_col within 0.2 %.

The energy W of the δ-ray is sampled from 1/W² and accepted by rejection with
the rest of the cross section. The directions of the δ-ray and of the primary
follow from energy and momentum conservation.

## Elastic scattering and the transport mean free path

  1/λ₁ = Σᵢ nᵢ (1 + 1/Zᵢ) σ_el,i (1 − ⟨cos θ⟩ᵢ)

with the large-angle elastic cross section (MT525) and the mean cosine of its
angular distribution (MF26).

- **Atomic electrons.** EEDL gives the elastic scattering by the atom. The
  atomic electrons also deflect the projectile in the inelastic collisions; as
  in the multiple-scattering theories of Molière and Bethe (and in EGSnrc and
  Geant4), the Z² of the elastic scattering becomes Z(Z + 1), so the elastic
  cross sections of each element are multiplied by (Z + 1)/Z: ×2 for hydrogen,
  ×1.125 for oxygen, ×1.013 for gold.
- **Between the angular tables.** They are sparse at high energy: for every
  element, 256 keV and then 10 MeV, while σ_el (1 − ⟨cos θ⟩) falls by a factor
  of about 300 between them. Across such a gap Guaraci interpolates, linearly
  in ln E, the ratio of the tabulated transport cross section to the screened
  Rutherford one,

    σ_tr,SR = 2π (Ze²/pv)² [ln(1 + 1/η) − 1/(1 + η)],
    η = (ħ/2pa)² (1.13 + 3.76 (αZ/β)²), a = 0.885 a₀ Z^(−1/3)

  (Molière screening). This ratio is the Mott correction and varies slowly
  (0.96 to 0.91 for oxygen, 1.27 to 1.33 for gold). Between close tables (a
  factor of 4 or less in energy), 1 − ⟨cos θ⟩ is interpolated log-log.
- **Checks.** Interpolating across a table left out (64 keV to 256 keV,
  10 MeV to 55 MeV), the ratio is within 4 % of the table, the log-log within
  25 %. In the gap, the transport cross sections are within 4 % of ELSEPA
  (partial waves) for oxygen and aluminium; for gold within 15 %, because the
  EEDL value at 10 MeV is itself 18 % above ELSEPA (chapter 9). Before version
  0.3, 1 − ⟨cos θ⟩ was interpolated log-log across the gap: at 1 MeV it was
  20 % too high for oxygen and 10 % too low for gold, and the missing (Z + 1)/Z
  factor partly compensated the first error.

**Hard and soft elastic collisions.** In x = 1 − cos θ, a cut-off x_c splits
the collisions:

- **hard** (x > x_c): the cut-off is chosen so that their mean free path is λ₁.
  Each one is simulated with the angular distribution of EEDL above x_c;
- **soft** (x ≤ x_c): what is left of 1/λ₁, and the matching part of
  1/λ₂ = Σᵢ nᵢ σ_el,i ⟨1 − P₂(cos θ)⟩ᵢ, make the deflection of each step.

**Angular distributions between the tables.** EEDL has no angular table
between 256 keV and 10 MeV. Each table is therefore written in the reduced
variable of the screened Rutherford distribution with the same mean,

  u = (1 + η) x / (x + 2η),

and only its departure from screened Rutherford is interpolated in ln E. At
energy E, u is mapped back with the η of the mean 1 − ⟨cos θ⟩ of λ₁ (above). The tail of the distribution reaches 180° at every
energy, which matters for backscattering.

**Soft deflection of a step.** After a path s, the Goudsmit–Saunderson theory
gives ⟨cos θ⟩ = e^(−s/λ₁) and ⟨P₂(cos θ)⟩ = e^(−s/λ₂) exactly. The deflection is
sampled from a distribution with these two moments: no deflection, or 1 − cos θ
uniform in [0, w], with the probability and w set by the two moments (the
artificial distribution of PENELOPE's mixed simulation). Matching only the first
moment made the backscatter depend on the step length.

## Energy-loss straggling

The energy lost in soft collisions along a step fluctuates around its mean
(the restricted stopping power integrated over the step). With
`straggling = on` (the default), it is sampled as in PENELOPE:

- **Variance.** Per unit path, Ω² = ∫₀^W_c W² dΣ/dW dW, the second moment of
  the Møller (electrons) or Bhabha (positrons) cross section below the δ-ray
  cut-off W_c (free electrons), in closed form and tabulated per material. The
  variance of a step of length s is Ω² s, at the mean energy of the step.
- **Distribution.** With the mean loss ω̄ and the variance Ω²s of the step:
  - if ω̄² > 9 Ω²s, a Gaussian truncated to (0, 2ω̄);
  - if 3 Ω²s < ω̄² ≤ 9 Ω²s, a uniform distribution with the same two moments;
  - otherwise, no loss with probability 1 − a, or a uniform loss in (0, ω₂)
    with probability a, where ω₂ = 3(ω̄² + Ω²s)/(2ω̄) and a = 2ω̄/ω₂.
- The step that ends the range (mean energy at the cut-off) keeps its mean
  loss: sampling it would leave the particle just above the cut-off for many
  more short steps.
- The soft bremsstrahlung losses (below the photon threshold) keep their mean
  value; their fluctuation is negligible.

With the default cut-off of 10 keV, the fluctuation of the soft losses is
small, and straggling changes the depth-dose of a 1 MeV beam by less than 2 %.
It matters with high cut-offs: with `electron_cut = 100 keV`, it keeps the
fall-off of the depth-dose within a few per cent of the 10 keV curve, against
10 to 30 % without it (chapter 9).

## Step

The path length s of a step is the smallest of:

1. the path that loses 15 % of the energy (from the range table);
2. λ₁;
3. the residual range down to the cut-off;
4. the distance to the next hard event, s_h = −ln ξ / Σ_max, where Σ_max is
   the largest Σ_δ + Σ_b + Σ_el over the energies of the step;
5. 0.3 times the distance to the nearest boundary (the *safety* distance), but
   not less than 0.01 λ₁: near the surface of a medium the steps are short, so
   that the first collisions of an entering electron and the end of its track
   are sampled as with very short steps. Without this limit, the energy
   deposited at the end of the electron range in aluminium was 15 % too high.

**Random hinge.** The step is travelled as in PENELOPE:

1. the particle moves a random fraction τ = ξ s along its direction;
2. it is deflected by the soft angle of the whole step;
3. it moves the rest, s − τ, along the new direction.

This reproduces both the shortening of the straight-line displacement (the
path-length correction) and the lateral displacement, without separate models
for them. A boundary met on either segment ends the step there, and the
particle continues with the tables of the new material.

**Energy.** The energy after a path s comes from the range:
E₁ = R⁻¹(R(E₀) − s). The loss is deposited at the hinge, or at a uniform point
of the first segment if the boundary comes before the hinge.

**Hard events.** When the step ends on a hard event, the event happens with
probability Σ(E₁)/Σ_max. It is then an elastic collision, a δ-ray or a photon,
in proportion to Σ_el, Σ_δ and Σ_b. Otherwise it is a virtual event, and
nothing happens: this keeps the sampling exact although Σ changes along the
step.

**Independence of the step length.** For a 1 MeV beam on thick slabs, the
fraction of backscattered electrons is the same within the statistics when the
limits of the step are changed by a factor of 30 (aluminium 0.115, gold 0.45).
With the earlier scheme (deflection at the end of the step, first moment only),
it fell by 15 to 40 % with the default steps.

## Electron impact ionisation

With `electron_impact_ionisation = on` (default off, as in EGSnrc and Geant4;
it needs `fluorescence = on`), electrons and positrons also leave vacancies in
the inner subshells, which relax as in chapter 6. The method is that of the
atomic de-excitation along the step of Geant4:

- Along a step of length s, the number of vacancies is Poisson-distributed
  with mean Σₖ nₖ σₖ(E) s, where σₖ is the EEDL ionisation cross section of
  subshell k (MT 534 and up) and nₖ the atom density of its element. Only the
  subshells bound by at least the relaxation cut-off are considered.
- The subshell of each vacancy is chosen in proportion to nₖ σₖ(E).
- The energy of the cascades (the binding energies) is taken from the energy
  lost along the step, and from the energy of the particle when the loss is not
  enough (the particle stays above the cut-off); a vacancy with no room left is
  not simulated.
- The δ-rays are still produced on free electrons, and the continuous loss is
  unchanged: only the binding energy is redistributed, as X-rays and Auger
  electrons.

For a 500 keV electron beam on lead, it adds about 25 % to the lead K X-rays,
which otherwise come only from the photoelectric absorption of bremsstrahlung
photons.

## Annihilation in flight

A positron of kinetic energy T can annihilate with an atomic electron (taken
as free and at rest) before it stops. Guaraci uses the Heitler cross section
for two-photon annihilation, per electron:

  σ = π r_e² / (γ + 1) · [ (γ² + 4γ + 1)/(γ² − 1) · ln(γ + √(γ² − 1)) − (γ + 3)/√(γ² − 1) ]

with γ = T/mₑc² + 1, and Σ_an = N_A ρ (Z/A) σ.

- **In the step:** annihilation is one more hard event, sampled with the
  δ-rays, bremsstrahlung and elastic collisions under the same bound Σ_max.
- **Photons:** the fraction ζ of the total energy T + 2mₑc² taken by one
  photon follows the Heitler differential, ∝ S(ζ) + S(1 − ζ) with
  S(ζ) = −(γ + 1)² + (γ² + 4γ + 1)/ζ − 1/ζ², between
  ζ_min,max = (1 ∓ √((γ − 1)/(γ + 1)))/2. The sampling is that of Geant4
  (`G4eeToTwoGammaModel`): the angle of the first photon follows from ζ, and
  the second one takes the rest of the energy and momentum, so both are
  conserved exactly.
- **Size:** for 1 MeV positrons in water about 3.4 % annihilate in flight,
  and the fraction grows with the energy. The 511 keV
  peak of a PET source loses those photons to a continuum that extends up to
  T + mₑc².

## Cut-off and positrons

- Below `electron_cut` (default 10 keV, minimum 1 keV), the particle deposits
  its energy on the spot.
- A positron below the cut-off, or at the end of its range, annihilates at
  rest: two photons of 511 keV leave in opposite, isotropic directions.

## Electrons created by photons

| Interaction | Electron |
|---|---|
| photoelectric | E − B with fluorescence (the vacancy relaxes, chapter 6), the whole photon energy without it; direction from the Sauter–Gavrila distribution (K shell) |
| Compton | E − E′ (minus the binding energy of the subshell, with fluorescence), direction from momentum conservation |
| pair production | E − 2mₑc² shared by the Bethe–Heitler cross section, angles from the modified Tsai distribution (chapter 6) |

## Electrons from radioactive decay

With `beta = transport` and the list `photon_electron`:

- **β⁻ and β⁺ branches:** one spectrum per branch, from the endpoint of the
  decay library and Fermi theory:

  N(T) ∝ F(Z, W) · p W (W₀ − W)² · C(W)

  - W is the total energy in units of mₑc² and p the momentum.
  - F is the relativistic Fermi function of a point nucleus,
    F₀ ∝ (2pR)^(2(γ₁−1)) e^(πη) |Γ(γ₁ + iη)|² / Γ(2γ₁ + 1)², with
    η = ±αZW/p and γ_k = √(k² − (αZ)²). Z is the charge of the daughter
    nucleus, the sign is negative for β⁺, and R = 1.2 A^(1/3) fm. The complex
    Γ function is computed with the Lanczos series.
  - C = 1 for allowed transitions, and q² + λ₂p² for first-forbidden unique
    ones (q = W₀ − W). λ₂ = F₁/F₀ is the ratio of the generalised Fermi
    functions of the k = 2 and k = 1 electron waves (Behrens and Bühring),
    normalised to 1 for Z → 0.
  - For β⁺, the library gives the decay energy of the branch, and the positron
    endpoint is that energy minus 2mₑc².
- **Conversion and Auger electrons:** discrete lines with their intensities.
- **Annihilation photons:** the 511 keV lines of the decay library are left
  out, since the transported positrons make their own.

**Checks:**
- **Mean energies of the branches against ENSDF:** within 0.5 % for the main
  I-131 branch (191.6 keV) and the three Lu-177 branches (149.4, 111.7 and
  47.7 keV), and within 0.6 % for the first-forbidden unique Y-90 and Sr-90
  branches (932.4 and 195.8 keV).
- **Against the library itself:** the mean energies of the branches plus the
  conversion and Auger lines give the mean electron energy per decay of
  ENDF/B-VIII.0 within 1 % for 16 of 18 emitters (Lu-177 +0.2 %, I-131
  +0.2 %, Y-90 −0.1 %). The two exceptions are within 4 %:
  - **Cu-67:** −3.2 %; its branches are ~3 % below the ENSDF means.
  - **Cs-137:** +3.7 %; the sum (186 keV) is close to ENSDF (188 keV), and the
    ENDF value (179 keV) is the low one.
- **Version 0.3.0 and earlier** used the approximation
  2πη/(1 − e^(−2πη)) · p^(2(γ₀−1)), which counts the Coulomb enhancement at
  low energy twice for heavy daughters. It gave means 6–10 % low for
  Lu-177 (Z = 72) and 1–3 % low for I-131, and, without λ₂, 1.6 % high for
  Y-90. The voxel phantom benchmark against GATE and EGSnrc showed it
  (chapter 9).

## Alpha particles

Alphas (sources with `particle = alpha`) are transported with the list
`photon_electron`; with `photon_local` they deposit their energy where they
are emitted. Module `guaraci-core/src/alpha.rs`.

- **Electronic stopping power:**
  - up to 8 MeV, the parametrisation of ICRU Report 49 for helium ions in the
    elements (Ziegler type, five coefficients per element, Z = 1–92; the values
    tabulated in Geant4), combined by the Bragg rule;
  - in condensed materials (density above 0.01 g/cm³) the hydrogen and oxygen
    terms are multiplied by the ratio of the ICRU 49 parametrisation of liquid
    water to the Bragg sum of its atoms. The elemental fits are for gases, and
    this phase factor removes most of the difference: without it, liquid water
    and muscle come out 14 % too high at 10 keV and 5–9 % at 0.5–1 MeV. The
    factor is used up to 1 MeV and goes linearly in ln E to 1 at 4 MeV;
  - above 8 MeV, the Bethe formula with the Bloch and density-effect
    corrections, multiplied by 1 + c · (8 MeV)/E with c chosen so that the two
    agree at 8 MeV (this factor stands for the shell and Barkas corrections).
- **Nuclear stopping power:** the universal screening of Ziegler, Biersack and
  Littmark (ZBL), by the Bragg rule. It is below 2 % of the total above
  100 keV.
- **Transport:** continuous slowing down in steps that lose at most 10 % of the
  energy and end at volume boundaries. The energy lost is spread along the
  step in eight parts that follow the mean loss (range table), each at a
  uniform point of its part.
  - **Straggling:** the soft electronic loss fluctuates with the Bohr variance
    of the collisions below the δ-ray threshold, sampled as for electrons.
  - **δ-rays:** above `electron_cut`, from the cross section of a spin-0
    particle on free electrons (maximum transfer 2mₑc²β²γ²/(1 + 2γmₑ/M +
    (mₑ/M)²), about 3 keV for 5.5 MeV alphas, so with the default cut-off there
    are none).
  - **Multiple scattering:** a deflection at the end of each step, sampled as
    for electrons (screened Rutherford shape with ⟨cos θ⟩ = exp(−s/λ₁)). The
    transport mean free path λ₁ comes from screened Rutherford scattering on
    the nuclei, with the screening of Molière for a projectile of charge 2;
    the recoil of the nucleus is neglected. This deflection matters for slow
    alphas in heavy elements: in gold, a Gaussian of Rossi width made the end
    of the Bragg curve 8 % too sharp against GATE.
  - **Cut-off:** below `alpha_cut` (default 10 keV, minimum 1 keV) the alpha
    deposits its energy on the spot.
- **Accuracy** (chapter 9), against ASTAR from 10 keV to 10 MeV:
  - electronic stopping powers within 2.5 % in water, muscle, adipose tissue,
    aluminium, copper and air, and within 4 % in bone and A-150;
  - CSDA ranges at 5.5 MeV within 1 % in all of these, and in gold.

## Limitations

- The soft bremsstrahlung losses keep their mean value (no straggling).
- δ-rays are produced on free electrons (atomic binding is neglected).
  Inner-shell vacancies of electron collisions are simulated only with
  `electron_impact_ionisation = on`, separately from the δ-rays.
- Annihilation in flight and at rest gives two photons only (the three-photon
  annihilation, about 0.3 %, is neglected), with the atomic electron at rest
  (the small angular spread from its motion, about 0.5°, is neglected).
- **Alphas:**
  - There is no charge exchange: the effective charge at low energy enters
    only through the ICRU 49 fit.
  - Above 8 MeV the stopping power of heavy elements lacks the shell
    correction (gold: +7 % at 20 MeV). Alphas from radioactive decay are below
    9 MeV.
  - Below 100 keV, the elemental fit for gold is 7–15 % below ASTAR.
  - Nuclear reactions are not simulated.
  - The recoil nuclei of nuclear stopping deposit their energy on the spot.
