# 6. Photon physics

Module `guaraci-core/src/physics.rs`. Units: MeV, cm, g/cm³, barn.

## Tables per material

For each material used in the geometry, the macroscopic cross sections
μ = Σᵢ nᵢ σᵢ(E) (cm⁻¹) are tabulated on a logarithmic energy grid with 1000
points per decade, from the energy cut-off up to 1.01 × the highest emitted
energy. Between points, interpolation is linear in the logarithmic index.

- **Atom density:** nᵢ = ρ wᵢ N_A / Aᵢ, with wᵢ the mass fraction and Aᵢ the
  atomic mass (from the ENDF AWR).
- **Element cross sections:** read from the ENDF tables with linear-linear interpolation.
- **Process switched off:** with `rayleigh = off`, for example, the process is
  simply left out of μ, which is the same as removing it from the physics.
- **Choice of the target atom:** the Compton, Rayleigh and photoelectric parts
  of each element are also stored. The atom is sampled with probability
  nᵢσᵢ(E)/Σⱼnⱼσⱼ(E) (for the photoelectric effect, only with `fluorescence = on`).

## Free path

The distance to the next interaction is s = −ln(ξ)/μ(E). If s is larger than
the distance to the next boundary, the photon moves to the boundary, crosses it
and continues in the new medium. The process is memoryless, so the remaining
path does not need to be kept.

## Photoelectric effect

The photon is absorbed. With `fluorescence = on` (the default with the list
`photon_electron`):

1. The atom is chosen with probability nᵢσ_pe,i(E)/Σⱼnⱼσ_pe,j(E).
2. The subshell is chosen with probability proportional to its photoelectric
   cross section at the photon energy (MT 534 and up of the photo-atomic data).
3. The photo-electron leaves with E − B, where B is the EADL binding energy of
   the subshell (the edge of the photo-atomic data if the subshell is not in the
   relaxation data), in the direction given by the Sauter–Gavrila distribution
   (chapter 7).
4. The vacancy left in the subshell relaxes (see *Atomic relaxation* below).

With `fluorescence = off`, the photo-electron takes the whole photon energy,
binding energy included, as in versions 0.1 and 0.2. The photo-electron is
transported (chapter 7) with the list `photon_electron`, and deposited on the
spot with `photon_local`.

## Compton scattering

Sampling follows the Klein-Nishina formula, with the composition and rejection
method of Geant4's `G4KleinNishinaCompton`. For ε = E′/E in [ε₀, 1],
ε₀ = 1/(1 + 2k), k = E/mₑc²:

1. With probability α₁/(α₁ + α₂), α₁ = −ln ε₀ and α₂ = (1 − ε₀²)/2, sample
   ε = ε₀^ξ; otherwise ε² is uniform in [ε₀², 1].
2. Accept with probability g = 1 − ε sin²θ / (1 + ε²).

With `compton = klein_nishina_sf` (the default), a second rejection uses the
incoherent scattering function: accept with probability S(x, Z)/Z, where
x = (E/hc) sin(θ/2). This reduces scattering at small angles, where the
binding of the electron matters. The energy T = E − E′ goes to the electron,
which is transported or deposited on the spot depending on the physics list.

With `fluorescence = on`, the electron is bound: among the subshells of the atom
bound by less than T, one is chosen with probability proportional to its number
of electrons; the electron leaves with T − B and the vacancy relaxes. This is
done only for atoms whose K shell is bound by more than the relaxation cut-off
(see below): in light atoms such as H, C, N and O every vacancy would deposit
its binding energy on the spot anyway.

Doppler broadening is not simulated: the energy of the scattered photon is the
Klein-Nishina one, whatever the momentum of the bound electron.

## Rayleigh scattering

Sampling follows dσ/dΩ ∝ (1 + cos²θ)/2 · F²(x, Z):

1. x² is sampled from the distribution F²(x²) between 0 and x²_max = (E/hc)²,
   by inverting the cumulative integral ∫F² d(x²), precomputed with the
   trapezoidal rule for each element.
2. cos θ = 1 − 2 x²/x²_max.
3. Accept with probability (1 + cos²θ)/2.

The photon keeps its energy.

## Pair production

The total cross section (nuclear and electron field) comes from the library;
the atom is chosen by its share of it.

- **Energy sharing:** the fraction ε of the photon energy carried by one
  lepton (total energy) follows the Bethe–Heitler cross section with the
  screening functions of Butcher and Messel,

  dσ/dε ∝ [ε² + (1 − ε)²] (Φ₁(δ) − F) + ⅔ ε(1 − ε) (Φ₂(δ) − F),
  δ = 136 mₑc² / (Z^(1/3) E ε(1 − ε)),

  with F = (4/3) ln Z, plus 4 f_c(Z) (Coulomb correction of Davies, Bethe and
  Maximon) above 50 MeV. The sampling is that of Geant4
  (`G4BetheHeitlerModel`); below 2 MeV the sharing is uniform. Either lepton
  takes ε with equal probability.
- **Angles:** each lepton leaves at a polar angle from the modified Tsai
  distribution of Geant4 (θ ≈ u mₑc²/E±, ⟨u⟩ = 1.6), in opposite azimuths.
- **Triplet production** (in the field of an atomic electron) is treated as
  pair production in the field of the nucleus: no recoil electron.
- **`photon_electron`:** the electron and the positron are transported. The
  positron annihilates in flight or when it stops (chapter 7).
- **`photon_local`:** the kinetic energy of the pair, E − 2mₑc², is deposited
  on the spot, and two photons of mₑc² leave in opposite, isotropic directions.

## Atomic relaxation

A vacancy left by a photoelectric absorption, a Compton scattering or (with
`electron_impact_ionisation = on`, chapter 7) an electron collision is filled
by the transitions of the EADL (chapter 4), module `atom.rs`:

- **Radiative transition:** an X-ray leaves with the energy of the transition,
  in an isotropic direction, and the vacancy moves to the subshell the electron
  came from.
- **Non-radiative transition (Auger, Coster–Kronig):** an electron leaves with
  the energy of the transition, isotropically, and two vacancies remain: the
  subshell the filling electron came from and that of the emitted electron.
- The transition is sampled with its probability; the vacancies are kept on a
  stack and followed until none is left.

Cut-offs:

- **Relaxation cut-off:** a vacancy in a subshell bound by less than the
  photon cut-off (or the electron cut-off, if lower and electrons are
  transported) is not followed: its binding energy is deposited on the spot.
  No particle above the cut-offs could come out of it.
- **Emitted particles:** an X-ray below `photon_cut`, or an Auger electron below
  `electron_cut` (or any Auger electron with the list `photon_local`), deposits
  its energy on the spot.

Energy balance: the EADL transition energies do not always equal the
differences of its binding energies (they come from separate calculations; for
lead, Kα₂ is 73.04 keV). The difference is deposited on the spot when positive
and, when negative, added to the emitted energy of the balance (chapter 10 of
Volume II), so that the balance stays exact. The cascade of a K vacancy
conserves energy exactly, and its K fluorescence yield is that of the EADL
(chapter 9).

The X-rays and Auger electrons of a radioactive decay are not produced this way
yet: they are the lines of the decay data (see below).

## Energy cut-off

A photon below `photon_cut` (default 1 keV) deposits its energy on the spot.

## Emission of radioactive sources

For each decay:

- **Photon lines:** a line of intensity I (photons per decay) emits ⌊I⌋
  photons, plus one with probability I − ⌊I⌋. Lines are independent of each
  other; γ-γ correlations are not reproduced.
- **Annihilation:** when positrons are not transported, the 511 keV lines of
  the library leave in collinear pairs from the decay point (without the
  positron range). When they are transported, the positrons make their own
  annihilation photons (chapter 7).
- **Electrons:**
  - with `beta = transport` (the default) and the list `photon_electron`, β
    particles and conversion and Auger electrons are emitted and transported
    (chapter 7); the X-rays and Auger electrons of the decay are the mean
    lines of the decay data (`atomic = lines`, the default) or come from an
    atomic relaxation cascade (`atomic = cascade`, below);
  - with `beta = local`, or with the list `photon_local`, the mean energy per
    decay carried by light particles, ⟨E_LP⟩ from ENDF (β⁻, β⁺, Auger and
    conversion electrons), is deposited at the decay point;
  - with `beta = off`, it is ignored.
- **Alphas:** the alpha lines of the library are emitted like the electron
  lines. With `alpha = transport` and the list `photon_electron` they are
  transported (chapter 7); otherwise their energy is deposited at the decay
  point. The recoil nucleus deposits E_α · M_α/M_daughter on the spot.
- **Atomic cascade of the decay** (`atomic = cascade`): every vacancy left
  by the decay relaxes with the EADL, as after a photoelectric absorption, and
  its X-rays and Auger electrons replace the X-ray and electron lines of the
  library. The X-rays and Auger electrons of a decay are then correlated, as
  they are in nature, which matters for microdosimetry.
  - **Internal conversion:** each gamma line of intensity I with conversion
    coefficients α, α_K and α_L adds I·α_K conversion electrons from K, I·α_L
    from L1 and I·(α − α_K − α_L) from M1. Each electron has energy E_γ − B
    and leaves its vacancy. This happens in the atom of the daughter of the
    main decay mode.
  - **Electron capture:** each capture leaves a vacancy in the atom Z − 1. The
    library gives no shell probabilities, so the probability of K capture is
    inferred from its own K X-rays: P_K = (N_KX/ω_K − N_K,conv)/N_EC. Here
    N_KX is the number of K X-rays per decay (lines above B_K/2), ω_K the
    fluorescence yield of the EADL, N_K,conv the K conversion electrons and
    N_EC the captures in branches with energy above B_K. The rest goes to L1,
    M1 and N1 in the ratio 1/n³ (density of an s electron at the nucleus,
    hydrogenic), only in subshells bound by less than the decay energy of the
    branch.
  - **Energy balance:** the binding energy of the vacancy is part of the decay
    energy.
  - **Accuracy:** for I-125, In-111 and Tc-99m the energy and number of the
    photons and electrons per decay agree with the library lines within 3 %.
    The energy absorbed per decay of I-125 in water spheres from 10 µm to
    1 cm is within 3 % of GATE (Geant4 radioactive decay); the library lines
    are 4–6 % low there (chapter 9).
  - **Requirements:** this needs electron transport (`photon_electron`,
    `beta = transport`) and the relaxation data (`fluorescence = on`).
- **Decay chains** (`chain = equilibrium`): every radioactive daughter is
  added with its number of decays per decay of the parent (the product of the
  branching ratios along each path). Its lines are added to those of the
  parent and are, like them, independent of each other. The chain stops at
  stable nuclides and at daughters that live longer than the parent.
- **Position and direction:**
  - for a source with `in = volume`, the position is uniform in the region of
    the volume (the solid minus its daughters), sampled by rejection in its
    bounding box;
  - the direction of each particle is isotropic.

## Constants

| Constant | Value | Source |
|---|---|---|
| mₑc² | 0.51099895000 MeV | CODATA 2018 |
| hc | 1.239841984×10⁻¹⁰ MeV·cm | CODATA 2018 |
| N_A | 6.02214076×10²³ mol⁻¹ | SI 2019 (exact) |
| 1 MeV | 1.602176634×10⁻¹³ J | SI 2019 (exact) |
| mₙ | 1.00866491595 u | CODATA 2018 |
