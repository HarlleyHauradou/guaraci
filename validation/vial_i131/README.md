# Vial benchmark: Guaraci × GATE 10 × EGSnrc × FLUKA

A 10 mL borosilicate glass vial filled with water and a uniform radioactive
source. The four codes describe exactly the same problem, so the differences
between the results come from the physics and the cross sections of each code.
Every run is timed on the same machine. Two modes:

- **photons** (default): the photon lines of I-131, photon transport only;
- **beta** (`--beta`): the β⁻ spectrum of Y-90, electron and photon transport.

MCNPX inputs are also written (`mcnpx_vial.inp`), as an optional extra for
those who have a licence. They are not part of the cross-validation, nor of
the timing.

## Problem

| Item | Value |
|---|---|
| Vial (glass) | cylinder, radius 1.1 cm, height 4.5 cm, centred at the origin, axis z |
| Cavity (air) | cylinder, radius 1.0 cm, height 4.3 cm: 1 mm wall, bottom and top |
| Water | cylinder, radius 1.0 cm, height 3.2 cm (10.05 mL), on the bottom (centre z = −0.55 cm) |
| Around | air cube, 30 cm side (EGSnrc: air cylinder of 15 cm radius and 30 cm height, see below) |
| Materials | water 0.998207 g/cm³, air 0.001205 g/cm³, borosilicate glass 2.23 g/cm³; mass fractions of PNNL-15870 Rev. 1, written explicitly in every input |
| Source | uniform in the water, isotropic; the same spectrum in every code (below) |

**Same spectrum everywhere.** `make_inputs.py` takes the source from Guaraci's
decay data (ENDF/B-VIII.0) and writes it into every input:

- photons: the 32 γ and X lines of I-131 (`guaraci info nuclide I-131 --csv`);
- beta: the β⁻ spectrum of Y-90 as a 200-bin histogram (`--beta-csv`).

EGSnrc and FLUKA read the lines as 1 eV wide histogram bins, as EGSnrc's own
line spectra do. In FLUKA the primaries are sampled by the user routine
`source.f`, which `make_inputs.py` writes from the FLUKA 4 template.

### Physics

| Code | Photon mode | Beta mode |
|---|---|---|
| Guaraci | `list = photon_local` | `list = photon_electron`, `electron_cut = 10 keV` |
| GATE 10 | `G4EmLivermorePhysics`; electrons killed at creation (user limit in the air box `room`) | `G4EmStandardPhysics_option4`, production cut 0.01 mm |
| EGSnrc (DOSRZnrc) | `Global ECUT= 50` (electrons deposit locally), `Bound Compton scattering= simple` | `Global ECUT= 0.521` (10 keV), `PCUT= 0.001` |
| FLUKA 4 | `DEFAULTS EM-CASCA` (electromagnetic only); `EMFCUT` −10 MeV: electrons deposit locally | `EMFCUT` 10 keV / 1 keV, also as production cuts |

In every code:
- no fluorescence (GATE `fluo` off, FLUKA `EMFFLUO` off). EGSnrc does not accept bound Compton
  scattering without atomic relaxations, so they are on there: in water, air and glass the
  fluorescence X-rays (Si K: 1.7 keV) and Auger electrons stop within micrometres, which is
  in effect local deposition;
- Rayleigh on;
- Compton with binding (S(x,Z)) and without Doppler broadening, where the code allows it.

The cross sections are each code's own: ENDF/B-VIII.0 (Guaraci), Livermore/EPDL
(GATE), XCOM (EGSnrc) and FLUKA's EPDL-based data.

### What each code scores

| Quantity | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| Energy in water and glass | `volume_dose` | `DoseActor` of one voxel on water, vial and cavity (glass = vial − cavity) | dose of every R-Z region × its mass | `USRBIN` R-Z, 1 mm bins aligned with the materials |
| Axial dose, r < 4 mm | 1 mm dose grid | 1 mm energy grid ÷ mass | regions of the 0.4 cm ring | `USRBIN` bins with r < 0.4 cm |
| Photon fluence in the water (photon mode) | `spectrum` | — | — | `USRTRACK` |

- The axial profile is compared in the water slices only. In the voxel codes,
  each voxel is weighted by the part of its area inside r < 4 mm, so that all
  four codes average over the same cylinder.
- For GATE, `compare.py` also checks that the energy of its dose grid equals
  water + glass.

## 1. Generate the inputs

```bash
python3 make_inputs.py --histories 1e7                                 # I-131, photons -> inputs/
python3 make_inputs.py --nuclide Y-90 --beta --histories 1e7 --out inputs_y90
```

Guaraci must be installed: the script calls `guaraci info nuclide` by itself,
and the decay data is downloaded on first use. If Guaraci fails, the script
shows its message.

## 2. Run and time everything: `run_all.py`

```bash
python3 run_all.py --inputs inputs --results results --gate-python ~/Gate/opengate_env/bin/python
python3 run_all.py --inputs inputs_y90 --results results_y90 --gate-python ~/Gate/opengate_env/bin/python
```

**What it does:**
- **One run at a time:** code after code, and for each code first with 1
  thread, then with every logical CPU (`--threads 1,16` by default on a
  16-thread machine). Two codes never run at the same time.
- **Guaraci and GATE** run with that many threads.
- **EGSnrc and FLUKA** are single-threaded, so they run that many independent
  processes. Each process has its own seed and 1/N of the histories, and the
  results are averaged.
- **Timing:** the wall-clock time from the start to the end of the last
  process is measured the same way for every code. It includes the
  initialisation of each code, so use enough histories (10⁷) for it to be
  small. Compiling FLUKA's `source.f` is not timed.
- **Output:**
  - `results/machine.txt`: CPU, memory, GPU, code versions;
  - `results/timing.csv`: one line per run;
  - one folder per run, e.g. `results/fluka_t16/`.

**Useful options:**
- `--codes guaraci,gate`: only some codes;
- `--threads 1,8`: other thread counts;
- `--histories 1e5`: a short test run;
- `--fluka-exe`: an already linked FLUKA executable.

**Before running:**
- **EGSnrc:** `EGS_HOME` and `HEN_HOUSE` set, and `dosrznrc` compiled. The
  media are defined in the input itself (pegsless), so no PEGS4 file is needed.
- **FLUKA:** `FLUPRO` set. The script compiles `source.f` with `fff` and links
  it with `lfluka` (from `$FLUPRO/bin` or `$FLUPRO/flutil`).
- **GATE:** `--gate-python` is the Python of the opengate environment.

Do a short run first (`--histories 1e5`): it catches input errors of a code
in seconds.

## 3. Compare

```bash
python3 compare.py --inputs inputs --results results
```

For each code, the run with the most threads is used (it has the most
histories per second, and the same total number of histories).

**What it prints:**
- energy in the water and in the glass per emitted particle, with the
  deviation of each code from the mean of the other three;
- the axial dose profile in the water;
- the photon fluence in the water;
- the speed table.

**What it writes:**
- `comparison.csv`;
- `comparison.png`, with four plots: energy, axial profile, fluence spectrum
  and histories per second. It needs matplotlib, which the opengate
  environment has.

**MCNPX (extra):** run it by hand and pass it with `--mcnp outp`. It is shown
apart, in the table only.

**If a code shows nothing:**
- EGSnrc: send the `.egslst` of its folder;
- FLUKA: send the `*_fort.21` file of one `run_k` folder.

The readers depend on the exact layout of these files. They were checked
with the versions listed under Results.

## Results

Run on a laptop: 13th Gen Intel Core i5-13450HX (10 cores, 16 logical CPUs),
16 GB of memory, Linux; Guaraci 0.2.1, GATE 10.1.1 (Geant4 11.4), EGSnrc
(DOSRZnrc), FLUKA 4.5.2. 10⁷ histories per run. No code used the GPU.
The Y-90 rows come from the development version of 0.4.0: the four codes were
run again with the histogram of the corrected β spectrum.

### Energy deposited

Δ is the deviation from the mean of the other three codes. The statistical
uncertainty of every value is below 0.2 % (Guaraci: water 0.09 %, glass 0.16 %
for I-131; 0.02 % and 0.06 % for Y-90).

| | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| **I-131**, water (keV per photon) | 11.227 (−0.16 %) | 11.242 (+0.02 %) | 11.252 (+0.14 %) | 11.240 (0.00 %) |
| **I-131**, glass | 3.818 (−0.22 %) | 3.835 (+0.38 %) | 3.813 (−0.38 %) | 3.830 (+0.22 %) |
| **Y-90**, water (keV per electron) | 779.60 (+0.12 %) | 778.66 (−0.04 %) | 777.65 (−0.21 %) | 779.59 (+0.12 %) |
| **Y-90**, glass | 110.39 (−0.45 %) | 110.71 (−0.07 %) | 111.40 (+0.76 %) | 110.57 (−0.23 %) |

The four codes agree within 0.4 % for photons and 0.9 % for electrons.

- **Photon fluence in the water (I-131):** Guaraci 9.595 × 10⁻² and FLUKA
  9.605 × 10⁻² cm⁻² per photon (+0.11 %); in the 364 keV bin 6.765 and
  6.772 × 10⁻² (+0.10 %).
- **Axial dose profile (r < 4 mm):**
  - Y-90: the four codes agree within about 1 % in every slice;
  - I-131: the values scatter by a few per cent from slice to slice, in every code and without any trend. This is statistics: little energy reaches each 1 mm slice of the inner cylinder.
- **Check of GATE's dose grid:** the energy of the grid equals water + glass within 0.01 %.

### Speed

Histories per second, wall clock, initialisation included. With 16, Guaraci
and GATE run 16 threads; EGSnrc and FLUKA run 16 independent processes.

| | Guaraci | GATE 10 | EGSnrc | FLUKA |
|---|---|---|---|---|
| I-131, 1 thread | 1.88 × 10⁶ | 2.8 × 10⁵ | 1.78 × 10⁶ | 5.4 × 10⁵ |
| I-131, 16 | 1.20 × 10⁷ | 3.3 × 10⁵ | 6.1 × 10⁶ | 1.44 × 10⁶ |
| Y-90, 1 thread | 4.75 × 10⁴ | 2.16 × 10⁴ | 4.27 × 10⁴ | 1.17 × 10⁴ |
| Y-90, 16 | 4.08 × 10⁵ | 2.45 × 10⁴ | 3.65 × 10⁵ | 8.7 × 10⁴ |

- **Guaraci is the fastest code, for photons and for electrons,** both per core and on the whole machine. For Y-90 it is 1.1× faster than EGSnrc, per core and with 16 threads.
- **Electrons in 0.2.0:**
  - each condensed-history step solved the multiple-scattering distribution by bisection, and Guaraci was the slowest code per core (9.9 × 10³ histories per second, 1.04 × 10⁵ with 16 threads);
  - version 0.2.1 tabulates this distribution: electron transport is 9× faster, with the same results.
- **Electrons in 0.3.0:** the hard elastic collisions and the steps limited by the distance to the nearest boundary make Y-90 1.9× slower than in 0.2.1 (8.97 × 10⁴ histories per second per core, 7.01 × 10⁵ with 16 threads), and the energy in the water moves closer to the other codes (from −0.33 % to +0.11 %).
- **GATE barely gains from threads:** in this geometry the dose grid is the bottleneck. GATE's `DoseActor` adds every deposit under one lock shared by all threads, so the 16 threads wait for each other. This is a property of GATE 10.1.1, not of the input. GATE's run log confirms that 16 threads were started.
- **EGSnrc and FLUKA with 16 processes:** the gain is below 16× because each process has its own initialisation, and the 16 logical CPUs are only 10 physical cores.

### Notes

- **Y-90 spectrum:**
  - the mean of the 200-bin histogram is 931.7 keV, 0.1 % below the ENDF value (933 keV). Before the correction of the Fermi function and of the shape factor of first-forbidden unique transitions (0.4.0), it was 945.8 keV (+1.4 %), and the energy deposited in every code was 1.3 % higher;
  - all four codes use the same histogram, so the comparison is not affected;
  - Guaraci also emits the photon lines and conversion electrons of Y-90 (less than 0.1 % of its energy); the other inputs leave them out.
- **Energy balance in Guaraci** (emitted − deposited − escaped): −1 × 10⁻¹¹ % for I-131, 5 × 10⁻¹² % for Y-90.
- **MCNPX (extra, outside the cross-validation):** with the I-131 input, MCNPX agreed with Guaraci within 0.06 % (water), 0.25 % (glass) and 0.09 % (photon fluence).
