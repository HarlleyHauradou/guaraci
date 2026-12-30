#!/usr/bin/env python3
"""ICRP adult male voxel phantom: Guaraci x GATE 10 x EGSnrc x FLUKA 4.

    python3 make_inputs.py                       # every case, 10^7 decays
    python3 make_inputs.py --histories 2e6 --cases lu177_organs

The four codes get the same phantom: the ICRP Publication 110 adult male
(254 x 127 x 222 voxels of 2.137 x 2.137 x 8 mm), with the same 53 media
(elemental mass fractions and densities of the ICRP files), centred at the
origin, in vacuum. Each source is an activity image on the phantom grid,
the same for every code:

    lu177_organs     Lu-177 uniform in the liver and the kidneys
    i131_thyroid     I-131 uniform in the thyroid
    lu177_map        Lu-177 from a synthetic SPECT-like map: kidneys, liver
                     with a 3 cm "tumour", spleen and a body background
                     (tests `activity_map`)
    photon50_liver   photons of 50 keV (80 keV, 1000 keV) uniform in the
    photon80_liver   liver: a cross-check of the self-irradiation SAFs of
    photon1000_liver ICRP Publication 133 (validation/icrp133_saf)

How each code emits the decay:

    Guaraci   ENDF/B-VIII.0 decay data, atomic cascade of the vacancies
    GATE      Geant4 radioactive decay (ENSDF), parent only
    EGSnrc    egs_radionuclide_source (its own ENSDF files), EADL relaxation
    FLUKA     the lines and the beta spectrum of the Guaraci library (from
              `guaraci info nuclide`), sampled by source.f

Each code writes the energy deposited in every voxel of the phantom grid;
compare.py turns them into organ doses, dose profiles and dose-volume
histograms in the same way.

The phantom files come from the user's own ICRP installation
(`guaraci data export`, downloaded from www.icrp.org): they are written in
inputs/ only and must not be redistributed (the data are (c) ICRP).

Writes inputs/phantom/ (the phantom for every code) and inputs/<case>/ with:

    phantom.gci            Guaraci
    gate10_phantom.py      GATE 10 (opengate)
    egsnrc_phantom.egsinp  EGSnrc (egs_app)
    fluka_phantom.inp      FLUKA 4, with source.f
    activity.mha           the activity image (relative)
    case.json              the parameters, read by compare.py

Needs Python 3 with numpy, and `guaraci` in the PATH (or --guaraci).
"""

import argparse
import csv
import gzip
import json
import os
import struct
import subprocess

import numpy as np

import codes

CASES = {
    "lu177_organs": ("Lu-177", 71, 177, "uniform in the liver and the kidneys"),
    "i131_thyroid": ("I-131", 53, 131, "uniform in the thyroid"),
    "lu177_map": ("Lu-177", 71, 177, "synthetic SPECT-like map (kidneys, liver with a tumour, spleen, body)"),
    # monoenergetic photons in the liver: the energies where Guaraci and the
    # self-irradiation SAFs of ICRP Publication 133 differ (validation/icrp133_saf)
    "photon50_liver": ("photon 50 keV", None, None, "uniform in the liver"),
    "photon80_liver": ("photon 80 keV", None, None, "uniform in the liver"),
    "photon1000_liver": ("photon 1000 keV", None, None, "uniform in the liver"),
}

# organs (Guaraci names, see <phantom>_organs.csv) of the sources and of the comparison
LIVER = ["liver"]
KIDNEYS = [
    "kidney_left_cortex", "kidney_left_medulla", "kidney_left_pelvis",
    "kidney_right_cortex", "kidney_right_medulla", "kidney_right_pelvis",
]
SPLEEN = ["spleen"]
THYROID = ["thyroid"]


# ---------------------------------------------------------------- phantom
def read_nifti(path):
    """A NIfTI-1 file as written by `guaraci data export`: (dims, spacing mm, array x fastest)."""
    raw = gzip.open(path).read() if path.endswith(".gz") else open(path, "rb").read()
    dims = struct.unpack("<8h", raw[40:56])[1:4]
    code = struct.unpack("<h", raw[70:72])[0]
    spacing = struct.unpack("<8f", raw[76:108])[1:4]
    offset = int(struct.unpack("<f", raw[108:112])[0])
    dtype = {2: np.uint8, 16: np.float32}[code]
    n = dims[0] * dims[1] * dims[2]
    data = np.frombuffer(raw, dtype=dtype, count=n, offset=offset)
    return tuple(dims), tuple(float(s) for s in spacing), data


class Phantom:
    """The exported phantom: labels, densities, organs and media."""

    def __init__(self, folder, name):
        self.name = name
        self.dims, self.spacing_mm, self.labels = read_nifti(os.path.join(folder, f"{name}_labels.nii.gz"))
        _, _, self.density = read_nifti(os.path.join(folder, f"{name}_density.nii.gz"))
        self.spacing_mm = tuple(round(s, 6) for s in self.spacing_mm)        # float32 in the file
        self.spacing = tuple(s / 10 for s in self.spacing_mm)                  # cm
        self.half = tuple(n * s / 2 for n, s in zip(self.dims, self.spacing))  # cm
        self.organs = list(csv.DictReader(open(os.path.join(folder, f"{name}_organs.csv"))))
        media = {}
        for r in csv.DictReader(open(os.path.join(folder, f"{name}_media.csv"))):
            m = media.setdefault(int(r["medium"]), {"name": r["name"], "fractions": []})
            m["fractions"].append((int(r["Z"]), float(r["mass_fraction"])))
        self.media = media
        # one material per (medium, density); the outside (ID 0) is air
        air = next(k for k, m in media.items() if m["name"].lower().startswith("air"))
        self.materials = []          # [(name, density, [(Z, w)])]
        index = {}
        self.material_of = {0: self._material(index, air, 0.001205)}
        for o in self.organs:
            if o["medium"]:
                self.material_of[int(o["id"])] = self._material(index, int(o["medium"]), float(o["density_g_cm3"]))
        self.ids = {o["name"]: int(o["id"]) for o in self.organs}

    def _material(self, index, medium, density):
        key = (medium, round(density, 6))
        if key not in index:
            index[key] = len(self.materials)
            self.materials.append((f"M{len(self.materials):02d}", density, self.media[medium]["fractions"]))
        return index[key]

    def mask(self, names):
        ids = [self.ids[n] for n in names]
        return np.isin(self.labels, ids)

    def centroid(self, names):
        """Voxel indices (i, j, k) of the centroid of some organs."""
        idx = np.nonzero(self.mask(names))[0]
        nx, ny, _ = self.dims
        i, j, k = idx % nx, (idx // nx) % ny, idx // (nx * ny)
        return int(round(i.mean())), int(round(j.mean())), int(round(k.mean()))


def write_mha(path, dims, spacing_mm, data, origin_mm=None):
    """MetaImage, first voxel centre at half a voxel (the phantom frame)."""
    origin = origin_mm or [s / 2 for s in spacing_mm]
    kind = {np.dtype(np.float32): "MET_FLOAT", np.dtype(np.uint8): "MET_UCHAR"}[data.dtype]
    header = (
        "ObjectType = Image\nNDims = 3\nBinaryData = True\nBinaryDataByteOrderMSB = False\n"
        "CompressedData = False\nTransformMatrix = 1 0 0 0 1 0 0 0 1\n"
        f"Offset = {' '.join(f'{o:g}' for o in origin)}\n"
        f"ElementSpacing = {' '.join(f'{s:g}' for s in spacing_mm)}\n"
        f"DimSize = {' '.join(str(d) for d in dims)}\nElementType = {kind}\nElementDataFile = LOCAL\n"
    )
    with open(path, "wb") as f:
        f.write(header.encode())
        f.write(np.ascontiguousarray(data).tobytes())


# ---------------------------------------------------------------- sources
def activity(ph, case):
    """Relative activity of each voxel (float32, x fastest)."""
    a = np.zeros(ph.labels.shape, np.float32)
    if case == "lu177_organs":
        a[ph.mask(LIVER + KIDNEYS)] = 1.0
    elif case.startswith("photon") and case.endswith("_liver"):
        a[ph.mask(LIVER)] = 1.0
    elif case == "i131_thyroid":
        a[ph.mask(THYROID)] = 1.0
    elif case == "lu177_map":
        a[ph.labels > 0] = 0.05                     # body background
        a[ph.mask(LIVER)] = 0.5
        a[ph.mask(SPLEEN)] = 0.8
        a[ph.mask(KIDNEYS)] = 1.5
        # a 3 cm sphere of 10 at the centroid of the liver
        nx, ny, nz = ph.dims
        ci, cj, ck = ph.centroid(LIVER)
        i = np.arange(nx)[None, None, :]
        j = np.arange(ny)[None, :, None]
        k = np.arange(nz)[:, None, None]
        dx, dy, dz = ph.spacing
        r2 = ((i - ci) * dx) ** 2 + ((j - cj) * dy) ** 2 + ((k - ck) * dz) ** 2
        tumour = (r2 <= 1.5 ** 2).reshape(-1) & ph.mask(LIVER)
        a[tumour] = 10.0
    else:
        raise ValueError(case)
    return a


def emissions(guaraci, nuclide):
    """Photon lines, electron lines and beta histogram of the Guaraci library:
    [(kind, E_low MeV, E_high MeV, per decay)], kind 'photon' or 'electron'."""
    def table(flag):
        out = subprocess.run([guaraci, "info", "nuclide", nuclide, flag], capture_output=True, text=True, check=True).stdout
        rows = [l for l in out.splitlines() if l and not l.startswith("#")]
        return [r.split(",") for r in rows[1:]], out
    kev = codes.mono_kev(nuclide)
    if kev is not None:
        return [("photon", kev * 1e-3, kev * 1e-3, 1.0)]
    out = []
    lines, _ = table("--csv")
    for e, p, _ in lines:
        e = float(e) * 1e-3
        out.append(("photon", e, e, float(p)))
    lines, _ = table("--electron-csv")
    for e, p in lines:
        e = float(e) * 1e-3
        out.append(("electron", e, e, float(p)))
    bins, text = table("--beta-csv")
    per_decay = float(text.split("beta_minus_per_decay = ")[1].split(";")[0])
    for lo, hi, p in bins:
        if float(p) > 0:
            out.append(("electron", float(lo), float(hi), float(p) * per_decay))
    return out


# ---------------------------------------------------------------- Guaraci
def guaraci_input(ph, case, nuclide, histories):
    kev = codes.mono_kev(nuclide)
    source_line = f"nuclide = {nuclide}" if kev is None else f"particle = photon\nenergy = {kev:g} keV"
    organs = ", ".join(["liver", "kidneys", "spleen", "thyroid", "lungs", "pancreas", "stomach_wall", "heart_wall", "brain"])
    return f"""# ICRP adult male, {nuclide} {CASES[case][3]} (generated by make_inputs.py)

[run]
histories = {histories:.0f}
seed = 2026

[physics]
list = photon_electron
electron_cut = 10 keV
photon_cut = 1 keV
fluorescence = on

[material Vacuum]
density = 1e-10 g/cm3
composition = {{ H = 1 }}

[world]
material = Vacuum
size = [70, 40, 200] cm

[volume body]
shape = phantom
phantom = {ph.name}

[source]
{source_line}
activity_map = "activity.mha"
in = body

[probe organs]
type = organ_dose
in = body
organs = [{organs}]

[probe dose]
type = dose_grid
in = body
output = dose.nii.gz
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--histories", type=float, default=1e7)
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--phantom", default="icrp110_male")
    ap.add_argument("--guaraci", default=os.environ.get("GUARACI", "guaraci"))
    ap.add_argument("--out", default="inputs")
    a = ap.parse_args()

    pdir = os.path.abspath(os.path.join(a.out, "phantom"))
    os.makedirs(pdir, exist_ok=True)
    print(f"Exporting {a.phantom} to {pdir}/ (from your ICRP installation; do not redistribute)")
    subprocess.run([a.guaraci, "data", "export", a.phantom, "-o", pdir], check=True, stdout=subprocess.DEVNULL)
    ph = Phantom(pdir, a.phantom)
    print(f"  {ph.dims[0]} x {ph.dims[1]} x {ph.dims[2]} voxels of "
          f"{' x '.join(f'{s:g}' for s in ph.spacing_mm)} mm, {len(ph.materials)} materials")

    # the phantom for every code
    write_mha(os.path.join(pdir, "labels.mha"), ph.dims, ph.spacing_mm, ph.labels)
    codes.write_egsphant(os.path.join(pdir, "phantom.egsphant"), ph)
    codes.write_fluka_voxels(os.path.join(pdir, "phantom.vxl"), ph)
    with open(os.path.join(pdir, "materials.json"), "w") as f:
        json.dump({"materials": ph.materials, "material_of": ph.material_of}, f)

    for case in [c.strip() for c in a.cases.split(",") if c.strip()]:
        if case not in CASES:
            raise SystemExit(f"unknown case `{case}` (known: {', '.join(CASES)})")
        nuclide, z, mass_number, what = CASES[case]
        d = os.path.abspath(os.path.join(a.out, case))
        os.makedirs(d, exist_ok=True)
        act = activity(ph, case)
        write_mha(os.path.join(d, "activity.mha"), ph.dims, ph.spacing_mm, act)
        lines = emissions(a.guaraci, nuclide)
        with open(os.path.join(d, "phantom.gci"), "w") as f:
            f.write(guaraci_input(ph, case, nuclide, a.histories))
        with open(os.path.join(d, "gate10_phantom.py"), "w") as f:
            f.write(codes.gate_input(ph, pdir, d, nuclide, z, mass_number, a.histories))
        codes.write_egs_voxel_source(os.path.join(d, "activity.egsvox"), ph, act)
        with open(os.path.join(d, "egsnrc_phantom.egsinp"), "w") as f:
            f.write(codes.egsnrc_input(ph, pdir, d, nuclide, a.histories))
        codes.write_fluka_source_voxels(os.path.join(d, "source_voxels.dat"), ph, act)
        with open(os.path.join(d, "source.f"), "w") as f:
            f.write(codes.fluka_source(ph, d, nuclide, lines))
        with open(os.path.join(d, "fluka_phantom.inp"), "w") as f:
            f.write(codes.fluka_input(ph, pdir, nuclide, a.histories))
        info = {
            "case": case, "nuclide": nuclide, "source": what, "phantom": a.phantom,
            "histories": a.histories,
            "fluka_particles_per_decay": sum(p for *_, p in lines),
            "liver_centroid": ph.centroid(LIVER), "kidney_centroid": ph.centroid(KIDNEYS),
            "thyroid_centroid": ph.centroid(THYROID),
            "photon_keV": codes.mono_kev(nuclide),
        }
        with open(os.path.join(d, "case.json"), "w") as f:
            json.dump(info, f, indent=1)
        print(f"{case} -> {d}/")


if __name__ == "__main__":
    main()
