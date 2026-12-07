#!/usr/bin/env python3
"""Compare the NaI pulse-height benchmark: Guaraci x GATE 10 x EGSnrc x FLUKA.

    python3 compare.py                       # inputs/ and results/
    python3 compare.py --fwhm 10             # also show the spectra with a 10 % FWHM resolution

For every case of inputs/ that has results in results/<case>/ (written by
../vial_i131/run_all.py --name phd), reads the spectrum of each code on 1 keV
bins, per incident photon, and prints:

- the total efficiency (photons that deposit energy in the crystal);
- the photopeak (full-energy) efficiency;
- the iodine K escape peak (beam energy minus 28 to 33 keV);
- with lead in front, the lead K X-ray peaks (Kα 72-77 keV, Kβ 84-89 keV);
- the Compton continuum (everything else);

each with the deviation from the mean of the other codes. Writes
comparison.csv and, with matplotlib, comparison.png. The detector resolution
(--fwhm, Gaussian, FWHM proportional to sqrt(E)) is applied only to the
plot, the same for every code; the numbers above are always without it.

Reading the GATE output needs uproot (installed with opengate): run this
script with the Python of the opengate environment.
"""

import argparse
import csv
import glob
import json
import math
import os
import re
import struct

CODES = ["Guaraci", "GATE 10", "EGSnrc", "FLUKA"]


def runs_of(results, code):
    """The run folder of `code` with the most threads (e.g. results/case/gate_t16)."""
    best = None
    for d in glob.glob(os.path.join(results, f"{code}_t*")):
        m = re.search(r"_t(\d+)$", d)
        if m and (best is None or int(m.group(1)) > best[0]):
            best = (int(m.group(1)), d)
    return best[1] if best else None


def add_energy(spec, e_kev, weight):
    k = int(math.floor(e_kev))
    if 0 <= k < len(spec):
        spec[k] += weight


# ------------------------------------------------------------------ readers
# Each returns the spectrum per incident photon: spec[k] = probability that a
# photon deposits between k and k + 1 keV in the crystal.

def guaraci(path, c):
    f = os.path.join(path, "phd.csv")
    if not os.path.exists(f):
        return None
    spec = [0.0] * c["emax_keV"]
    for row in csv.DictReader(open(f)):
        add_energy(spec, float(row["energy_low_keV"]) + 0.5, float(row["pulses"]))
    return spec


def gate(path, c):
    roots = glob.glob(os.path.join(path, "**", "singles*.root"), recursive=True)
    ev = os.path.join(path, "events.txt")
    if not roots or not os.path.exists(ev):
        return None
    try:
        import numpy as np
        import uproot
    except ImportError:
        print("GATE: uproot is needed (run compare.py with the Python of the opengate environment)")
        return None
    events = float(open(ev).read().split()[0])
    tree = uproot.open(roots[0])["Singles"]
    edep = np.asarray(tree["TotalEnergyDeposit"].array(library="np"), dtype=float) * 1e3   # MeV -> keV
    if "EventID" in tree.keys():
        ids = np.asarray(tree["EventID"].array(library="np"))
        _, inverse = np.unique(ids, return_inverse=True)
        edep = np.bincount(inverse, weights=edep)          # one pulse per event
    spec = [0.0] * c["emax_keV"]
    counts, _ = np.histogram(edep[edep > 0], bins=np.arange(c["emax_keV"] + 1))
    for k, n in enumerate(counts):
        spec[k] = n / events
    return spec


def egsnrc(path, c):
    """DOSRZnrc .egseff files: bin tops (MeV), counts per MeV as a fraction of
    all counts, then the peak efficiencies and the total efficiency (counts
    per incident photon). One file per process; the processes are averaged."""
    acc, runs = [0.0] * c["emax_keV"], 0
    for f in sorted(glob.glob(os.path.join(path, "*.egseff"))):
        lines = open(f, errors="replace").read().splitlines()
        try:
            nbins = int(lines[1].split()[0])
            rows = [[float(x) for x in l.replace(",", " ").split()] for l in lines[2:2 + nbins]]
            tail = [float(x) for l in lines[2 + nbins + 1:] for x in l.split()]
            total = tail[8]                                # after the 4 peak efficiencies and errors
        except (ValueError, IndexError):
            print(f"EGSnrc: could not read {f}; please send this file")
            continue
        prev = 0.0
        for top, per_mev, _ in rows:
            width = top - prev
            prev = top
            # a bin with top n keV holds the energies from n - 1 to n keV
            add_energy(acc, top * 1e3 - 0.5, per_mev * width * total)
        runs += 1
    return [x / runs for x in acc] if runs else None


def fortran_records(data):
    """Records of a Fortran sequential unformatted file (4-byte markers)."""
    out, i = [], 0
    while i + 4 <= len(data):
        (n,) = struct.unpack("<i", data[i:i + 4])
        out.append(data[i + 4:i + 4 + n])
        i += 8 + n
    return out


def fluka(path, c):
    """DETECT output (unit 17), one file per process:
    RUNTIT, RUNTIM, WEIPRI, NCASE / NDET, CHNAME, NBIN, EMIN, EBIN, ECUT / IV(NBIN)."""
    spec, cases = [0.0] * c["emax_keV"], 0
    for f in sorted(glob.glob(os.path.join(path, "run_*", "*fort.17"))):
        rec = fortran_records(open(f, "rb").read())
        if len(rec) < 3:
            print(f"FLUKA: could not read {f}; please send this file")
            continue
        r1, r2, r3 = rec[0], rec[1], rec[2]
        wsize = len(r1) - 112 - 4                         # WEIPRI: 4 or 8 bytes
        # primaries of this process: the START card of its input (the layout
        # of NCASE in the first record differs between FLUKA versions)
        ncase = None
        for inp in glob.glob(os.path.join(os.path.dirname(f), "*.inp")):
            m = re.search(r"^START\s+(\S+)", open(inp).read(), re.M)
            if m:
                ncase = int(float(m.group(1)))
        if ncase is None:
            ncase = struct.unpack("<i", r1[112 + wsize:116 + wsize])[0]
        rsize = (len(r2) - 4 - 10 - 4) // 3               # EMIN, EBIN, ECUT: 4 or 8 bytes
        fmt = "<f" if rsize == 4 else "<d"
        nbin = struct.unpack("<i", r2[14:18])[0]
        emin = struct.unpack(fmt, r2[18:18 + rsize])[0]
        ebin = struct.unpack(fmt, r2[18 + rsize:18 + 2 * rsize])[0]
        isize = len(r3) // nbin
        counts = struct.unpack(f"<{nbin}{'i' if isize == 4 else 'q'}", r3[:nbin * isize])
        for k, n in enumerate(counts):
            add_energy(spec, (emin + (k + 0.5) * ebin) * 1e6, n)   # GeV -> keV
        cases += ncase
    return [x / cases for x in spec] if cases else None


READERS = [("Guaraci", "guaraci", guaraci), ("GATE 10", "gate", gate), ("EGSnrc", "egsnrc", egsnrc), ("FLUKA", "fluka", fluka)]


# ------------------------------------------------------------------ analysis
def windows(c):
    e0 = c["energy_MeV"] * 1e3
    k0 = int(math.floor(e0))
    w = {
        "photopeak": (k0 - 1, k0 + 2),
        "iodine K escape": (int(math.floor(e0 - 35)), int(math.floor(e0 - 27))),
    }
    if c["lead_cm"] > 0:
        w["lead Kα"] = (72, 77)
        w["lead Kβ"] = (84, 89)
    return w


def broaden(spec, fwhm_pct, e0):
    """Gaussian resolution with FWHM = fwhm_pct % of E at the beam energy, ∝ sqrt(E)."""
    out = [0.0] * len(spec)
    for k, v in enumerate(spec):
        if v == 0.0:
            continue
        e = k + 0.5
        sigma = fwhm_pct / 100 * math.sqrt(e * e0) / 2.3548
        lo, hi = max(0, int(e - 4 * sigma)), min(len(spec), int(e + 4 * sigma) + 2)
        norm = sum(math.exp(-0.5 * ((j + 0.5 - e) / sigma) ** 2) for j in range(lo, hi))
        for j in range(lo, hi):
            out[j] += v * math.exp(-0.5 * ((j + 0.5 - e) / sigma) ** 2) / norm
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default="inputs")
    ap.add_argument("--results", default="results")
    ap.add_argument("--fwhm", type=float, default=0.0, help="resolution for the plot, FWHM in %% at the beam energy")
    a = ap.parse_args()

    rows, plots = [], []
    for cfile in sorted(glob.glob(os.path.join(a.inputs, "*", "case.json"))):
        c = json.load(open(cfile))
        case = c["case"]
        res = {}
        for label, key, reader in READERS:
            d = runs_of(os.path.join(a.results, case), key)
            got = reader(d, c) if d else None
            if got:
                res[label] = got
        if not res:
            continue
        e0 = c["energy_MeV"] * 1e3
        lead = f", behind {c['lead_cm'] * 10:g} mm of lead" if c["lead_cm"] > 0 else ""
        print(f"\n=== {case}: {e0:g} keV{lead}; counts per incident photon (Δ: from the mean of the other codes)")
        quantities = {"total": {k: sum(v) for k, v in res.items()}}
        for name, (lo, hi) in windows(c).items():
            quantities[f"{name} ({lo}-{hi} keV)"] = {k: sum(v[lo:hi]) for k, v in res.items()}
        quantities["Compton continuum and rest"] = {
            k: quantities["total"][k] - sum(q[k] for n, q in quantities.items() if n != "total") for k in res
        }
        for name, q in quantities.items():
            print(f"  {name}")
            for k, x in q.items():
                others = [v for kk, v in q.items() if kk != k]
                mean = sum(others) / len(others) if others else 0.0
                dev = f"   Δ {100 * (x / mean - 1):+6.2f} %" if others and mean > 0 else ""
                print(f"    {k:<10} {x:.5f}{dev}")
                rows.append([case, name, k, x])
        for k, v in res.items():
            for i, x in enumerate(v):
                rows.append([case, f"bin_{i}_keV", k, x])
        plots.append((case, c, res, e0, lead))

    if not rows:
        print("no results found: run the codes first (see README.md)")
        return
    with open("comparison.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "quantity", "code", "value"])
        w.writerows(rows)
    print("\nWritten comparison.csv")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not found: no plot")
        return
    fig, axes = plt.subplots(1, len(plots), figsize=(5.6 * len(plots), 4.4), squeeze=False)
    for ax, (case, c, res, e0, lead) in zip(axes[0], plots):
        for k, v in res.items():
            y = broaden(v, a.fwhm, e0) if a.fwhm > 0 else v
            ax.step(range(len(y)), y, where="post", lw=0.9, label=k)
        ax.set_yscale("log")
        ax.set_title(f"{e0:g} keV{lead}" + (f", FWHM {a.fwhm:g} %" if a.fwhm > 0 else ""))
        ax.set_xlabel("energy deposited in the crystal (keV)")
        ax.set_ylabel("counts per keV per incident photon")
        ax.legend()
    fig.tight_layout()
    fig.savefig("comparison.png", dpi=130)
    print("Written comparison.png")


if __name__ == "__main__":
    main()
