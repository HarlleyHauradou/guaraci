#!/usr/bin/env python3
"""Compare the electron slab benchmark: Guaraci x GATE 10 x EGSnrc x FLUKA.

    python3 compare.py                      # inputs/ and results/
    python3 compare.py --inputs inputs --results results

For every case of inputs/ (one folder per material and energy) that has
results in results/<case>/ (written by ../vial_i131/run_all.py), prints:

- the fraction of the beam energy absorbed in the slab, per code, with the
  deviation from the mean of the other codes;
- the depth-dose curve: fraction of the beam energy deposited per slice;
- Guaraci's backscattered electrons per incident electron.

Writes comparison.csv and, with matplotlib, comparison.png.
"""

import argparse
import csv
import glob
import json
import math
import os
import re
import struct

KEV_PER_J = 1.0 / 1.602176634e-16
CODES = ["Guaraci", "GATE 10", "EGSnrc", "FLUKA"]


def read_mhd(path):
    hdr = {}
    for line in open(path):
        if "=" in line:
            k, v = line.split("=", 1)
            hdr[k.strip()] = v.strip()
    dims = [int(x) for x in hdr["DimSize"].split()]
    kind = {"MET_FLOAT": "f", "MET_DOUBLE": "d"}[hdr["ElementType"]]
    raw = os.path.join(os.path.dirname(path), hdr["ElementDataFile"])
    n = dims[0] * dims[1] * dims[2]
    return dims, struct.unpack(f"<{n}{kind}", open(raw, "rb").read(n * struct.calcsize(kind)))


def fit(values, n):
    """Exactly n slices: a grid with an extra, almost empty slice (rounding of
    the slab thickness) has it added to the last one."""
    values = list(values)
    if len(values) > n:
        values = values[: n - 1] + [sum(values[n - 1:])]
    return values + [0.0] * (n - len(values))


def runs_of(results, code):
    """The run folder of `code` with the most threads (e.g. results/case/gate_t16)."""
    best = None
    for d in glob.glob(os.path.join(results, f"{code}_t*")):
        m = re.search(r"_t(\d+)$", d)
        if m and (best is None or int(m.group(1)) > best[0]):
            best = (int(m.group(1)), d)
    return best[1] if best else None


def guaraci(path, c):
    f = os.path.join(path, "depth.mhd")
    if not os.path.exists(f):
        return None
    _, dose = read_mhd(f)
    mass = c["density"] * (2 * c["half_width_cm"]) ** 2 * c["slice_cm"] * 1e-3      # kg
    edep = [d * mass * KEV_PER_J for d in dose]                                    # keV per electron
    edep = fit(edep, c["slices"])
    back = None
    rep = os.path.join(path, "report.txt")
    if os.path.exists(rep):
        m = re.search(r"^\s+electrons\s+\S+ MeV, (\S+) particles", open(rep).read(), re.M)
        if m:
            back = float(m.group(1))
    return edep, back


def gate(path, c):
    f = sorted(glob.glob(os.path.join(path, "depth*edep*.mhd")))
    ev = os.path.join(path, "events.txt")
    if not f or not os.path.exists(ev):
        return None
    events = float(open(ev).read().split()[0])
    _, data = read_mhd(f[0])
    return fit([x * 1e3 / events for x in data], c["slices"]), None              # MeV -> keV


def egsnrc(path, c):
    """DOSRZnrc listings. With a beam source (SOURCE NUMBER= 0) the dose is
    normalised per incident fluence (Gy cm2), so the energy of a slice is the
    dose times its mass per unit area."""
    row = re.compile(r"^\s*\d+\s+(\d+)\s+(\d+)\s+(\d\.\d+E[-+]\d+)\s*\+/-\s*([\d.]+)\s*%")
    mass = c["density"] * c["slice_cm"] * 1e-3      # kg per cm2
    acc, runs = [0.0] * c["slices"], 0
    for lst in sorted(glob.glob(os.path.join(path, "*.egslst"))):
        found = 0
        for line in open(lst, errors="replace"):
            m = row.match(line)
            if m and int(m.group(2)) == 1 and 1 <= int(m.group(1)) <= c["slices"]:
                acc[int(m.group(1)) - 1] += float(m.group(3)) * mass * KEV_PER_J
                found += 1
        if found:
            runs += 1
        else:
            print(f"EGSnrc: no dose table found in {lst}; please send this file")
    return ([x / runs for x in acc], None) if runs else None


def fluka_numbers(text):
    return [float(x) for x in re.findall(r"[-+]?\d+\.\d+E[-+]\d+", text)]


def fluka(path, c):
    n = c["slices"]
    vol = (2 * c["half_width_cm"]) ** 2 * c["slice_cm"]
    acc, runs = [0.0] * n, 0
    for d in sorted(glob.glob(os.path.join(path, "run_*"))):
        f21 = sorted(glob.glob(os.path.join(d, "*_fort.21")))
        if not f21:
            continue
        text = open(f21[0]).read()
        m = re.search(r"Data follow in a [^\n]*\n", text)
        vals = fluka_numbers(text[m.end():] if m else text)[:n]
        if len(vals) != n:
            print(f"FLUKA: could not read {f21[0]}; please send this file")
            continue
        runs += 1
        for k in range(n):
            acc[k] += vals[k] * vol * 1e6                                            # GeV -> keV
    return ([x / runs for x in acc], None) if runs else None


READERS = [("Guaraci", "guaraci", guaraci), ("GATE 10", "gate", gate), ("EGSnrc", "egsnrc", egsnrc), ("FLUKA", "fluka", fluka)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default="inputs")
    ap.add_argument("--results", default="results")
    a = ap.parse_args()

    rows, plots = [], []
    for cdir in sorted(glob.glob(os.path.join(a.inputs, "*", "case.json"))):
        c = json.load(open(cdir))
        case = os.path.basename(os.path.dirname(cdir))
        e0 = c["energy_MeV"] * 1e3
        res = {}
        for label, key, reader in READERS:
            d = runs_of(os.path.join(a.results, case), key)
            got = reader(d, c) if d else None
            if got:
                res[label] = got
        if not res:
            continue
        print(f"\n=== {case}: {c['material']}, {c['energy_MeV']} MeV, slices of {c['slice_cm']:.4g} cm")
        absorbed = {k: sum(v[0]) / e0 for k, v in res.items()}
        print("Fraction of the beam energy absorbed in the slab (Δ: from the mean of the other codes)")
        for k, f in absorbed.items():
            others = [v for kk, v in absorbed.items() if kk != k]
            dev = f"   Δ {100 * (f / (sum(others) / len(others)) - 1):+.2f} %" if others else ""
            print(f"  {k:<10} {f:.4f}{dev}")
            rows.append([case, "absorbed_fraction", k, f])
        if res.get("Guaraci") and res["Guaraci"][1] is not None:
            print(f"  Guaraci: {res['Guaraci'][1]:.4f} backscattered electrons per incident electron")
            rows.append([case, "backscattered_electrons", "Guaraci", res["Guaraci"][1]])
        print("Energy deposited per slice, fraction of the beam energy (every 6th slice)")
        print("  depth/cm  " + "".join(f"{k:>12}" for k in res))
        for i in range(0, c["slices"], 6):
            z = (i + 0.5) * c["slice_cm"]
            print(f"  {z:8.4f}  " + "".join(f"{v[0][i] / e0:12.4e}" for v in res.values()))
        for k, v in res.items():
            for i, x in enumerate(v[0]):
                rows.append([case, f"slice_{i}", k, x / e0])
        plots.append((case, c, res, e0))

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
    fig, axes = plt.subplots(1, len(plots), figsize=(5.2 * len(plots), 4.2), squeeze=False)
    for ax, (case, c, res, e0) in zip(axes[0], plots):
        for k, v in res.items():
            z = [(i + 0.5) * c["slice_cm"] * c["density"] for i in range(c["slices"])]
            ax.plot(z, [x / e0 / (c["slice_cm"] * c["density"]) for x in v[0]], ".-", ms=3, label=k)
        ax.set_title(f"{c['material']}, {c['energy_MeV']:g} MeV")
        ax.set_xlabel("depth (g/cm²)")
        ax.set_ylabel("energy deposited / beam energy (cm²/g)")
        ax.legend()
    fig.tight_layout()
    fig.savefig("comparison.png", dpi=130)
    print("Written comparison.png")


if __name__ == "__main__":
    main()
