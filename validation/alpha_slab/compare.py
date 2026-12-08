#!/usr/bin/env python3
"""Compare the alpha slab benchmark: Guaraci x GATE 10 x FLUKA.

    python3 compare.py                      # inputs/ and results/
    python3 compare.py --inputs inputs --results results

For every case of inputs/ (one folder per material and energy) that has
results in results/<case>/ (written by ../vial_i131/run_all.py), prints:

- the fraction of the beam energy deposited in the slab, per code;
- the depth of the Bragg peak and of the distal 50 % point, per code, with the
  deviation from the mean of the other codes, and the ranges of ASTAR;
- the root-mean-square deviation of each Bragg curve from the mean of the
  others, over the slices above 10 % of the maximum;
- the Bragg curve: fraction of the beam energy deposited per slice.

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
# CSDA and projected ranges of 5.5 MeV alphas, g/cm2 (NIST ASTAR, ICRU Report 49)
ASTAR_5_5 = {"water": (4.344e-3, 4.318e-3), "aluminium": (6.678e-3, 6.600e-3), "gold": (1.971e-2, 1.812e-2)}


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
    return fit([d * mass * KEV_PER_J for d in dose], c["slices"])                 # keV per alpha


def gate(path, c):
    f = sorted(glob.glob(os.path.join(path, "depth*edep*.mhd")))
    ev = os.path.join(path, "events.txt")
    if not f or not os.path.exists(ev):
        return None
    events = float(open(ev).read().split()[0])
    _, data = read_mhd(f[0])
    return fit([x * 1e3 / events for x in data], c["slices"])                     # MeV -> keV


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
        vals = [float(x) for x in re.findall(r"[-+]?\d+\.\d+E[-+]\d+", text[m.end():] if m else text)][:n]
        if len(vals) != n:
            print(f"FLUKA: could not read {f21[0]}; please send this file")
            continue
        runs += 1
        for k in range(n):
            acc[k] += vals[k] * vol * 1e6                                            # GeV -> keV
    return [x / runs for x in acc] if runs else None


READERS = [("Guaraci", "guaraci", guaraci), ("GATE 10", "gate", gate), ("FLUKA", "fluka", fluka)]


def peak_and_distal(curve, dz):
    """Depth (cm) of the centre of the maximum slice and of the distal 50 % point."""
    mx = max(curve)
    i0 = curve.index(mx)
    for i in range(i0 + 1, len(curve)):
        if curve[i] < 0.5 * mx:
            f = (curve[i - 1] - 0.5 * mx) / (curve[i - 1] - curve[i])
            return (i0 + 0.5) * dz, (i - 0.5 + f) * dz
    return (i0 + 0.5) * dz, float("nan")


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
        dz = c["slice_cm"]
        print(f"\n=== {case}: {c['material']}, {c['energy_MeV']} MeV, slices of {dz * 1e4:.3g} um")
        print("Fraction of the beam energy deposited in the slab")
        for k, v in res.items():
            print(f"  {k:<10} {sum(v) / e0:.4f}")
            rows.append([case, "deposited_fraction", k, sum(v) / e0])

        pd = {k: peak_and_distal(v, dz) for k, v in res.items()}
        ref = ""
        if c["material"] in ASTAR_5_5:
            scale = (c["energy_MeV"] / 5.5) ** 1.7 / c["density"] * 1e4
            csda, proj = (x * scale for x in ASTAR_5_5[c["material"]])
            exact = abs(c["energy_MeV"] - 5.5) < 1e-9
            ref = f"\n  ASTAR: CSDA range {csda:.2f} um, projected range {proj:.2f} um{'' if exact else ' (scaled)'}"
        print(f"Bragg peak and distal 50 % point, um (Δ: from the mean of the other codes){ref}")
        for k, (p, d50) in pd.items():
            others = [v[1] for kk, v in pd.items() if kk != k and not math.isnan(v[1])]
            dev = f"   Δ {100 * (d50 / (sum(others) / len(others)) - 1):+.2f} %" if others else ""
            print(f"  {k:<10} peak {p * 1e4:7.2f}   distal 50 % {d50 * 1e4:7.2f}{dev}")
            rows.append([case, "peak_um", k, p * 1e4])
            rows.append([case, "distal50_um", k, d50 * 1e4])

        if len(res) > 1:
            print("Bragg curve: rms deviation from the mean of the other codes (slices above 10 % of the maximum)")
            for k, v in res.items():
                others = [vv for kk, vv in res.items() if kk != k]
                mean = [sum(o[i] for o in others) / len(others) for i in range(c["slices"])]
                mx = max(mean)
                sel = [i for i in range(c["slices"]) if mean[i] > 0.1 * mx]
                rms = math.sqrt(sum((v[i] / mean[i] - 1) ** 2 for i in sel) / len(sel))
                print(f"  {k:<10} {100 * rms:.1f} %")
                rows.append([case, "rms_from_others", k, rms])

        print("Energy deposited per slice, fraction of the beam energy (every 4th slice)")
        print("  depth/um  " + "".join(f"{k:>12}" for k in res))
        for i in range(0, c["slices"], 4):
            z = (i + 0.5) * dz * 1e4
            print(f"  {z:8.2f}  " + "".join(f"{v[i] / e0:12.4e}" for v in res.values()))
        for k, v in res.items():
            for i, x in enumerate(v):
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
            z = [(i + 0.5) * c["slice_cm"] * 1e4 for i in range(c["slices"])]
            ax.plot(z, [x / e0 / (c["slice_cm"] * 1e4) for x in v], ".-", ms=3, label=k)
        ax.set_title(f"{c['material']}, {c['energy_MeV']:g} MeV alphas")
        ax.set_xlabel("depth (µm)")
        ax.set_ylabel("energy deposited / beam energy (1/µm)")
        ax.legend()
    fig.tight_layout()
    fig.savefig("comparison.png", dpi=130)
    print("Written comparison.png")


if __name__ == "__main__":
    main()
