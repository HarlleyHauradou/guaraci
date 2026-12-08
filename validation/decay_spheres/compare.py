#!/usr/bin/env python3
"""Compare the decay-in-spheres benchmark: Guaraci x GATE 10.

    python3 compare.py                      # inputs/ and results/

For every case of inputs/ with results in results/<case>/ (written by
../vial_i131/run_all.py), prints the energy absorbed in the sphere per decay
of the parent nuclide, per code, with the deviation of Guaraci from GATE.
Writes comparison.csv and, with matplotlib, comparison.png.
"""

import argparse
import csv
import glob
import json
import os
import re
import struct

RADIUS_ORDER = ["10um", "100um", "1mm", "1cm"]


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
    return struct.unpack(f"<{n}{kind}", open(raw, "rb").read(n * struct.calcsize(kind)))


def runs_of(results, code):
    """The run folder of `code` with the most threads (e.g. results/case/gate_t16)."""
    best = None
    for d in glob.glob(os.path.join(results, f"{code}_t*")):
        m = re.search(r"_t(\d+)$", d)
        if m and (best is None or int(m.group(1)) > best[0]):
            best = (int(m.group(1)), d)
    return best[1] if best else None


def guaraci(path):
    """Energy (keV) per decay and its relative uncertainty, from absorbed.csv."""
    f = os.path.join(path, "absorbed.csv")
    if not os.path.exists(f):
        return None
    row = next(csv.DictReader(open(f)))
    return float(row["energy_MeV_per_decay"]) * 1e3, float(row["uncertainty_percent"]) / 100


def gate(path):
    f = sorted(glob.glob(os.path.join(path, "absorbed*edep*.mhd")))
    ev = os.path.join(path, "events.txt")
    if not f or not os.path.exists(ev):
        return None
    events = float(open(ev).read().split()[0])
    return sum(read_mhd(f[0])) * 1e3 / events, None                 # MeV -> keV per decay


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default="inputs")
    ap.add_argument("--results", default="results")
    a = ap.parse_args()

    table = {}
    for cj in sorted(glob.glob(os.path.join(a.inputs, "*", "case.json"))):
        c = json.load(open(cj))
        folder = os.path.basename(os.path.dirname(cj))
        res = {}
        for label, key, reader in [("Guaraci", "guaraci", guaraci), ("GATE 10", "gate", gate)]:
            d = runs_of(os.path.join(a.results, folder), key)
            got = reader(d) if d else None
            if got:
                res[label] = got
        if res:
            table.setdefault(c["case"], {})[c["radius_label"]] = (c, res)
    if not table:
        print("no results found: run the codes first (see README.md)")
        return

    rows = []
    print("Energy absorbed in the sphere per decay of the parent (keV)")
    print(f"  {'case':<14} {'radius':>7} {'Guaraci':>12} {'GATE 10':>12} {'Guaraci/GATE':>13}")
    for case, by_r in table.items():
        for rl in RADIUS_ORDER:
            if rl not in by_r:
                continue
            c, res = by_r[rl]
            g = res.get("Guaraci")
            t = res.get("GATE 10")
            ratio = f"{100 * (g[0] / t[0] - 1):+.2f} %" if g and t and t[0] > 0 else ""
            gs = f"{g[0]:12.4g}" if g else f"{'':>12}"
            ts = f"{t[0]:12.4g}" if t else f"{'':>12}"
            print(f"  {case:<14} {rl:>7} {gs} {ts} {ratio:>13}")
            for k, v in res.items():
                rows.append([case, rl, c["radius_cm"], k, v[0]])
    with open("comparison.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "radius", "radius_cm", "code", "keV_per_decay"])
        w.writerows(rows)
    print("\nWritten comparison.csv")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not found: no plot")
        return
    fig, axes = plt.subplots(1, len(table), figsize=(4.6 * len(table), 4.0), squeeze=False)
    for ax, (case, by_r) in zip(axes[0], table.items()):
        for code, marker in [("Guaraci", "o-"), ("GATE 10", "s--")]:
            pts = [(by_r[r][0]["radius_cm"] * 1e4, by_r[r][1][code][0]) for r in RADIUS_ORDER
                   if r in by_r and code in by_r[r][1]]
            if pts:
                ax.plot(*zip(*pts), marker, ms=4, label=code)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(case.replace("_", ", "))
        ax.set_xlabel("sphere radius (µm)")
        ax.set_ylabel("energy absorbed per decay (keV)")
        ax.legend()
    fig.tight_layout()
    fig.savefig("comparison.png", dpi=130)
    print("Written comparison.png")


if __name__ == "__main__":
    main()
