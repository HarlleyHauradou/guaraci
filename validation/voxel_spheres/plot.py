#!/usr/bin/env python3
"""Plot the voxelised spheres: deviation of the absorbed fraction of the
voxelised sphere from the same sphere built as a solid, against the voxel
size. Reads voxel_spheres.csv (written by the `voxel_spheres_full` test, see
README.md) and writes docs/_static/validation/voxel_spheres.png.

    python3 plot.py
"""

import csv
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    rows = list(csv.DictReader(open(os.path.join(HERE, "voxel_spheres.csv"))))
    cases = {}
    for r in rows:
        key = (r["particle"], float(r["mass_g"]), float(r["energy_MeV"]))
        cases.setdefault(key, []).append(r)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
    for (particle, mass, energy), rs in sorted(cases.items()):
        a = ax[0] if particle == "photon" else ax[1]
        h = [float(r["voxel_mm"]) for r in rs]
        dev = [float(r["deviation_from_solid_percent"]) for r in rs]
        sig = [100 * (float(r["af_rel_sigma"]) ** 2 + float(r["solid_rel_sigma"]) ** 2) ** 0.5 for r in rs]
        label = f"{mass:g} g, {energy * 1e3:g} keV" if energy < 1 else f"{mass:g} g, {energy:g} MeV"
        a.errorbar(h, dev, yerr=sig, marker="o", ms=4, capsize=2, label=label)
    for a, title in zip(ax, ("photons", "electrons")):
        a.axhline(0, color="k", lw=0.8)
        a.set_xscale("log")
        a.set_xticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"])
        a.minorticks_off()
        a.set_xlabel("voxel size (mm)")
        a.set_title(f"Stabin & Konijnenberg spheres, {title}")
        a.legend(fontsize=8)
    for a in ax:
        a.set_ylabel("absorbed fraction, voxels / solid − 1 (%)")
    fig.tight_layout()
    out = os.path.join(HERE, "..", "..", "docs", "_static", "validation", "voxel_spheres.png")
    fig.savefig(out, dpi=130)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
