#!/usr/bin/env python3
"""Compare the specific absorbed fractions of Guaraci (run.py) with those of
ICRP Publication 133.

    python3 compare.py --zip safs_and_masses_for_icrp_133.zip

The zip is the electronic annex of the publication, (c) ICRP: it is not in
this repository. Download it from the supplementary material of the
publication (Ann. ICRP 45(2), doi:10.1177/0146645316661077).

How the two are compared. The target masses of the annex include the blood
of the region (liver of the male: 2.360 kg; the organ of the voxel phantom,
1.800 kg). The annex SAFs follow two rules, which its own values show:
- self-irradiation (target = source): SAF = absorbed fraction in the organ
  / target mass of the annex (low-energy electrons: 1/m_T);
- cross-fire: SAF = absorbed dose in the organ per emitted energy, i.e. the
  absorbed fraction / mass of the organ of the phantom.
So the self pairs are compared through the absorbed fraction
(SAF x m_T of the annex) and the cross-fire pairs through the SAF itself.

Writes icrp133_saf.csv and icrp133_saf.png (with matplotlib).
"""
import argparse
import csv
import glob
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from icrp133 import Annex  # noqa: E402
from run import TARGETS  # noqa: E402

PHANTOM = {"icrp110_male": "am", "icrp110_female": "af"}
# the pairs of the acceptance criterion (plan, stage 7b)
CROSS = [("kidneys", "liver"), ("liver", "kidneys"), ("spleen", "kidneys"),
         ("pancreas", "liver"), ("heart_wall", "liver")]


def read_runs(results):
    rows = []
    for path in sorted(glob.glob(os.path.join(results, "*", "*", "saf.csv"))):
        phantom = path.split(os.sep)[-3]
        particle, source, kev = os.path.basename(os.path.dirname(path)).split("_", 2)
        energy = float(kev.replace("keV", "")) / 1e3
        with open(path) as f:
            for r in csv.DictReader(f):
                rows.append(dict(phantom=phantom, particle=particle, source=source, energy=energy,
                                 target=r["organ"], phi=float(r["absorbed_fraction"]),
                                 saf=float(r["saf_per_kg"]), rel=float(r["uncertainty_percent"])))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--zip", required=True, help="safs_and_masses_for_icrp_133.zip")
    ap.add_argument("--results", default="results")
    ap.add_argument("--out", default="icrp133_saf.csv")
    ap.add_argument("--figure", default="icrp133_saf.png")
    a = ap.parse_args()
    annex = Annex(a.zip)
    rows = read_runs(a.results)
    if not rows:
        sys.exit(f"no results in {a.results}: run run.py first")
    out = []
    for r in rows:
        ph = PHANTOM[r["phantom"]]
        t, s = TARGETS[r["target"]], TARGETS[r["source"]]
        self_pair = r["target"] == r["source"]
        ref_saf = annex.saf(ph, r["particle"], t, s, r["energy"])
        if self_pair:
            quantity, g, ref = "absorbed_fraction", r["phi"], ref_saf * annex.target_mass[ph][t]
        else:
            quantity, g, ref = "saf_per_kg", r["saf"], ref_saf
        dev = 100 * (g / ref - 1) if ref > 0 and g > 0 else float("nan")
        crit = None
        if self_pair:
            crit = 5.0
        elif (r["target"], r["source"]) in CROSS and r["particle"] == "photon" and r["energy"] >= 0.03:
            crit = 10.0
        elif (r["target"], r["source"]) == ("kidneys", "liver") and r["energy"] >= 4.0:
            crit = 10.0
        ok = ""
        if crit is not None and not math.isnan(dev):
            ok = "yes" if abs(dev) <= crit or abs(dev) <= 2 * r["rel"] else "NO"
        out.append(dict(phantom=r["phantom"], particle=r["particle"], energy_MeV=r["energy"],
                        source=r["source"], target=r["target"], quantity=quantity,
                        guaraci=g, icrp133=ref, deviation_percent=dev,
                        uncertainty_percent=r["rel"], criterion_percent=crit or "", within=ok))
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        for o in out:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in o.items()})
    print(f"Written {a.out} ({len(out)} pairs)")

    print("\nPairs of the acceptance criterion: Guaraci vs ICRP 133 (deviation %, 1σ %)")
    for ph in PHANTOM:
        sel = [o for o in out if o["phantom"] == ph and o["criterion_percent"] != ""]
        if not sel:
            continue
        print(f"  {ph}")
        for o in sorted(sel, key=lambda o: (o["particle"] != "photon", o["source"], o["target"], o["energy_MeV"])):
            print(f"    {o['particle']:<8} {o['energy_MeV']*1e3:6g} keV  {o['target']:>10} <- {o['source']:<8}"
                  f" {o['deviation_percent']:+7.2f} %  ± {o['uncertainty_percent']:5.2f}  {o['within']}")
        n = len(sel)
        k = sum(o["within"] == "yes" for o in sel)
        print(f"    within the criterion: {k} of {n}")
    plot(out, a.figure)


def plot(out, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed: no figure")
        return
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, ph in zip(axes, PHANTOM):
        sel = [o for o in out if o["phantom"] == ph and o["criterion_percent"] != ""]
        labels = sorted({(o["particle"], o["target"], o["source"]) for o in sel})
        for k, lab in enumerate(labels):
            pts = sorted((o["energy_MeV"], o["deviation_percent"], o["uncertainty_percent"])
                         for o in sel if (o["particle"], o["target"], o["source"]) == lab)
            marker = "o" if lab[0] == "photon" else "s"
            ax.errorbar([p[0] for p in pts], [p[1] for p in pts], yerr=[p[2] for p in pts],
                        marker=marker, ms=4, lw=1, capsize=2,
                        label=f"{lab[0][0]}: {lab[1]} ← {lab[2]}")
        ax.axhspan(-5, 5, color="0.9", zorder=0)
        ax.axhline(0, color="0.4", lw=0.8)
        ax.set_xscale("log")
        ax.set_xlabel("energy (MeV)")
        ax.set_ylabel("Guaraci / ICRP 133 − 1 (%)")
        ax.set_title({"am": "adult male", "af": "adult female"}[PHANTOM[ph]])
        ax.set_ylim(-15, 15)
    axes[1].legend(fontsize=7, ncol=2, loc="lower left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    print(f"Written {path}")


if __name__ == "__main__":
    main()
