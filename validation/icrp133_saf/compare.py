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
    ap.add_argument("--voxel-phantom", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "voxel_phantom", "results"),
                    help="results of validation/voxel_phantom with the photon*_liver cases (optional)")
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
    others = arbitration(out, a.voxel_phantom)
    if others:
        print("\nThe other codes in the same phantom (photons in the liver, adult male), liver <- liver vs ICRP 133:")
        for code, pts in sorted(others.items()):
            print(f"  {code:<8}" + "".join(f"  {e * 1e3:g} keV {d:+.2f} %" for e, d in pts))
    plot(out, a.figure, others)


def arbitration(out, folder):
    """The photon cases of validation/voxel_phantom (photons uniform in the
    liver of the adult male): the other codes against ICRP 133, from the
    ratio Guaraci / code of their comparison.csv and Guaraci / ICRP 133 of
    the runs here. {code: [(MeV, deviation %)]}."""
    res = {}
    for path in sorted(glob.glob(os.path.join(folder, "photon*_liver", "comparison.csv"))):
        kev = float(os.path.basename(os.path.dirname(path))[len("photon"):-len("_liver")])
        mine = [o for o in out if o["phantom"] == "icrp110_male" and o["particle"] == "photon"
                and o["source"] == "liver" and o["target"] == "liver" and abs(o["energy_MeV"] * 1e3 - kev) < 1e-6]
        if not mine:
            continue
        g = 1 + mine[0]["deviation_percent"] / 100              # Guaraci / ICRP 133
        with open(path) as f:
            for r in csv.DictReader(f):
                if r["organ"] == "liver" and r["code"] != "guaraci":
                    code_to_icrp = g / float(r["ratio_guaraci_to_code"])
                    res.setdefault(r["code"], []).append((kev / 1e3, 100 * (code_to_icrp - 1)))
    for c in res:
        res[c].sort()
    return res


def plot(out, path, others=None):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed: no figure")
        return
    panels = [
        ("photons, self-irradiation", lambda o: o["particle"] == "photon" and o["source"] == o["target"]),
        ("photons, cross-fire", lambda o: o["particle"] == "photon" and o["source"] != o["target"]),
        ("electrons", lambda o: o["particle"] == "electron"),
    ]
    sel = [o for o in out if o["criterion_percent"] != ""]
    fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=True)
    colours = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for ax, (title, keep) in zip(axes, panels):
        rows = [o for o in sel if keep(o)]
        pairs = sorted({(o["target"], o["source"]) for o in rows})
        for k, pair in enumerate(pairs):
            for ph, marker, fill in (("icrp110_male", "o", True), ("icrp110_female", "s", False)):
                pts = sorted((o["energy_MeV"], o["deviation_percent"], o["uncertainty_percent"])
                             for o in rows if (o["target"], o["source"]) == pair and o["phantom"] == ph)
                if not pts:
                    continue
                c = colours[k % len(colours)]
                ax.errorbar([p[0] for p in pts], [p[1] for p in pts], yerr=[p[2] for p in pts],
                            color=c, marker=marker, ms=4, lw=0.8, capsize=2,
                            mfc=c if fill else "white",
                            label=(pair[0] if pair[0] == pair[1] else f"{pair[0]} ← {pair[1]}") if fill else None)
        if others and title.endswith("self-irradiation"):
            for code, m in zip(sorted(others), ("*", "P", "X")):
                pts = others[code]
                ax.plot([p[0] for p in pts], [p[1] for p in pts], m, color="black", ms=8, ls="none",
                        label=f"{code.replace('gate', 'GATE 10').replace('egsnrc', 'EGSnrc').replace('fluka', 'FLUKA')}, liver ← liver (AM)")
        ax.axhspan(-5, 5, color="0.92", zorder=0)
        ax.axhline(0, color="0.4", lw=0.8)
        ax.set_xscale("log")
        ax.set_xlabel("energy (MeV)")
        ax.set_title(title)
        ax.set_ylim(-12, 8)
        ax.legend(fontsize=7, loc="lower right", ncol=2 if len(pairs) > 4 else 1)
    axes[0].set_ylabel("code / ICRP 133 − 1 (%)")
    fig.text(0.5, 0.005, "circles: adult male; squares: adult female; grey band: ±5 %; "
             "black: the other codes in the same phantom (validation/voxel_phantom)", ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, dpi=150)
    print(f"Written {path}")


if __name__ == "__main__":
    main()
