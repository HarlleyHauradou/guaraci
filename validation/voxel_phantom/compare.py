#!/usr/bin/env python3
"""Compare the voxel phantom results of Guaraci, GATE 10, EGSnrc and FLUKA 4.

    python3 compare.py --case lu177_organs
    python3 compare.py --case lu177_organs --runs guaraci=results/lu177_organs/guaraci_t16,...

Every code is turned into a dose map (Gy per decay) in the same way: the
energy deposited in each voxel divided by the voxel mass from the phantom
densities. From the maps:

- organ doses: the mass-weighted mean dose of the organ (its ICRP organ IDs);
- dose profiles along three lines through the source organ;
- cumulative dose-volume histograms of the liver and the kidneys.

Uncertainties of the organ doses: Guaraci from its batches (organs.csv);
EGSnrc and FLUKA from the spread of their independent processes; GATE from
its voxel uncertainties taken as independent (a lower bound).

Writes results/<case>/comparison.csv, and comparison.png if matplotlib is
installed.
"""

import argparse
import csv
import glob
import json
import math
import os
import re

import numpy as np

from make_inputs import KIDNEYS, LIVER, Phantom, read_nifti

MEV_J = 1.602176634e-13
# organ groups of the comparison (Guaraci names; as the groups of the input)
ORGANS = {
    "liver": lambda k: k == "liver",
    "kidneys": lambda k: k.startswith("kidney_"),
    "spleen": lambda k: k == "spleen",
    "thyroid": lambda k: k == "thyroid",
    "lungs": lambda k: k.startswith("lung_"),
    "pancreas": lambda k: k == "pancreas",
    "stomach_wall": lambda k: k == "stomach_wall",
    "heart_wall": lambda k: k == "heart_wall",
    "brain": lambda k: k == "brain",
}


# ---------------------------------------------------------------- readers
def read_mhd(path):
    hdr, raw = {}, open(path, "rb").read()
    text_end = raw.find(b"ElementDataFile")
    header = raw[: raw.find(b"\n", text_end) + 1].decode()
    for line in header.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            hdr[k.strip()] = v.strip()
    dims = [int(x) for x in hdr["DimSize"].split()]
    dtype = {"MET_FLOAT": np.float32, "MET_DOUBLE": np.float64}[hdr["ElementType"]]
    n = dims[0] * dims[1] * dims[2]
    if hdr["ElementDataFile"] == "LOCAL":
        return np.frombuffer(raw, dtype, count=n, offset=len(header)).astype(np.float64)
    data = os.path.join(os.path.dirname(path), hdr["ElementDataFile"])
    return np.fromfile(data, dtype, count=n).astype(np.float64)


def guaraci(path, ph, mass):
    _, _, dose = read_nifti(os.path.join(path, "dose.nii.gz"))
    out = {"dose": dose.astype(np.float64)}
    organs = os.path.join(path, "organs.csv")
    if os.path.exists(organs):
        out["organs"] = {}
        for r in csv.DictReader(open(organs)):
            keys = list(r)
            dose_key = next(k for k in keys if k.startswith("dose"))
            unc_key = next((k for k in keys if "uncertainty" in k or "error" in k), None)
            unc = float(r[unc_key]) if unc_key else float("nan")
            out["organs"][r[keys[0]]] = (float(r[dose_key]), unc / 100 if unc_key and "percent" in unc_key else unc)
    return out


def gate(path, ph, mass):
    hits = [p for p in glob.glob(os.path.join(path, "*edep*.mhd")) if "uncertainty" not in p and "squared" not in p]
    if not hits:
        return {}
    ev = os.path.join(path, "events.txt")
    events = int(open(ev).read().split()[0]) if os.path.exists(ev) else None
    st = os.path.join(path, "stats.json")
    if os.path.exists(st):
        m = re.search(r'"events"\s*:\s*\{?[^0-9]*(\d+)', open(st).read())
        if m:
            events = int(m.group(1))
    if not events:
        print("GATE: number of events unknown")
        return {}
    edep = read_mhd(sorted(hits)[0]) / events                      # MeV per decay
    out = {"dose": np.where(mass > 0, edep * MEV_J / np.maximum(mass, 1e-30), 0.0)}
    unc = [p for p in glob.glob(os.path.join(path, "*edep*uncertainty*.mhd"))]
    if unc:
        out["rel_voxel"] = read_mhd(sorted(unc)[0])
    return out


def egsnrc(path, ph, mass):
    """3ddose files of the processes: Gy per decay (radionuclide source)."""
    runs = []
    for f in sorted(glob.glob(os.path.join(path, "*.3ddose"))):
        tok = open(f).read().split()
        nx, ny, nz = (int(t) for t in tok[:3])
        start = 3 + (nx + 1) + (ny + 1) + (nz + 1)
        n = nx * ny * nz
        if len(tok) < start + n:
            print(f"EGSnrc: {f} holds fewer values than the grid; skipped")
            continue
        runs.append(np.array(tok[start:start + n], np.float64))
    if not runs:
        return {}
    return {"dose": np.mean(runs, axis=0), "runs": runs}


def fluka(path, ph, mass, per_decay):
    """USRBIN (unit 21): GeV/cm3 per primary; one primary is one emission."""
    n = ph.labels.size
    vol = ph.spacing[0] * ph.spacing[1] * ph.spacing[2]
    runs = []
    for d in sorted(glob.glob(os.path.join(path, "run_*"))):
        f = sorted(glob.glob(os.path.join(d, "*_fort.21")))
        if not f:
            continue
        text = open(f[0]).read()
        m = re.search(r"Data follow in a [^\n]*\n", text)
        # only the numbers: text lines follow the marker too
        # (e.g. "accurate deposition along the tracks requested")
        body = text[m.end():] if m else ""
        vals = np.array(re.findall(r"-?\d\.\d+E[-+]\d+", body, re.I)[:n], np.float64)
        if len(vals) != n:
            head = "\n".join(body.splitlines()[:5])
            print(f"FLUKA: read {len(vals)} values from {f[0]}, the grid has {n}; skipped. After the marker:\n{head}")
            continue
        edep = vals * vol * 1e3 * per_decay                        # MeV per decay
        runs.append(np.where(mass > 0, edep * MEV_J / np.maximum(mass, 1e-30), 0.0))
    if not runs:
        return {}
    return {"dose": np.mean(runs, axis=0), "runs": runs}


# ---------------------------------------------------------------- results
def organ_masks(ph):
    return {name: np.isin(ph.labels, [int(o["id"]) for o in ph.organs if test(o["name"])])
            for name, test in ORGANS.items()}


def organ_doses(res, masks, mass):
    out = {}
    for name, m in masks.items():
        mm = mass[m].sum()
        if mm <= 0:
            continue
        d = (res["dose"][m] * mass[m]).sum() / mm
        if "runs" in res and len(res["runs"]) > 1:
            per = [(r[m] * mass[m]).sum() / mm for r in res["runs"]]
            rel = np.std(per, ddof=1) / math.sqrt(len(per)) / d if d > 0 else float("nan")
        elif "rel_voxel" in res:
            e = res["dose"][m] * mass[m] * res["rel_voxel"][m]
            rel = math.sqrt((e ** 2).sum()) / (d * mm) if d > 0 else float("nan")
        elif "organs" in res and name in res["organs"]:
            rel = res["organs"][name][1]
        else:
            rel = float("nan")
        out[name] = (d, rel)
    return out


def profiles(dose, ph, centre):
    """Dose along x, y and z through the voxel `centre` (i, j, k)."""
    nx, ny, nz = ph.dims
    d = dose.reshape(nz, ny, nx)
    i, j, k = centre
    return {"x": d[k, j, :], "y": d[k, :, i], "z": d[:, j, i]}


def dvh(dose, mask, bins):
    v = dose[mask]
    return np.array([(v >= b).mean() for b in bins])


def latest_runs(results):
    best = {}
    timing = os.path.join(results, "timing.csv")
    if os.path.exists(timing):
        for r in csv.DictReader(open(timing)):
            if r.get("ok", "True") != "True":
                continue
            if r["code"] not in best or int(r["threads"]) >= int(best[r["code"]]["threads"]):
                best[r["code"]] = r
    return {k: v["folder"] for k, v in best.items()}, best


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", required=True)
    ap.add_argument("--inputs", default="inputs")
    ap.add_argument("--results", default="results")
    ap.add_argument("--runs", help="code=folder,... (default: the runs with most threads in timing.csv)")
    a = ap.parse_args()
    inputs = os.path.join(a.inputs, a.case)
    results = os.path.join(a.results, a.case)
    info = json.load(open(os.path.join(inputs, "case.json")))
    ph = Phantom(os.path.join(a.inputs, "phantom"), info["phantom"])
    vol_kg = ph.spacing[0] * ph.spacing[1] * ph.spacing[2] * 1e-3
    mass = ph.density.astype(np.float64) * vol_kg
    masks = organ_masks(ph)

    folders, timing = latest_runs(results)
    if a.runs:
        folders.update(dict(kv.split("=", 1) for kv in a.runs.split(",")))
    readers = {
        "guaraci": lambda p: guaraci(p, ph, mass),
        "gate": lambda p: gate(p, ph, mass),
        "egsnrc": lambda p: egsnrc(p, ph, mass),
        "fluka": lambda p: fluka(p, ph, mass, info["fluka_particles_per_decay"]),
    }
    res = {}
    for code in ("guaraci", "gate", "egsnrc", "fluka"):
        if code in folders and os.path.isdir(folders[code]):
            r = readers[code](folders[code])
            if r:
                res[code] = r
                print(f"{code}: {folders[code]}")
    if "guaraci" not in res:
        raise SystemExit("no Guaraci results: run run_all.py first")

    doses = {c: organ_doses(r, masks, mass) for c, r in res.items()}
    others = [c for c in res if c != "guaraci"]
    print(f"\n{info['nuclide']} {info['source']}, {info['phantom']}: organ dose (Gy per decay)")
    print(f"{'organ':<14}" + "".join(f"{c:>24}" for c in res) + "".join(f"{'G/' + c:>12}" for c in others))
    rows = []
    for organ in ORGANS:
        if organ not in doses["guaraci"]:
            continue
        g = doses["guaraci"][organ][0]
        line = f"{organ:<14}"
        for c in res:
            d, rel = doses[c].get(organ, (float("nan"), float("nan")))
            line += f"{d:>14.4e} ± {100 * rel:5.2f} %"
            rows.append({"organ": organ, "code": c, "dose_Gy_per_decay": d, "rel_uncertainty": rel,
                         "ratio_guaraci_to_code": g / d if d > 0 else float("nan")})
        for c in others:
            d = doses[c].get(organ, (float("nan"),))[0]
            line += f"{(g / d - 1) * 100:>+11.2f}%" if d > 0 else f"{'':>12}"
        print(line)
    if info.get("photon_keV"):
        # monoenergetic photons: absorbed fraction in each organ, phi = D m / E
        e_j = info["photon_keV"] * 1e-3 * MEV_J
        print(f"\nAbsorbed fraction (photons of {info['photon_keV']:g} keV in the liver)")
        print(f"{'organ':<14}" + "".join(f"{c:>14}" for c in res) + "".join(f"{'G/' + c:>12}" for c in others))
        for organ, m in masks.items():
            if organ not in doses["guaraci"]:
                continue
            mo = mass[m].sum()
            phi = {c: doses[c].get(organ, (float("nan"),))[0] * mo / e_j for c in res}
            line = f"{organ:<14}" + "".join(f"{phi[c]:>14.5e}" for c in res)
            line += "".join(f"{(phi['guaraci'] / phi[c] - 1) * 100:>+11.2f}%" if phi[c] > 0 else f"{'':>12}"
                            for c in others)
            print(line)
    with open(os.path.join(results, "comparison.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    if timing:
        print("\nSpeed (decays per second, wall clock):")
        for code, r in sorted(timing.items()):
            print(f"  {code:<8} {float(r['histories_per_s']):>12.4g}   ({r['threads']} threads/processes)")

    if info["case"] == "i131_thyroid":
        centre = tuple(info["thyroid_centroid"])
    else:
        centre = tuple(info["liver_centroid"])
    profs = {c: profiles(r["dose"], ph, centre) for c, r in res.items()}
    gmax = max(res["guaraci"]["dose"][masks["liver"] | masks["kidneys"]].max(), 1e-30)
    bins = np.linspace(0, gmax, 200)
    dvhs = {c: {o: dvh(r["dose"], masks[o], bins) for o in ("liver", "kidneys")} for c, r in res.items()}
    print(f"\nWrote {os.path.join(results, 'comparison.csv')}")
    plot(results, info, ph, doses, profs, bins, dvhs, centre)


def plot(results, info, ph, doses, profs, bins, dvhs, centre):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed: no comparison.png (pip install matplotlib)")
        return
    colours = {"guaraci": "#0b6e4f", "gate": "#c8553d", "egsnrc": "#2d7dd2", "fluka": "#8f2d56"}
    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    # organ doses relative to Guaraci
    organs = [o for o in ORGANS if o in doses["guaraci"]]
    xs = np.arange(len(organs))
    others = [c for c in doses if c != "guaraci"]
    for n, c in enumerate(others):
        r = [doses[c][o][0] / doses["guaraci"][o][0] if o in doses[c] else np.nan for o in organs]
        e = [doses[c][o][1] * doses[c][o][0] / doses["guaraci"][o][0] if o in doses[c] else np.nan for o in organs]
        ax[0, 0].errorbar(xs + 0.12 * (n - 1), r, yerr=e, fmt="o", color=colours[c], label=c.upper() if c != "egsnrc" else "EGSnrc")
    ax[0, 0].axhline(1.0, color="k", lw=0.8)
    ax[0, 0].set_xticks(xs, organs, rotation=40, ha="right")
    ax[0, 0].set_ylabel("organ dose / Guaraci")
    ax[0, 0].set_title(f"{info['nuclide']} {info['source']}")
    ax[0, 0].legend()
    # profiles
    for axis, a in (("x", ax[0, 1]), ("z", ax[1, 0])):
        n = ph.dims["xyz".index(axis)]
        s = ph.spacing["xyz".index(axis)]
        pos = (np.arange(n) + 0.5) * s - n * s / 2
        for c, p in profs.items():
            a.semilogy(pos, np.maximum(p[axis], 1e-30), color=colours[c], lw=1, label=c)
        a.set_xlabel(f"{axis} (cm), through voxel {centre}")
        a.set_ylabel("dose (Gy per decay)")
        a.legend()
    # DVH
    for c, d in dvhs.items():
        for o, style in (("liver", "-"), ("kidneys", "--")):
            ax[1, 1].plot(bins, d[o], style, color=colours[c], label=f"{c} {o}")
    ax[1, 1].set_xlabel("dose (Gy per decay)")
    ax[1, 1].set_ylabel("volume fraction")
    ax[1, 1].legend(fontsize=8)
    fig.tight_layout()
    out = os.path.join(results, "comparison.png")
    fig.savefig(out, dpi=130)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
