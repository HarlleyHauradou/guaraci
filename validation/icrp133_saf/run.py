#!/usr/bin/env python3
"""Run Guaraci for the specific absorbed fractions of ICRP Publication 133.

One run per (phantom, particle, source organ, energy): a uniform
monoenergetic source in the organ of the ICRP 110 phantom and an
`organ_dose` probe with `quantity = saf` on every target organ.

    python3 run.py                      # all runs, 5e5 histories each
    python3 run.py --histories 1e5 --phantoms icrp110_male

Writes results/<phantom>/<particle>_<source>_<keV>keV/saf.csv. Runs whose
saf.csv exists are skipped (delete results/ to run them again). Then run
compare.py with the annex of the publication.
"""
import argparse
import os
import subprocess
import time

# Guaraci organ key: ICRP 133 region acronym (source and target).
ORGANS = {
    "liver": "Liver",
    "kidneys": "Kidneys",
    "spleen": "Spleen",
    "pancreas": "Pancreas",
    "thyroid": "Thyroid",
    "brain": "Brain",
}
# targets only
TARGETS = dict(ORGANS, heart_wall="Ht-wall")

PHOTON_MEV = [0.01, 0.03, 0.05, 0.08, 0.1, 0.3, 1.0, 4.0]
ELECTRON_MEV = [0.1, 1.0]
# electron cross-fire at high energy: kidneys <- liver
EXTRA = [("electron", "liver", 4.0)]


def runs():
    for src in ORGANS:
        for e in PHOTON_MEV:
            yield "photon", src, e
        for e in ELECTRON_MEV:
            yield "electron", src, e
    yield from EXTRA


def gci(phantom, particle, source, energy, histories, seed):
    targets = ", ".join(TARGETS)
    return f"""# ICRP Publication 133: {particle}s of {energy} MeV in the {source} of {phantom}
[run]
histories = {histories:.0f}
seed = {seed}

[world]
material = Air
size = [80, 50, 200] cm

[volume body]
shape = phantom
phantom = {phantom}

[source]
particle = {particle}
energy = {energy} MeV
in = {source}

[probe saf]
type = organ_dose
in = body
quantity = saf
organs = [{targets}]
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--guaraci", default="guaraci")
    ap.add_argument("--histories", type=float, default=5e5)
    ap.add_argument("--phantoms", default="icrp110_male,icrp110_female")
    ap.add_argument("--results", default="results")
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    todo = [(ph, *r) for ph in a.phantoms.split(",") for r in runs()]
    t0 = time.time()
    for i, (ph, particle, src, e) in enumerate(todo, 1):
        d = os.path.abspath(os.path.join(a.results, ph, f"{particle}_{src}_{e * 1e3:g}keV"))
        if os.path.exists(os.path.join(d, "saf.csv")):
            continue
        os.makedirs(d, exist_ok=True)
        path = os.path.join(d, "input.gci")
        with open(path, "w") as f:
            f.write(gci(ph, particle, src, e, a.histories, a.seed))
        t = time.time()
        with open(os.path.join(d, "run.log"), "w") as log:
            r = subprocess.run([a.guaraci, "run", path, "-o", d], stdout=log, stderr=subprocess.STDOUT)
        status = "ok" if r.returncode == 0 else f"FAILED ({r.returncode}, see {d}/run.log)"
        print(f"[{i}/{len(todo)}] {ph} {particle} {e:g} MeV in {src}: {time.time() - t:.1f} s {status}", flush=True)
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
