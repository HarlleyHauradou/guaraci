#!/usr/bin/env python3
"""Run the voxel phantom benchmark with every code on this machine and time each run.

    python3 run_all.py --case lu177_organs
    python3 run_all.py --case lu177_organs --codes guaraci,gate --threads 16 --histories 1e6

For each code and each thread count:

- Guaraci and GATE 10 run with that many threads;
- EGSnrc (egs_app) and FLUKA run that many independent processes, each with
  its own random seed and 1/N of the histories (they are single-threaded);
- the wall-clock time from start to the end of the last process is measured
  the same way for every code (compilation of the FLUKA source routine is not
  included).

Writes results/<case>/machine.txt, results/<case>/timing.csv and one folder
per run, e.g. results/lu177_organs/gate_t16/. Then run compare.py.

Needs: `guaraci` in the PATH (or --guaraci); the Python of the opengate
environment (--gate-python); EGSnrc with EGS_HOME set and egs_app compiled;
FLUKA 4 with FLUPRO set.
"""

import argparse
import csv
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "vial_i131"))
from run_all import machine_info, run_parallel  # noqa: E402  (same machine report and timing)


def histories_of(inputs):
    m = re.search(r"^histories = (\S+)", open(os.path.join(inputs, "phantom.gci")).read(), re.M)
    return int(float(m.group(1)))


def guaraci(a, n, threads, out):
    os.makedirs(out, exist_ok=True)
    cmd = [a.guaraci, "run", os.path.join(a.inputs, "phantom.gci"), "-o", out, "--threads", str(threads),
           "--histories", str(n)]
    return run_parallel([(cmd, None, os.environ.copy(), os.path.join(out, "run.log"))])


def gate(a, n, threads, out):
    os.makedirs(out, exist_ok=True)
    env = dict(os.environ, GATE_THREADS=str(threads), GATE_OUTPUT=os.path.abspath(out), GATE_HISTORIES=str(n))
    cmd = [a.gate_python, os.path.join(a.inputs, "gate10_phantom.py")]
    return run_parallel([(cmd, None, env, os.path.join(out, "run.log"))])


def find_egs_app():
    """egs_app in the PATH, else in $EGS_HOME/bin/*/ or $HEN_HOUSE/bin/*/."""
    hit = shutil.which("egs_app")
    if hit:
        return hit
    for root in (os.environ.get("EGS_HOME"), os.environ.get("HEN_HOUSE")):
        if root:
            for p in sorted(glob.glob(os.path.join(root, "bin", "*", "egs_app"))):
                if os.access(p, os.X_OK):
                    return p
    return None


def egsnrc(a, n, procs, out):
    home = os.environ.get("EGS_HOME")
    if not home:
        print("    EGS_HOME is not set: skipping EGSnrc")
        return None, False
    exe = find_egs_app()
    if not exe:
        print("    egs_app is not compiled: skipping EGSnrc. Compile it once with")
        print("      cp -r $HEN_HOUSE/user_codes/egs_app $EGS_HOME/ && cd $EGS_HOME/egs_app && make")
        return None, False
    work = os.path.join(home, "egs_app")
    os.makedirs(work, exist_ok=True)
    os.makedirs(out, exist_ok=True)
    text = open(os.path.join(a.inputs, "egsnrc_phantom.egsinp")).read()
    tag = f"{a.case}_{os.path.basename(os.path.abspath(out))}"
    # ncase counts emitted particles: scale it so that EGSnrc simulates about
    # as many decays as the other codes (emissions per decay of the library)
    per_decay = json.load(open(os.path.join(a.inputs, "case.json"))).get("fluka_particles_per_decay", 1.0)
    jobs = []
    for k in range(procs):
        name = f"guaraci_phantom_{tag}_{k}"
        t = re.sub(r"ncase = \S+", f"ncase = {max(100, round(n * per_decay / procs))}", text)
        t = re.sub(r"initial seeds = .*", f"initial seeds = {33 + k} {97 + 13 * k}", t)
        # egs_dose_scoring writes <object name>.3ddose in the egs_app folder:
        # one name per process, or they overwrite each other
        t = re.sub(r"name = dose\n", f"name = {name}\n", t)
        with open(os.path.join(work, name + ".egsinp"), "w") as f:
            f.write(t)
        jobs.append(([exe, "-i", name], work, os.environ.copy(), os.path.join(out, f"run_{k}.log")))
    wall, ok = run_parallel(jobs)
    decays = 0
    for k in range(procs):
        name = f"guaraci_phantom_{tag}_{k}"
        for src in glob.glob(os.path.join(work, name + "*")):
            if src.endswith((".3ddose", ".egslog", ".egsinp", ".egsdat", ".mederr")):
                shutil.move(src, os.path.join(out, os.path.basename(src)))
        # ncase counts emitted particles; the decays are the source "fluence"
        # (a monoenergetic source has no such line: one particle per history)
        m = re.search(r"fluence = (\S+)", open(os.path.join(out, f"run_{k}.log")).read())
        decays += float(m.group(1)) if m else max(100, round(n * per_decay / procs))
    if decays:
        print(f"    {decays:.4g} decays (EGSnrc counts emitted particles as histories)")
        a.decays = decays
    return wall, ok


def fluka_build(a):
    """Compile the source routine and link a FLUKA executable (not timed)."""
    flupro = os.environ.get("FLUPRO")
    if a.fluka_exe:
        return os.path.abspath(a.fluka_exe)
    if not flupro:
        print("    FLUPRO is not set: skipping FLUKA")
        return None
    build = os.path.abspath(os.path.join(a.results, "fluka_build"))
    os.makedirs(build, exist_ok=True)
    shutil.copy(os.path.join(a.inputs, "source.f"), build)
    tool = lambda t: next((p for p in (os.path.join(flupro, "bin", t), os.path.join(flupro, "flutil", t))
                           if os.path.exists(p)), t)
    for cmd in ([tool("fff"), "source.f"], [tool("lfluka"), "-m", "fluka", "-o", "flukaphantom", "source.o"]):
        p = subprocess.run(cmd, cwd=build, capture_output=True, text=True)
        if p.returncode != 0:
            print(f"    FLUKA build failed: {' '.join(cmd)}\n{p.stdout}{p.stderr}")
            return None
    return os.path.join(build, "flukaphantom")


def fluka(a, n, procs, out, exe):
    flupro = os.environ.get("FLUPRO")
    if exe is None or not flupro:
        return None, False
    rfluka = next((p for p in (os.path.join(flupro, "bin", "rfluka"), os.path.join(flupro, "flutil", "rfluka"))
                   if os.path.exists(p)), "rfluka")
    text = open(os.path.join(a.inputs, "fluka_phantom.inp")).read()
    phantom = os.path.abspath(os.path.join(a.inputs, "..", "phantom", "phantom.vxl"))
    # each FLUKA primary is one emission: n decays are n x emissions per decay
    per_decay = json.load(open(os.path.join(a.inputs, "case.json"))).get("fluka_particles_per_decay", 1.0)
    primaries = n * per_decay
    jobs = []
    for k in range(procs):
        d = os.path.abspath(os.path.join(out, f"run_{k}"))
        os.makedirs(d, exist_ok=True)
        # the voxel file of the VOXELS card is read from the running folder
        # (rfluka links its files into its temporary folder)
        link = os.path.join(d, "phantom.vxl")
        if not os.path.exists(link):
            os.symlink(phantom, link)
        t = re.sub(r"^RANDOMIZ .*$", f"RANDOMIZ  {1.0:>10}{float(k + 1):>10}", text, flags=re.M)
        t = re.sub(r"^START .*$", f"START     {float(max(1, round(primaries / procs))):>10}", t, flags=re.M)
        with open(os.path.join(d, "fluka_phantom.inp"), "w") as f:
            f.write(t)
        jobs.append(([rfluka, "-e", exe, "-N0", "-M1", "fluka_phantom"], d, os.environ.copy(),
                     os.path.join(d, "run.log")))
    return run_parallel(jobs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", required=True, help="a case of make_inputs.py, e.g. lu177_organs")
    ap.add_argument("--inputs", default="inputs")
    ap.add_argument("--results", default="results")
    ap.add_argument("--codes", default="guaraci,gate,egsnrc,fluka")
    ap.add_argument("--threads", default=f"{os.cpu_count()}", help="thread / process counts, e.g. 1,16")
    ap.add_argument("--histories", type=float, help="decays of every run (default: those of the inputs)")
    ap.add_argument("--guaraci", default=os.environ.get("GUARACI", "guaraci"))
    ap.add_argument("--gate-python", default=sys.executable, help="Python of the opengate environment")
    ap.add_argument("--fluka-exe", help="an already linked FLUKA executable with source.f")
    ap.add_argument("--skip-done", action="store_true",
                    help="do not run again a code and thread count that already ran successfully")
    a = ap.parse_args()
    a.inputs = os.path.abspath(os.path.join(a.inputs, a.case))
    a.results = os.path.abspath(os.path.join(a.results, a.case))

    n = int(a.histories) if a.histories else histories_of(a.inputs)
    codes = [c.strip() for c in a.codes.split(",") if c.strip()]
    counts = [int(t) for t in a.threads.split(",")]
    os.makedirs(a.results, exist_ok=True)
    a.name = "phantom"
    info = machine_info(a)
    with open(os.path.join(a.results, "machine.txt"), "w") as f:
        f.write(info)
    print(info)

    timing_path = os.path.join(a.results, "timing.csv")
    new = not os.path.exists(timing_path)
    done = set()
    if not new:
        done = {(r["code"], int(r["threads"])) for r in csv.DictReader(open(timing_path)) if r.get("ok") == "True"}
    exe = fluka_build(a) if "fluka" in codes else None
    with open(timing_path, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["code", "threads", "histories", "wall_s", "histories_per_s", "folder", "ok"])
        for code in codes:
            for t in counts:
                out = os.path.join(a.results, f"{code}_t{t}")
                if a.skip_done and (code, t) in done:
                    print(f"{code}: already done with {t} thread(s)/process(es), skipped (--skip-done)")
                    continue
                print(f"{code}: {n:.3g} decays, {t} thread(s)/process(es) -> {out}")
                runner = {"guaraci": guaraci, "gate": gate, "egsnrc": egsnrc}.get(code)
                try:
                    if code == "fluka":
                        wall, ok = fluka(a, n, t, out, exe)
                    elif runner:
                        wall, ok = runner(a, n, t, out)
                    else:
                        print(f"    unknown code `{code}` (guaraci, gate, egsnrc, fluka)")
                        continue
                except FileNotFoundError as e:
                    # a program of this code is missing: go on with the others
                    print(f"    {code}: {e.strerror}: {e.filename}; skipped")
                    continue
                if wall is None:
                    continue
                decays = getattr(a, "decays", None) or n
                a.decays = None
                if ok:
                    print(f"    {wall:.1f} s, {decays / wall:.4g} decays/s")
                w.writerow([code, t, int(decays), f"{wall:.3f}", f"{decays / wall:.6g}", out, ok])
                f.flush()
    print(f"\nTimes in {timing_path}. Compare: python3 compare.py --case {a.case}")


if __name__ == "__main__":
    main()
