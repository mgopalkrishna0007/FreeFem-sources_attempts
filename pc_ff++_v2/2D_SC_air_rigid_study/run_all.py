#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
run_all.py -- one command for the whole 2D sonic-crystal band-gap study.

Design (book: V. Laude, "Phononic Crystals", Sec. 4.2.1, Fig. 4.8):
    square lattice of RIGID cylinders in AIR, d/a = 0.85, complete band gap
    between bands 1 and 2 (Miyashita's experiment: acrylic rods, a = 24 mm).

What it does
    1. finds FreeFem++ (PATH, $FREEFEM, or --freefem /path/to/FreeFem++)
    2. runs the FreeFem++ scripts of this folder (in parallel by default):
         band_structure.edp  band diagram, Bloch modes, residuals, long-wave check
         convergence.edp     mesh-convergence study (P1/P2, cylinder vs bulk)
         empty_lattice.edp   code verification against an exact solution
         transmission.edp    transmission through 8 rows (independent check)
         gap_map.edp         complete band gaps versus d/a
    3. opens ONE window with a tab per figure (summary, model & mesh, band
       structure, Bloch modes, verification, cross-checks); PNG copies are saved
       in results/figures and the checklist in results/summary.txt.

Usage
    python3 run_all.py                 # full study (~25 s on 4 cores, ~70 s serial)
    python3 run_all.py --quick         # faster, coarser check
    python3 run_all.py --serial        # one FreeFem++ process at a time
    python3 run_all.py --plot-only     # re-plot existing results
    python3 run_all.py --no-show       # compute + save figures, no window
    python3 run_all.py --freefem "C:/Program Files/FreeFem++/FreeFem++.exe"
Requirements: FreeFem++ (>= 4.6, with ARPACK), Python 3 with numpy and matplotlib
(tkinter for the tabbed window).
"""

import argparse
import glob
import os
import shutil
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")

# (name, script, description, extra args in quick mode)
SCRIPTS = [
    ("band_structure", "band_structure.edp", "band structure M-G-X-M, Bloch modes, residuals, long-wave check",
     ["-nk", "8"]),
    ("transmission", "transmission.edp", "transmission through 8 rows (independent cross-check)",
     ["-nf", "60"]),
    ("gap_map", "gap_map.edp", "complete band gaps versus d/a", ["-quick", "1"]),
    ("empty_lattice", "empty_lattice.edp", "code verification vs exact empty-lattice bands", ["-quick", "1"]),
    ("convergence", "convergence.edp", "mesh-convergence study (P1/P2, cylinder vs bulk refinement)",
     ["-quick", "1"]),
]
EXPECTED = {
    "band_structure": ["bands.dat", "mesh.msh", "mesh_info.txt", "modes_X.dat", "modes_M.dat", "longwave.dat"],
    "convergence": ["convergence.dat"],
    "empty_lattice": ["empty_lattice.dat"],
    "transmission": ["transmission.dat", "transmission_fields.dat"],
    "gap_map": ["gap_map.dat"],
}


def find_freefem(user=None):
    if user:                                   # an explicit path is used as given, or rejected
        user = os.path.expanduser(user)
        if os.path.isfile(user) and os.access(user, os.X_OK):
            return user
        found = shutil.which(user)
        if found:
            return found
        print(" --freefem: '%s' is not an executable file" % user)
        return None
    cands = []
    for env in ("FREEFEM", "FREEFEM_EXE", "FREEFEMPP"):
        if os.environ.get(env):
            cands.append(os.environ[env])
    for name in ("FreeFem++", "FreeFem++-nw", "freefem++", "FreeFem++.exe", "FreeFem++-nw.exe"):
        p = shutil.which(name)
        if p:
            cands.append(p)
    cands += ["/usr/local/bin/FreeFem++", "/usr/bin/FreeFem++", "/opt/freefem/bin/FreeFem++",
              "/usr/local/ff++/bin/FreeFem++"]
    cands += sorted(glob.glob("/Applications/FreeFem++.app/Contents/ff-*/bin/FreeFem++"), reverse=True)
    for root in (os.environ.get("ProgramFiles", r"C:\Program Files"),
                 os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)")):
        cands += sorted(glob.glob(os.path.join(root, "FreeFem++*", "FreeFem++.exe")), reverse=True)
    for c in cands:
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    return None


def child_env():
    env = dict(os.environ)
    # small sparse problems: threaded BLAS only adds overhead (and oversubscribes in parallel runs)
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env.setdefault(k, "1")
    return env


def run_script(ff, name, script, extra, logdir, lock):
    log = os.path.join(logdir, name + ".log")
    cmd = [ff, "-nw", "-ne", script, "-out", "results"] + extra
    t0 = time.time()
    with open(log, "w") as fh:
        fh.write("command: %s\n\n" % " ".join(cmd))
        fh.flush()
        try:
            rc = subprocess.call(cmd, cwd=HERE, stdout=fh, stderr=subprocess.STDOUT, env=child_env())
        except OSError as exc:
            fh.write("could not start FreeFem++: %s\n" % exc)
            rc = -1
    dt = time.time() - t0
    # every expected output must exist AND have been written by this run (no stale files)
    missing = [f for f in EXPECTED.get(name, [])
               if not os.path.isfile(os.path.join(RESULTS, f))
               or os.path.getmtime(os.path.join(RESULTS, f)) < t0 - 2.0]
    ok = rc == 0 and not missing
    with lock:
        print("   %-15s %s  (%5.1f s)%s" % (name, "done  " if ok else "FAILED", dt,
                                           "" if ok else "  -> see results/logs/%s.log" % name))
        if not ok:
            try:
                with open(log) as fh:
                    tail = fh.read().splitlines()[-12:]
                print("      " + "\n      ".join(tail))
            except OSError:
                pass
        sys.stdout.flush()
    return name, ok, dt


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--freefem", help="path to the FreeFem++ executable")
    ap.add_argument("--quick", action="store_true", help="coarser, faster study (for a smoke test)")
    ap.add_argument("--serial", action="store_true", help="run the FreeFem++ scripts one after another")
    ap.add_argument("--jobs", type=int, default=0, help="number of parallel FreeFem++ processes")
    ap.add_argument("--only", default="", help="comma-separated subset, e.g. band_structure,convergence")
    ap.add_argument("--plot-only", action="store_true", help="skip the computations, plot existing results")
    ap.add_argument("--no-show", action="store_true", help="do not open the result window")
    args = ap.parse_args()

    print("=" * 78)
    print(" 2D sonic crystal band gap: rigid cylinders in air, square lattice, d/a = 0.85")
    print(" (V. Laude, Phononic Crystals, Sec. 4.2.1, Fig. 4.8)")
    print("=" * 78)
    for d in (RESULTS, os.path.join(RESULTS, "logs"), os.path.join(RESULTS, "figures")):
        if not os.path.isdir(d):
            os.makedirs(d)

    try:
        import numpy  # noqa: F401
        import matplotlib  # noqa: F401
    except ImportError as exc:
        print("Missing Python package (%s). Install with:  python3 -m pip install numpy matplotlib" % exc)
        return 1

    timing = {}
    if not args.plot_only:
        ff = find_freefem(args.freefem)
        if ff is None:
            print("FreeFem++ was not found. Install it (https://freefem.org) and make sure 'FreeFem++' is on\n"
                  "the PATH, or pass --freefem /path/to/FreeFem++ (or set the FREEFEM environment variable).")
            return 1
        print(" FreeFem++ : %s" % ff)
        todo = [s for s in SCRIPTS if not args.only or s[0] in args.only.split(",")]
        jobs = 1 if args.serial else (args.jobs or max(1, min(len(todo), os.cpu_count() or 1)))
        print(" running %d FreeFem++ script(s), %d at a time%s:" % (len(todo), jobs, " (quick mode)" if args.quick else ""))
        for name, script, desc, _ in todo:
            print("   - %-15s %s" % (name, desc))
        print(" progress:")
        sys.stdout.flush()
        lock = threading.Lock()
        t_all = time.time()
        results = []
        pending = list(todo)
        running = []

        def worker(item):
            name, script, desc, quick = item
            results.append(run_script(ff, name, script, quick if args.quick else [],
                                      os.path.join(RESULTS, "logs"), lock))
        while pending or running:
            running = [t for t in running if t.is_alive()]
            while pending and len(running) < jobs:
                t = threading.Thread(target=worker, args=(pending.pop(0),))
                t.daemon = True
                t.start()
                running.append(t)
            time.sleep(0.2)
        total = time.time() - t_all
        for name, ok, dt in results:
            timing[name] = dt
        timing["total"] = total
        with open(os.path.join(RESULTS, "timing.txt"), "w") as fh:
            for k, v in timing.items():
                fh.write("%s %.2f\n" % (k, v))
        failed = [r[0] for r in results if not r[1]]
        print(" all computations finished in %.1f s%s" % (total, "" if not failed else
                                                         " -- FAILED: " + ", ".join(failed)))
        if "band_structure" in failed:
            print(" The band structure is required for the plots; see results/logs/band_structure.log")
            return 1

    sys.path.insert(0, HERE)
    import plot_results
    print("-" * 78)
    print(" building figures ...")
    rc = plot_results.main(RESULTS, show=not args.no_show)
    return rc


if __name__ == "__main__":
    sys.exit(main())
