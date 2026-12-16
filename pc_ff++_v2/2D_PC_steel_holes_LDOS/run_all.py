#!/usr/bin/env python3
"""run_all.py -- runs every FreeFem++ job of the LDOS study (in parallel), then analyze.py and the report.

    python3 run_all.py                 # everything that is missing (results are reused: resumable)
    python3 run_all.py --groups prod2d forced dense      # only some groups
    python3 run_all.py --quick         # small grids: a smoke test of the FreeFem++ jobs (~15 min on 4 cores)
    python3 run_all.py --analyze-only  # figures, tables and checks from existing results
    python3 run_all.py --report        # also compile report/report.pdf
Options: -j N parallel FreeFem++ processes (default 4); --freefem PATH (or env FREEFEM); --force (rerun).

Job groups (outputs in results/<group>/, logs in logs/):
  prod2d  eigenmode route, crystal (64x64 half zone, maps) and plain cell (32x32)          ~45 min CPU
  forced  oscillating point force / force dipole (frequency domain), 16x16 half zone,
          6 frequencies x 2 damping values, + the eigenmode route on the same grid            ~30 min CPU
  dense   coarse-mesh export for the exact identity test (check_dense.py)                  ~5 s
  mesh    eigenmode route on 3 meshes (32x32), mesh convergence of F                        ~30 min CPU
  wedge   irreducible-wedge sampling (demonstration that it is wrong for a projected LDOS)   ~3 min CPU
  3d      k_z slices (26 x 32x32 crystal, 26 x 16x16 plain) for a point emitter in 3D       ~3 h CPU
  cbs     complex band structure (adapted book script) at in-gap frequencies, Gamma-X and Gamma-M  ~3 min
  finite  8 rows of holes in steel with PML, 64 ky values, 5 frequencies, + homogeneous strip ~2.5 h CPU
"""
import argparse, os, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
LOGS = os.path.join(HERE, "logs")

KZ3D = [round(0.025 + 0.05 * i, 4) for i in range(26)]      # kz a / 2pi, midpoint grid on (0, 1.3)


def jobs_for(group, quick):
    J = []
    nk64, nk32, nk16 = (16, 8, 8) if quick else (64, 32, 16)
    if group == "prod2d":
        for p in range(4):
            J.append((f"prod2d_crystal_p{p}", ["ldos_eigen.edp", "-nk", nk64, "-zone", "half", "-kz", 0, "-nev", 16,
                      "-famax", 4600, "-sites", "sites_cell.txt", "-tag", "crystal", "-maps", 1, "-mapn", 81,
                      "-binw", 50, "-mapmax", 3600, "-ops", "ops_maps.txt", "-part", p, "-nparts", 4],
                      f"eiginfo_crystal_p{p}.dat"))
            J.append((f"prod2d_plain_p{p}", ["ldos_eigen.edp", "-nk", nk32, "-zone", "half", "-kz", 0, "-nev", 24,
                      "-famax", 4600, "-sites", "sites_cell.txt", "-tag", "plain", "-plain", 1, "-maps", 1,
                      "-mapn", 41, "-binw", 50, "-mapmax", 3600, "-ops", "ops_maps.txt", "-part", p, "-nparts", 4],
                      f"eiginfo_plain_p{p}.dat"))
    elif group == "forced":
        for p in range(4):
            J.append((f"forced_crystal_p{p}", ["ldos_forced.edp", "-nk", nk16, "-zone", "half", "-kz", 0,
                      "-freqs", "freqs_forced.txt", "-eps", 20, "-sites", "sites_forced.txt", "-ops", "ops_maps.txt",
                      "-tag", "crystal", "-deltas", "0.08,0.04,0.02,0.01", "-part", p, "-nparts", 4],
                      f"forced_crystal_p{p}.dat"))
        for p in range(2):
            J.append((f"forced_eig_p{p}", ["ldos_eigen.edp", "-nk", nk16, "-zone", "half", "-kz", 0, "-nev", 40,
                      "-famax", 1e9, "-sites", "sites_forced.txt", "-tag", "eig", "-part", p, "-nparts", 2],
                      f"eiginfo_eig_p{p}.dat"))
    elif group == "dense":
        J.append(("dense", ["export_dense.edp"], "dense_g.txt"))
    elif group == "mesh":
        for nnb, nni in ((14, 100), (20, 144), (28, 200)):
            for p in range(2):
                J.append((f"mesh_{nnb}_p{p}", ["ldos_eigen.edp", "-nk", nk32, "-zone", "half", "-kz", 0, "-nev", 16,
                          "-famax", 4600, "-sites", "sites_cell.txt", "-tag", f"m{nnb}", "-nnb", nnb, "-nni", nni,
                          "-part", p, "-nparts", 2], f"eiginfo_m{nnb}_p{p}.dat"))
    elif group == "wedge":
        J.append(("wedge", ["ldos_eigen.edp", "-nk", nk32, "-zone", "wedge", "-kz", 0, "-nev", 16, "-famax", 4600,
                  "-sites", "sites_cell.txt", "-tag", "wedge"], "eiginfo_wedge_p0.dat"))
    elif group == "3d":
        kzs = KZ3D[::4] if quick else KZ3D
        for kz in kzs:
            J.append((f"3d_c_kz{kz:.3f}", ["ldos_eigen.edp", "-nk", 16 if quick else 32, "-zone", "half", "-kz", kz,
                      "-nev", 16, "-famax", 4200, "-sites", "sites_3d.txt", "-tag", f"c_kz{kz:.3f}", "-nnb", 16, "-nni", 96],
                      f"eiginfo_c_kz{kz:.3f}_p0.dat"))
            J.append((f"3d_p_kz{kz:.3f}", ["ldos_eigen.edp", "-nk", 8 if quick else 16, "-zone", "half", "-kz", kz,
                      "-nev", 24, "-famax", 4200, "-sites", "sites_3d.txt", "-tag", f"p_kz{kz:.3f}", "-plain", 1,
                      "-nnb", 16], f"eiginfo_p_kz{kz:.3f}_p0.dat"))
    elif group == "cbs":
        J.append(("cbs_X", ["cbs_steel.edp", "-fas", "1750,2000,2070,2140,2300", "-psi", 0, "-cbsout", "results/cbs/cbs_X.dat"], "cbs_X.dat"))
        J.append(("cbs_M", ["cbs_steel.edp", "-fas", "2000,2070,2140", "-psi", 45, "-cbsout", "results/cbs/cbs_M.dat"], "cbs_M.dat"))
    elif group == "finite":
        nky = 8 if quick else 64
        for p in range(4):
            J.append((f"finite_p{p}", ["ldos_finite.edp", "-ncell", 8, "-lb", 3, "-lpml", 2, "-nnbs", 16, "-nnis", 72,
                      "-nky", nky, "-freqs", "freqs_finite.txt", "-epsrel", 0.005, "-sites", "sites_finite.txt",
                      "-ops", "ops_finite.txt", "-tag", "strip8", "-part", p, "-nparts", 4], f"finite_strip8_p{p}.dat"))
        for p in range(2):
            J.append((f"finite_hom_p{p}", ["ldos_finite.edp", "-ncell", 8, "-lb", 3, "-lpml", 2, "-nnbs", 16, "-nky", nky,
                      "-freqs", "freqs_finite_hom.txt", "-epsrel", 0.005, "-sites", "sites_finite_hom.txt",
                      "-ops", "ops_finite.txt", "-tag", "hom", "-noholes", 1, "-part", p, "-nparts", 2],
                      f"finite_hom_p{p}.dat"))
    return J


def run(groups, nproc, freefem, force, quick):
    os.makedirs(LOGS, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    todo = []
    for g in groups:
        out = os.path.join(RES, g + ("_quick" if quick else ""))
        os.makedirs(out, exist_ok=True)
        for name, args, marker in jobs_for(g, quick):
            done = os.path.join(out, marker)
            if not force and os.path.exists(done) and os.path.getsize(done) > 0 and _finished(name):
                continue
            cmd = [freefem, "-nw"] + [str(a) for a in args] + ["-out", out]
            todo.append((name, cmd))
    print(f"{len(todo)} FreeFem++ jobs to run with {nproc} processes")
    t0 = time.time()

    def one(name, cmd):
        log = os.path.join(LOGS, name + ".log")
        with open(log, "w") as fh:
            r = subprocess.run(cmd, cwd=HERE, stdout=fh, stderr=subprocess.STDOUT, env=env)
        ok = r.returncode == 0 and "Exec error" not in open(log).read()
        with open(log, "a") as fh:
            fh.write(f"\n### exit {r.returncode} ok {ok}\n")
        return name, ok
    fails = []
    with ThreadPoolExecutor(max_workers=nproc) as ex:
        futs = [ex.submit(one, n, c) for n, c in todo]
        for k, f in enumerate(as_completed(futs)):
            name, ok = f.result()
            print(f"  [{k + 1}/{len(todo)}] {name}: {'ok' if ok else 'FAILED (see logs/' + name + '.log)'}"
                  f"  ({time.time() - t0:.0f} s)", flush=True)
            if not ok:
                fails.append(name)
    return fails


def _finished(name):
    log = os.path.join(LOGS, name + ".log")
    return os.path.exists(log) and "### exit 0 ok True" in open(log).read()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--groups", nargs="*", default=["prod2d", "forced", "dense", "mesh", "wedge", "cbs", "3d", "finite"])
    ap.add_argument("-j", type=int, default=4)
    ap.add_argument("--freefem", default=os.environ.get("FREEFEM", shutil.which("FreeFem++") or "FreeFem++"))
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--analyze-only", action="store_true")
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    subprocess.run([sys.executable, "make_inputs.py"], cwd=HERE, check=True)
    if not a.analyze_only:
        fails = run(a.groups, a.j, a.freefem, a.force, a.quick)
        if fails:
            print("FAILED jobs:", fails)
    if a.quick:
        print("quick mode: results in results/*_quick (analysis uses the full-size results only)")
        return
    subprocess.run([sys.executable, "analyze.py"] + ["all"], cwd=HERE)
    if a.report:
        subprocess.run([sys.executable, os.path.join("report", "make_report.py")], cwd=HERE)


if __name__ == "__main__":
    main()
