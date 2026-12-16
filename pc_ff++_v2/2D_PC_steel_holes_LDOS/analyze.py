#!/usr/bin/env python3
"""analyze.py -- every number, table, figure and automated check of the LDOS report, computed from the
FreeFem++ outputs in results/ (no FreeFem++ run here).  Writes report/generated/ and results/analysis/.

Sections (each is skipped with a note if its data are missing):
  2d      infinite crystal, in-plane Bloch waves (k_z = 0): LDOS and Purcell factor F at the sites, maps,
          plain-cell and analytic bulk references, k-grid / integrator / symmetry checks
  forced  frequency-domain point force / force dipole (the "oscillating dipole") vs eigenmode route
  dense   exact identity "direct solve = complete mode sum" (check_dense.py)
  mesh    mesh convergence of F
  wedge   whole zone vs irreducible wedge (demonstration of Step 22b)
  3d      point emitter in the z-invariant crystal: k_z-integrated LDOS (linear tetrahedra)
  finite  N rows of holes in bulk steel with PML: LDOS vs depth below the crystal surface
"""
import os, sys, json, glob, subprocess, time
sys.dont_write_bytecode = True
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
import matplotlib.patches as mpatches
import ldos_post as lp

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
GEN = os.path.join(HERE, "report", "generated")
ANA = os.path.join(RES, "analysis")
os.makedirs(GEN, exist_ok=True)
os.makedirs(ANA, exist_ok=True)

# ----------------------------------------------------------------------------- style (validated palette)
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = ("#257de0", "#f47230", "#00b894", "#f2a600",
                                                          "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
SERIES = [BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED]
INK, INK2, GRIDC, AXISC = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
GAPC, GAPC2 = "#d9d9d9", "#efefef"
plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 6.8, "axes.edgecolor": AXISC, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "text.color": INK, "axes.grid": True, "grid.color": GRIDC, "grid.linewidth": 0.5,
    "axes.titleweight": "bold", "legend.frameon": False, "lines.linewidth": 1.4, "savefig.dpi": 200,
    "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
DIVERGE = LinearSegmentedColormap.from_list("bluegrayred", ["#0e3d7e", "#2370cd", "#84b9f3", "#efefef",
                                                            "#f7a5a5", "#ec4647", "#8c1d1e"])

# ----------------------------------------------------------------------------- reference values
GAP_REPORT = {"inplane": (1973.36, 2442.09), "outplane": (1566.96, 2168.04), "complete": (1973.36, 2168.04)}
FA_TOP = 3400.0
WINDOWS = [("A", 300, 800), ("B", 800, 1500), ("C", 1600, 1950), ("D", 1995, 2145),
           ("E", 2200, 2420), ("F", 2470, 3000), ("G", 3000, 3400)]
WIN_DESC = {"A": "low frequency", "B": "below all gaps", "C": "out-of-plane gap only (in-plane modes)",
            "D": "complete gap", "E": "in-plane gap only (out-of-plane modes)", "F": "above both gaps",
            "G": "high frequency"}
MAPWIN = [("B", 800, 1500), ("C", 1600, 1950), ("E", 2200, 2400), ("F", 2500, 3000)]
OPS2D = ["ux", "uy", "uz", "u", "SiV", "SiVx", "SiVy", "SiVavg", "trace"]
SITE_LABEL = {"w45_d0.0025": "near surface, 0.0025a (45°)", "w0_d0.0025": "near surface, 0.0025a (0°)",
              "web": "web centre (0.083a)", "node": "node centre (0.29a)", "w45_d0.1": "0.1a from surface (45°)",
              "w45_d0.01": "near surface, 0.01a (45°)", "w0_d0.01": "near surface, 0.01a (0°)",
              "w22_d0.05": "0.05a from surface (22.5°)"}
MAIN_SITES = ["w45_d0.0025", "w0_d0.0025", "web", "node"]

CHECKS = []
NUM = {}


CURRENT = {"section": None}


def check(group, name, value, criterion, ok, note=""):
    CHECKS.append(dict(group=group, name=name, value=value, criterion=criterion,
                       status="PASS" if ok else "FAIL", note=note, section=CURRENT["section"]))
    print(f"[{'PASS' if ok else 'FAIL'}] {group}: {name}: {value} ({criterion})")


def num(key, val, fmt="{:.3g}"):
    NUM[key] = fmt.format(val) if not isinstance(val, str) else val


def fmt_sci(x, d=1):
    if x == 0 or not np.isfinite(x):
        return f"{x:g}"
    e = int(np.floor(np.log10(abs(x))))
    m = x / 10 ** e
    return f"\\ensuremath{{{m:.{d}f}\\times 10^{{{e}}}}}"


def shade_gaps(ax, which=("complete",), alpha=1.0):
    lo, hi = GAP_REPORT["complete"]
    ax.axvspan(lo, hi, color=GAPC, lw=0, zorder=0)
    if "partial" in which:
        ax.axvspan(GAP_REPORT["outplane"][0], GAP_REPORT["complete"][0], color=GAPC2, lw=0, zorder=0)
        ax.axvspan(GAP_REPORT["complete"][1], GAP_REPORT["inplane"][1], color=GAPC2, lw=0, zorder=0)


def savefig(fig, name):
    fig.savefig(os.path.join(GEN, name + ".pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(ANA, name + ".png"), bbox_inches="tight", dpi=110)
    plt.close(fig)


def window_ratio(fa_c, n, nb, lo, hi):
    m = (fa_c > lo) & (fa_c < hi)
    return n[m].sum() / nb[m].sum() if nb[m].sum() > 0 else np.nan


# ============================================================================= 2D infinite crystal
def analyze_2d():
    d = os.path.join(RES, "prod2d")
    if not glob.glob(os.path.join(d, "eig_crystal_p*.dat")):
        print("2d: no data"); return None
    t0 = time.time()
    C = lp.EigData(d, "crystal")
    P = lp.EigData(d, "plain")
    out = {"nk_crystal": C.nk, "nk_plain": P.nk, "nkpt_crystal": C.nkpt, "nkpt_plain": P.nkpt}
    num("nkC", C.nk, "{:d}"); num("nkP", P.nk, "{:d}"); num("nkptC", C.nkpt, "{:d}"); num("nkptP", P.nkpt, "{:d}")
    num("ndofC", int(C.meta["ndof"]), "{:d}"); num("ndofP", int(P.meta["ndof"]), "{:d}")
    num("nsites", len(C.sites), "{:d}")
    # ---------------------------------------------------------------- solver checks
    for tag, D, top in (("crystal", C, FA_TOP + 300), ("plain", P, FA_TOP + 300)):
        ok, fmin = D.coverage_ok(top)
        check("solver", f"eigenpairs cover f*a <= {top:.0f} m/s ({tag})", f"lowest top mode {fmin:.0f} m/s",
              f"> {top:.0f}", ok)
        rmax = D.info.max_residual.max()
        check("solver", f"eigen-pair residual ({tag})", f"max {rmax:.1e}", "< 1e-6", rmax < 1e-6)
        imax = D.info.max_imag_rel.max()
        check("solver", f"real spectrum, |Im lambda|/|lambda| ({tag})", f"max {imax:.1e}", "< 1e-8", imax < 1e-8)
        num(f"res{tag}", fmt_sci(rmax)); num(f"imag{tag}", fmt_sci(imax))
        num(f"maxclus{tag}", int(D.info.max_cluster.max()), "{:d}")
        num(f"maxovl{tag}", fmt_sci(D.info.max_overlap.max()))
    out["plain_max_overlap_removed"] = float(P.info.max_overlap.max())
    out["crystal_max_overlap_removed"] = float(C.info.max_overlap.max())
    # ---------------------------------------------------------------- frequency bins and bands
    dfa = 5.0
    fa_edges = np.arange(5.0, FA_TOP + dfa / 2, dfa)
    edges = lp.fa2w(fa_edges)
    fa_c = 0.5 * (fa_edges[1:] + fa_edges[:-1])
    wc = lp.fa2w(fa_c)
    nbC = C.nbands_below(FA_TOP + 300)
    nbP = P.nbands_below(FA_TOP + 300)
    TOPW = lp.fa2w(FA_TOP + 20.0)
    EC, _ = C.grid(C.sites[0], "u", nbC, top=TOPW)
    EP, _ = P.grid(P.sites[0], "u", nbP, top=TOPW)
    TC = lp.tri_matrix(EC, edges)
    TP = lp.tri_matrix(EP, edges)
    dosC = TC @ np.ones(EC.size)
    dosP = TP @ np.ones(EP.size)
    dosB = wc * (1 / lp.CL ** 2 + 2 / lp.CT ** 2) / (2 * np.pi)          # per cell (a^2 = 1), per unit omega
    # gap from the k-grid band extrema (all k, all bands)
    allf = np.sort(C.df[C.df.site == 0].fa.values)
    m = (allf > 1800) & (allf < 2600)
    ff = allf[m]
    gi = np.argmax(np.diff(ff))
    gap_grid = (ff[gi], ff[gi + 1])
    out["gap_grid"] = gap_grid
    num("gaplo", gap_grid[0], "{:.1f}"); num("gaphi", gap_grid[1], "{:.1f}")
    ok = abs(gap_grid[0] - GAP_REPORT["complete"][0]) < 15 and abs(gap_grid[1] - GAP_REPORT["complete"][1]) < 5
    check("2D", "complete gap from the LDOS k-grid vs report (1973.36-2168.04 m/s)",
          f"{gap_grid[0]:.1f}-{gap_grid[1]:.1f} m/s", "edges within 15 / 5 m/s (grid never hits Gamma)", ok)
    dgap = dosC[(fa_c > gap_grid[0] + 5) & (fa_c < gap_grid[1] - 5)]
    check("2D", "DOS inside the complete gap (triangle method)", f"max {dgap.max():.1e}", "= 0", dgap.max() == 0.0)
    # ---------------------------------------------------------------- spectra at the sites
    bulk = {op: lp.bulk2d(wc, op) for op in OPS2D}
    spec = {}
    for s in C.sites:
        for op in OPS2D:
            _, W = C.grid(s, op, nbC, top=TOPW)
            spec[(s, op)] = TC @ W.ravel()
    specP = {}
    for s in ("node", "w45_d0.01", "web"):
        for op in OPS2D:
            _, W = P.grid(s, op, nbP, top=TOPW)
            specP[(s, op)] = TP @ W.ravel()
    np.savez_compressed(os.path.join(ANA, "ldos2d.npz"), fa=fa_c, dosC=dosC, dosP=dosP, dosB=dosB,
                        **{f"n__{s}__{op}": v for (s, op), v in spec.items()},
                        **{f"bulk__{op}": v for op, v in bulk.items()},
                        **{f"plain__{s}__{op}": v for (s, op), v in specP.items()})
    # CSV for later use (T1 relaxometry): F(f*a) per site and operator, 2D (k_z = 0)
    import pandas as pd
    cols = {"fa_m_per_s": fa_c}
    for s in C.sites:
        for op in ("u", "ux", "uy", "uz", "SiV", "SiVavg", "trace"):
            cols[f"F_{op}__{s}"] = spec[(s, op)] / bulk[op]
    pd.DataFrame(cols).to_csv(os.path.join(ANA, "F_2d_sites.csv"), index=False, float_format="%.6e")
    # ---------------------------------------------------------------- plain cell vs analytic 2D bulk
    # (wide windows: the folded plane-wave bands of the homogeneous cell cross exactly everywhere, which
    #  limits the linear triangle method on the 32x32 plain-cell grid in narrow windows)
    WIDE = [(800, 1600), (1600, 2400), (2400, 3400)]
    rows = []
    worst = 0.0
    worst_narrow = 0.0
    for op in ("ux", "uy", "uz", "u", "SiV", "SiVavg", "trace"):
        rr = [window_ratio(fa_c, specP[("node", op)], bulk[op], lo, hi) for (lo, hi) in WIDE]
        rn = [window_ratio(fa_c, specP[("node", op)], bulk[op], lo, hi) for (_, lo, hi) in WINDOWS[1:]]
        rows.append((op, rr))
        worst = max(worst, max(abs(np.array(rr) - 1)))
        worst_narrow = max(worst_narrow, max(abs(np.array(rn) - 1)))
    out["plain_vs_analytic_wide"] = {op: rr for op, rr in rows}
    check("2D", "plain (hole-free) cell vs analytic 2D bulk LDOS, 800 m/s windows, 7 operators",
          f"max |ratio-1| = {worst:.3f}", "< 0.02", worst < 0.02,
          note=f"narrow windows B-G: up to {worst_narrow:.3f} (k-sampling of exactly crossing folded bands, 32x32)")
    num("plainworst", worst * 100, "{:.1f}"); num("plainnarrow", worst_narrow * 100, "{:.1f}")
    rpos = max(abs(window_ratio(fa_c, specP[(s, "u")], specP[("node", "u")], 800, 3000) - 1) for s in ("w45_d0.01", "web"))
    check("2D", "plain cell: LDOS independent of position", f"max deviation {rpos:.1e}", "< 1e-2", rpos < 1e-2)
    dosr = window_ratio(fa_c, dosP, dosB, 800, 3400)
    check("2D", "plain-cell DOS vs analytic (800-3400 m/s)", f"ratio {dosr:.4f}", "|ratio-1| < 0.01", abs(dosr - 1) < 0.01)
    # ---------------------------------------------------------------- plane-wave group sums (plain cell)
    # each degenerate group of m plane waves: rho sum|u|^2 = m (normalisation), rho sum|u_z|^2 = number of
    # out-of-plane waves (integer), and the strain sum fixes the number of L waves (integer up to the P2 error)
    gn, gz, gs_ = [], [], []
    for s in ("node", "w45_d0.01"):
        g = P.df[P.df.site == P.site_index(s)].sort_values(["ik", "band"])
        U, Em = lp.mode_arrays(g)
        om = lp.fa2w(g.fa.values)
        uu = np.sum(np.abs(U) ** 2, 1) * lp.RHO
        uz = np.abs(U[:, 2]) ** 2 * lp.RHO
        ee = np.sum(np.abs(Em) ** 2, axis=(1, 2)) * lp.RHO
        ik = g.ik.values
        i, N = 0, len(g)
        while i < N:
            j = i
            while j + 1 < N and ik[j + 1] == ik[i] and abs(om[j + 1] - om[i]) < 1e-3 * om[i]:
                j += 1
            last = (j + 1 == N) or ik[j + 1] != ik[i]
            if not last:
                sl = slice(i, j + 1); m = j - i + 1; w = om[i:j + 1].mean()
                gn.append(abs(uu[sl].sum() - m) / m)
                nz = uz[sl].sum(); gz.append(abs(nz - round(nz)))
                mL = (ee[sl].sum() - m * (w / lp.CT) ** 2 / 2) / ((w / lp.CL) ** 2 - (w / lp.CT) ** 2 / 2)
                mLi = np.clip(round(mL), 0, m)
                pred = mLi * (w / lp.CL) ** 2 + (m - mLi) * (w / lp.CT) ** 2 / 2
                gs_.append(abs(ee[sl].sum() / pred - 1))
            i = j + 1
    check("2D", "plain cell, degenerate plane-wave groups: rho sum|u|^2 = group size; out-of-plane count integer",
          f"max {max(gn):.1e}; {max(gz):.1e}", "< 1e-3", max(gn) < 1e-3 and max(gz) < 1e-3,
          note="requires the Gram-Schmidt step of ldos_eigen.edp (ARPACK vectors in degenerate eigenspaces are not M-orthogonal)")
    check("2D", "plain cell, strain of plane waves |eps|^2 = |q|^2|u|^2 (L) or |q|^2|u|^2/2 (T), group sums",
          f"median {np.median(gs_):.1e}, max {max(gs_):.1e}", "median < 1e-2 (P2 strain error)", np.median(gs_) < 1e-2,
          note="zero-G waves exact; folded waves carry the O(h^2) error of the P2 strain")
    num("pwnorm", fmt_sci(max(gn))); num("pwstrmed", fmt_sci(np.median(gs_))); num("pwstrmax", fmt_sci(max(gs_)))
    # ---------------------------------------------------------------- window tables
    win = {}
    for s in C.sites:
        for op in OPS2D:
            win[(s, op)] = [window_ratio(fa_c, spec[(s, op)], bulk[op], lo, hi) for (_, lo, hi) in WINDOWS]
    out["F_windows"] = {f"{s}|{op}": v for (s, op), v in win.items()}
    codes = {"w45_d0.0025": "surfa", "w0_d0.0025": "surfb", "web": "web", "node": "node", "w45_d0.1": "midA",
             "w45_d0.05": "midB", "w45_d0.01": "surfc"}
    for s, sc in codes.items():
        for op, oc in (("u", "u"), ("SiV", "siv"), ("trace", "tr"), ("uz", "uz")):
            for i, (wn, _, _) in enumerate(WINDOWS):
                v = win[(s, op)][i]
                NUM[f"F{sc}{oc}{wn}"] = "0" if v < 1e-12 else (f"{v:.2g}" if v < 0.1 else f"{v:.2f}" if v < 10 else f"{v:.1f}")
    # ---------------------------------------------------------------- long-wavelength (homogenisation) limit
    # effective constants of the porous steel from the report (Sec. 4.3): C11, C12, C66, C44 (GPa), rho_H
    C11h, C12h, C66h, C44h = 61.71, 9.27, 5.618, 23.65
    th = (np.arange(4096) + 0.5) * 2 * np.pi / 4096
    cth, sth = np.cos(th), np.sin(th)
    G11 = C11h * cth ** 2 + C66h * sth ** 2; G22 = C11h * sth ** 2 + C66h * cth ** 2; G12 = (C12h + C66h) * cth * sth
    nxy_h = ((G11 + G22) / (G11 * G22 - G12 ** 2)).mean() / (2 * np.pi)
    nz_h = 1 / (2 * np.pi * C44h)
    c11s, c44s = lp.C11 * 100, lp.C44 * 100
    Fh_u = (nxy_h + nz_h) / ((1 / c11s + 1 / c44s) / (2 * np.pi) + 1 / (2 * np.pi * c44s))
    Fh_z = nz_h / (1 / (2 * np.pi * c44s))
    mlow = (fa_c > 100) & (fa_c < 250)
    dev = []
    for s in C.sites:
        dev.append(abs((spec[(s, "u")][mlow] / bulk["u"][mlow]).mean() / Fh_u - 1))
        dev.append(abs((spec[(s, "uz")][mlow] / bulk["uz"][mlow]).mean() / Fh_z - 1))
    out["homog"] = dict(Fu=Fh_u, Fz=Fh_z, maxdev=max(dev))
    check("2D", f"long-wavelength limit: F_u -> {Fh_u:.3f}, F_z -> {Fh_z:.3f} (homogenised constants of the report), all sites",
          f"max deviation {max(dev) * 100:.1f} % at 100-250 m/s", "< 3 %", max(dev) < 0.03)
    num("homFu", Fh_u, "{:.3f}"); num("homFz", Fh_z, "{:.3f}"); num("homdev", max(dev) * 100, "{:.1f}")
    # ---------------------------------------------------------------- k-grid convergence (half-density subgrid)
    Esub = EC[::2, ::2, :]
    Tsub = lp.tri_matrix(Esub, edges)
    conv = []
    for s in MAIN_SITES:
        for op in ("u", "SiV"):
            _, W = C.grid(s, op, nbC, top=TOPW)
            nsub = Tsub @ W[::2, ::2, :].ravel()
            for (wn, lo, hi) in WINDOWS:
                if wn == "D":
                    continue
                a = window_ratio(fa_c, spec[(s, op)], bulk[op], lo, hi)
                b = window_ratio(fa_c, nsub, bulk[op], lo, hi)
                conv.append(abs(b / a - 1))
    convmax = max(conv)
    out["kgrid_conv_max"] = convmax
    check("2D", f"k-grid convergence: window F, {C.nk // 2}^2 subgrid vs {C.nk}^2 grid",
          f"max change {convmax * 100:.2f} %", "< 3 %", convmax < 0.03)
    num("kconv", convmax * 100, "{:.2f}")
    # ---------------------------------------------------------------- triangle vs Gaussian (integrator check)
    sig = 30.0
    g_fa = np.arange(400, 3200, 5.0)
    gw = lp.fa2w(g_fa)
    errs = []
    for s in ("node", "w45_d0.01"):
        for op in ("u", "SiV"):
            E, W = C.grid(s, op, nbC, top=TOPW)
            ng = lp.gauss_ldos(E, W, gw, lp.fa2w(sig))
            x = fa_c
            ker = np.exp(-0.5 * ((x[:, None] - g_fa[None, :]) / sig) ** 2) / (np.sqrt(2 * np.pi) * sig)
            nt = (spec[(s, op)][:, None] * ker * dfa).sum(0)
            errs.append(np.abs(ng - nt).sum() / np.abs(nt).sum())
            if s == "node" and op == "SiV":
                out["gauss_vs_tri_example"] = dict(fa=g_fa.tolist(), gauss=ng.tolist(), tri=nt.tolist())
    gerr = max(errs)
    check("2D", f"Gaussian line (sigma = {sig:.0f} m/s) vs triangle method convolved with the same Gaussian",
          f"max L1 difference {gerr * 100:.2f} %", "< 2 %", gerr < 0.02)
    num("gausstri", gerr * 100, "{:.2f}")
    # ---------------------------------------------------------------- symmetry checks (C4v of the crystal)
    def wr(s, op, lo=800, hi=3000):
        return window_ratio(fa_c, spec[(s, op)], bulk[op], lo, hi)
    pairs = [("w0_d0.01", "ux", "w90_d0.01", "uy"), ("w0_d0.01", "uy", "w90_d0.01", "ux"),
             ("web", "ux", "web90", "uy"), ("w22_d0.05", "ux", "w67_d0.05", "uy"),
             ("w22_d0.05", "uz", "w67_d0.05", "uz"), ("w45_d0.05", "ux", "w135_d0.05", "ux"),
             ("node", "ux", "node", "uy"), ("w45_d0.05", "ux", "w45_d0.05", "uy"),
             ("w0_d0.01", "trace", "w90_d0.01", "trace")]
    symerr = []
    for a, oa, b, ob in pairs:
        va = spec[(a, oa)]; vb = spec[(b, ob)]
        symerr.append(np.abs(va - vb).sum() / np.abs(va).sum())
    se = max(symerr)
    out["symmetry_L1"] = se
    check("2D", "C4v symmetry of site LDOS (9 pairs of symmetry-related sites/components)",
          f"max L1 difference {se:.1e}", "< 2e-2 (mesh is not exactly symmetric)", se < 2e-2)
    num("symerr", fmt_sci(se))
    # ---------------------------------------------------------------- site jump indicator
    J = C.jump
    jmax = float((J.num / J.den).max())
    check("2D", "P2 strain spread over the 4 sub-points of each site", f"max {jmax:.1e}", "< 1e-2", jmax < 1e-2)
    num("jump", fmt_sci(jmax))
    # ---------------------------------------------------------------- figures
    fig_dos(fa_c, dosC, dosP, dosB, gap_grid)
    fig_spectra(fa_c, spec, bulk)
    fig_profiles(C, win)
    mp = fig_maps()
    if mp:
        info = json.load(open(os.path.join(HERE, "sites_cell.json")))
        devs = []
        for wn, lo, hi in MAPWIN:
            for q in ("u", "SiV"):
                for s in ("node", "w45_d0.1", "w45_d0.2", "w22_d0.05", "w0_d0.04"):
                    x, y = info[s][0], info[s][1]
                    j = np.argmin((mp["xy"][:, 0] - x) ** 2 + (mp["xy"][:, 1] - y) ** 2)
                    dist = np.hypot(mp["xy"][j, 0] - x, mp["xy"][j, 1] - y)
                    if dist > 0.01:
                        continue
                    fs = window_ratio(fa_c, spec[(s, q)], bulk[q], lo, hi)
                    devs.append(abs(mp["res"][(wn, q)][j] / fs - 1))
        if devs:
            check("2D", "maps (histogram accumulation in FreeFem++) vs site spectra (triangle method), nearest map point",
                  f"max deviation {max(devs) * 100:.1f} %", "< 10 % (map points up to 0.009a away)", max(devs) < 0.10)
            num("mapdev", max(devs) * 100, "{:.1f}")
        # sum rule (Step 22): int_cell rho n_u dA = DOS per cell; the map grid misses the steel within 0.004a of the hole
        dosw = []
        for wn, lo, hi in MAPWIN:
            m = (fa_c > lo) & (fa_c < hi)
            dosw.append(dosC[m].sum() * (edges[1] - edges[0]))
        ratio = mp["sumrule"] / np.array(dosw)
        out["sumrule_ratio"] = ratio.tolist()
        check("2D", "sum rule int_cell rho n_u dA = DOS (map grid quadrature, 4 windows)",
              f"ratio {ratio.min():.3f}-{ratio.max():.3f}", "0.95-1.02 (grid misses a 0.004a annulus at the hole)",
              bool(ratio.min() > 0.95 and ratio.max() < 1.02))
        num("sumrlo", ratio.min(), "{:.3f}"); num("sumrhi", ratio.max(), "{:.3f}")
    fig_checks2d(fa_c, specP, bulk, out)
    table_windows(win)
    out["time_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ANA, "summary_2d.json"), "w"), indent=1, default=float)
    return out


def fig_dos(fa_c, dosC, dosP, dosB, gap_grid):
    fig, ax = plt.subplots(figsize=(6.6, 2.4))
    shade_gaps(ax, ("partial",))
    s = lp.FASCALE
    ax.plot(fa_c, dosB / s, color=INK2, lw=1.2, ls="--", label="bulk steel, analytic (2D, $k_z=0$)")
    ax.plot(fa_c, dosP / s, color=ORANGE, lw=1.0, label="plain cell, FreeFem++ (check)")
    ax.plot(fa_c, dosC / s, color=BLUE, lw=1.2, label="phononic crystal, FreeFem++")
    ax.set_xlim(0, FA_TOP)
    ax.set_ylim(0, np.percentile(dosC / s, 99.5) * 1.1)
    ax.set_xlabel("reduced frequency $f\\cdot a$ (m/s)")
    ax.set_ylabel("DOS per cell\n(modes per m/s)")
    ax.legend(loc="upper left", ncol=1)
    ax.text(0.5 * sum(GAP_REPORT["complete"]), ax.get_ylim()[1] * 0.92, "complete\ngap", ha="center", va="top", fontsize=6.5, color=INK2)
    savefig(fig, "fig_dos")


def fig_spectra(fa_c, spec, bulk):
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9), sharey=True)
    sty = ["-", "-", "--", "-."]
    for ax, op, title in ((axs[0], "u", "(a) displacement LDOS: $F_u = n_u/n_u^{\\rm bulk}$"),
                          (axs[1], "SiV", "(b) SiV strain LDOS: $F_{\\rm SiV} = n_{\\rm SiV}/n_{\\rm SiV}^{\\rm bulk}$")):
        shade_gaps(ax, ("partial",))
        for i, s in enumerate(MAIN_SITES):
            F = spec[(s, op)] / bulk[op]
            F = np.where(F > 0, F, np.nan)
            ax.semilogy(fa_c, F, color=SERIES[i], lw=1.0, ls=sty[i], label=SITE_LABEL[s])
        ax.axhline(1, color=INK2, lw=0.6, ls=":")
        ax.set_xlim(200, FA_TOP)
        ax.set_ylim(1e-2, 3e2)
        ax.set_xlabel("$f\\cdot a$ (m/s)")
        ax.set_title(title, loc="left")
    axs[0].set_ylabel("Purcell factor $F$ (2D, $k_z=0$)")
    axs[1].legend(loc="upper left", fontsize=6.2)
    savefig(fig, "fig_spectra")


def fig_profiles(C, win):
    import json as _j
    info = _j.load(open(os.path.join(HERE, "sites_cell.json")))
    lines = {"0°": [s for s in C.sites if s.startswith("w0_")] + ["web"],
             "45°": [s for s in C.sites if s.startswith("w45_")] + ["node"]}
    wsel = [("B", 1), ("C", 2), ("E", 4), ("F", 5)]
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), sharey=True)
    mk = {"0°": "o", "45°": "s"}
    for ax, op, title in ((axs[0], "u", "(a) displacement"), (axs[1], "SiV", "(b) SiV strain")):
        for j, (wn, wi) in enumerate(wsel):
            for ln, sl in lines.items():
                dist = [info[s][2] for s in sl]
                Fv = [win[(s, op)][wi] for s in sl]
                ax.semilogy(dist, Fv, color=SERIES[j], marker=mk[ln], ms=3.2, lw=1.0, ls="-" if ln == "45°" else "--")
        ax.axhline(1, color=INK2, lw=0.6, ls=":")
        ax.set_xscale("log")
        ax.set_xlabel("distance from the hole surface $\\delta/a$")
        ax.set_title(title, loc="left")
    axs[0].set_ylabel("window-averaged $F$")
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], color=SERIES[j], lw=1.2, label=f"{wn}: {WINDOWS[wi][1]}-{WINDOWS[wi][2]} m/s") for j, (wn, wi) in enumerate(wsel)]
    hs += [Line2D([], [], color=INK2, ls="--", marker="o", ms=3, label="towards the web (0°)"),
           Line2D([], [], color=INK2, ls="-", marker="s", ms=3, label="towards the node (45°)")]
    axs[1].legend(handles=hs, fontsize=5.6, ncol=1, loc="lower left")
    savefig(fig, "fig_profiles")


def fig_maps():
    d = os.path.join(RES, "prod2d")
    if not glob.glob(os.path.join(d, "maps_crystal_p*.dat")):
        return
    M = lp.load_maps(d, "crystal")
    xy, acc, nk = M["xy"], M["acc"], M["nk"]
    binw = M["binw"]
    edges = np.arange(0, M["nbins"] + 1) * binw
    qn = M["q"]
    # nk counts the half-zone points; BZ average = mean over them (time reversal)
    res = {}
    for wn, lo, hi in MAPWIN:
        b = (edges[:-1] >= lo - 1e-9) & (edges[1:] <= hi + 1e-9)
        wl, wh = lp.fa2w(lo), lp.fa2w(hi)
        ww = np.linspace(wl, wh, 401)
        for qname, op in (("u", "u"), ("SiV", "SiV")):
            if qname == "u":
                val = acc[0][b].sum(0) + acc[1][b].sum(0) + acc[2][b].sum(0)
            else:
                val = acc[qn.index("SiVx")][b].sum(0) + acc[qn.index("SiVy")][b].sum(0)
            val = val / nk
            nbulk = np.trapezoid(lp.bulk2d(ww, op), ww)
            res[(wn, qname)] = val / nbulk
        # sum rule: int_cell rho n_u dA = DOS (map grid: uniform spacing a/mapn)
    mapn = int(round(1.0 / np.min(np.diff(np.unique(np.round(xy[:, 0], 9))))))
    dA = (1.0 / mapn) ** 2
    srs = []
    for wn, lo, hi in MAPWIN:
        b = (edges[:-1] >= lo - 1e-9) & (edges[1:] <= hi + 1e-9)
        val = (acc[0][b].sum(0) + acc[1][b].sum(0) + acc[2][b].sum(0)) / nk
        srs.append(lp.RHO * val.sum() * dA)
    np.savez_compressed(os.path.join(ANA, "maps2d.npz"), xy=xy, **{f"{k[0]}_{k[1]}": v for k, v in res.items()})
    fig, axs = plt.subplots(2, 4, figsize=(7.2, 3.9))
    norm = LogNorm(vmin=1e-2, vmax=1e2)
    for j, (wn, lo, hi) in enumerate(MAPWIN):
        for i, q in enumerate(("u", "SiV")):
            ax = axs[i, j]
            v = np.clip(res[(wn, q)], 1e-3, 1e3)
            sc = ax.scatter(xy[:, 0], xy[:, 1], c=v, s=1.6, marker="s", lw=0, cmap=DIVERGE, norm=norm, rasterized=True)
            ax.add_patch(mpatches.Circle((0, 0), lp.R_HOLE, fc="white", ec=AXISC, lw=0.6))
            ax.set_xlim(-0.5, 0.5); ax.set_ylim(-0.5, 0.5); ax.set_aspect("equal")
            ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
            for sp in ax.spines.values():
                sp.set_visible(True); sp.set_color(AXISC)
            if i == 0:
                ax.set_title(f"{wn}: {lo}-{hi} m/s", fontsize=7)
        axs[0, 0].set_ylabel("displacement $F_u$", fontsize=7.5)
        axs[1, 0].set_ylabel("SiV strain $F_{\\rm SiV}$", fontsize=7.5)
    cb = fig.colorbar(sc, ax=axs, shrink=0.8, pad=0.02)
    cb.set_label("window-averaged Purcell factor $F$ (log scale; 1 = bulk)")
    savefig(fig, "fig_maps")
    return dict(res=res, xy=xy, sumrule=np.array(srs))


def fig_checks2d(fa_c, specP, bulk, out):
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.3))
    ax = axs[0]
    for i, op in enumerate(("u", "SiV", "trace")):
        r = specP[("node", op)] / bulk[op]
        # smooth over 50 m/s for display (bins are 5 m/s)
        k = np.ones(10) / 10
        ax.plot(fa_c, np.convolve(r, k, mode="same"), color=SERIES[i], lw=1.0, label=op)
    ax.axhline(1, color=INK2, lw=0.6, ls=":")
    ax.set_ylim(0.8, 1.2); ax.set_xlim(500, 3300)
    ax.set_title("(a) plain cell / analytic bulk", loc="left")
    ax.set_xlabel("$f\\cdot a$ (m/s)"); ax.legend(fontsize=6)
    ax = axs[1]
    g = out.get("gauss_vs_tri_example")
    if g:
        ax.plot(g["fa"], np.array(g["tri"]) / lp.FASCALE, color=BLUE, lw=1.2, label="triangle method * Gaussian")
        ax.plot(g["fa"], np.array(g["gauss"]) / lp.FASCALE, color=ORANGE, lw=1.0, ls="--", label="Gaussian line, discrete k")
    ax.set_title("(b) integrators, SiV at the node", loc="left"); ax.set_xlabel("$f\\cdot a$ (m/s)")
    ax.legend(fontsize=6)
    ax = axs[2]
    ax.axis("off")
    savefig(fig, "fig_checks2d")


def table_windows(win):
    sites = ["w45_d0.0025", "w45_d0.01", "w45_d0.05", "w45_d0.1", "w45_d0.2", "node",
             "w0_d0.0025", "w0_d0.01", "w0_d0.04", "web", "w22_d0.05"]
    import json as _j
    info = _j.load(open(os.path.join(HERE, "sites_cell.json")))
    wsel = [i for i, w in enumerate(WINDOWS) if w[0] in ("B", "C", "D", "E", "F")]
    lines = []
    for op, lab in (("u", "displacement $F_u$"), ("SiV", "SiV strain $F_{\\rm SiV}$")):
        lines.append(f"\\multicolumn{{7}}{{l}}{{\\textit{{{lab}}}}}\\\\")
        for s in sites:
            vals = []
            for i in wsel:
                v = win[(s, op)][i]
                vals.append("0" if v < 1e-12 else (sig(v, 3) if v >= 1e-3 else fmt_sci_plain(v)))
            nm = s.replace("_", "\\_")
            lines.append(f"\\texttt{{{nm}}} & {info[s][2]:.4f} & " + " & ".join(vals) + "\\\\")
    hdr = " & ".join(f"{WINDOWS[i][0]}: {WINDOWS[i][1]}--{WINDOWS[i][2]}" for i in wsel)
    tex = ("\\begin{tabular}{lrrrrrr}\\toprule\n site & $\\delta/a$ & " + hdr + "\\\\\\midrule\n"
           + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\n")
    open(os.path.join(GEN, "tab_windows.tex"), "w").write(tex)


def sig(v, n=3):
    """n significant digits, trailing zeros kept (4 -> 4.00, 0.3 -> 0.30 for n = 2)"""
    if v == 0 or not np.isfinite(v):
        return f"{v:g}"
    t = f"{v:#.{n}g}"
    if "e" in t:
        return fmt_sci_plain(v)
    return t[:-1] if t.endswith(".") else t


def fmt_sci_plain(v):
    e = int(np.floor(np.log10(abs(v))))
    return f"${v / 10 ** e:.1f}\\!\\times\\!10^{{{e}}}$"


# ============================================================================= forced route vs eigenmode route
def analyze_forced():
    d = os.path.join(RES, "forced")
    if not glob.glob(os.path.join(d, "forced_crystal_p*.dat")) or not glob.glob(os.path.join(d, "eig_eig_p*.dat")):
        print("forced: no data"); return None
    F, meta = lp.load_forced(d, "crystal")
    R = lp.forced_ldos(F)
    E = lp.EigData(d, "eig")
    sites = [l.split()[0] for l in open(os.path.join(HERE, "sites_forced.txt")).read().split("\n")[1:] if l.strip()]
    nkF = int(meta["nk"])
    out = {"nk": nkF, "rows": []}
    # eigenmode route on the same grid with the line shape of the forced route (truncated mode set)
    nb = int(E.df.band.max())
    for s_i, s in enumerate(sites):
        for ch, op in (("fx", "ux"), ("fy", "uy"), ("fz", "uz"), ("D:SiVx", "SiVx"), ("D:SiVy", "SiVy"), ("D:trace", "trace")):
            # all modes written (famax = 1e9): use the complete computed set at every k
            nbk = E.info.nconv.min()
            Eg, Wg = E.grid(s, op, nbk)
            for fa in sorted(R.fa.unique()):
                r = R[(R.site == s_i) & (R.ch == ch) & (R.fa == fa)]
                if r.empty:
                    continue
                r = r.iloc[0]
                w = lp.fa2w(np.array([fa]))
                e1, e2 = lp.fa2w(r.eps), lp.fa2w(r.eps) / 2
                ne1 = lp.cfreq_ldos(Eg, Wg, w, e1)[0]
                ne2 = lp.cfreq_ldos(Eg, Wg, w, e2)[0]
                out["rows"].append(dict(site=s, ch=ch, fa=fa, forced_eps=r.n_eps, forced_eps2=r.n_eps2,
                                        forced_ex=r.n_extrap, eig_eps=ne1, eig_eps2=ne2, eig_ex=2 * ne2 - ne1))
    rows = out["rows"]
    # agreement at equal eps: point forces (tails small) and dipoles (tails of the truncated set)
    def rel(a, b):
        return abs(a - b) / max(abs(b), 1e-300)
    errF = [rel(r["eig_eps"], r["forced_eps"]) for r in rows if r["ch"].startswith("f")]
    errD = [rel(r["eig_eps"], r["forced_eps"]) for r in rows if r["ch"].startswith("D")]
    # extrapolated values: error relative to the pass-band scale of each (site, channel) -- several
    # channels vanish identically at some frequencies (polarisation gaps), where a relative error is meaningless
    PASS_F = (800.0, 1400.0, 2900.0)
    scale = {}
    for r in rows:
        if r["fa"] in PASS_F:
            k = (r["site"], r["ch"])
            scale[k] = max(scale.get(k, 0.0), abs(r["forced_ex"]))
    exF = [abs(r["eig_ex"] - r["forced_ex"]) / scale[(r["site"], r["ch"])] for r in rows if r["ch"].startswith("f")]
    exD = [abs(r["eig_ex"] - r["forced_ex"]) / scale[(r["site"], r["ch"])] for r in rows if r["ch"].startswith("D")]
    out.update(err_force_eps=max(errF), err_dipole_eps=max(errD), err_force_ex=max(exF), err_dipole_ex=max(exD))
    check("forced", f"point force: direct solve vs {nb}-mode sum, same eps and k-grid",
          f"max rel. diff. {max(errF):.1e}", "< 1e-2 (mode-sum truncation)", max(errF) < 1e-2)
    check("forced", "force dipole: direct solve vs mode sum after eps-extrapolation, all frequencies",
          f"max diff. {max(exD):.1e} of the pass-band LDOS", "< 1e-2", max(exD) < 1e-2,
          note=f"before extrapolation up to {max(errD):.2f} (relative): non-resonant tails of modes above the computed set")
    num("errFeps", fmt_sci(max(errF))); num("errDeps", f"{max(errD):.2f}")
    num("errFex", fmt_sci(max(exF))); num("errDex", fmt_sci(max(exD)))
    # in-gap: extrapolated LDOS relative to the pass-band level of the same (site, channel)
    gaprows = [r for r in rows if GAP_REPORT["complete"][0] < r["fa"] < GAP_REPORT["complete"][1]]
    gfr = max(abs(r["forced_ex"]) / scale[(r["site"], r["ch"])] for r in gaprows)
    gfr_raw = max(abs(r["forced_eps"]) / scale[(r["site"], r["ch"])] for r in gaprows)
    out["gap_floor_extrap"] = gfr; out["gap_floor_raw"] = gfr_raw
    check("forced", "complete gap (2070 m/s): forced-route LDOS / pass-band LDOS of the same site and channel",
          f"{gfr_raw:.1e} raw (eps), {gfr:.1e} extrapolated", "extrapolated < 0.05", gfr < 0.05,
          note="the raw value is the damping-tail floor of Step 11; the remainder is O(eps^2)")
    num("gapraw", fmt_sci(gfr_raw)); num("gapex", fmt_sci(gfr))
    # finite-offset force couples (Table IV recipe) vs the exact dipole
    cp_rows = []
    for (s, fa), g in R.groupby(["site", "fa"]):
        ex = g[g.ch == "D:SiVx"]
        if ex.empty:
            continue
        ref = ex.n_extrap.values[0]
        for _, r in g[g.ch.str.startswith("C") & g.ch.str.endswith(":SiVx")].iterrows():
            dlt = float(r.ch[1:].split(":")[0])
            cp_rows.append(dict(site=int(s), fa=fa, delta=dlt, rel=abs(r.n_extrap - ref) / abs(ref)))
    out["couples"] = cp_rows
    if cp_rows:
        import pandas as pd
        cpd = pd.DataFrame(cp_rows)
        cpd = cpd[cpd.fa.isin([800.0, 1400.0, 1800.0, 2900.0])]
        med = cpd.groupby("delta").rel.median()
        out["couples_median"] = med.to_dict()
        slope = np.polyfit(np.log(med.index.values), np.log(med.values), 1)[0]
        out["couples_slope"] = slope
        check("forced", "finite-offset force couples (Table IV) -> exact point dipole as delta -> 0",
              f"median error {med.max():.1e} (delta = {med.index.max():g}a) to {med.min():.1e} ({med.index.min():g}a), order {slope:.2f}",
              "order ~ 2", 1.5 < slope < 2.6)
        num("cpslope", slope, "{:.2f}"); num("cpmax", fmt_sci(med.max())); num("cpmin", fmt_sci(med.min()))
    # comparison with the converged LDOS (triangle method, 64^2): what a 16^2 forced run gives
    z = os.path.join(ANA, "ldos2d.npz")
    if os.path.exists(z):
        Z = np.load(z)
        fa = Z["fa"]
        comp = []
        for r in rows:
            key = f"n__{r['site']}__{ {'fx': 'ux', 'fy': 'uy', 'fz': 'uz', 'D:SiVx': 'SiVx', 'D:SiVy': 'SiVy', 'D:trace': 'trace'}[r['ch']] }"
            key = key.replace(" ", "")
            if key in Z:
                i = np.argmin(abs(fa - r["fa"]))
                # average the triangle LDOS over +-25 m/s (the eps-broadened forced value is smooth)
                m = abs(fa - r["fa"]) <= 25
                comp.append(dict(site=r["site"], ch=r["ch"], fa=r["fa"], tri=float(Z[key][m].mean()),
                                 forced_ex=r["forced_ex"]))
        out["vs_converged"] = comp
    fig_forced(out, R)
    json.dump(out, open(os.path.join(ANA, "summary_forced.json"), "w"), indent=1, default=float)
    return out


def fig_forced(out, R):
    import pandas as pd
    rows = pd.DataFrame(out["rows"])
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4))
    ax = axs[0]
    for i, (ch, lab) in enumerate((("fx", "point force $x$"), ("D:SiVx", "force dipole $S_x$"))):
        g = rows[(rows.ch == ch) & (rows.site == "node")].sort_values("fa")
        s = lp.FASCALE
        ax.semilogy(g.fa, np.abs(g.forced_eps), color=SERIES[i], ls="--", lw=1.0, marker="o", ms=3, label=f"{lab}: $\\epsilon$")
        ax.semilogy(g.fa, np.abs(g.forced_ex), color=SERIES[i], ls="-", lw=1.2, marker="s", ms=3, label=f"{lab}: $2n(\\epsilon/2)-n(\\epsilon)$")
        ax.semilogy(g.fa, np.abs(g.eig_ex), color=INK, ls="none", marker="x", ms=4, label="mode sum (same grid)" if i == 0 else None)
    shade_gaps(ax)
    ax.set_xlabel("$f\\cdot a$ (m/s)"); ax.set_ylabel("$n$ at the node (internal units)")
    ax.set_title("(a) forced route, node", loc="left"); ax.legend(fontsize=5.4)
    ax = axs[1]
    if out.get("couples"):
        cp = pd.DataFrame(out["couples"])
        sites_f = [l.split()[0] for l in open(os.path.join(HERE, "sites_forced.txt")).read().split("\n")[1:] if l.strip()]
        for i, (s, g) in enumerate(cp[cp.fa.isin([800.0, 1400.0, 1800.0, 2900.0])].groupby("site")):
            gg = g.groupby("delta").rel.median()
            ax.loglog(gg.index, gg.values, color=SERIES[i], marker="o", ms=3, lw=1.0, label=sites_f[int(s)].replace("_", " "))
        dd = np.array([0.01, 0.08]); ax.loglog(dd, 0.1 * (dd / 0.08) ** 2, color=INK2, ls=":", lw=0.8, label="$\\propto\\delta^2$")
        ax.set_xticks([0.01, 0.02, 0.04, 0.08]); ax.set_xticklabels(["0.01", "0.02", "0.04", "0.08"])
        ax.minorticks_off()
    ax.set_xlabel("couple offset $\\delta/a$"); ax.set_ylabel("relative error vs exact dipole")
    ax.set_title("(b) Table IV couples", loc="left"); ax.legend(fontsize=5.2, loc="upper left")
    ax = axs[2]
    if out.get("vs_converged"):
        vc = pd.DataFrame(out["vs_converged"])
        for i, ch in enumerate(("fx", "D:SiVx")):
            g = vc[vc.ch == ch]
            big = g.tri.abs() > 1e-3 * vc[vc.ch == ch].tri.abs().max()
            g = g[big]
            ax.semilogy(g.fa + (i - 0.5) * 30, (g.forced_ex / g.tri).abs(), ls="none", marker="o" if i == 0 else "s", ms=3.2,
                        color=SERIES[i], label=ch.replace("D:SiVx", "force dipole $S_x$").replace("fx", "point force $x$"))
        ax.axhline(1, color=INK2, lw=0.7, ls=":")
        ax.set_ylim(0.1, 10)
    shade_gaps(ax)
    ax.set_xlabel("$f\\cdot a$ (m/s)"); ax.set_ylabel("forced ($16^2$, extrap.) / converged ($64^2$)")
    ax.set_title("(c) coarse forced vs converged", loc="left"); ax.legend(fontsize=5.6, loc="lower left")
    fig.subplots_adjust(wspace=0.55)
    savefig(fig, "fig_forced")


# ============================================================================= dense identity test
def analyze_dense():
    d = os.path.join(RES, "dense")
    if not os.path.exists(os.path.join(d, "dense_g.txt")):
        print("dense: no data"); return None
    r = subprocess.run([sys.executable, os.path.join(HERE, "check_dense.py"), d], capture_output=True, text=True)
    res = json.loads(r.stdout)
    json.dump(res, open(os.path.join(ANA, "summary_dense.json"), "w"), indent=1)
    w = res["direct_vs_modesum_worst"]
    check("dense", f"direct dipole/force solve = complete mode sum ({res['ndof']} DOF, all eigenpairs)",
          f"max rel. diff. {w:.1e}", "< 1e-9 (identity of Steps 16-19)", w < 1e-9)
    check("dense", "ARPACK eigenvalues and |r^T v|^2 weights vs dense eigensolver",
          f"{res['arpack_eig_rel_err']:.1e}, {max(res['arpack_weight_rel_err_force'], res['arpack_weight_rel_err_dipole']):.1e}",
          "< 1e-8", max(res['arpack_eig_rel_err'], res['arpack_weight_rel_err_force'], res['arpack_weight_rel_err_dipole']) < 1e-8)
    check("dense", "K Hermitian, M symmetric", f"{res['K_hermiticity']:.1e}, {res['M_symmetry']:.1e}", "< 1e-12",
          max(res['K_hermiticity'], res['M_symmetry']) < 1e-12)
    num("densendof", res["ndof"], "{:d}"); num("densew", fmt_sci(w))
    num("densearp", fmt_sci(max(res['arpack_eig_rel_err'], res['arpack_weight_rel_err_force'], res['arpack_weight_rel_err_dipole'])))
    tf = max(t["tail_fraction_dipole"] for t in res["tail_fraction_beyond_12_modes"])
    num("densetail", f"{tf * 100:.0f}")
    return res


# ============================================================================= mesh convergence
def analyze_mesh():
    d = os.path.join(RES, "mesh")
    tags = [t for t in ("m14", "m20", "m28") if glob.glob(os.path.join(d, f"eig_{t}_p*.dat"))]
    if len(tags) < 3:
        print("mesh: no data"); return None
    fa_edges = np.arange(5.0, FA_TOP + 2.5, 5.0)
    edges = lp.fa2w(fa_edges)
    fa_c = 0.5 * (fa_edges[1:] + fa_edges[:-1])
    wc = lp.fa2w(fa_c)
    res = {}
    for t in tags:
        D = lp.EigData(d, t)
        nb = D.nbands_below(FA_TOP + 300)
        E, _ = D.grid(D.sites[0], "u", nb)
        T = lp.tri_matrix(E, edges)
        for s in MAIN_SITES + ["w45_d0.01", "w45_d0.05"]:
            for op in ("u", "SiV"):
                _, W = D.grid(s, op, nb)
                n = T @ W.ravel()
                b = lp.bulk2d(wc, op)
                res[(t, s, op)] = [window_ratio(fa_c, n, b, lo, hi) for (_, lo, hi) in WINDOWS]
        res[(t, "ndof")] = int(D.meta["ndof"])
    diffs = []
    rows = []
    for s in MAIN_SITES + ["w45_d0.01", "w45_d0.05"]:
        for op in ("u", "SiV"):
            for i, (wn, lo, hi) in enumerate(WINDOWS):
                if wn in ("A", "D"):
                    continue
                a, b, c = (res[(t, s, op)][i] for t in tags)
                diffs.append(abs(b / c - 1))
                rows.append(dict(site=s, op=op, win=wn, m14=a, m20=b, m28=c))
    dm = max(diffs)
    # Richardson estimate (error ~ h^2, h ~ 1/nnb) of the production-mesh error, from the 20 and 28 meshes
    rich = []
    for r in rows:
        c = (r["m20"] - r["m28"]) / (1 / 20 ** 2 - 1 / 28 ** 2)
        finf = r["m28"] - c / 28 ** 2
        r["rich_err20"] = abs(r["m20"] / finf - 1)
        rich.append(r["rich_err20"])
    worst = max(rows, key=lambda r: r["rich_err20"])
    check("mesh", "window F on the production mesh (20/144) vs the fine mesh (28/200), 6 sites x 2 operators x 5 windows",
          f"max change {dm * 100:.2f} % (median {np.median(diffs) * 100:.2f} %)", "< 3 %", dm < 0.03,
          note=f"Richardson (h^2) estimate of the production-mesh error: median {np.median(rich) * 100:.2f} %, "
               f"max {max(rich) * 100:.1f} % ({worst['site']}, {worst['op']}, window {worst['win']})")
    num("meshdiff", dm * 100, "{:.2f}"); num("meshmed", np.median(diffs) * 100, "{:.2f}")
    num("richmax", max(rich) * 100, "{:.1f}"); num("richmed", np.median(rich) * 100, "{:.2f}")
    num("richsite", worst["site"].replace("_", "\\_"))
    for t, w in zip(tags, ("coarse", "prod", "fine")):
        num(f"ndofmesh{w}", res[(t, "ndof")], "{:d}")
    json.dump(dict(rows=rows, maxdiff=dm), open(os.path.join(ANA, "summary_mesh.json"), "w"), indent=1, default=float)
    return rows


# ============================================================================= wedge demonstration
def analyze_wedge():
    d = os.path.join(RES, "wedge")
    dm = os.path.join(RES, "mesh")
    if not glob.glob(os.path.join(d, "eig_wedge_p*.dat")) or not glob.glob(os.path.join(dm, "eig_m20_p*.dat")):
        print("wedge: no data"); return None
    Wd = lp.EigData(d, "wedge")
    H = lp.EigData(dm, "m20")
    sig = lp.fa2w(40.0)
    fa = np.arange(500, 3300, 10.0)
    w = lp.fa2w(fa)
    out = {}
    nb = H.nbands_below(FA_TOP + 300)
    for s in ("node", "w45_d0.05", "w0_d0.01"):
        g = Wd.df[Wd.df.site == Wd.site_index(s)]
        nxW = lp.wedge_ldos_gauss(g, "ux", Wd.nk, w, sig)
        nyW = lp.wedge_ldos_gauss(g, "uy", Wd.nk, w, sig)
        E, Wx = H.grid(s, "ux", nb); _, Wy = H.grid(s, "uy", nb)
        nx = lp.gauss_ldos(E, Wx, w, sig); ny = lp.gauss_ldos(E, Wy, w, sig)
        _, Wu = H.grid(s, "u", nb)
        nu = lp.gauss_ldos(E, Wu, w, sig)
        nuW = nxW + nyW + lp.wedge_ldos_gauss(g, "uz", Wd.nk, w, sig)
        m = nx > 0.05 * nx.max()
        out[s] = dict(fa=fa.tolist(), nx=nx.tolist(), ny=ny.tolist(), nxW=nxW.tolist(), nyW=nyW.tolist(),
                      err_x=float(np.max(np.abs(nxW[m] / nx[m] - 1))), err_tot=float(np.max(np.abs(nuW[m] / nu[m] - 1))),
                      ratio_xy_wedge=float(np.max(np.maximum(nxW[m] / nyW[m], nyW[m] / nxW[m]))),
                      ratio_xy_half=float(np.max(np.maximum(nx[m] / ny[m], ny[m] / nx[m]))))
    e = out["node"]
    check("wedge", "C4v site (node): n_x = n_y with the half zone",
          f"max n_x/n_y = {e['ratio_xy_half']:.3f}", "< 1.05", e["ratio_xy_half"] < 1.05)
    check("wedge", "irreducible wedge (wrong for a projected LDOS): n_x != n_y at the node, total n_u still right",
          f"n_x/n_y up to {e['ratio_xy_wedge']:.2f}; total n_u error {e['err_tot'] * 100:.1f} %",
          "demonstration of Step 22b", e["ratio_xy_wedge"] > 1.2)
    num("wedgexy", e["ratio_xy_wedge"], "{:.2f}"); num("wedgetot", e["err_tot"] * 100, "{:.1f}")
    num("halfxy", e["ratio_xy_half"], "{:.3f}")
    fig, ax = plt.subplots(figsize=(3.4, 2.3))
    s = lp.FASCALE
    ax.plot(fa, np.array(e["nx"]) / s, color=BLUE, lw=1.4, label="$n_x$ = $n_y$, half zone")
    ax.plot(fa, np.array(e["nxW"]) / s, color=ORANGE, lw=1.0, ls="--", label="$n_x$, irreducible wedge")
    ax.plot(fa, np.array(e["nyW"]) / s, color=AQUA, lw=1.0, ls="-.", label="$n_y$, irreducible wedge")
    shade_gaps(ax)
    ax.set_xlabel("$f\\cdot a$ (m/s)"); ax.set_ylabel("$n_x$, $n_y$ at the node")
    ax.legend(fontsize=6)
    savefig(fig, "fig_wedge")
    json.dump(out, open(os.path.join(ANA, "summary_wedge.json"), "w"), indent=1)
    return out


# ============================================================================= 3D point emitter (k_z integration)
OPS3D = ["ux", "uz", "u", "SiV", "trace"]
SITES3D = ["w45_d0.0025", "w45_d0.01", "w45_d0.05", "w45_d0.1", "w45_d0.2", "node", "w0_d0.0025", "web", "w22_d0.05"]


def _load_slices(d, prefix):
    import run_all
    sl = []
    for kz in run_all.KZ3D:
        tag = f"{prefix}_kz{kz:.3f}"
        if not glob.glob(os.path.join(d, f"eig_{tag}_p*.dat")):
            return None
        sl.append(lp.EigData(d, tag))
    return sl


def _ldos3d(slices, sites, ops, edges, top_w):
    """n^3D(w) = (1/2pi) int dkz <sum W delta>_BZ ; slices at +kz (midpoint grid), mirror images at -kz.
    All bands that come below the analysis top in ANY slice are kept (missing values above -famax are
    filled far above the range by lp.fill_missing)."""
    nb = max(D.nbands_below(lp.w2fa(top_w) + 300) for D in slices)
    kz = np.array([2 * np.pi * D.kzred for D in slices])
    E0 = [D.grid(D.sites[0], "u", nb, top=top_w)[0] for D in slices]
    E3 = np.stack(E0[::-1] + E0, axis=2)                      # [-kz_N..-kz_1, kz_1..kz_N]
    kzs = np.concatenate([-kz[::-1], kz])
    T = lp.tet_matrix(E3, edges, kzs)
    # half-density k_z subgrid: every other slice (k_z = kz_0, kz_2, ...) and mirror images
    sel = np.arange(0, len(slices), 2)
    E3h = np.stack([E0[i] for i in sel[::-1]] + [E0[i] for i in sel], axis=2)
    kzh = np.concatenate([-kz[sel][::-1], kz[sel]])
    Th = lp.tet_matrix(E3h, edges, kzh)
    res, resh = {}, {}
    for s in sites:
        for op in ops:
            Ws = [D.grid(s, op, nb, top=top_w)[1] / 2.0 for D in slices]      # (w_D + w_D')/2 at each of +-kz
            W3 = np.stack(Ws[::-1] + Ws, axis=2)
            res[(s, op)] = (T @ W3.ravel()) / (2 * np.pi)
            if s in sites[:3]:
                W3h = np.stack([Ws[i] for i in sel[::-1]] + [Ws[i] for i in sel], axis=2)
                resh[(s, op)] = (Th @ W3h.ravel()) / (2 * np.pi)
    dos = (T @ np.ones(E3.size)) / (2 * np.pi)
    return res, dos, resh, nb


def analyze_3d():
    d = os.path.join(RES, "3d")
    Cs = _load_slices(d, "c")
    Ps = _load_slices(d, "p")
    if Cs is None or Ps is None:
        print("3d: no data"); return None
    FA3 = 3200.0
    fa_edges = np.arange(20.0, FA3 + 1, 20.0)
    edges = lp.fa2w(fa_edges)
    fa_c = 0.5 * (fa_edges[1:] + fa_edges[:-1])
    wc = lp.fa2w(fa_c)
    top = lp.fa2w(FA3 + 30)
    lowest_last = min(Cs[-1].info.fa_lowest.min(), Ps[-1].info.fa_lowest.min())
    check("3D", f"k_z cut-off: lowest mode at the last slice (k_z a/2pi = {Cs[-1].kzred:.3f})",
          f"{lowest_last:.0f} m/s", f"> {FA3:.0f} m/s (analysis range)", lowest_last > FA3)
    rc, dosC, rch, nbC = _ldos3d(Cs, SITES3D, OPS3D, edges, top)
    rp, dosP, rph, nbP = _ldos3d(Ps, ["node", "w45_d0.01"], OPS3D, edges, top)
    bulk = {op: lp.bulk3d(wc, op) for op in OPS3D}
    WIDE = [(600, 1400), (1400, 2200), (2200, 3200)]
    worst = 0.0
    rows = {}
    for op in OPS3D:
        rr = [window_ratio(fa_c, rp[("node", op)], bulk[op], lo, hi) for lo, hi in WIDE]
        rows[op] = rr
        worst = max(worst, max(abs(np.array(rr) - 1)))
    check("3D", "plain cell, k_z-integrated, vs analytic 3D bulk (Eq. 27), 800 m/s windows, 5 operators",
          f"max |ratio-1| = {worst:.3f}", "< 0.03", worst < 0.03)
    num("plainthreed", worst * 100, "{:.1f}")
    dosb = wc ** 2 * (1 / lp.CL ** 3 + 2 / lp.CT ** 3) / (2 * np.pi ** 2)
    rd = window_ratio(fa_c, dosP, dosb, 600, 3200)
    check("3D", "plain-cell 3D DOS vs Debye law w^2/(2 pi^2)(1/c_L^3 + 2/c_T^3)", f"ratio {rd:.4f}", "|ratio-1| < 0.02", abs(rd - 1) < 0.02)
    # no complete gap for a point emitter
    gl, gh = GAP_REPORT["complete"]
    m = (fa_c > gl) & (fa_c < gh)
    mind = dosC[m].min() / np.interp(0.5 * (gl + gh), fa_c, dosb)
    check("3D", "crystal 3D DOS inside the 2D complete gap (no complete gap for k_z != 0)",
          f"min DOS / bulk DOS = {mind:.2f}", "> 0 (expected: gap closes)", mind > 0)
    num("threedgapdos", mind, "{:.2f}")
    # convergence: half-density k_z subgrid
    cv = []
    for (s, op), v in rch.items():
        for lo, hi in ((600, 1400), (1400, 2200), (2200, 3200), (gl, gh)):
            cv.append(abs(window_ratio(fa_c, v, bulk[op], lo, hi) / window_ratio(fa_c, rc[(s, op)], bulk[op], lo, hi) - 1))
    check("3D", "k_z-grid convergence: every other slice (2 dk_z) vs all slices, window F",
          f"max change {max(cv) * 100:.1f} %", "< 10 %", max(cv) < 0.10)
    num("kzconv", max(cv) * 100, "{:.1f}")
    win = {}
    W3 = [("A", 300, 800), ("B", 800, 1500), ("C", 1600, 1950), ("D", 1995, 2145), ("E", 2200, 2420), ("F", 2470, 3000)]
    for s in SITES3D:
        for op in OPS3D:
            win[(s, op)] = [window_ratio(fa_c, rc[(s, op)], bulk[op], lo, hi) for _, lo, hi in W3]
    codes = {"node": "node", "w45_d0.0025": "surfa", "web": "web", "w0_d0.0025": "surfb"}
    for s, sc in codes.items():
        for op, oc in (("u", "u"), ("SiV", "siv")):
            for i, (wn, _, _) in enumerate(W3):
                v = win[(s, op)][i]
                NUM[f"Fthree{sc}{oc}{wn}"] = f"{v:.2g}" if v < 0.1 else (f"{v:.2f}" if v < 10 else f"{v:.1f}")
    import pandas as pd
    cols = {"fa_m_per_s": fa_c}
    for (s, op), v in rc.items():
        cols[f"F_{op}__{s}"] = v / bulk[op]
    pd.DataFrame(cols).to_csv(os.path.join(ANA, "F_3d_sites.csv"), index=False, float_format="%.6e")
    # range of F^3D over the sites in the window of the 2D complete gap (D)
    iD = [w[0] for w in W3].index("D")
    for op, oc in (("u", "u"), ("SiV", "siv")):
        vals = [win[(s, op)][iD] for s in SITES3D]
        num(f"threeDmin{oc}", min(vals), "{:.2f}"); num(f"threeDmax{oc}", max(vals), "{:.1f}")
    num("threeDdosmin", mind, "{:.2f}")
    np.savez_compressed(os.path.join(ANA, "ldos3d.npz"), fa=fa_c, dosC=dosC, dosP=dosP, dosb=dosb,
                        **{f"n__{s}__{op}": v for (s, op), v in rc.items()}, **{f"bulk__{op}": v for op, v in bulk.items()})
    json.dump(dict(win={f"{s}|{op}": v for (s, op), v in win.items()}, plain=rows, windows=W3, nb=nbC),
              open(os.path.join(ANA, "summary_3d.json"), "w"), indent=1, default=float)
    # figure: F^3D vs F^2D at three sites
    z2 = np.load(os.path.join(ANA, "ldos2d.npz")) if os.path.exists(os.path.join(ANA, "ldos2d.npz")) else None
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5))
    ax = axs[0]
    shade_gaps(ax, ("partial",))
    ax.plot(fa_c, dosb / lp.FASCALE, color=INK2, ls="--", lw=1.0, label="bulk steel (3D Debye)")
    ax.plot(fa_c, dosP / lp.FASCALE, color=ORANGE, lw=1.0, label="plain cell, $k_z$-integrated")
    ax.plot(fa_c, dosC / lp.FASCALE, color=BLUE, lw=1.2, label="crystal, $k_z$-integrated")
    ax.set_xlabel("$f\\cdot a$ (m/s)"); ax.set_ylabel("3D DOS per cell volume")
    ax.set_title("(a) DOS for a point emitter", loc="left"); ax.legend(fontsize=5.6)
    for ax, op, ttl in ((axs[1], "u", "(b) displacement, $F_u$"), (axs[2], "SiV", "(c) SiV strain, $F_{\\rm SiV}$")):
        shade_gaps(ax, ("partial",))
        for i, s in enumerate(("w45_d0.0025", "web", "node")):
            k = np.ones(3) / 3
            F3 = np.convolve(rc[(s, op)] / bulk[op], k, mode="same")
            ax.semilogy(fa_c, F3, color=SERIES[i], lw=1.2, label=f"3D: {SITE_LABEL[s].split(' (')[0]}")
            if z2 is not None:
                F2 = z2[f"n__{s}__{op}"] / z2[f"bulk__{op}"]
                ax.semilogy(z2["fa"], np.where(F2 > 0, F2, np.nan), color=SERIES[i], lw=0.7, ls=":", alpha=0.9)
        ax.axhline(1, color=INK2, lw=0.6, ls=":")
        ax.set_ylim(1e-2, 1e2); ax.set_xlim(200, FA3)
        ax.set_xlabel("$f\\cdot a$ (m/s)"); ax.set_title(ttl, loc="left")
    h, l = axs[2].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.66, -0.02), ncol=3, fontsize=6.2,
               title="solid: point emitter (3D); dotted: same site, 2D ($k_z=0$)", title_fontsize=6.2)
    savefig(fig, "fig_3d")
    return win


# ============================================================================= finite crystal with PML
def fit_two_sided(x, n, L=8.0):
    """fit n(x) = C [exp(-2 kappa x) + exp(-2 kappa (L - x))] (leakage through both surfaces of a crystal
    slab of thickness L) by least squares on log n; returns 2 kappa (in 1/a) and the rms log residual"""
    x = np.asarray(x, float); ln = np.log(np.asarray(n, float))
    best = (None, np.inf)
    for tk in np.linspace(0.01, 6.0, 6000):
        model = np.log(np.exp(-tk * x) + np.exp(-tk * (L - x)))
        c = np.mean(ln - model)
        r = np.sqrt(np.mean((ln - model - c) ** 2))
        if r < best[1]:
            best = (tk, r)
    return best


def _cbs_kappa():
    """smallest |Im k| (Gamma-X, k_y = 0) per frequency and polarisation from cbs_steel.edp, as kappa a"""
    f = os.path.join(RES, "cbs", "cbs_X.dat")
    if not os.path.exists(f):
        return None
    out = {}
    for ln in open(f):
        t = ln.split()
        if len(t) != 8:
            continue
        try:
            imk, fa, p3 = abs(float(t[1])), float(t[4]), float(t[7])
        except ValueError:
            continue
        key = (fa, "out" if p3 > 0.5 else "in")
        out[key] = min(out.get(key, np.inf), 2 * np.pi * imk)
    return out


def _finite_ldos(d, tag):
    import pandas as pd
    files = sorted(glob.glob(os.path.join(d, f"finite_{tag}_p*.dat")))
    if not files:
        return None, None
    meta = lp._meta(files[0])
    cols = "iky kyred fa eps site ch reg img".split()
    df = pd.concat([pd.read_csv(f, sep=r"\s+", comment="#", names=cols) for f in files], ignore_index=True)
    nky = int(meta["nky"])
    if df.iky.nunique() != nky:
        print(f"finite {tag}: incomplete ky set ({df.iky.nunique()}/{nky})"); return None, None
    df["n"] = 2 * lp.fa2w(df.fa) / np.pi * df.img
    df["even"] = df.iky % 2 == 0
    g = df.groupby(["site", "ch", "fa", "eps"], as_index=False).n.mean()
    gh = df[df.even].groupby(["site", "ch", "fa", "eps"], as_index=False).n.mean()
    out = {}
    for (s, ch, fa), h in g.groupby(["site", "ch", "fa"]):
        h = h.sort_values("eps")
        hh = gh[(gh.site == s) & (gh.ch == ch) & (gh.fa == fa)].sort_values("eps")
        out[(int(s), ch, fa)] = dict(n_eps2=h.n.values[0], n_eps=h.n.values[1], ex=2 * h.n.values[0] - h.n.values[1],
                                     ex_half=2 * hh.n.values[0] - hh.n.values[1])
    return out, meta


def analyze_finite():
    d = os.path.join(RES, "finite")
    H, mh = _finite_ldos(d, "hom")
    S, ms = _finite_ldos(d, "strip8")
    if H is None or S is None:
        print("finite: no data"); return None
    names = [l.split()[0] for l in open(os.path.join(HERE, "sites_finite.txt")).read().split("\n")[1:] if l.strip()]
    xs = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(HERE, "sites_finite.txt")).read().split("\n")[1:] if l.strip()}
    chans = {"ux": ["fx"], "uy": ["fy"], "uz": ["fz"], "u": ["fx", "fy", "fz"], "uxy": ["fx", "fy"],
             "SiV": ["D:SiVx", "D:SiVy"]}

    def val(R, s, op, fa, key="ex"):
        return sum(R[(s, c, fa)][key] for c in chans[op])
    # homogeneous strip vs analytic 2D bulk (PML + ky quadrature check), single damping and extrapolated
    errs, errs1 = [], []
    for (s, c, fa) in [k for k in H if k[1] == "fx"]:
        for op in ("ux", "uy", "uz", "u", "SiV"):
            b = lp.bulk2d(np.array([lp.fa2w(fa)]), op)[0]
            errs.append(abs(val(H, s, op, fa) / b - 1))
            errs1.append(abs(val(H, s, op, fa, "n_eps") / b - 1))
    eh, eh1 = max(errs), max(errs1)
    check("finite", "homogeneous strip with PML, ky-averaged, vs analytic 2D bulk (3 positions, 2 frequencies, 5 operators)",
          f"single damping (eps/w = 0.5 %): max |ratio-1| = {eh1:.3f}; extrapolated: {eh:.3f}",
          "single eps < 0.05, extrapolated < 0.12", eh1 < 0.05 and eh < 0.12,
          note="the extrapolation 2n(eps/2) - n(eps) doubles the error of the 64-value ky quadrature at eps/2 "
               "(sharper features at the bulk-wave thresholds); it is needed only where the damping tail dominates (in the gap)")
    num("homstrip", eh * 100, "{:.1f}"); num("homstripone", eh1 * 100, "{:.1f}")
    # crystal strip
    fas = sorted({k[2] for k in S})
    prof = {}
    for fa in fas:
        for op in ("u", "SiV", "uz", "uxy"):
            b = lp.bulk2d(np.array([lp.fa2w(fa)]), "ux")[0] * 2 if op == "uxy" else lp.bulk2d(np.array([lp.fa2w(fa)]), op)[0]
            prof[(fa, op)] = {n: val(S, i, op, fa) / b for i, n in enumerate(names)}
    # mirror symmetry of the strip: node_x0 <-> node_x8
    sym = max(abs(prof[(fa, op)]["node_x0"] / prof[(fa, op)]["node_x8"] - 1) for fa in fas for op in ("u", "SiV"))
    check("finite", "mirror symmetry of the 8-row crystal: F(node at x=0) = F(node at x=8a)", f"max diff {sym:.1e}",
          "< 2e-2", sym < 2e-2)
    # ky-grid indicator
    kyc = []
    for (s, c, fa), v in S.items():
        if abs(v["ex"]) > 1e-3 * max(abs(w["ex"]) for w in S.values()):
            kyc.append(abs(v["ex_half"] / v["ex"] - 1))
    kyq = float(np.median(kyc)); kyx = float(np.max(kyc))
    # per frequency (sites on the node and web lines)
    import collections
    byf = collections.defaultdict(list)
    mxv = max(abs(w["ex"]) for w in S.values())
    for (si, c, fa), v in S.items():
        if abs(v["ex"]) > 1e-6 * mxv and (names[si].startswith("node") or names[si].startswith("web")):
            byf[fa].append(abs(v["ex_half"] / v["ex"] - 1))
    gapf = [fa for fa in byf if GAP_REPORT["complete"][0] < fa < GAP_REPORT["complete"][1]]
    passf = [fa for fa in byf if fa not in gapf]
    if gapf:
        g_ = np.concatenate([byf[f] for f in gapf])
        num("kygapmed", 100 * np.median(g_), "{:.1f}"); num("kygapmax", 100 * np.max(g_), "{:.0f}")
    if passf:
        p_ = np.concatenate([byf[f] for f in passf])
        num("kypassmed", 100 * np.median(p_), "{:.1f}"); num("kypassmax", 100 * np.max(p_), "{:.0f}")
        num("kypassninety", 100 * np.percentile(p_, 90), "{:.0f}")
    check("finite", "ky quadrature: 32 vs 64 ky values (median over sites/channels/frequencies)",
          f"median {kyq * 100:.1f} %, max {kyx * 100:.0f} %", "median < 5 %", kyq < 0.05)
    num("kyq", kyq * 100, "{:.1f}"); num("kyx", kyx * 100, "{:.0f}")
    # decay inside the crystal along the node line, ky-averaged LDOS: two-sided model (both surfaces)
    fit = {}
    xin = [float(i) for i in range(1, 8)]
    for fa in fas:
        for op in ("u", "SiV", "uz", "uxy"):
            F = np.array([prof[(fa, op)][f"node_x{i}"] for i in range(1, 8)])
            if np.all(F > 0):
                tk, rr = fit_two_sided(xin, F)
                fit[(fa, op)] = dict(slope=-tk, rms=rr, F=F.tolist())
    # per-ky decay at the smallest ky (~0) vs the complex band structure along Gamma-X (k_y = 0)
    import pandas as pd
    raw = pd.concat([pd.read_csv(f, sep=r"\s+", comment="#", names="iky kyred fa eps site ch reg img".split())
                     for f in sorted(glob.glob(os.path.join(d, "finite_strip8_p*.dat")))], ignore_index=True)
    r0 = raw[raw.iky == 0]
    cbs = _cbs_kappa()
    cmp_cbs = []
    for fa, pol, chs in ((2070.0, "in", ["fx", "fy"]), (2070.0, "out", ["fz"]), (2000.0, "in", ["fx", "fy"]),
                         (2140.0, "out", ["fz"]), (1750.0, "out", ["fz"]), (2300.0, "in", ["fx", "fy"])):
        if fa not in fas or cbs is None or (fa, pol) not in cbs:
            continue
        vals = []
        for i in range(1, 8):
            si = names.index(f"node_x{i}")
            tot = 0.0
            for ch in chs:
                h = r0[(r0.site == si) & (r0.ch == ch) & (r0.fa == fa)].sort_values("eps")
                tot += 2 * h.img.values[0] - h.img.values[1]
            vals.append(tot)
        vals = np.array(vals)
        if np.all(vals > 0):
            tk, rr = fit_two_sided(xin, vals)
            cmp_cbs.append(dict(fa=fa, pol=pol, slope_strip=-tk, rms=rr, two_kappa_cbs=-2 * cbs[(fa, pol)]))
    out_cbs = cmp_cbs
    if out_cbs:
        worst = max(abs(c["slope_strip"] / c["two_kappa_cbs"] - 1) for c in out_cbs)
        check("finite", "decay of the strip response at ky ~ 0 inside the crystal vs complex band structure (Gamma-X), "
              f"{len(out_cbs)} cases (frequency x polarisation)",
              "; ".join(f"{c['fa']:.0f}/{c['pol']}: {-c['slope_strip']:.2f} vs {-c['two_kappa_cbs']:.2f}" for c in out_cbs),
              "within 10 % (fit of n = C[e^{-2kx} + e^{-2k(8a-x)}], x = 1-7a)", worst < 0.10)
        flab = {1750.0: "A", 2000.0: "B", 2070.0: "C", 2140.0: "D", 2300.0: "E"}
        for c in out_cbs:
            NUM[f"cbs{flab[c['fa']]}{c['pol']}"] = f"{-c['two_kappa_cbs']:.2f}"
            NUM[f"strip{flab[c['fa']]}{c['pol']}"] = f"{-c['slope_strip']:.2f}"
    if 2070.0 in fas:
        for op, oc in (("u", "u"), ("SiV", "s")):
            Fn = [prof[(2070.0, op)][f"node_x{i}"] for i in range(0, 5)]
            facs = [Fn[i] / Fn[i + 1] for i in range(4)]
            num(f"rowfacmin{oc}", min(facs[:3]), "{:.1f}"); num(f"rowfacmax{oc}", max(facs[:3]), "{:.1f}")
            num(f"drop{oc}", Fn[0] / Fn[4], "{:.0f}")
            num(f"Ftwo{oc}", Fn[2], "{:.3f}")
            num(f"invFone{oc}", 1 / Fn[1], "{:.1f}"); num(f"invFtwo{oc}", 1 / Fn[2], "{:.0f}")
            num(f"invFcentre{oc}", 1 / Fn[4], "{:.0f}")
        if cbs is not None:
            for pol in ("in", "out"):
                if (2070.0, pol) in cbs:
                    num(f"cbsrow{pol}", np.exp(2 * cbs[(2070.0, pol)]), "{:.1f}")
    g = fit.get((2070.0, "u")); gs = fit.get((2070.0, "SiV"))
    if g and gs:
        num("kappau", -g["slope"] / 2, "{:.2f}"); num("kappas", -gs["slope"] / 2, "{:.2f}")
        num("twokappau", -g["slope"], "{:.2f}"); num("twokappas", -gs["slope"], "{:.2f}")
        for op, oc in (("u", "u"), ("SiV", "s")):
            num(f"Fcentre{oc}", prof[(2070.0, op)]["node_x4"], "{:.2g}")
            num(f"Fedge{oc}", prof[(2070.0, op)]["node_x0"], "{:.2f}")
            num(f"Fbulkside{oc}", prof[(2070.0, op)]["bulkN_x-1"], "{:.2f}")
            num(f"Fone{oc}", prof[(2070.0, op)]["node_x1"], "{:.2f}")
    out = dict(prof={f"{fa}|{op}": v for (fa, op), v in prof.items()}, fit={f"{fa}|{op}": v for (fa, op), v in fit.items()},
               hom_err=eh, sym=sym, cbs=out_cbs, kyq=kyq, kyx=kyx)
    # compare the crystal centre with the infinite crystal (triangle LDOS averaged over +-25 m/s)
    z = os.path.join(ANA, "ldos2d.npz")
    if os.path.exists(z):
        Z = np.load(z)
        cmp_ = []
        lines = []
        for fa in fas:
            m = abs(Z["fa"] - fa) <= 25
            r = [f"{fa:.0f}"]
            for site_inf, site_fin in (("node", "node_x4"), ("web", "web_x4")):
                for op in ("u", "SiV"):
                    Finf = float((Z[f"n__{site_inf}__{op}"][m] / Z[f"bulk__{op}"][m]).mean())
                    Ffin = prof[(fa, op)][site_fin]
                    cmp_.append(dict(fa=fa, site=site_fin, op=op, finite=Ffin, infinite=Finf))
                    r.append(f"{sig(Ffin, 2) if Ffin >= 1e-3 else fmt_sci_plain(Ffin)} / "
                             f"{sig(Finf, 2) if Finf >= 1e-3 else ('0' if Finf < 1e-12 else fmt_sci_plain(Finf))}")
            lines.append(" & ".join(r) + "\\\\")
        out["centre_vs_infinite"] = cmp_
        tex = ("\\begin{tabular}{lrrrr}\\toprule\n $f\\cdot a$ (m/s) & node $F_u$ & node $F_{\\rm SiV}$ & web $F_u$ & web $F_{\\rm SiV}$\\\\\\midrule\n"
               + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\n")
        open(os.path.join(GEN, "tab_finite_centre.tex"), "w").write(tex)
    json.dump(out, open(os.path.join(ANA, "summary_finite.json"), "w"), indent=1, default=float)
    rows_csv = []
    for n in names:
        r = {"site": n, "x_over_a": xs[n]}
        for fa in fas:
            for op in ("u", "uz", "uxy", "SiV"):
                r[f"F_{op}__{fa:.0f}"] = prof[(fa, op)][n]
        rows_csv.append(r)
    pd.DataFrame(rows_csv).to_csv(os.path.join(ANA, "F_finite_sites.csv"), index=False, float_format="%.6e")
    fig_finite(prof, names, xs, fas)
    return out


def fig_finite(prof, names, xs, fas):
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8), sharey=True)
    node = [n for n in names if n.startswith("bulkN") or n.startswith("node")]
    x = np.array([xs[n] for n in node])
    o = np.argsort(x)
    for ax, op, ttl in ((axs[0], "u", "(a) displacement $F_u$"), (axs[1], "SiV", "(b) SiV strain $F_{\\rm SiV}$")):
        ax.axvspan(0, 8, color=GAPC2, lw=0, zorder=0)
        for i, fa in enumerate(fas):
            F = np.array([prof[(fa, op)][n] for n in node])
            ax.semilogy(x[o], np.abs(F[o]), color=SERIES[i], marker="o", ms=3, lw=1.1, label=f"{fa:.0f} m/s")
        ax.axhline(1, color=INK2, lw=0.6, ls=":")
        ax.set_xlabel("position $x/a$ along the node line ($y = a/2$)")
        ax.set_title(ttl, loc="left")
        ax.text(4, ax.get_ylim()[0] if False else 1.3e-4, "crystal (8 rows of holes)", ha="center", fontsize=6.5, color=INK2)
        ax.text(-1.2, 1.3e-4, "bulk steel", ha="center", fontsize=6.5, color=INK2)
    axs[0].set_ylabel("$F = n/n^{\\rm bulk}_{\\rm 2D}$")
    axs[0].set_ylim(1e-4, 50)
    axs[1].legend(fontsize=6, loc="upper left", bbox_to_anchor=(1.01, 1.0), title="$f\\cdot a$", title_fontsize=6)
    savefig(fig, "fig_finite")


# ============================================================================= geometry figure
def fig_geometry():
    info = json.load(open(os.path.join(HERE, "sites_cell.json")))
    fig = plt.figure(figsize=(7.0, 4.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 0.75], hspace=0.12, wspace=0.05)
    STEEL = "#c9ced6"
    ax = fig.add_subplot(gs[0, 0])
    ax.add_patch(mpatches.Rectangle((-1.5, -1.5), 3, 3, fc=STEEL, ec="none"))  # noqa
    for i in range(-1, 2):
        for j in range(-1, 2):
            ax.add_patch(mpatches.Circle((i, j), lp.R_HOLE, fc="white", ec="none"))
    ax.add_patch(mpatches.Rectangle((-0.5, -0.5), 1, 1, fill=False, ec=BLUE, lw=1.4))
    ax.annotate("", xy=(0.5, 1.6), xytext=(-0.5, 1.6), arrowprops=dict(arrowstyle="<->", lw=0.7, color=INK))
    ax.text(0, 1.63, "$a$", ha="center", va="bottom")
    ax.text(0, 0, "hole\n(free\nsurface)", ha="center", va="center", fontsize=6, color=INK2)
    ax.set_xlim(-1.55, 1.55); ax.set_ylim(-1.55, 1.9); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("(a) crystal, $d/a = 0.8333$", loc="left")
    ax = fig.add_subplot(gs[0, 1])
    ax.add_patch(mpatches.Rectangle((-0.5, -0.5), 1, 1, fc=STEEL, ec=BLUE, lw=1.0))  # noqa
    ax.add_patch(mpatches.Circle((0, 0), lp.R_HOLE, fc="white", ec=INK2, lw=0.6))
    dist = np.array([v[2] for v in info.values()])
    xy = np.array([[v[0], v[1]] for v in info.values()])
    sc = ax.scatter(xy[:, 0], xy[:, 1], c=np.log10(dist), cmap=LinearSegmentedColormap.from_list("b", ["#cce3fd", "#257de0", "#0e3d7e"]),
                    s=14, edgecolor="white", linewidth=0.5, zorder=3)
    for nm, lab, tx, ty in (("node", "node centre", 0.30, 0.53), ("web", "web centre", 0.36, -0.30),
                            ("w45_d0.0025", "near surface", 0.05, 0.22), ("w0_d0.0025", "", 0.0, 0.0)):
        if not lab:
            continue
        x, y = info[nm][0], info[nm][1]
        ax.annotate(lab, (x, y), xytext=(tx, ty), fontsize=6.5, ha="center", color=INK,
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2))
    ax.set_xlim(-0.56, 0.56); ax.set_ylim(-0.56, 0.56); ax.set_aspect("equal"); ax.axis("off")
    cb = fig.colorbar(sc, ax=ax, shrink=0.7, pad=0.01)
    cb.set_label("$\\log_{10}(\\delta/a)$", fontsize=6.5); cb.ax.tick_params(labelsize=6)
    ax.set_title("(b) emitter sites (unit cell)", loc="left")
    ax = fig.add_subplot(gs[1, :])
    xL, xR = -5, 13
    ax.add_patch(mpatches.Rectangle((xL, -0.5), xR - xL, 1, fc=STEEL, ec="none"))
    ax.add_patch(mpatches.Rectangle((xL, -0.5), 2, 1, fc="#f2a600", alpha=0.35, ec="none"))
    ax.add_patch(mpatches.Rectangle((xR - 2, -0.5), 2, 1, fc="#f2a600", alpha=0.35, ec="none"))
    for i in range(8):
        for j in (-1, 0, 1):
            c = mpatches.Circle((i + 0.5, j), lp.R_HOLE, fc="white", ec="none")
            ax.add_patch(c); c.set_clip_path(mpatches.Rectangle((xL, -0.5), xR - xL, 1, transform=ax.transData))
    fs = [l.split() for l in open(os.path.join(HERE, "sites_finite.txt")).read().split("\n")[1:] if l.strip()]
    for nm, x, y in fs:
        x, y = float(x), float(y)
        col = ORANGE if (nm.startswith("node") or nm.startswith("bulkN")) else (AQUA if (nm.startswith("web") or nm.startswith("bulkW")) else MAGENTA)
        ax.plot(x, min(y, 0.47), marker="o", ms=2.6, color=col, mec="white", mew=0.3, zorder=4)
    ax.text(-4, 0.62, "PML", fontsize=6, ha="center"); ax.text(12, 0.62, "PML", fontsize=6, ha="center")
    ax.text(-1.5, 0.62, "bulk steel", fontsize=6, ha="center"); ax.text(4, 0.62, "8 rows of holes", fontsize=6, ha="center")
    ax.text(10, 0.62, "bulk steel", fontsize=6, ha="center")
    ax.text(-4.9, -0.85, "sites:", fontsize=6, color=INK)
    ax.text(-3.6, -0.85, "nodes ($y=a/2$)", fontsize=6, color=ORANGE)
    ax.text(-0.4, -0.85, "webs ($y=0$)", fontsize=6, color=AQUA); ax.text(2.4, -0.85, "near hole walls", fontsize=6, color=MAGENTA)
    ax.annotate("", xy=(xR + 0.3, 0.5), xytext=(xR + 0.3, -0.5), arrowprops=dict(arrowstyle="<->", lw=0.7))
    ax.text(xR + 0.45, 0, "$a$, Bloch $k_y$", fontsize=6, va="center", rotation=90)
    ax.set_xlim(xL - 0.2, xR + 1.2); ax.set_ylim(-1.0, 0.9); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("(c) finite crystal (strip, periodic in $y$)", loc="left")
    savefig(fig, "fig_geometry")


# ============================================================================= T1 tables (1/F)
def tables_t1():
    def inv(F):
        if F is None or not np.isfinite(F):
            return "--"
        if F < 1e-12:
            return "$\\infty$"
        v = 1.0 / F
        return sig(v, 2) if v < 100 else (f"{v:.0f}" if v < 1e4 else fmt_sci_plain(v))
    j2 = os.path.join(ANA, "summary_2d.json"); j3 = os.path.join(ANA, "summary_3d.json"); jf = os.path.join(ANA, "summary_finite.json")
    S2 = json.load(open(j2)) if os.path.exists(j2) else None
    S3 = json.load(open(j3)) if os.path.exists(j3) else None
    sites = [("w45_d0.0025", "near hole surface (45°), $\\delta=0.0025a$"), ("w0_d0.0025", "near hole surface (0°), $\\delta=0.0025a$"),
             ("web", "web centre, $\\delta=0.083a$"), ("w45_d0.1", "$\\delta=0.1a$ (45°)"), ("node", "node centre, $\\delta=0.29a$")]
    w2 = [("B", 1), ("C", 2), ("D", 3), ("E", 4), ("F", 5)]
    w3 = [("C", 2), ("D", 3), ("F", 5)]
    lines = []
    for op, lab in (("u", "displacement coupling"), ("SiV", "SiV strain coupling")):
        lines.append(f"\\multicolumn{{9}}{{l}}{{\\textit{{{lab}}}}}\\\\")
        for s, sl in sites:
            r = [sl.replace("°", "$^\\circ$")]
            for wn, i in w2:
                r.append(inv(S2["F_windows"][f"{s}|{op}"][i]) if S2 else "--")
            for wn, i in w3:
                if S3 and f"{s}|{op}" in S3["win"]:
                    r.append(inv(S3["win"][f"{s}|{op}"][i]))
                else:
                    r.append("--")
            lines.append(" & ".join(r) + "\\\\")
    tex = ("\\begin{tabular}{lrrrrr|rrr}\\toprule\n & \\multicolumn{5}{c|}{2D, $k_z=0$ (line emitter / 2D model)} & "
           "\\multicolumn{3}{c}{3D point emitter}\\\\\n site & B & C & D & E & F & C & D & F\\\\\\midrule\n"
           + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\n")
    open(os.path.join(GEN, "tab_t1.tex"), "w").write(tex)
    if os.path.exists(jf):
        SF = json.load(open(jf))
        prof0 = SF["prof"]
        prof = {f"{float(k.split('|')[0])}|{k.split('|')[1]}": v for k, v in prof0.items()}   # keys "1400.0|u"
        fas = sorted({float(k.split("|")[0]) for k in prof})
        pos = [("bulkN_x-2", "$-2a$ (bulk steel)"), ("bulkN_x-1", "$-a$ (bulk steel)"), ("bulkN_x-0.25", "$-0.25a$"),
               ("node_x0", "$0$ (crystal edge)"), ("node_x1", "$a$"), ("node_x2", "$2a$"), ("node_x3", "$3a$"), ("node_x4", "$4a$ (centre)")]
        lines = []
        for op, lab in (("u", "displacement"), ("SiV", "SiV strain")):
            lines.append(f"\\multicolumn{{{len(fas) + 1}}}{{l}}{{\\textit{{{lab} coupling}}}}\\\\")
            for nm, pl in pos:
                r = [pl] + [inv(prof[f"{fa}|{op}"][nm]) for fa in fas]
                lines.append(" & ".join(r) + "\\\\")
        tex = ("\\begin{tabular}{l" + "r" * len(fas) + "}\\toprule\n position $x$ on the node line & "
               + " & ".join(f"{fa:.0f}\\ms" for fa in fas) + "\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\n")
        open(os.path.join(GEN, "tab_t1_finite.tex"), "w").write(tex)


# ============================================================================= main
def write_numbers(groups_run):
    import re
    # merge with the results of earlier (partial) runs so that sections can be re-analysed separately
    jn = os.path.join(ANA, "numbers.json")
    allnum = json.load(open(jn)) if os.path.exists(jn) else {}
    allnum.update(NUM)
    json.dump(allnum, open(jn, "w"), indent=1)
    jc = os.path.join(ANA, "checks.json")
    old = json.load(open(jc)) if os.path.exists(jc) else []
    ran = set(groups_run)
    keep = [c for c in old if c.get("section") not in ran]
    CHECKS[:] = keep + CHECKS
    order = ["solver", "2D", "dense", "forced", "mesh", "wedge", "3D", "finite"]
    CHECKS.sort(key=lambda c: order.index(c["group"]) if c["group"] in order else 99)
    seen = {}
    for k in list(allnum):
        key = "".join(ch for ch in k if ch.isalpha())
        if key in seen and seen[key] != k:
            print(f"WARNING: macro name collision {k} / {seen[key]} -> dropping {k}")
            del allnum[k]
        seen[key] = k
    with open(os.path.join(GEN, "numbers.tex"), "w") as f:
        for k, v in allnum.items():
            key = "".join(ch for ch in k if ch.isalpha())
            f.write(f"\\newcommand{{\\v{key}}}{{{v}}}\n")
    # fallbacks for numbers that are not computed yet (draft builds)
    used = set()
    for fn in glob.glob(os.path.join(HERE, "report", "sections", "*.tex")) + [os.path.join(HERE, "report", "report.tex")]:
        used |= set(re.findall(r"\\(v[a-zA-Z]+)", open(fn).read()))
    with open(os.path.join(GEN, "defaults.tex"), "w") as f:
        for m in sorted(used):
            f.write(f"\\providecommand{{\\{m}}}{{\\textbf{{??}}}}\n")
    # placeholders for figures and tables of sections that have not been computed (draft builds only)
    for fn in glob.glob(os.path.join(HERE, "report", "sections", "*.tex")):
        txt = open(fn).read()
        for fig in re.findall(r"includegraphics\[[^]]*\]\{generated/([^}]+\.pdf)\}", txt):
            if not os.path.exists(os.path.join(GEN, fig)):
                f0, ax0 = plt.subplots(figsize=(4, 1)); ax0.axis("off")
                ax0.text(0.5, 0.5, f"{fig}: not computed yet", ha="center", va="center")
                f0.savefig(os.path.join(GEN, fig)); plt.close(f0)
        for tab in re.findall(r"input\{generated/(tab_[^}]+\.tex)\}", txt):
            if not os.path.exists(os.path.join(GEN, tab)):
                open(os.path.join(GEN, tab), "w").write("(not computed yet)\n")
    def esc(t):
        t = str(t)
        rep = {"\\": "\\textbackslash{}", "&": "\\&", "%": "\\%", "$": "\\$", "#": "\\#", "_": "\\_",
               "{": "\\{", "}": "\\}", "~": "\\textasciitilde{}", "^": "\\textasciicircum{}",
               "<": "\\textless{}", ">": "\\textgreater{}", "|": "\\textbar{}"}
        return "".join(rep.get(ch, ch) for ch in t)
    rows = []
    for i, c in enumerate(CHECKS):
        note = f" \\newline\\emph{{{esc(c['note'])}}}" if c.get("note") else ""
        rows.append(f"{i + 1} & {esc(c['group'])} & {esc(c['name'])}{note} & {esc(c['value'])} & {esc(c['criterion'])} & \\textbf{{{c['status']}}}\\\\")
    tex = ("\\begin{longtable}{rp{0.06\\linewidth}p{0.35\\linewidth}p{0.19\\linewidth}p{0.16\\linewidth}l}\n"
           "\\caption{Automated numerical and sanity checks (computed by \\texttt{analyze.py}).}\\label{tab:checks}\\\\\\toprule\n"
           "\\# & group & check & value & criterion & status\\\\\\midrule\\endhead\n" + "\n".join(rows)
           + "\n\\bottomrule\\end{longtable}\n")
    open(os.path.join(GEN, "tab_checks.tex"), "w").write(tex)
    npass = sum(c["status"] == "PASS" for c in CHECKS)
    num("npass", npass, "{:d}"); num("nchecks", len(CHECKS), "{:d}")
    with open(os.path.join(GEN, "numbers.tex"), "a") as f:
        f.write(f"\\newcommand{{\\vnpass}}{{{npass}}}\n\\newcommand{{\\vnchecks}}{{{len(CHECKS)}}}\n")
    json.dump(CHECKS, open(os.path.join(ANA, "checks.json"), "w"), indent=1)
    print(f"{npass} of {len(CHECKS)} checks passed")


if __name__ == "__main__":
    which = sys.argv[1:] or ["all"]
    if "all" in which:
        which = ["2d", "forced", "dense", "mesh", "wedge", "3d", "finite"]
    if "2d" in which:
        fig_geometry()
    fns = {"2d": "analyze_2d", "forced": "analyze_forced", "dense": "analyze_dense", "mesh": "analyze_mesh",
           "wedge": "analyze_wedge", "3d": "analyze_3d", "finite": "analyze_finite"}
    for w in which:
        CURRENT["section"] = w
        f = globals().get(fns[w])
        if f is None:
            print(f"{w}: not implemented yet"); continue
        try:
            f()
        except Exception as exc:
            import traceback; traceback.print_exc()
            check(w, "analysis section ran", f"exception: {exc}", "no exception", False)
    try:
        tables_t1()
    except Exception as exc:
        print("tables_t1:", exc)
    write_numbers(which)
