#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_report.py -- builds the LaTeX report (report.pdf) of the phononic-crystal study.

Reads ../results (written by ../run_all.py), draws vector figures sized for A4,
writes every number into generated/results.tex (LaTeX macros) and generated/tab_*.tex
(tables), then compiles report.tex with latexmk or pdflatex if available.

Usage:  python3 report/make_report.py [--results DIR] [--no-compile]
"""

import argparse
import math
import os
import shutil
import subprocess
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
HERE = os.path.dirname(os.path.abspath(__file__))
STUDY = os.path.dirname(HERE)
sys.path.insert(0, STUDY)
import plot_results as pr  # noqa: E402

GEN = os.path.join(HERE, "generated")


def newfig(w, h):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    try:
        f = Figure(figsize=(w, h), layout="constrained", dpi=100)
    except TypeError:
        f = Figure(figsize=(w, h), constrained_layout=True, dpi=100)
    FigureCanvasAgg(f)
    return f


def style():
    pr.apply_style()
    for k, v in {"font.size": 7.6, "axes.titlesize": 8.0, "axes.labelsize": 7.6, "xtick.labelsize": 7.0,
                 "ytick.labelsize": 7.0, "legend.fontsize": 6.6, "lines.linewidth": 1.4,
                 "axes.titlelocation": "left", "pdf.fonttype": 42}.items():
        try:
            matplotlib.rcParams[k] = v
        except (KeyError, ValueError):
            pass


def save(fig, name):
    fig.savefig(os.path.join(GEN, name), dpi=300)


# ----------------------------------------------------------------------------- figures
def fig_geometry(R):
    fig = newfig(6.6, 2.45)
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.08, 1.0])
    dA = R.mesh_info.get("dA", 0.83333)
    from matplotlib.patches import Rectangle, Circle
    ax = fig.add_subplot(gs[0, 0])
    ax.add_patch(Rectangle((-1.5, -1.5), 3, 3, fc=pr.STEEL, ec="none"))
    for i in range(-1, 2):
        for j in range(-1, 2):
            ax.add_patch(Circle((i, j), dA / 2, fc=pr.SURF, ec="none"))
    ax.add_patch(Rectangle((-0.5, -0.5), 1, 1, fill=False, ec=pr.SLOT[0], lw=1.6))
    ax.annotate("", xy=(dA / 2, 0), xytext=(-dA / 2, 0), arrowprops=dict(arrowstyle="<->", lw=0.8, color=pr.INK))
    ax.text(0, 0.06, "d", ha="center", va="bottom", fontsize=8)
    ax.annotate("", xy=(0.0, 1.62), xytext=(-1.0, 1.62), arrowprops=dict(arrowstyle="<->", lw=0.8, color=pr.INK))
    ax.text(-0.5, 1.66, "a", ha="center", va="bottom", fontsize=8)
    ax.set_xlim(-1.55, 1.55)
    ax.set_ylim(-1.55, 1.9)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(a) holes in steel, d/a = %.4f" % dA)
    ax = fig.add_subplot(gs[0, 1])
    m = R.mesh
    ax.triplot(m["pts"][:, 0], m["pts"][:, 1], m["tri"], color=pr.INK2, lw=0.25)
    for labs, col, name in (((1, 3), pr.SLOT[0], "periodic 1↔3"), ((2, 4), pr.SLOT[1], "periodic 2↔4"),
                            ((5,), pr.SLOT[2], "free hole, T·n = 0")):
        sel = np.isin(m["elabel"], labs)
        first = True
        for sg in m["pts"][m["edges"][sel]]:
            ax.plot(sg[:, 0], sg[:, 1], color=col, lw=1.6, solid_capstyle="butt", label=name if first else None)
            first = False
    ax.set_aspect("equal")
    ax.set_xlim(-0.52, 0.52)
    ax.set_ylim(-0.52, 0.52)
    ax.axis("off")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.0), ncol=3, fontsize=5.8, handlelength=1.2, columnspacing=0.8)
    ax.set_title("(b) mesh: %d triangles, %d DOFs" % (len(m["tri"]), int(R.mesh_info["ndof_P2x3_periodic"])))
    ax = fig.add_subplot(gs[0, 2])
    q = R.mq
    ax.hist(q["q"], bins=np.linspace(0.5, 1.0, 21), color=pr.SLOT[0], ec=pr.SURF, lw=0.6)
    ax.set_xlabel("element quality q (1 = equilateral)")
    ax.set_ylabel("triangles")
    ax.set_title("(c) element quality")
    ax.text(0.04, 0.95, "min %.2f\nmean %.2f" % (q["q"].min(), q["q"].mean()), transform=ax.transAxes,
            va="top", fontsize=7, color=pr.INK)
    save(fig, "fig_geometry_mesh.pdf")


def fig_bands(R):
    fig = newfig(6.6, 4.4)
    gs = fig.add_gridspec(1, 2)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    for ax, fam, ttl, bg in ((ax1, "in", "(a) in-plane polarization (u1, u2)", pr.BOOK_GAP_IN),
                             (ax2, "out", "(b) out-of-plane polarization (u3)", pr.BOOK_GAP_OUT)):
        pr.draw_bands(ax, R, fam, label_bands=False, compact=True)
        for yv in bg:
            ax.axhline(yv, color=pr.INK2, lw=0.9, ls=(0, (5, 3)), zorder=2)
        ax.set_title(ttl)
        ax.set_xlabel("reduced wavenumber ka/2π")
    ax1.set_ylabel("reduced frequency f·a (m/s)")
    pr.plt_setp_hide_ylabels(ax2)
    h = [Line2D([], [], color=pr.SLOT[0], lw=1.4, label="this work (FreeFem++, P2)"),
         Line2D([], [], ls="none", marker="o", mfc="none", mec=pr.SLOT[1], ms=3.6, label="book data file"),
         Patch(fc=pr.GAPFILL, label="gap of this polarization"),
         Patch(fc=pr.GAPBOTH, label="complete gap, all polarizations"),
         Line2D([], [], color=pr.INK2, lw=0.9, ls=(0, (5, 3)), label="gap edges drawn in book Fig. 6.12")]
    try:
        fig.legend(handles=h, loc="outside lower center", ncol=3, fontsize=6.6, frameon=False)
    except (ValueError, TypeError):            # matplotlib < 3.7
        fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.08), ncol=3, fontsize=6.6, frameon=False)
    for a in (ax1, ax2):
        leg = a.get_legend()
        if leg:
            leg.remove()
    save(fig, "fig_bands.pdf")


def fig_modes(R):
    fig = newfig(6.6, 5.6)
    fr, p3, data = R.modes["X"]
    xin = [m for m in R.x_point_inplane() if m[4] < 0.5][:4]
    xout = [m for m in R.x_point_inplane() if m[4] >= 0.5][:4]
    gs = fig.add_gridspec(3, 5, width_ratios=[1, 1, 1, 1, 0.06])
    cmap = pr.cmap_from(pr.DIVERGING, "div")
    from matplotlib.patches import Circle
    dA = R.mesh_info.get("dA", 0.83333)

    def field(i):
        u = [data[:, 2 + 6 * i + 2 * c] + 1j * data[:, 3 + 6 * i + 2 * c] for c in range(3)]
        phi = 0.5 * np.angle(np.sum(u[0] ** 2 + u[1] ** 2 + u[2] ** 2))
        ur = [np.real(c * np.exp(-1j * phi)) for c in u]
        mx = max(np.abs(c).max() for c in ur)
        return [c / mx for c in ur]
    last = None
    for col in range(4):
        for row in range(3):
            ax = fig.add_subplot(gs[row, col])
            mode = xin[col] if row < 2 else xout[col]
            val = field(mode[0])[row if row < 2 else 2]
            last = ax.tripcolor(data[:, 0], data[:, 1], R.mesh["tri"], val, shading="gouraud", cmap=cmap,
                                vmin=-1, vmax=1, rasterized=True)
            ax.add_patch(Circle((0, 0), dA / 2, fc="none", ec=pr.AXIS, lw=0.5))
            ax.set_xlim(-0.5, 0.5)
            ax.set_ylim(-0.5, 0.5)
            ax.set_aspect("equal")
            ax.axis("off")
            if row == 0:
                ax.set_title("%.1f m/s\nRe u1, p1 = %.3f" % (mode[1], mode[2]), fontsize=7)
            elif row == 1:
                ax.set_title("Re u2, p2 = %.3f" % mode[3], fontsize=7)
            else:
                ax.set_title("%.1f m/s\nRe u3, p3 = %.3f" % (mode[1], mode[4]), fontsize=7)
    cax = fig.add_subplot(gs[:, 4])
    cb = fig.colorbar(last, cax=cax)
    cb.set_label("Re u (normalised per mode)")
    cb.outline.set_visible(False)
    save(fig, "fig_modes_X.pdf")


def fig_convergence(R):
    fig = newfig(6.6, 2.9)
    gs = fig.add_gridspec(1, 2)
    E = R.edges
    for col, key, ttl in ((0, "in_lo", "(a) lower edge: in-plane band 3 at Γ"),
                          (1, "out_hi", "(b) upper edge: out-of-plane band 2 at X")):
        ax = fig.add_subplot(gs[0, col])
        c = pr.EDGE_COL[key]
        ref = R.ref[key][0]
        for (st, od), colr, mk, lab in (((1, 1), pr.SLOT[0], "o", "P1 uniform"), ((1, 2), pr.SLOT[1], "s", "P2 uniform"),
                                        ((2, 2), pr.SLOT[2], "^", "P2 hole boundary only"),
                                        ((3, 2), pr.NEUTRAL, "D", "P2 bulk only")):
            s = E[(E[:, 0] == st) & (E[:, 1] == od)]
            s = s[np.argsort(s[:, 4])]
            err = np.abs(s[:, c] - ref) / ref
            k = err > 0
            ax.loglog(s[k, 4], err[k], color=colr, marker=mk, ms=3.8, mec=pr.SURF, mew=0.7, label=lab)
        p = R.production_edges()
        ax.loglog(p[4], abs(p[c] - ref) / ref, ls="none", marker="*", ms=10, mfc=pr.INK, mec=pr.SURF, mew=0.7,
                  label="production mesh", zorder=5)
        b = E[(E[:, 0] == 1) & (E[:, 1] == 2) & (E[:, 2] == 20)]
        if len(b):
            ax.loglog(b[0, 4], abs(b[0, c] - ref) / ref, ls="none", marker="o", ms=8, mfc="none", mec=pr.INK, mew=0.9,
                      label="book mesh (20 / 48)", zorder=5)
        ax.set_xlabel("degrees of freedom N")
        ax.set_ylabel("relative error")
        ax.set_title(ttl)
        if col == 0:
            ax.legend(loc="lower left", fontsize=6.0)
    save(fig, "fig_convergence.pdf")


def fig_verification(R):
    fig = newfig(6.6, 2.75)
    gs = fig.add_gridspec(1, 3)
    ax = fig.add_subplot(gs[0, 0])
    e = pr.empty_lattice_errors(R)
    for o, colr, mk in ((1, pr.SLOT[0], "o"), (2, pr.SLOT[1], "s")):
        ax.loglog(e[o]["ndof"], e[o]["err"], color=colr, marker=mk, ms=3.8, mec=pr.SURF, mew=0.7,
                  label="P%d (order %.2f)" % (o, e[o]["order"]))
    ax.set_xlabel("degrees of freedom N")
    ax.set_ylabel("max relative error")
    ax.set_title("(a) exact empty lattice")
    ax.legend(loc="lower left", fontsize=6.0)
    ax = fig.add_subplot(gs[0, 1])
    cur = pr.longwave_curves(R)
    hv = {0: pr.christoffel_velocities(R.hom, (1.0, 0.0)),
          1: pr.christoffel_velocities(R.hom, (math.sqrt(0.5), math.sqrt(0.5)))}
    for br, colr, lab in (("L", pr.SLOT[0], "L"), ("T", pr.SLOT[1], "T"), ("z", pr.SLOT[2], "u3")):
        for dd, mk, mfc in ((0, "o", colr), (1, "s", pr.SURF)):
            k, v = cur[(dd, br)]
            dev = np.abs(np.array(v) - hv[dd][br]) / hv[dd][br]
            ax.loglog(k, np.maximum(dev, 1e-12), color=colr, marker=mk, ms=3.2, mfc=mfc, mec=colr, mew=0.7, lw=1.0,
                      label="%s %s" % (lab, "ΓX" if dd == 0 else "ΓM"))
    ax.set_xlabel("ka/2π")
    ax.set_ylabel("|v_FEM − v_hom| / v_hom")
    ax.set_title("(b) long-wave limit")
    ax.legend(loc="upper left", fontsize=5.6, ncol=2)
    ax = fig.add_subplot(gs[0, 2])
    dev = pr.book_deviation(R)
    o = pr.path_order(R.keys)
    x = pr.path_x(R.keys[o, 0], R.keys[o, 2], R.keys[o, 3])
    for fam, b, colr, lab in (("in", 2, pr.SLOT[0], "in-plane band 3"), ("out", 1, pr.SLOT[1], "out-of-plane band 2")):
        ax.plot(x, 100 * dev[fam]["rel"][o, b], color=colr, lw=1.2, label=lab)
    ax.axhline(0, color=pr.AXIS, lw=0.6)
    ax.set_xlim(-1, 2)
    ax.set_xticks([-1, 0, 1, 2])
    ax.set_xticklabels(["M", "Γ", "X", "M"])
    ax.set_ylabel("this work − book data (%)")
    ax.set_title("(c) vs book data")
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.62), fontsize=6.0)
    save(fig, "fig_verification.pdf")


def fig_transmission(R):
    fig = newfig(6.6, 3.9)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.6, 0.75], width_ratios=[0.55, 1.0])
    sel = R.keys[:, 0] == 0
    kx = R.keys[sel, 2]
    F = R.fam["out"]
    X = sel & np.isclose(R.keys[:, 2], 0.5)
    o1X, o2X = F[X, 0][0], F[X, 1][0]
    fmax = 3100.0
    ax1 = fig.add_subplot(gs[0, 0])
    oo = np.argsort(kx)
    for b in range(F.shape[1]):
        ax1.plot(kx[oo], F[sel, b][oo], color=pr.SLOT[0], lw=1.4)
    for ax in (ax1,):
        ax.axhspan(o1X, o2X, color="#e9f2fc", lw=0, zorder=0.6)
        ax.axhspan(R.complete[0][0], R.complete[0][1], color=pr.GAPBOTH, lw=0, zorder=0.7)
    ax1.set_xlim(0, 0.5)
    ax1.set_ylim(0, fmax)
    ax1.set_xticks([0, 0.25, 0.5])
    ax1.set_xticklabels(["Γ", "0.25", "X"])
    ax1.set_ylabel("f·a (m/s)")
    ax1.set_title("(a) out-of-plane bands, ΓX")
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)
    t = R.trans
    ax2.axhspan(o1X, o2X, color="#e9f2fc", lw=0, zorder=0.6)
    ax2.axhspan(R.complete[0][0], R.complete[0][1], color=pr.GAPBOTH, lw=0, zorder=0.7)
    ax2.plot(10 * np.log10(np.maximum(t[:, 1], 1e-300)), t[:, 0], color=pr.SLOT[0], lw=1.4, zorder=3)
    ax2.set_xlim(-115, 5)
    ax2.set_xlabel("SH transmission |T|² (dB)")
    ax2.set_title("(b) SH transmission through 8 rows (normal incidence)")
    pr.plt_setp_hide_ylabels(ax2)
    ax3 = fig.add_subplot(gs[1, :])
    tf, tm = R.tfield, R.tmesh
    amp = 20 * np.log10(np.maximum(np.hypot(tf[:, 4], tf[:, 5]), 1e-12))
    tc = ax3.tripcolor(tf[:, 0], tf[:, 1], tm["tri"], amp, shading="gouraud", cmap=pr.cmap_from(pr.BLUE_RAMP, "b"),
                       vmin=-100, vmax=10, rasterized=True)
    ax3.set_xlim(tf[:, 0].min(), tf[:, 0].max())
    ax3.set_ylim(tf[:, 1].min(), tf[:, 1].max())
    ax3.set_aspect("equal", adjustable="box")
    ax3.set_yticks([])
    ax3.grid(False)
    ax3.set_xlabel("x / a")
    hg = pr.read_header_values(os.path.join(R.dir, "transmission_fields.dat"), "fa_gap")
    ax3.set_title("(c) |u3| (dB) at f·a = %.0f m/s, inside the complete gap" % (hg[0] if hg else 0))
    cb = fig.colorbar(tc, ax=ax3, shrink=0.9, pad=0.01)
    cb.set_label("dB")
    cb.outline.set_visible(False)
    save(fig, "fig_transmission.pdf")


# ----------------------------------------------------------------------------- numbers and tables
def tex_escape(s):
    rep = {"%": r"\%", "_": r"\_", "&": r"\&", "#": r"\#", "Γ": r"$\Gamma$", "λ": r"$\lambda$", "≤": r"$\le$",
           "≥": r"$\ge$", "≈": r"$\approx$", "−": "-", "→": r"$\to$", "∪": r"$\cup$", "|": r"$|$", "·": r"$\cdot$",
           "²": r"$^2$", "⁴": r"$^4$", "°": r"$^\circ$", "ρ": r"$\rho$", "ν": r"$\nu$", "∫": r"$\int$", "Σ": r"$\Sigma$",
           "ũ": r"$\tilde u$", "^": r"\^{}", "–": "--", "×": r"$\times$", "√": r"$\sqrt{}$", "✓": "ok", "Δ": r"$\Delta$",
           "<": r"$<$", ">": r"$>$", "~": r"$\sim$", "π": r"$\pi$", "↔": r"$\leftrightarrow$",
           "₁": r"$_1$", "₀": r"$_0$", "α": r"$\alpha$", "∝": r"$\propto$", "φ": r"$\varphi$"}
    import re
    out = []
    for ch in s:
        out.append(rep.get(ch, ch))
    t = "".join(c if ord(c) < 128 else "?" for c in "".join(out)).replace("$$", "")
    return re.sub(r"h\\\^\{\}([0-9.]+)", r"$h^{\1}$", t)


def sci(x, digits=1):
    """LaTeX scientific notation usable in text and math mode."""
    if x == 0 or not np.isfinite(x):
        return "\\ensuremath{0}"
    e = int(math.floor(math.log10(abs(x))))
    m = x / 10 ** e
    return "\\ensuremath{%.*f\\times10^{%d}}" % (digits, m, e)


def write_numbers(R, checks):
    lo, hi = R.complete[0]
    gi, go = R.main_gap("in"), R.main_gap("out")
    bl, bh = R.book_complete[0]
    p = R.production_edges()
    errs = {k: abs(p[c] - R.ref[k][0]) / R.ref[k][0] for k, c in pr.EDGE_COL.items()}
    b20 = R.edges[(R.edges[:, 0] == 1) & (R.edges[:, 1] == 2) & (R.edges[:, 2] == 20)][0]
    berrs = {k: (b20[c] - R.ref[k][0]) / R.ref[k][0] for k, c in pr.EDGE_COL.items()}
    e = pr.empty_lattice_errors(R)
    dev = pr.book_deviation(R)
    lw = pr.longwave_table(R)
    mt = R.mat
    lam, mu = mt["c12_Pa"], mt["c44_Pa"]
    E = mu * (3 * lam + 2 * mu) / (lam + mu)
    nu = lam / (2 * (lam + mu))
    run = R.run
    rl, rh = R.ref["in_lo"][0], R.ref["out_hi"][0]
    macros = {
        "dA": "%.4f" % R.mesh_info["dA"], "fillF": "%.4f" % R.mesh_info["fill_fraction_exact"],
        "cgLo": "%.2f" % lo, "cgHi": "%.2f" % hi, "cgWidth": "%.2f" % (hi - lo),
        "cgMid": "%.2f" % (0.5 * (lo + hi)), "cgRatio": "%.2f" % (200 * (hi - lo) / (hi + lo)),
        "inLo": "%.2f" % gi[1], "inHi": "%.2f" % gi[2], "outLo": "%.2f" % go[1], "outHi": "%.2f" % go[2],
        "inRatio": "%.1f" % (200 * (gi[2] - gi[1]) / (gi[2] + gi[1])),
        "outRatio": "%.1f" % (200 * (go[2] - go[1]) / (go[2] + go[1])),
        "refInLo": "%.2f" % R.ref["in_lo"][0], "refInHi": "%.2f" % R.ref["in_hi"][0],
        "refOutLo": "%.2f" % R.ref["out_lo"][0], "refOutHi": "%.2f" % R.ref["out_hi"][0],
        "refRatio": "%.2f" % (200 * (rh - rl) / (rh + rl)), "refWidth": "%.2f" % (rh - rl),
        "bookLo": "%.2f" % bl, "bookHi": "%.2f" % bh, "bookWidth": "%.2f" % (bh - bl),
        "bookRatio": "%.2f" % (200 * (bh - bl) / (bh + bl)),
        "widthGain": "%.1f" % (100 * ((rh - rl) / (bh - bl) - 1)),
        "errInLo": "%.3f" % (100 * errs["in_lo"]), "errInHi": "%.3f" % (100 * errs["in_hi"]),
        "errOutLo": "%.3f" % (100 * errs["out_lo"]), "errOutHi": "%.3f" % (100 * errs["out_hi"]),
        "bookErrInLo": "%+.2f" % (100 * berrs["in_lo"]), "bookErrInHi": "%+.2f" % (100 * berrs["in_hi"]),
        "bookErrOutLo": "%+.2f" % (100 * berrs["out_lo"]), "bookErrOutHi": "%+.2f" % (100 * berrs["out_hi"]),
        "ordInLo": "%.2f" % R.ref["in_lo"][1], "ordOutHi": "%.2f" % R.ref["out_hi"][1],
        "elOrdA": "%.2f" % e[1]["order"], "elOrdB": "%.2f" % e[2]["order"], "elErrB": sci(e[2]["err"][-1]),
        "devIn": "%.2f" % (100 * dev["in"]["max"]), "devOut": "%.2f" % (100 * dev["out"]["max"]),
        "nDof": "%d" % int(R.mesh_info["ndof_P2x3_periodic"]), "nTri": "%d" % int(R.mesh_info["nt"]),
        "nVert": "%d" % int(R.mesh_info["nv"]), "nnb": "%d" % int(R.mesh_info["nnb"]), "nni": "%d" % int(R.mesh_info["nni"]),
        "nnz": "%d" % int(run["matrix_nnz"]), "nev": "%d" % int(run["nev"]), "nk": "%d" % int(run["nk_per_segment"]),
        "maxRes": sci(run["max_residual"]), "maxIm": sci(run["max_imag_rel"]), "maxMix": sci(run["max_mix"]),
        "rhoSteel": "%.0f" % mt["rho_kg_m3"], "cOneOne": "%.1f" % (mt["c11_Pa"] / 1e9), "cOneTwo": "%.1f" % (mt["c12_Pa"] / 1e9),
        "cFourFour": "%.1f" % (mt["c44_Pa"] / 1e9), "cL": "%.1f" % R.cL, "cT": "%.1f" % R.cT,
        "Ey": "%.1f" % (E / 1e9), "poisson": "%.4f" % nu,
        "CHoneone": "%.2f" % (R.hom["C11H_Pa"] / 1e9), "CHonetwo": "%.2f" % (R.hom["C12H_Pa"] / 1e9),
        "CHsixsix": "%.3f" % (R.hom["C66H_Pa"] / 1e9), "CHfourfour": "%.2f" % (R.hom["C44H_Pa"] / 1e9),
        "rhoH": "%.1f" % R.hom["rhoH_kg_m3"], "lwMaxDev": sci(max(abs(v["fem"] - v["hom"]) / v["hom"] for v in lw)),
        "ebal": sci(np.abs(R.trans[:, 3]).max()),
        "wallTime": "%.0f" % R.timing.get("total", float("nan")),
        "ffVersion": "%s" % R.mesh_info.get("freefem_version", "?"),
        "nPass": "%d" % sum(c["status"] == "PASS" for c in checks), "nChecks": "%d" % len(checks),
        "aOneMmLo": "%.3f" % (lo / 1e3), "aOneMmHi": "%.3f" % (hi / 1e3),
    }
    with open(os.path.join(GEN, "results.tex"), "w", encoding="utf-8") as f:
        f.write("% generated by make_report.py -- do not edit\n")
        for k, v in macros.items():
            f.write("\\newcommand{\\%s}{%s}\n" % (k, v))
    # tables
    with open(os.path.join(GEN, "tab_checks.tex"), "w", encoding="utf-8") as f:
        f.write("\\begin{tabularx}{\\textwidth}{>{\\raggedright\\arraybackslash}p{0.27\\textwidth}"
                ">{\\raggedright\\arraybackslash}X>{\\raggedright\\arraybackslash}p{0.17\\textwidth}l}\n"
                "\\toprule\ncheck & value & criterion & status\\\\\n\\midrule\n")
        for c in checks:
            f.write("%s & %s & %s & %s \\\\\n" % (tex_escape(c["name"]), tex_escape(c["value"]), tex_escape(c["crit"]),
                                                  "\\textbf{%s}" % c["status"]))
        f.write("\\bottomrule\n\\end{tabularx}\n")
    xin = [m for m in R.x_point_inplane() if m[4] < 0.5][:4]
    bk = R.book
    bx = bk[(bk[:, 0] == 0) & np.isclose(bk[:, 2], 0.5) & np.isclose(bk[:, 3], 0.0)]
    bx = bx[np.argsort(bx[:, 5])]
    bk_rows = [(r[6], r[7], r[5]) for r in bx if r[8] < 0.5][:4]
    with open(os.path.join(GEN, "tab_pol.tex"), "w", encoding="utf-8") as f:
        f.write("\\begin{tabular}{ccccccc}\n\\toprule\nmode & $f\\!\\cdot\\!a$ (m/s) & $p_1$ & $p_2$ & "
                "book Fig.~6.12(b) $p_1/p_2$ & book data $f\\!\\cdot\\!a$ & book data $p_1/p_2$\\\\\n\\midrule\n")
        for i, (m, bp, bd) in enumerate(zip(xin, pr.BOOK_POL_X, bk_rows)):
            f.write("%d & %.2f & %.3f & %.3f & %.2f / %.2f & %.2f & %.3f / %.3f \\\\\n"
                    % (i + 1, m[1], m[2], m[3], bp[0], bp[1], bd[2], bd[0], bd[1]))
        f.write("\\bottomrule\n\\end{tabular}\n")
    with open(os.path.join(GEN, "tab_longwave.tex"), "w", encoding="utf-8") as f:
        f.write("\\begin{tabular}{llccc}\n\\toprule\ndirection & branch & homogenisation & FEM band slope & "
                "relative difference\\\\\n\\midrule\n")
        names = {"L": "quasi-longitudinal", "T": "quasi-shear (in-plane)", "z": "shear $u_3$ (out-of-plane)"}
        for v in lw:
            f.write("%s & %s & %.3f & %.3f & %s \\\\\n" % (v["dir"].replace("Γ", "$\\Gamma$"), names[v["branch"]],
                                                       v["hom"], v["fem"], sci(abs(v["fem"] - v["hom"]) / v["hom"])))
        f.write("\\bottomrule\n\\end{tabular}\n")
    q = R.mq
    mi = R.mesh_info
    with open(os.path.join(GEN, "tab_mesh.tex"), "w", encoding="utf-8") as f:
        rows = [("Boundary points", "%d per cell side, %d on the hole (book: 20 and 48)" % (mi["nnb"], mi["nni"])),
                ("Vertices / triangles / boundary edges", "%d / %d / %d" % (mi["nv"], mi["nt"], mi["nbe"])),
                ("Finite element", "P2 Lagrange for $u_1, u_2, u_3$, periodic"),
                ("Degrees of freedom / non-zeros", "%d / %d" % (mi["ndof_P2x3_periodic"], run["matrix_nnz"])),
                ("Element size $h_T$ (min / mean / max)", "%.4f / %.4f / %.4f $a$" % (q["h"].min(), q["h"].mean(), q["h"].max())),
                ("Quality $q$ (min / mean), angles", "%.3f / %.3f, %.1f$^\\circ$ -- %.1f$^\\circ$"
                 % (q["q"].min(), q["q"].mean(), q["amin"].min(), q["amax"].max())),
                ("Steel area (mesh vs exact)", "%.6f vs %.6f $a^2$" % (mi["solid_area_mesh"], mi["solid_area_exact"])),
                ("Hole perimeter (mesh vs exact)", "%.5f vs %.5f $a$" % (mi["hole_perimeter_mesh"], mi["hole_perimeter_exact"])),
                ("Shear wavelength / $h_{max}$", "%.1f at 3500 m/s, %.1f at the gap top" % (
                    R.cT / pr.FMAX / q["h"].max(), R.cT / hi / q["h"].max()))]
        f.write("\\begin{tabular}{ll}\n\\toprule\n")
        for a, b in rows:
            f.write("%s & %s \\\\\n" % (a, b))
        f.write("\\bottomrule\n\\end{tabular}\n")


def compile_pdf():
    tex = os.path.join(HERE, "report.tex")
    if shutil.which("latexmk"):
        cmd = ["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", "report.tex"]
    elif shutil.which("pdflatex"):
        cmd = ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "report.tex"]
    else:
        print("   no LaTeX found: figures and tables are in report/generated, compile report.tex yourself")
        return False
    for _ in range(1 if cmd[0] == "latexmk" else 2):
        r = subprocess.run(cmd, cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        if r.returncode != 0:
            print(r.stdout[-3000:])
            return False
    if shutil.which("latexmk"):
        subprocess.run(["latexmk", "-c"], cwd=HERE, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print("   report written: %s" % os.path.join(HERE, "report.pdf"))
    return os.path.isfile(tex)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=os.path.join(STUDY, "results"))
    ap.add_argument("--no-compile", action="store_true")
    a = ap.parse_args()
    if not os.path.isdir(GEN):
        os.makedirs(GEN)
    style()
    R = pr.Results(os.path.abspath(a.results))
    checks = pr.compute_checks(R)
    fig_geometry(R)
    fig_bands(R)
    fig_modes(R)
    fig_convergence(R)
    fig_verification(R)
    fig_transmission(R)
    write_numbers(R, checks)
    print("   report figures and tables written to %s" % GEN)
    if not a.no_compile:
        compile_pdf()
    return 0


if __name__ == "__main__":
    sys.exit(main())
