#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_results.py -- figures, benchmark comparison and verification summary for the
2D PHONONIC-crystal study: square lattice of cylindrical holes in steel, d/a = 0.8333
(V. Laude, "Phononic Crystals", Section 6.2.3, Fig. 6.12).

Reads the files written by the FreeFem++ scripts into results/ and builds:

  0  Summary          complete band gap + benchmark/verification checklist (PASS/WARN/FAIL)
  1  Model & mesh     crystal, FE mesh, mesh quality, mesh table, material (steel) table
  2  Band structure   in-plane and out-of-plane bands (as Fig. 6.12a) vs the book's data,
                      Brillouin zone, gap table against the book's values
  3  Bloch modes (X)  u1, u2 of the first four in-plane and u3 of the first four
                      out-of-plane Bloch waves at X with polarization contents (Fig. 6.12b)
  4  Verification     mesh convergence of the complete-gap edges, exact elastic
                      empty-lattice test, eigen-solver residuals and polarization purity,
                      difference to the book's data, long-wavelength (homogenisation) limit
  5  Cross-checks     SH-wave transmission through 8 rows vs the out-of-plane bands,
                      displacement maps, energy balance, coupled/decoupled spectra

Benchmarks taken from the book (stored in this repository):
  * ../2D_PC/bs2d_pc_sq_steel_void.dat  -- the book's band data (same 150 k-points)
  * gap rectangles of Fig. 6.12 in ../2D_PC/bs.plt (in-plane 1986-2447, out-of-plane 1575-2166)
  * polarization contents p1, p2 printed in Fig. 6.12(b) for the first four in-plane
    Bloch waves at X: (0.01, 0.99), (0.29, 0.71), (1.00, 0.00), (0.90, 0.10)

Usage:  python plot_results.py [--results DIR] [--no-show] [--dpi 150] [--figdir DIR]
"""

import argparse
import math
import os
import subprocess
import sys

import numpy as np
import matplotlib

HERE = os.path.dirname(os.path.abspath(__file__))
BOOK_DATA = os.path.join(HERE, "..", "2D_PC", "bs2d_pc_sq_steel_void.dat")

# ----------------------------------------------------------------------------- style
INK, INK2 = "#191919", "#666666"
GRID, AXIS, SURF = "#e7e7e7", "#c2c2c2", "#ffffff"
NEUTRAL = "#9c9c9c"
GAPFILL = "#e2e2e2"
GAPBOTH = "#c9c9c9"                         # complete gap for all polarizations (darker neutral)
STEEL = "#b4b4b4"                           # steel in geometry sketches
SLOT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
STATUS = {"PASS": ("#0aac23", "#ffffff"), "WARN": ("#fbb315", "#0b0b0b"),
          "FAIL": ("#dc3c3d", "#ffffff"), "N/A": ("#c2c2c2", "#0b0b0b")}
BLUE_RAMP = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
             "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
DIVERGING = ["#0e3d7e", "#2370cd", "#84b9f3", "#efefef", "#f4a3a3", "#e0393a", "#8c1717"]

# ----------------------------------------------------------------------------- book benchmarks
BOOK_GAP_IN = (1986.0, 2447.0)      # Fig. 6.12(a), in-plane panel (gray rectangle, ../2D_PC/bs.plt)
BOOK_GAP_OUT = (1575.0, 2166.0)     # Fig. 6.12(a), out-of-plane panel
BOOK_POL_X = [(0.01, 0.99), (0.29, 0.71), (1.00, 0.00), (0.90, 0.10)]   # Fig. 6.12(b)
FMAX = 3500.0                        # frequency range of Fig. 6.12 (m/s)

TAB_TITLES = ["Summary", "Model & mesh", "Band structure", "Bloch modes (X)",
              "Verification", "Cross-checks"]
FIG_FILES = ["0_summary.png", "1_model_mesh.png", "2_band_structure.png",
             "3_bloch_modes_X.png", "4_verification.png", "5_cross_checks.png"]
EDGE_NAMES = {"in_lo": "in-plane band 3 at Γ (lower edge of the complete gap)",
              "in_hi": "in-plane band 4 at Γ",
              "out_lo": "out-of-plane band 1 at M",
              "out_hi": "out-of-plane band 2 at X (upper edge of the complete gap)"}


# ----------------------------------------------------------------------------- helpers
def apply_style():
    params = {
        "font.family": "sans-serif", "font.size": 9.0,
        "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.labelcolor": INK2,
        "axes.titlesize": 10.0, "axes.titleweight": "bold", "axes.titlecolor": INK,
        "axes.titlelocation": "left", "axes.titlepad": 6.0,
        "axes.grid": True, "axes.axisbelow": True,
        "axes.spines.top": False, "axes.spines.right": False,
        "grid.color": GRID, "grid.linewidth": 0.8, "grid.linestyle": "-",
        "xtick.color": INK2, "ytick.color": INK2, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "lines.linewidth": 2.0, "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round",
        "legend.frameon": False, "legend.fontsize": 8.0,
        "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
        "mathtext.default": "regular",
    }
    for k, v in params.items():       # tolerate older matplotlib versions
        try:
            matplotlib.rcParams[k] = v
        except (KeyError, ValueError):
            pass


def cmap_from(colors, name):
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list(name, colors)


def read_kv(path):
    out = {}
    if not os.path.isfile(path):
        return out
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2 and not parts[0].startswith("#"):
                try:
                    out[parts[0]] = float(parts[1])
                except ValueError:
                    out[parts[0]] = " ".join(parts[1:])
    return out


def read_msh(path):
    """FreeFem .msh: nv nt nbe / x y label / i j k region / i j label (1-based)."""
    with open(path) as f:
        tok = f.read().split()
    nv, nt, nbe = int(tok[0]), int(tok[1]), int(tok[2])
    p = 3
    v = np.array(tok[p:p + 3 * nv], float).reshape(nv, 3); p += 3 * nv
    t = np.array(tok[p:p + 4 * nt], float).astype(int).reshape(nt, 4); p += 4 * nt
    e = np.array(tok[p:p + 3 * nbe], float).astype(int).reshape(nbe, 3)
    return {"pts": v[:, :2], "tri": t[:, :3] - 1, "region": t[:, 3],
            "edges": e[:, :2] - 1, "elabel": e[:, 2]}


def load_table(path):
    if not os.path.isfile(path):
        return None
    data = np.loadtxt(path, comments="#", ndmin=2)
    return data if data.size else None


def read_header_values(path, key):
    """Numbers that follow `key` on a '#' header line (up to the next non-numeric token)."""
    if not os.path.isfile(path):
        return []
    with open(path) as f:
        for line in f:
            if not line.startswith("#"):
                continue
            parts = line.replace("#", " ").split()
            if key in parts:
                vals = []
                for tok in parts[parts.index(key) + 1:]:
                    try:
                        vals.append(float(tok))
                    except ValueError:
                        break
                return vals
    return []


def mesh_quality(mesh):
    P = mesh["pts"][mesh["tri"]]
    e0, e1, e2 = P[:, 1] - P[:, 0], P[:, 2] - P[:, 1], P[:, 0] - P[:, 2]
    l0, l1, l2 = (np.hypot(e[:, 0], e[:, 1]) for e in (e0, e1, e2))
    area = 0.5 * np.abs(e0[:, 0] * (-e2[:, 1]) - e0[:, 1] * (-e2[:, 0]))
    q = 4.0 * math.sqrt(3.0) * area / (l0 ** 2 + l1 ** 2 + l2 ** 2)

    def ang(opp, s1, s2):
        c = np.clip((s1 ** 2 + s2 ** 2 - opp ** 2) / (2 * s1 * s2), -1, 1)
        return np.degrees(np.arccos(c))
    angles = np.stack([ang(l1, l0, l2), ang(l2, l0, l1), ang(l0, l1, l2)], axis=1)
    h = np.maximum(np.maximum(l0, l1), l2)
    return {"q": q, "area": area, "h": h, "amin": angles.min(axis=1), "amax": angles.max(axis=1)}


def table(ax, rows, title=None, fs=8.3, lab_w=0.46, top=0.97):
    ax.set_axis_off()
    if title:
        ax.set_title(title)
    n = max(len(rows), 1)
    h = min(0.072, 0.95 / n)
    y = top
    for lab, val in rows:
        ax.text(0.0, y, lab, transform=ax.transAxes, va="top", ha="left", color=INK2, fontsize=fs)
        ax.text(lab_w, y, val, transform=ax.transAxes, va="top", ha="left", color=INK, fontsize=fs)
        y -= h
        ax.plot([0, 1], [y + 0.25 * h] * 2, transform=ax.transAxes, color=GRID, lw=0.6, clip_on=False)


def pill(ax, x, y, status, fs=7.5):
    bg, fg = STATUS.get(status, STATUS["N/A"])
    ax.text(x, y, " %s " % status, transform=ax.transAxes, va="center", ha="left", fontsize=fs,
            color=fg, fontweight="bold", family="monospace",
            bbox=dict(boxstyle="round,pad=0.25", fc=bg, ec="none"))


def ref_hline(ax, y, label, x_text=None, va="bottom", ha="right"):
    from matplotlib.transforms import offset_copy
    ax.axhline(y, color=INK2, lw=1.5, ls=(0, (6, 4)), zorder=1.5)
    if x_text is None:
        x_text = ax.get_xlim()[1] if ha == "right" else ax.get_xlim()[0]
    tr = offset_copy(ax.transData, fig=ax.figure, y=(3 if va == "bottom" else -3), units="points")
    ax.text(x_text, y, label, color=INK2, fontsize=7.8, ha=ha, va=va, transform=tr)


def slope_line(ax, x0, y0, order_in_n, label, x_span=4.0):
    """Dashed reference slope starting at (x0, y0) and running to the right."""
    xs = np.array([x0, x0 * x_span])
    ys = y0 * (xs / x0) ** (-order_in_n)
    ax.plot(xs, ys, color=INK2, lw=1.5, ls=(0, (6, 4)))
    ax.text(xs[1], ys[1], "  " + label, color=INK2, fontsize=7.8, ha="left", va="center")


def no_data(ax, msg="no data (script not run or failed)"):
    ax.set_axis_off()
    ax.text(0.5, 0.5, msg, transform=ax.transAxes, ha="center", va="center", color=INK2)


def plt_setp_hide_ylabels(ax):
    for lbl in ax.get_yticklabels():
        lbl.set_visible(False)


# ----------------------------------------------------------------------------- data model
def load_book_bands(path):
    """Book data file: blocks separated by blank lines (1 blank = next k, 2 = next direction).
    Columns kx ky kz f(Hz, a = 1 um) p1 p2 p3. Returns rows: seg ik kx ky band fa p1 p2 p3."""
    if not os.path.isfile(path):
        return None
    raw, seg, ik, blanks, started = [], 0, 0, 0, False
    with open(path) as f:
        for line in f:
            s = line.split()
            if not s:
                blanks += 1
                continue
            if started and blanks >= 2:
                seg, ik = seg + 1, 0
            elif started and blanks == 1:
                ik += 1
            blanks, started = 0, True
            raw.append((seg, ik, float(s[0]), float(s[1]), float(s[3]) * 1.0e-6,
                        float(s[4]), float(s[5]), float(s[6])))
    raw = np.array(raw)
    rows = []
    for s in np.unique(raw[:, 0]):
        for k in np.unique(raw[raw[:, 0] == s, 1]):
            r = raw[(raw[:, 0] == s) & (raw[:, 1] == k)]
            r = r[np.argsort(r[:, 4])]
            for b, x in enumerate(r):
                rows.append((x[0], x[1], x[2], x[3], b + 1, x[4], x[5], x[6], x[7]))
    return np.array(rows)


def split_families(rows):
    """rows: seg ik kx ky band fa p1 p2 p3 (+...). Returns keys (n,4), dict fam -> (n, nb) arrays
    of sorted f*a, and dict fam -> (n, nb) polarization p1 (in-plane) for in-plane modes.
    At Gamma the three rigid-body modes (f*a ~ 0) are split 2 in-plane + 1 out-of-plane."""
    keys, fin, fout, pin = [], [], [], []
    for s in np.unique(rows[:, 0]):
        rs = rows[rows[:, 0] == s]
        for k in np.unique(rs[:, 1]):
            r = rs[rs[:, 1] == k]
            r = r[np.argsort(r[:, 5])]
            zero = np.abs(r[:, 5]) < 1.0
            out = r[:, 8] >= 0.5
            if zero.any():
                iz = np.where(zero)[0]
                out[iz] = False
                out[iz[2:]] = True
            keys.append(r[0, :4])
            fin.append(r[~out, 5])
            pin.append(r[~out, 6])
            fout.append(r[out, 5])
    nin = min(len(v) for v in fin)
    nout = min(len(v) for v in fout)
    return (np.array(keys), {"in": np.array([v[:nin] for v in fin]), "out": np.array([v[:nout] for v in fout])},
            np.array([v[:nin] for v in pin]))


def family_gaps(F, fmax=FMAX, rel=0.005):
    """Complete gaps of one polarization family: list of (lower band, lo, hi, i_lo, i_hi)."""
    gaps = []
    for b in range(F.shape[1] - 1):
        lo, hi = F[:, b].max(), F[:, b + 1].min()
        if lo < fmax and hi - lo > rel * 0.5 * (hi + lo):
            gaps.append((b + 1, lo, hi, int(F[:, b].argmax()), int(F[:, b + 1].argmin())))
    return gaps


def overlap_gaps(g1, g2):
    out = []
    for a in g1:
        for b in g2:
            lo, hi = max(a[1], b[1]), min(a[2], b[2])
            if hi > lo:
                out.append((lo, hi))
    return sorted(out)


def path_x(seg, kx, ky):
    """Abscissa of the book's layout M(-1) - Gamma(0) - X(1) - M(2), equal segment lengths."""
    seg = np.asarray(seg)
    return np.where(seg == 0, 2.0 * kx, np.where(seg == 1, -2.0 * kx, 1.0 + 2.0 * ky))


def path_order(keys):
    order = []
    for s, rev in ((1, True), (0, False), (2, False)):     # M->G, G->X, X->M
        idx = np.where(keys[:, 0] == s)[0]
        idx = idx[np.argsort(keys[idx, 1])]
        order.extend(idx[::-1] if rev else idx)
    return np.array(order, dtype=int)


def k_name(kx, ky):
    names = {(0.0, 0.0): "Γ", (0.5, 0.0): "X", (0.5, 0.5): "M"}
    return names.get((round(float(kx), 6), round(float(ky), 6)), "(%.3f, %.3f)" % (kx, ky))


def conv_edges(conv):
    """Gap edges per mesh: study order nnb nni ndof in_lo in_hi out_lo out_hi cpu."""
    out = []
    keys = np.unique(conv[:, 0:4], axis=0)
    for key in keys:
        rows = conv[np.all(conv[:, 0:4] == key, axis=1)]

        def fam(kk, outp):
            r = rows[rows[:, 9] == kk]
            r = r[np.argsort(r[:, 11])]
            r = r[r[:, 11] > 1.0]
            return r[(r[:, 12] >= 0.5) if outp else (r[:, 12] < 0.5), 11]
        gin, xo, mo = fam(0, False), fam(1, True), fam(2, True)
        if len(gin) < 2 or len(xo) < 2 or len(mo) < 1:
            continue
        out.append(list(key) + [rows[0, 6], gin[0], gin[1], mo[0], xo[1], rows[0, 8]])
    return np.array(out)


EDGE_COL = {"in_lo": 5, "in_hi": 6, "out_lo": 7, "out_hi": 8}


def richardson(edges):
    """Reference values from the hole-boundary refinement (study 2, nni doubling)."""
    s2 = edges[edges[:, 0] == 2]
    s2 = s2[np.argsort(s2[:, 3])]
    ref = {}
    for key, c in EDGE_COL.items():
        if len(s2) < 3:
            ref[key] = (s2[-1, c] if len(s2) else float("nan"), float("nan"))
            continue
        f1, f2, f3 = s2[-3, c], s2[-2, c], s2[-1, c]
        r = s2[-1, 3] / s2[-2, 3]
        p_obs = math.log(abs((f1 - f2) / (f3 - f2))) / math.log(r) if f3 != f2 else float("nan")
        p_use = p_obs if 1.0 < p_obs < 3.0 else 2.0
        ref[key] = (f3 + (f3 - f2) / (r ** p_use - 1.0), p_obs)
    return ref


def christoffel_velocities(h, n):
    """Long-wave velocities of the homogenised medium for direction n (in-plane unit vector)."""
    rho = h["rhoH_kg_m3"]
    C11, C22, C12, C66 = h["C11H_Pa"], h["C22H_Pa"], h["C12H_Pa"], h["C66H_Pa"]
    C16, C26 = h["C16H_Pa"], h["C26H_Pa"]
    C44, C55, C45 = h["C44H_Pa"], h["C55H_Pa"], h["C45H_Pa"]
    n1, n2 = n
    G = np.array([[C11 * n1 ** 2 + 2 * C16 * n1 * n2 + C66 * n2 ** 2,
                   C16 * n1 ** 2 + (C12 + C66) * n1 * n2 + C26 * n2 ** 2],
                  [C16 * n1 ** 2 + (C12 + C66) * n1 * n2 + C26 * n2 ** 2,
                   C66 * n1 ** 2 + 2 * C26 * n1 * n2 + C22 * n2 ** 2]])
    lam = np.sort(np.linalg.eigvalsh(G))
    vz = math.sqrt((C55 * n1 ** 2 + 2 * C45 * n1 * n2 + C44 * n2 ** 2) / rho)
    return {"T": math.sqrt(lam[0] / rho), "L": math.sqrt(lam[1] / rho), "z": vz}


class Results(object):
    def __init__(self, rdir):
        self.dir = rdir
        j = lambda n: os.path.join(rdir, n)
        self.mesh_info = read_kv(j("mesh_info.txt"))
        self.mat = read_kv(j("material_info.txt"))
        self.hom = read_kv(j("homogenization.txt"))
        self.timing = read_kv(j("timing.txt"))
        self.mesh = read_msh(j("mesh.msh")) if os.path.isfile(j("mesh.msh")) else None
        parts = [load_table(j("bands_%s.dat" % d)) for d in ("GX", "GM", "XM")]
        self.bands = np.vstack([p for p in parts if p is not None]) if any(p is not None for p in parts) else None
        self.bsinfo = [read_kv(j("bsinfo_%s.txt" % d)) for d in ("GX", "GM", "XM")]
        self.longwave = load_table(j("longwave.dat"))
        self.conv = load_table(j("convergence.dat"))
        self.empty = load_table(j("empty_lattice.dat"))
        self.trans = load_table(j("transmission_sh.dat"))
        self.decoup = load_table(j("decoupling.dat"))
        self.tmesh = read_msh(j("transmission_mesh.msh")) if os.path.isfile(j("transmission_mesh.msh")) else None
        self.tfield = load_table(j("transmission_fields.dat"))
        self.book = load_book_bands(BOOK_DATA)
        self.modes = {}
        for tag in ("X", "M"):
            p = j("modes_%s.dat" % tag)
            if os.path.isfile(p):
                self.modes[tag] = (np.array(read_header_values(p, "fa_m_per_s")),
                                   np.array(read_header_values(p, "p3")),
                                   np.loadtxt(p, comments="#", ndmin=2))
        self.cL = self.mat.get("cL_m_s", float("nan"))
        self.cT = self.mat.get("cT_m_s", float("nan"))
        self._derive()

    def _derive(self):
        self.keys = self.fam = self.pin = None
        self.gaps = {"in": [], "out": []}
        self.complete = []
        if self.bands is not None:
            self.keys, self.fam, self.pin = split_families(self.bands)
            self.gaps = {f: family_gaps(self.fam[f]) for f in ("in", "out")}
            self.complete = overlap_gaps(self.gaps["in"], self.gaps["out"])
        self.book_fam = self.book_gaps = self.book_complete = None
        if self.book is not None:
            bk, bf, _ = split_families(self.book)
            self.book_keys, self.book_fam = bk, bf
            self.book_gaps = {f: family_gaps(bf[f]) for f in ("in", "out")}
            self.book_complete = overlap_gaps(self.book_gaps["in"], self.book_gaps["out"])
        self.mq = mesh_quality(self.mesh) if self.mesh is not None else None
        self.edges = conv_edges(self.conv) if self.conv is not None else None
        self.ref = richardson(self.edges) if self.edges is not None and len(self.edges) else None
        self.run = {}
        if all(self.bsinfo):
            self.run = {"nconv_min": min(b["nconv_min"] for b in self.bsinfo),
                        "nev": self.bsinfo[0]["nev"],
                        "nk_per_segment": self.bsinfo[0]["nk_per_segment"],
                        "max_residual": max(b["max_residual"] for b in self.bsinfo),
                        "max_imag_rel": max(b["max_imag_rel"] for b in self.bsinfo),
                        "max_mix": max(b["max_polarization_mixing"] for b in self.bsinfo),
                        "min_fa": min(b["min_fa"] for b in self.bsinfo),
                        "matrix_size": self.bsinfo[0]["matrix_size"], "matrix_nnz": self.bsinfo[0]["matrix_nnz"],
                        "eig_tol": self.bsinfo[0]["eig_tol"]}

    def main_gap(self, fam):
        """The gap of a family that takes part in the first complete gap."""
        g = self.gaps.get(fam, [])
        if not g:
            return None
        if self.complete:
            lo, hi = self.complete[0]
            for x in g:
                if x[1] <= lo + 1e-9 and x[2] >= hi - 1e-9:
                    return x
        return g[0]

    def production_edges(self):
        if self.edges is None or not self.mesh_info:
            return None
        nnb, nni = int(self.mesh_info["nnb"]), int(self.mesh_info["nni"])
        p = self.edges[(self.edges[:, 0] == 3) & (self.edges[:, 2] == nnb) & (self.edges[:, 3] == nni)]
        return p[0] if len(p) else None

    def x_point_inplane(self):
        """Sorted modes at X with polarization: list of (index in modes file, fa, p1, p2, p3)."""
        if self.bands is None:
            return []
        b = self.bands
        sel = (b[:, 0] == 0) & np.isclose(b[:, 2], 0.5) & np.isclose(b[:, 3], 0.0)
        r = b[sel]
        r = r[np.argsort(r[:, 4])]
        return [(int(x[4]) - 1, x[5], x[6], x[7], x[8]) for x in r]


# ----------------------------------------------------------------------------- checks
def compute_checks(R):
    checks = []

    def add(name, value, crit, ok, warn=False):
        st = "PASS" if ok else ("WARN" if warn else "FAIL")
        if ok is None:
            st = "N/A"
        checks.append({"name": name, "value": value, "crit": crit, "status": st})

    if R.run:
        nev = int(R.run["nev"])
        add("Eigen-solver converged at every k-point",
            "%d / %d eigenpairs at all %d k-points" % (int(R.run["nconv_min"]), nev, 3 * int(R.run["nk_per_segment"])),
            "all requested", int(R.run["nconv_min"]) == nev)
        add("Eigen-pair residuals", "max %.1e" % R.run["max_residual"], "< 1e-6", R.run["max_residual"] < 1e-6)
        add("Real spectrum (Hermitian problem)", "max |Im λ|/|λ| = %.1e" % R.run["max_imag_rel"], "< 1e-8",
            R.run["max_imag_rel"] < 1e-8)
    else:
        add("Band-structure run", "missing results", "", None)

    if R.bands is not None:
        b = R.bands
        g = b[(b[:, 0] == b[:, 0].min()) & (b[:, 2] == 0) & (b[:, 3] == 0)]     # Gamma, first occurrence only
        fz = np.sort(np.abs(g[:, 5]))
        nzero = int(np.sum(fz < 0.01))
        ok = nzero == 3 and fz[3] > 100.0 and b[:, 5].min() > -0.01
        add("Three rigid-body modes at Γ, no spurious modes", "%d zero modes (|f·a| ≤ %.1e m/s), next %.1f m/s"
            % (nzero, fz[2], fz[3]), "exactly 3, all f·a ≥ 0", ok)
        add("Polarization purity (in-plane / out-of-plane)", "max min(p3, 1−p3) = %.1e" % R.run.get("max_mix", 1.0),
            "< 1e-6 (isotropic steel)", R.run.get("max_mix", 1.0) < 1e-6)
    if R.decoup is not None:
        d = R.decoup
        worst = 0.0
        for kk in range(3):
            c = np.sort(d[(d[:, 0] == kk) & (d[:, 1] == 0), 3])
            u = np.sort(np.concatenate([d[(d[:, 0] == kk) & (d[:, 1] == 1), 3], d[(d[:, 0] == kk) & (d[:, 1] == 2), 3]]))
            n = min(len(c), len(u), 12)
            m = c[:n] > 1.0
            worst = max(worst, np.max(np.abs(c[:n][m] - u[:n][m])))
        add("Coupled spectrum = in-plane ∪ out-of-plane spectra", "max |Δf·a| = %.1e m/s at Γ, X, M" % worst,
            "< 1e-6 m/s", worst < 1e-6)
    if R.fam is not None:
        gi, go = R.main_gap("in"), R.main_gap("out")
        if gi and go:
            kin_lo, kin_hi = R.keys[gi[3]], R.keys[gi[4]]
            kout_lo, kout_hi = R.keys[go[3]], R.keys[go[4]]
            names = (k_name(kin_lo[2], kin_lo[3]), k_name(kin_hi[2], kin_hi[3]),
                     k_name(kout_lo[2], kout_lo[3]), k_name(kout_hi[2], kout_hi[3]))
            ok = names == ("Γ", "Γ", "M", "X")
            add("Gap edges at high-symmetry points", "in-plane %s/%s, out-of-plane %s/%s" % names,
                "sampled exactly (Γ/Γ, M/X)", ok, warn=True)

    if R.empty is not None:
        e = empty_lattice_errors(R)
        add("Exact solution (elastic empty lattice): order", "P1 h^%.2f, P2 h^%.2f (finest P2 error %.1e)"
            % (e[1]["order"], e[2]["order"], e[2]["err"][-1]), "P1 ≈ h², P2 ≈ h⁴ (theory)",
            1.7 < e[1]["order"] < 2.4 and 3.3 < e[2]["order"] < 4.7)

    prod = R.production_edges()
    if prod is not None and R.ref:
        errs = {k: abs(prod[c] - R.ref[k][0]) / R.ref[k][0] for k, c in EDGE_COL.items()}
        worst = max(errs.values())
        add("Discretisation error of the 4 gap edges (production mesh)",
            "max %.3f %% (in-plane %.3f/%.3f %%, out-of-plane %.3f/%.3f %%)"
            % (100 * worst, 100 * errs["in_lo"], 100 * errs["in_hi"], 100 * errs["out_lo"], 100 * errs["out_hi"]),
            "< 0.1 %", worst < 1e-3, warn=worst < 3e-3)
        orders = [R.ref[k][1] for k in EDGE_COL]
        add("Observed order, hole-boundary refinement", ", ".join("%.2f" % o for o in orders),
            "≈ 2 (polygonal hole)", all(1.6 < o < 2.4 for o in orders), warn=True)
        s3 = R.edges[R.edges[:, 0] == 3]
        if len(s3) >= 2:
            fin = s3[np.argmax(s3[:, 2])]
            bulk = max(abs(prod[c] - fin[c]) / fin[c] for c in EDGE_COL.values())
            add("Bulk-mesh error at production resolution", "%.4f %%" % (100 * bulk), "< 0.02 %", bulk < 2e-4, warn=True)

    if R.fam is not None and R.book_fam is not None:
        dev = book_deviation(R)
        if dev is not None:
            add("Book data file: same 150 k-points, all bands < 3500 m/s",
                "max |Δf|/f = %.2f %% in-plane, %.2f %% out-of-plane" % (100 * dev["in"]["max"], 100 * dev["out"]["max"]),
                "< 1 % (book mesh nni = 48)", max(dev["in"]["max"], dev["out"]["max"]) < 1e-2, warn=True)
    gi, go = R.main_gap("in"), R.main_gap("out")
    if gi and go:
        d_in = max(abs(gi[1] - BOOK_GAP_IN[0]) / BOOK_GAP_IN[0], abs(gi[2] - BOOK_GAP_IN[1]) / BOOK_GAP_IN[1])
        d_out = max(abs(go[1] - BOOK_GAP_OUT[0]) / BOOK_GAP_OUT[0], abs(go[2] - BOOK_GAP_OUT[1]) / BOOK_GAP_OUT[1])
        add("Gaps vs book Fig. 6.12 (in-plane 1986-2447, out-of-plane 1575-2166)",
            "%.1f-%.1f and %.1f-%.1f m/s (max dev. %.2f %%, %.2f %%)" % (gi[1], gi[2], go[1], go[2], 100 * d_in, 100 * d_out),
            "within 1 %", max(d_in, d_out) < 0.01, warn=True)
    xp = [m for m in R.x_point_inplane() if m[4] < 0.5][:4]
    if len(xp) == 4:
        dp = max(max(abs(m[2] - b[0]), abs(m[3] - b[1])) for m, b in zip(xp, BOOK_POL_X))
        add("Polarization contents at X vs book Fig. 6.12(b)",
            "p1 = " + ", ".join("%.3f" % m[2] for m in xp) + " (book 0.01, 0.29, 1.00, 0.90)",
            "|Δp| ≤ 0.01 (book prints 2 decimals)", dp <= 0.01)

    if R.longwave is not None and R.hom:
        lw = longwave_table(R)
        worst = max(abs(v["fem"] - v["hom"]) / v["hom"] for v in lw)
        iso = abs(R.hom["C11H_Pa"] - R.hom["C22H_Pa"]) / R.hom["C11H_Pa"]
        add("Long-wavelength limit vs homogenisation (6 velocities)",
            "max deviation %.1e at ka/2π = %.4f (C11 = C22 to %.0e)" % (worst, min(R.longwave[:, 1]), iso),
            "< 1e-4", worst < 1e-4 and iso < 1e-6, warn=worst < 1e-3)

    if R.trans is not None and R.fam is not None:
        t = R.trans
        ebal = np.abs(t[:, 3]).max()
        add("SH transmission: energy conservation |R|²+|T|² = 1", "max error %.1e" % ebal, "< 1e-3",
            ebal < 1e-3, warn=ebal < 1e-2)
        X = (R.keys[:, 0] == 0) & np.isclose(R.keys[:, 2], 0.5)
        G = (R.keys[:, 0] == 0) & (R.keys[:, 2] == 0)
        o1X, o2X, o2G = R.fam["out"][X, 0][0], R.fam["out"][X, 1][0], R.fam["out"][G, 1][0]
        TdB = 10 * np.log10(np.maximum(t[:, 1], 1e-300))
        inside = (t[:, 0] > 1.03 * o1X) & (t[:, 0] < 0.97 * o2X)
        passb = (t[:, 0] > 1.03 * o2X) & (t[:, 0] < 0.97 * o2G)
        ok = inside.any() and TdB[inside].max() < -20 and passb.any() and TdB[passb].max() > -3
        add("SH stop band = out-of-plane ΓX gap of the band structure",
            "T ≤ %.0f dB inside %.0f-%.0f m/s, recovers to %.2f dB above"
            % (TdB[inside].max() if inside.any() else float("nan"), o1X, o2X,
               TdB[passb].max() if passb.any() else float("nan")),
            "< -20 dB inside, > -3 dB above", ok)
    return checks


def empty_lattice_errors(R):
    d = R.empty
    G = np.array([(m, n) for m in range(-6, 7) for n in range(-6, 7)], float)
    out = {}
    for o in (1, 2):
        do = d[d[:, 0] == o]
        ndofs, errs = [], []
        for nb in np.unique(do[:, 1]):
            dl = do[do[:, 1] == nb]
            emax = 0.0
            for s in np.unique(dl[:, 4]):
                for ik in np.unique(dl[dl[:, 4] == s, 5]):
                    rows = dl[(dl[:, 4] == s) & (dl[:, 5] == ik)]
                    k = rows[0, 6:8]
                    q = np.hypot(k[0] + G[:, 0], k[1] + G[:, 1])
                    exact = np.sort(np.concatenate([R.cL * q, R.cT * q, R.cT * q]))
                    nb_ = min(10, len(rows))
                    fe, ex = rows[:nb_, 9], exact[:nb_]
                    sel = ex > 1.0
                    if sel.any():
                        emax = max(emax, np.max(np.abs(fe[sel] - ex[sel]) / ex[sel]))
            ndofs.append(dl[0, 2])
            errs.append(emax)
        ndofs, errs = np.array(ndofs), np.array(errs)
        nfit = min(3, len(ndofs))
        slope = np.polyfit(np.log(ndofs[-nfit:]), np.log(errs[-nfit:]), 1)[0]
        out[o] = {"ndof": ndofs, "err": errs, "order": -2.0 * slope}
    return out


def book_deviation(R):
    out = {}
    for f in ("in", "out"):
        A, B = R.fam[f], R.book_fam[f]
        if A.shape[0] != B.shape[0]:
            return None
        nb = min(A.shape[1], B.shape[1])
        a, b = A[:, :nb], B[:, :nb]
        m = (b > 1.0) & (b < FMAX) & (a < FMAX)
        rel = np.where(m, (a - b) / np.where(b > 1.0, b, 1.0), np.nan)
        out[f] = {"rel": rel, "max": np.nanmax(np.abs(rel))}
    return out


def longwave_table(R):
    """FEM phase velocities at the smallest k vs homogenised velocities (T, L, z; GX and GM)."""
    lw = R.longwave
    rows = []
    for dd, n in ((0, (1.0, 0.0)), (1, (math.sqrt(0.5), math.sqrt(0.5)))):
        hv = christoffel_velocities(R.hom, n)
        s = lw[lw[:, 0] == dd]
        kmin = s[:, 1].min()
        r = s[s[:, 1] == kmin]
        z = r[np.argmax(r[:, 3])]
        inp = np.sort(r[r[:, 3] < 0.5][:, 4])
        fem = {"T": inp[0], "L": inp[1], "z": z[4]}
        for br in ("T", "L", "z"):
            rows.append({"dir": "ΓX" if dd == 0 else "ΓM", "branch": br, "fem": fem[br], "hom": hv[br]})
    return rows


def longwave_curves(R):
    """Per direction and branch: arrays (k_red, phase velocity)."""
    lw = R.longwave
    out = {}
    for dd in (0, 1):
        s = lw[lw[:, 0] == dd]
        ks = np.unique(s[:, 1])
        for br in ("T", "L", "z"):
            out[(dd, br)] = ([], [])
        for k in ks:
            r = s[s[:, 1] == k]
            z = r[np.argmax(r[:, 3])]
            inp = np.sort(r[r[:, 3] < 0.5][:, 4])
            for br, v in (("T", inp[0]), ("L", inp[1]), ("z", z[4])):
                out[(dd, br)][0].append(k)
                out[(dd, br)][1].append(v)
    return out


def write_summary(R, checks, path):
    lines = ["2D phononic crystal: cylindrical holes in steel, square lattice, d/a = %.4f"
             % R.mesh_info.get("dA", 0.83333),
             "Book: V. Laude, Phononic Crystals, Sec. 6.2.3, Fig. 6.12", ""]
    gi, go = R.main_gap("in"), R.main_gap("out")
    if R.complete:
        lo, hi = R.complete[0]
        lines += ["Complete band gap, all polarizations: f*a = %.3f -> %.3f m/s (gap/mid-gap %.2f %%)"
                  % (lo, hi, 200 * (hi - lo) / (hi + lo))]
    if gi:
        lines.append("  in-plane gap (bands %d-%d):     %.3f -> %.3f m/s" % (gi[0], gi[0] + 1, gi[1], gi[2]))
    if go:
        lines.append("  out-of-plane gap (bands %d-%d): %.3f -> %.3f m/s" % (go[0], go[0] + 1, go[1], go[2]))
    if R.ref:
        lines.append("  mesh-converged (Richardson): in-plane %.3f -> %.3f, out-of-plane %.3f -> %.3f m/s"
                     % (R.ref["in_lo"][0], R.ref["in_hi"][0], R.ref["out_lo"][0], R.ref["out_hi"][0]))
    if R.book_complete:
        lo, hi = R.book_complete[0]
        lines.append("  book data file (nni = 48): complete gap %.3f -> %.3f m/s" % (lo, hi))
    lines.append("")
    lines.append("Benchmark and verification checklist:")
    for c in checks:
        lines.append("  [%-4s] %s: %s   (criterion: %s)" % (c["status"], c["name"], c["value"], c["crit"]))
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    return lines


# ----------------------------------------------------------------------------- figures
def draw_bands(ax, R, fam, fmax=FMAX, book=True, label_bands=False, compact=False, both_gap=True):
    keys, F = R.keys, R.fam[fam]
    o = path_order(keys)
    xs = path_x(keys[o, 0], keys[o, 2], keys[o, 3])
    g = R.main_gap(fam)
    if g:
        ax.axhspan(g[1], g[2], color=GAPFILL, lw=0, zorder=0.6)
    if both_gap and R.complete:
        ax.axhspan(R.complete[0][0], R.complete[0][1], color=GAPBOTH, lw=0, zorder=0.7)
    for b in range(F.shape[1]):
        ax.plot(xs, F[o, b], color=SLOT[0], lw=1.6 if compact else 2.0, zorder=3,
                label=("This work (FreeFem++ P2)" if b == 0 else None))
    if book and R.book_fam is not None:
        bk, BF = R.book_keys, R.book_fam[fam]
        sel = (bk[:, 1] % 3 == 0)
        xb = path_x(bk[sel, 0], bk[sel, 2], bk[sel, 3])
        for b in range(BF.shape[1]):
            yb = BF[sel, b]
            m = yb < fmax
            ax.plot(xb[m], yb[m], ls="none", marker="o", ms=3.6 if compact else 4.4, mfc="none", mec=SLOT[1],
                    mew=1.0, zorder=4, label=("Book data (2D_PC/bs2d_pc_sq_steel_void.dat)" if b == 0 else None))
    ax.set_xlim(-1, 2)
    ax.set_ylim(0, fmax)
    ax.set_xticks([-1, 0, 1, 2])
    ax.set_xticklabels(["M", "Γ", "X", "M"])
    ax.grid(axis="x", color=AXIS, lw=0.8)
    if label_bands:
        iL = o[np.argmin(np.abs(xs - 1.2))]
        for b in range(min(F.shape[1], 8)):
            if F[iL, b] < fmax - 80:
                ax.text(1.2, F[iL, b] + 25, str(b + 1), ha="center", va="bottom", fontsize=8, color=INK2, zorder=6,
                        bbox=dict(boxstyle="round,pad=0.1", fc=SURF, ec="none", alpha=0.8))
    return xs, F, o


def fig_summary(R, checks, newfig):
    fig = newfig(figsize=(15, 9.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.2, 1.0], width_ratios=[1.3, 1.0])
    ax0 = fig.add_subplot(gs[0, :])
    ax0.set_axis_off()
    ax0.text(0.0, 1.0, "2D phononic crystal: cylindrical holes in steel, square lattice, d/a = %.4f (elastic waves)"
             % R.mesh_info.get("dA", 0.83333), transform=ax0.transAxes, fontsize=12, color=INK2, va="top")
    gi, go = R.main_gap("in"), R.main_gap("out")
    if R.complete:
        lo, hi = R.complete[0]
        ax0.text(0.0, 0.62, "Complete band gap (all polarizations)   %.1f – %.1f m/s  (f·a)" % (lo, hi),
                 transform=ax0.transAxes, fontsize=21, color=INK, va="top", fontweight="bold")
        sub = "gap / mid-gap = %.1f %%" % (200 * (hi - lo) / (hi + lo))
        if gi and go:
            sub += "    ·    in-plane gap %.1f – %.1f    ·    out-of-plane gap %.1f – %.1f m/s" % (gi[1], gi[2], go[1], go[2])
        sub += "    ·    book Fig. 6.12: %.0f – %.0f / %.0f – %.0f" % (BOOK_GAP_IN + BOOK_GAP_OUT)
        ax0.text(0.0, 0.06, sub, transform=ax0.transAxes, fontsize=9.3, color=INK2, va="bottom")
    info = []
    if R.mesh_info:
        info.append("FreeFem++ %s · P2 × 3 components · %d DOFs (nnb=%d, nni=%d)"
                    % (str(R.mesh_info.get("freefem_version", "?")), int(R.mesh_info["ndof_P2x3_periodic"]),
                       int(R.mesh_info["nnb"]), int(R.mesh_info["nni"])))
    if R.timing:
        info.append("wall time %.0f s (parallel)" % R.timing.get("total", float("nan")))
    ax0.text(1.0, 1.0, "\n".join(info), transform=ax0.transAxes, fontsize=8, color=INK2, va="top", ha="right")
    ax = fig.add_subplot(gs[1, 0])
    ax.set_axis_off()
    npass = sum(c["status"] == "PASS" for c in checks)
    ax.set_title("Benchmarks and verification: %d of %d checks passed" % (npass, len(checks)))
    n = max(len(checks), 1)
    h = min(0.068, 0.985 / n)
    y = 0.975
    for c in checks:
        pill(ax, 0.0, y - 0.011, c["status"], fs=7.2)
        ax.text(0.08, y, c["name"], transform=ax.transAxes, va="center", ha="left", fontsize=8.3, color=INK)
        ax.text(0.08, y - 0.024, c["value"] + "     criterion: " + c["crit"], transform=ax.transAxes,
                va="center", ha="left", fontsize=7.3, color=INK2)
        y -= h
        ax.plot([0, 1], [y + 0.018] * 2, transform=ax.transAxes, color=GRID, lw=0.6)
    sub = gs[1, 1].subgridspec(1, 2, wspace=0.05)
    for i, (fam, ttl) in enumerate((("in", "In-plane (u1, u2)"), ("out", "Out-of-plane (u3)"))):
        axb = fig.add_subplot(sub[0, i])
        if R.fam is not None:
            draw_bands(axb, R, fam, compact=True)
            axb.set_title(ttl, fontsize=9.5)
            if i == 0:
                axb.set_ylabel("f·a  (m/s)")
                axb.legend(loc="lower right", fontsize=6.8)
            else:
                plt_setp_hide_ylabels(axb)
        else:
            no_data(axb)
    return fig


def fig_model(R, newfig):
    fig = newfig(figsize=(15, 9))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 0.95])
    dA = R.mesh_info.get("dA", 0.83333)
    from matplotlib.patches import Rectangle, Circle
    ax = fig.add_subplot(gs[0, 0])
    ax.add_patch(Rectangle((-2.5, -2.5), 5, 5, fc=STEEL, ec="none", zorder=1))
    for i in range(-2, 3):
        for j in range(-2, 3):
            ax.add_patch(Circle((i, j), dA / 2, fc=SURF, ec="none", zorder=2))
    ax.add_patch(Rectangle((-0.5, -0.5), 1, 1, fill=False, ec=SLOT[0], lw=2.0, zorder=5))
    ax.annotate("", xy=(-1.0, 2.62), xytext=(-2.0, 2.62), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.0))
    ax.text(-1.5, 2.68, "a", ha="center", va="bottom", color=INK, fontsize=10)
    ax.annotate("", xy=(dA / 2, 0), xytext=(-dA / 2, 0), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.0), zorder=6)
    ax.text(0, 0.05, "d", ha="center", va="bottom", color=INK, fontsize=10, zorder=6)
    ax.text(0.45, 2.68, "steel matrix (gray), empty holes (white)", color=INK2, fontsize=8.5, ha="left", va="bottom")
    ax.text(0.55, 0.55, "unit cell", color=INK, fontsize=8.5, zorder=6)
    ax.set_xlim(-2.6, 2.6)
    ax.set_ylim(-2.6, 3.0)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("Crystal: cylindrical holes in steel, d/a = %.4f\nfilling fraction πd²/4a² = %.4f" % (dA, math.pi * dA ** 2 / 4))
    ax = fig.add_subplot(gs[0, 1])
    if R.mesh is not None:
        m = R.mesh
        ax.triplot(m["pts"][:, 0], m["pts"][:, 1], m["tri"], color=INK2, lw=0.35)
        roles = [((1, 3), SLOT[0], "periodic pair: bottom ↔ top (labels 1, 3)"),
                 ((2, 4), SLOT[1], "periodic pair: right ↔ left (labels 2, 4)"),
                 ((5,), SLOT[2], "traction-free hole T·n = 0 (label 5)")]
        for labs, col, name in roles:
            sel = np.isin(m["elabel"], labs)
            first = True
            for sgm in m["pts"][m["edges"][sel]]:
                ax.plot(sgm[:, 0], sgm[:, 1], color=col, lw=2.4, solid_capstyle="butt",
                        label=name if first else None, zorder=4)
                first = False
        ax.set_aspect("equal")
        ax.set_xlim(-0.55, 0.55)
        ax.set_ylim(-0.75, 0.55)
        ax.legend(loc="lower center", fontsize=7.6, handlelength=1.6)
        ax.grid(False)
        ax.set_xticks([-0.5, 0, 0.5])
        ax.set_yticks([-0.5, 0, 0.5])
        ax.set_title("Finite-element mesh of the unit cell (steel only)\n%d triangles, %d vertices, P2 × 3 → %d DOFs"
                     % (len(m["tri"]), len(m["pts"]), int(R.mesh_info.get("ndof_P2x3_periodic", 0))))
    else:
        no_data(ax)
    ax = fig.add_subplot(gs[0, 2])
    if R.mesh is not None:
        m, q = R.mesh, R.mq
        tc = ax.tripcolor(m["pts"][:, 0], m["pts"][:, 1], m["tri"], facecolors=q["h"],
                          cmap=cmap_from(BLUE_RAMP, "blue_seq"), edgecolors="face", lw=0.0)
        cb = fig.colorbar(tc, ax=ax, shrink=0.85)
        cb.set_label("element size h_T / a (longest edge)", color=INK2)
        cb.outline.set_visible(False)
        ax.set_aspect("equal")
        ax.set_xlim(-0.55, 0.55)
        ax.set_ylim(-0.55, 0.55)
        ax.grid(False)
        ax.set_xticks([-0.5, 0, 0.5])
        ax.set_yticks([-0.5, 0, 0.5])
        ax.set_title("Element size: refined along the curved free boundary\n(nnb = %d points per side, nni = %d on the hole)"
                     % (int(R.mesh_info["nnb"]), int(R.mesh_info["nni"])))
    else:
        no_data(ax)
    ax = fig.add_subplot(gs[1, 0])
    if R.mq is not None:
        q = R.mq
        ax.hist(q["q"], bins=np.linspace(0.5, 1.0, 26), color=SLOT[0], ec=SURF, lw=1.0)
        ax.set_xlabel("element quality q = 4√3·area / Σ edge²   (1 = equilateral)")
        ax.set_ylabel("number of triangles")
        ax.set_title("Mesh quality")
        ax.text(0.03, 0.95, "min q = %.3f   mean q = %.3f\nangles: min %.1f°, max %.1f°"
                % (q["q"].min(), q["q"].mean(), q["amin"].min(), q["amax"].max()),
                transform=ax.transAxes, va="top", ha="left", color=INK, fontsize=8.5)
        ax.set_xlim(0.5, 1.0)
    else:
        no_data(ax)
    ax = fig.add_subplot(gs[1, 1])
    if R.mesh_info and R.mq is not None:
        mi, q = R.mesh_info, R.mq
        rows = [
            ("Mesher", "buildmesh (Delaunay) via CrystalMesh2D()"),
            ("Boundary points", "%d per cell side, %d on the hole" % (mi["nnb"], mi["nni"])),
            ("Vertices / triangles", "%d / %d  (%d boundary edges)" % (mi["nv"], mi["nt"], mi["nbe"])),
            ("Finite element", "P2 Lagrange for u1, u2, u3 (periodic)"),
            ("Degrees of freedom", "%d  (P1 would give %d)" % (mi["ndof_P2x3_periodic"], mi["ndof_P1x3_periodic"])),
            ("Matrix size / nnz", "%d / %d non-zeros" % (R.run.get("matrix_size", 0), R.run.get("matrix_nnz", 0))),
            ("Element size h_T", "%.4f / %.4f / %.4f a  (min / mean / max)" % (q["h"].min(), q["h"].mean(), q["h"].max())),
            ("Steel area", "%.6f a²  (exact %.6f, %+.3f %%)" % (
                mi["solid_area_mesh"], mi["solid_area_exact"], 100 * (mi["solid_area_mesh"] / mi["solid_area_exact"] - 1))),
            ("Hole perimeter", "%.5f a  (exact %.5f, %+.4f %%)" % (
                mi["hole_perimeter_mesh"], mi["hole_perimeter_exact"],
                100 * (mi["hole_perimeter_mesh"] / mi["hole_perimeter_exact"] - 1))),
            ("Filling fraction", "%.5f  (exact %.5f)" % (1 - mi["solid_area_mesh"], mi["fill_fraction_exact"])),
            ("Resolution λ_T / h_max", "%.1f elements at 3500 m/s, %.1f at the gap top" % (
                R.cT / FMAX / q["h"].max(), (R.cT / R.complete[0][1] / q["h"].max()) if R.complete else float("nan"))),
        ]
        table(ax, rows, "Mesh properties", lab_w=0.34)
    else:
        no_data(ax)
    ax = fig.add_subplot(gs[1, 2])
    if R.mat:
        mt = R.mat
        lam, mu = mt["c12_Pa"], mt["c44_Pa"]
        E = mu * (3 * lam + 2 * mu) / (lam + mu)
        nu = lam / (2 * (lam + mu))
        rows = [
            ("Matrix", "steel  (../constants/steel.const)"),
            ("Density ρ", "%.0f kg/m³" % mt["rho_kg_m3"]),
            ("c11 = c22 = c33", "%.1f GPa" % (mt["c11_Pa"] / 1e9)),
            ("c12 = c13 = c23", "%.1f GPa" % (mt["c12_Pa"] / 1e9)),
            ("c44 = c55 = c66", "%.1f GPa  (isotropic: c12 = c11 − 2c44 ✓)" % (mt["c44_Pa"] / 1e9)
             if abs(mt["c12_Pa"] - (mt["c11_Pa"] - 2 * mt["c44_Pa"])) < 1e-6 * mt["c11_Pa"] else "%.1f GPa" % (mt["c44_Pa"] / 1e9)),
            ("E and Poisson's ν", "E = %.1f GPa,  ν = %.4f" % (E / 1e9, nu)),
            ("Bulk wave velocities", "c_L = %.1f m/s,  c_T = %.1f m/s" % (R.cL, R.cT)),
            ("Holes", "empty, traction free (T·n = 0, natural BC)"),
            ("Lattice", "square, d/a = %.4f, F = %.4f" % (dA, math.pi * dA ** 2 / 4)),
            ("Elastodynamics", "(c_ijkl u_k,l),j = ρ ∂²u_i/∂t²   (book eq. 6.4)"),
            ("Bloch waves", "u = ũ(x)·exp(i k·x), weak form eq. 6.38"),
            ("Polarization", "p_i ∝ ∫ρ|u_i|², Σp_i = 1   (eq. 6.41)"),
            ("Eigen-solver", "ARPACK shift-invert, %d pairs / k, tol %.0e" % (int(R.run.get("nev", 0)),
                                                                             R.run.get("eig_tol", 0))),
        ]
        table(ax, rows, "Material & model", lab_w=0.36)
    else:
        no_data(ax)
    return fig


def fig_bands(R, newfig):
    fig = newfig(figsize=(15, 9))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 0.85, 0.95], height_ratios=[1.0, 1.25])
    if R.fam is None:
        no_data(fig.add_subplot(111))
        return fig
    ax1 = fig.add_subplot(gs[:, 0])
    ax2 = fig.add_subplot(gs[:, 1], sharey=ax1)
    for ax, fam, ttl, bookgap in ((ax1, "in", "In-plane polarization (u1, u2)", BOOK_GAP_IN),
                                  (ax2, "out", "Out-of-plane polarization (u3)", BOOK_GAP_OUT)):
        draw_bands(ax, R, fam, label_bands=True)
        for yv in bookgap:
            ax.axhline(yv, color=INK2, lw=1.2, ls=(0, (6, 4)), zorder=2)
        g = R.main_gap(fam)
        if g:
            ax.text(0.5, 0.5 * (g[1] + g[2]) + (40 if fam == "in" else -60),
                    "%s gap\n%.1f – %.1f m/s" % ("in-plane" if fam == "in" else "out-of-plane", g[1], g[2]),
                    ha="center", va="center", fontsize=8.5, color=INK, zorder=6,
                    bbox=dict(boxstyle="round,pad=0.3", fc=SURF, ec="none", alpha=0.85))
        ax.set_title(ttl)
        ax.set_xlabel("Reduced wavenumber ka/2π")
    ax1.set_ylabel("Reduced frequency  f·a = ωa/2π  (m/s)")
    plt_setp_hide_ylabels(ax2)
    ax1.legend(loc="lower right", fontsize=7.6)
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    ax2.legend(handles=[Patch(fc=GAPFILL, ec="none", label="gap of this polarization"),
                        Patch(fc=GAPBOTH, ec="none", label="complete gap, all polarizations"),
                        Line2D([], [], color=INK2, lw=1.2, ls=(0, (6, 4)), label="book Fig. 6.12 gap edges")],
               loc="lower right", fontsize=7.4)
    # Brillouin zone
    axz = fig.add_subplot(gs[0, 2])
    from matplotlib.patches import Rectangle, Polygon
    axz.add_patch(Rectangle((-0.5, -0.5), 1, 1, fill=False, ec=INK2, lw=1.0))
    axz.add_patch(Polygon([(0, 0), (0.5, 0), (0.5, 0.5)], closed=True, fc=SLOT[0], alpha=0.12, ec="none"))
    for (p0, p1) in (((0.5, 0.5), (0, 0)), ((0, 0), (0.5, 0)), ((0.5, 0), (0.5, 0.5))):
        axz.annotate("", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="-|>", color=SLOT[0], lw=2.0))
    for (xx, yy, s, ha, va) in ((0, 0, "Γ", "right", "top"), (0.5, 0, "X", "left", "top"), (0.5, 0.5, "M", "left", "bottom")):
        axz.text(xx + (0.03 if ha == "left" else -0.03), yy + (0.03 if va == "bottom" else -0.03), s,
                 ha=ha, va=va, fontsize=11, color=INK)
    axz.set_xlim(-0.62, 0.68)
    axz.set_ylim(-0.62, 0.62)
    axz.set_aspect("equal")
    axz.set_xlabel("k_x a / 2π")
    axz.set_ylabel("k_y a / 2π")
    axz.set_title("Brillouin zone and path (%d k-points per segment)" % int(R.run.get("nk_per_segment", 50)))
    axt = fig.add_subplot(gs[1, 2])
    gi, go = R.main_gap("in"), R.main_gap("out")
    rows = []
    if gi and go and R.complete:
        lo, hi = R.complete[0]
        rows += [("Complete gap (this work)", "%.2f – %.2f m/s" % (lo, hi)),
                 ("  gap / mid-gap", "%.2f %%" % (200 * (hi - lo) / (hi + lo))),
                 ("In-plane gap, bands %d–%d" % (gi[0], gi[0] + 1), "%.2f – %.2f m/s" % (gi[1], gi[2])),
                 ("Out-of-plane gap, bands %d–%d" % (go[0], go[0] + 1), "%.2f – %.2f m/s" % (go[1], go[2]))]
    if R.ref:
        rows += [("Mesh-converged (Richardson)", "in %.1f – %.1f, out %.1f – %.1f"
                  % (R.ref["in_lo"][0], R.ref["in_hi"][0], R.ref["out_lo"][0], R.ref["out_hi"][0]))]
    if R.book_gaps:
        bi = [g for g in R.book_gaps["in"] if g[1] < 2200][0] if R.book_gaps["in"] else None
        bo = R.book_gaps["out"][0] if R.book_gaps["out"] else None
        if bi and bo:
            rows += [("Book data file (nni = 48)", "in %.1f – %.1f, out %.1f – %.1f" % (bi[1], bi[2], bo[1], bo[2]))]
        if R.book_complete:
            rows += [("  → book complete gap", "%.2f – %.2f m/s" % R.book_complete[0])]
    rows += [("Book Fig. 6.12 (drawn)", "in %.0f – %.0f, out %.0f – %.0f" % (BOOK_GAP_IN + BOOK_GAP_OUT)),
             ("Example: a = 1 mm", "complete gap %.3f – %.3f MHz" % (R.complete[0][0] / 1e3, R.complete[0][1] / 1e3)
              if R.complete else "-")]
    table(axt, rows, "Band gaps compared with the book", lab_w=0.47, fs=8.0)
    return fig


def fig_modes(R, newfig):
    fig = newfig(figsize=(15, 9.6))
    if "X" not in R.modes or R.mesh is None:
        no_data(fig.add_subplot(111))
        return fig
    fr, p3, data = R.modes["X"]
    xin = [m for m in R.x_point_inplane() if m[4] < 0.5][:4]
    xout = [m for m in R.x_point_inplane() if m[4] >= 0.5][:4]
    gs = fig.add_gridspec(3, 5, width_ratios=[1, 1, 1, 1, 0.05])
    cmap = cmap_from(DIVERGING, "blue_gray_red")
    tri = R.mesh["tri"]
    dA = R.mesh_info.get("dA", 0.83333)
    from matplotlib.patches import Circle
    last = None

    def field(i):
        u = [data[:, 2 + 6 * i + 2 * c] + 1j * data[:, 3 + 6 * i + 2 * c] for c in range(3)]
        phi = 0.5 * np.angle(np.sum(u[0] ** 2 + u[1] ** 2 + u[2] ** 2))
        ur = [np.real(c * np.exp(-1j * phi)) for c in u]
        m = max(np.abs(c).max() for c in ur)
        return [c / m for c in ur] if m > 0 else ur

    for col in range(4):
        for row in range(3):
            ax = fig.add_subplot(gs[row, col])
            mode = xin[col] if row < 2 and col < len(xin) else (xout[col] if row == 2 and col < len(xout) else None)
            if mode is None:
                ax.set_axis_off()
                continue
            comp = row if row < 2 else 2
            val = field(mode[0])[comp]
            last = ax.tripcolor(data[:, 0], data[:, 1], tri, val, shading="gouraud", cmap=cmap, vmin=-1, vmax=1)
            ax.add_patch(Circle((0, 0), dA / 2, fc="none", ec=AXIS, lw=0.8))
            ax.set_aspect("equal")
            ax.set_xlim(-0.5, 0.5)
            ax.set_ylim(-0.5, 0.5)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.grid(False)
            for sp in ax.spines.values():
                sp.set_visible(False)
            if row == 0:
                bp = BOOK_POL_X[col] if col < len(BOOK_POL_X) else (float("nan"),) * 2
                ax.set_title("in-plane #%d · f·a = %.1f m/s\nRe u1 · p1 = %.3f (book %.2f)" % (col + 1, mode[1], mode[2], bp[0]),
                             fontsize=8.8)
            elif row == 1:
                bp = BOOK_POL_X[col] if col < len(BOOK_POL_X) else (float("nan"),) * 2
                ax.set_title("Re u2 · p2 = %.3f (book %.2f)" % (mode[3], bp[1]), fontsize=8.8)
            else:
                ax.set_title("out-of-plane #%d · f·a = %.1f m/s\nRe u3 · p3 = %.3f" % (col + 1, mode[1], mode[4]), fontsize=8.8)
    cax = fig.add_subplot(gs[:, 4])
    cb = fig.colorbar(last, cax=cax)
    cb.set_label("Re u (normalised per mode); white disk = hole", color=INK2)
    cb.outline.set_visible(False)
    fig.suptitle("Bloch waves at the X point, as in book Fig. 6.12(b): rows 1-2 = Re u1, Re u2 of the first four in-plane "
                 "waves, row 3 = Re u3 of the first four out-of-plane waves", x=0.01, ha="left", fontsize=10.3,
                 color=INK, fontweight="bold")
    return fig


def fig_verification(R, newfig):
    fig = newfig(figsize=(15, 9.4))
    gs = fig.add_gridspec(2, 3)
    for col, key in enumerate(("in_lo", "out_hi")):
        ax = fig.add_subplot(gs[0, col])
        if R.edges is None or R.ref is None:
            no_data(ax)
            continue
        c = EDGE_COL[key]
        E, ref = R.edges, R.ref[key][0]
        series = [((1, 1), SLOT[0], "o", "P1, uniform refinement (book ratio nni = 2.4 nnb)"),
                  ((1, 2), SLOT[1], "s", "P2, uniform refinement (book ratio)"),
                  ((2, 2), SLOT[2], "^", "P2, hole boundary only (nnb = 40)"),
                  ((3, 2), NEUTRAL, "D", "P2, bulk only (nni fixed): floor = hole error")]
        for (st, od), colr, mk, lab in series:
            s = E[(E[:, 0] == st) & (E[:, 1] == od)]
            s = s[np.argsort(s[:, 4])]
            err = np.abs(s[:, c] - ref) / ref
            keep = err > 0
            ax.loglog(s[keep, 4], err[keep], color=colr, marker=mk, ms=6, mec=SURF, mew=1.2, label=lab)
        ymin = ax.get_ylim()[0]
        ax.set_ylim(ymin / 4.0, None)
        prod = R.production_edges()
        if prod is not None:
            e = abs(prod[c] - ref) / ref
            ax.loglog(prod[4], e, ls="none", marker="*", ms=16, mfc=INK, mec=SURF, mew=1.2, zorder=6,
                      label="production mesh (used for all plots)")
            ax.annotate("production mesh: %.3f %%" % (100 * e), (prod[4], e), xytext=(0.97, 0.05),
                        textcoords="axes fraction", fontsize=8, color=INK, ha="right", va="bottom",
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8, shrinkB=7))
        book = E[(E[:, 0] == 1) & (E[:, 1] == 2) & (E[:, 2] == 20)]
        if len(book):
            e = abs(book[0, c] - ref) / ref
            ax.annotate("book mesh (nnb 20, nni 48): %.2f %%" % (100 * e), (book[0, 4], e), xytext=(0.03, 0.05),
                        textcoords="axes fraction", fontsize=8, color=INK, ha="left", va="bottom",
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8, shrinkB=4))
        ax.set_xlabel("number of degrees of freedom N (3 components)")
        ax.set_ylabel("relative error vs Richardson reference")
        ax.set_title("Mesh convergence: %s\nreference %.3f m/s (Richardson, order %.2f)"
                     % ("lower edge of the complete gap\n(in-plane band 3 at Γ)" if key == "in_lo"
                        else "upper edge of the complete gap\n(out-of-plane band 2 at X)", ref, R.ref[key][1]),
                     fontsize=9.5)
        if col == 0:
            ax.legend(loc="upper right", fontsize=7.0)
    ax = fig.add_subplot(gs[0, 2])
    if R.empty is not None:
        e = empty_lattice_errors(R)
        for o, colr, mk in ((1, SLOT[0], "o"), (2, SLOT[1], "s")):
            ax.loglog(e[o]["ndof"], e[o]["err"], color=colr, marker=mk, ms=6, mec=SURF, mew=1.2,
                      label="P1" if o == 1 else "P2")
            ax.text(e[o]["ndof"][-1] * 1.15, e[o]["err"][-1], "h^%.2f" % e[o]["order"], fontsize=8, color=INK, va="center")
        slope_line(ax, e[1]["ndof"][-1] * 1.3, e[1]["err"][-1] * 0.45, 1.0, "∝ N⁻¹ (h²)", x_span=3.0)
        slope_line(ax, e[2]["ndof"][-1] * 1.3, e[2]["err"][-1] * 0.45, 2.0, "∝ N⁻² (h⁴)", x_span=3.0)
        ax.set_xlim(None, max(e[1]["ndof"][-1], e[2]["ndof"][-1]) * 30)
        ax.set_xlabel("number of degrees of freedom N")
        ax.set_ylabel("max relative error, bands 1-10, all k")
        ax.set_title("Code verification: elastic empty lattice (exact)\nf·a = c_L|k+G|, c_T|k+G| (×2), same 3-component code",
                     fontsize=9.5)
        ax.legend(loc="lower left", fontsize=7.8)
    else:
        no_data(ax)
    ax = fig.add_subplot(gs[1, 0])
    if R.bands is not None:
        b = R.bands
        keys = []
        res, imr, mix = [], [], []
        for s in range(3):
            for k in np.unique(b[b[:, 0] == s, 1]):
                r = b[(b[:, 0] == s) & (b[:, 1] == k)]
                keys.append(r[0, :4])
                res.append(r[:, 10].max())
                imr.append(r[:, 9].max())
                nz = np.abs(r[:, 5]) > 1.0
                mix.append(np.maximum(np.minimum(r[nz, 8], 1 - r[nz, 8]), 1e-30).max() if nz.any() else 1e-30)
        keys = np.array(keys)
        x = path_x(keys[:, 0], keys[:, 2], keys[:, 3])
        o = np.argsort(x, kind="stable")
        ax.semilogy(x[o], np.array(res)[o], color=SLOT[0], marker="o", ms=3.4, lw=1.3, label="max relative residual")
        ax.semilogy(x[o], np.array(imr)[o], color=SLOT[1], marker="s", ms=3.4, lw=1.3, label="max |Im λ| / |λ|")
        ax.semilogy(x[o], np.maximum(np.array(mix)[o], 1e-30), color=SLOT[2], marker="^", ms=3.4, lw=1.3,
                    label="max polarization mixing min(p3, 1−p3)")
        ax.set_xlim(-1, 2)
        ax.set_xticks([-1, 0, 1, 2])
        ax.set_xticklabels(["M", "Γ", "X", "M"])
        ax.set_ylim(1e-32, 1e-2)
        ref_hline(ax, 1e-6, "acceptance threshold 1e-6")
        ax.set_ylabel("dimensionless")
        ax.set_title("Eigen-solver accuracy and polarization purity\nat every k-point (%d pairs each)" % int(R.run.get("nev", 0)),
                     fontsize=9.5)
        ax.legend(loc="lower left", fontsize=7.4)
    else:
        no_data(ax)
    ax = fig.add_subplot(gs[1, 1])
    dev = book_deviation(R) if (R.fam is not None and R.book_fam is not None) else None
    if dev is not None:
        o = path_order(R.keys)
        x = path_x(R.keys[o, 0], R.keys[o, 2], R.keys[o, 3])
        hd = {}
        for fam, gband, colr, mk in (("in", 2, SLOT[0], "o"), ("out", 1, SLOT[1], "s")):
            rel = 100 * dev[fam]["rel"]
            for b in range(rel.shape[1]):
                if b == gband or (fam == "out" and b == 0) or (fam == "in" and b == 3):
                    continue
                hd["others"] = ax.plot(x, rel[o, b], color=NEUTRAL, lw=0.9)[0]
        hl = [("in", 2, SLOT[0], "o", "in-plane band 3 (lower edge, complete gap)"),
              ("in", 3, SLOT[2], "^", "in-plane band 4"),
              ("out", 0, SLOT[3], "D", "out-of-plane band 1"),
              ("out", 1, SLOT[1], "s", "out-of-plane band 2 (upper edge, complete gap)")]
        handles = []
        for fam, b, colr, mk, lab in hl:
            rel = 100 * dev[fam]["rel"]
            handles.append(ax.plot(x, rel[o, b], color=colr, lw=1.8, marker=mk, ms=3.0, label=lab)[0])
        if "others" in hd:
            hd["others"].set_label("other bands below 3500 m/s")
            handles.append(hd["others"])
        ax.axhline(0, color=AXIS, lw=0.8)
        ax.set_xlim(-1, 2)
        ax.set_xticks([-1, 0, 1, 2])
        ax.set_xticklabels(["M", "Γ", "X", "M"])
        ax.set_ylabel("(this work − book data) / book data  (%)")
        ax.set_title("Difference to the book's FEM data, same 150 k-points (= error of the\nbook's coarser mesh, nni = 48; sorted bands jump where bands cross)",
                     fontsize=9.5)
        ax.legend(handles=handles, loc="lower left", fontsize=7.0)
    else:
        no_data(ax, "book data file not found")
    ax = fig.add_subplot(gs[1, 2])
    if R.longwave is not None and R.hom:
        cur = longwave_curves(R)
        hv = {0: christoffel_velocities(R.hom, (1.0, 0.0)), 1: christoffel_velocities(R.hom, (math.sqrt(0.5), math.sqrt(0.5)))}
        for br, colr, lab in (("L", SLOT[0], "quasi-longitudinal (in-plane)"), ("T", SLOT[1], "quasi-shear (in-plane)"),
                              ("z", SLOT[2], "shear u3 (out-of-plane)")):
            for dd, mk, mfc in ((0, "o", colr), (1, "s", SURF)):
                k, v = cur[(dd, br)]
                dev_ = np.abs(np.array(v) - hv[dd][br]) / hv[dd][br]
                ax.loglog(k, np.maximum(dev_, 1e-12), color=colr, marker=mk, ms=5.5, mfc=mfc, mec=colr, mew=1.2,
                          lw=1.4, label="%s, %s" % (lab, "ΓX" if dd == 0 else "ΓM"))
        kk = np.array([1e-3, 0.3])
        ax.loglog(kk, 2e-1 * (kk / 0.3) ** 2, color=INK2, lw=1.5, ls=(0, (6, 4)))
        ax.text(0.3, 2e-1, "  ∝ k²", color=INK2, fontsize=7.8, va="center")
        ax.set_xlabel("reduced wavenumber ka/2π")
        ax.set_ylabel("|v_FEM − v_homogenised| / v_homogenised")
        ax.set_title("Long-wavelength limit: acoustic-band slopes vs\nindependent homogenisation (effective C^H, ρ^H = ρφ)",
                     fontsize=9.5)
        ax.legend(loc="upper left", fontsize=6.6, ncol=1)
        txt = "homogenised velocities (m/s)\nΓX: L %.1f, T %.1f, u3 %.1f\nΓM: L %.1f, T %.1f, u3 %.1f" % (
            hv[0]["L"], hv[0]["T"], hv[0]["z"], hv[1]["L"], hv[1]["T"], hv[1]["z"])
        ax.text(0.98, 0.03, txt, transform=ax.transAxes, fontsize=7.6, color=INK2, ha="right", va="bottom")
    else:
        no_data(ax)
    return fig


def fig_cross(R, newfig):
    fig = newfig(figsize=(15, 9.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1.0], width_ratios=[0.62, 1.0, 1.15])
    have = R.trans is not None and R.fam is not None
    fmax = 3100.0
    o1X = o2X = o2G = None
    if have:
        sel = R.keys[:, 0] == 0
        kx = R.keys[sel, 2]
        X = sel & np.isclose(R.keys[:, 2], 0.5)
        G = sel & (R.keys[:, 2] == 0)
        F = R.fam["out"]
        o1X, o2X, o2G = F[X, 0][0], F[X, 1][0], F[G, 1][0]
    ax1 = fig.add_subplot(gs[0, 0])
    if have:
        for b in range(F.shape[1]):
            ax1.plot(kx[np.argsort(kx)], F[sel, b][np.argsort(kx)], color=SLOT[0], lw=2.0)
        shade_sh(ax1, R, o1X, o2X, o2G, fmax, labels=False)
        ax1.set_xlim(0, 0.5)
        ax1.set_ylim(0, fmax)
        ax1.set_xticks([0, 0.25, 0.5])
        ax1.set_xticklabels(["Γ", "0.25", "X"])
        ax1.set_xlabel("ka/2π along ΓX")
        ax1.set_ylabel("f·a  (m/s)")
        ax1.set_title("Out-of-plane bands along ΓX")
    else:
        no_data(ax1)
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1 if have else None)
    if have:
        t = R.trans
        TdB = 10 * np.log10(np.maximum(t[:, 1], 1e-300))
        shade_sh(ax2, R, o1X, o2X, o2G, fmax, labels=True)
        ax2.plot(TdB, t[:, 0], color=SLOT[0], lw=2.0)
        ax2.set_xlim(-115, 8)
        ax2.set_ylim(0, fmax)
        ax2.set_xlabel("transmission |T|²  (dB)")
        nc = read_header_values(os.path.join(R.dir, "transmission_sh.dat"), "ncell")
        ax2.set_title("SH-wave transmission through %d rows of holes (normal incidence, ΓX)\n"
                      "independent harmonic computation vs band structure" % (int(nc[0]) if nc else 8))
        plt_setp_hide_ylabels(ax2)
    else:
        no_data(ax2)
    ax3 = fig.add_subplot(gs[0, 2])
    if R.decoup is not None:
        d = R.decoup
        for kk, colr, mk, name in ((0, SLOT[0], "o", "Γ"), (1, SLOT[1], "s", "X"), (2, SLOT[2], "^", "M")):
            c = np.sort(d[(d[:, 0] == kk) & (d[:, 1] == 0), 3])
            u = np.sort(np.concatenate([d[(d[:, 0] == kk) & (d[:, 1] == 1), 3], d[(d[:, 0] == kk) & (d[:, 1] == 2), 3]]))
            n = min(len(c), len(u), 12)
            m = c[:n] > 1.0
            diff = np.abs(c[:n] - u[:n])[m]
            ax3.semilogy(c[:n][m], np.maximum(diff, 1e-14), ls="none", marker=mk, ms=7, mfc=colr, mec=SURF, mew=1.2,
                         label="point %s" % name)
        ax3.set_ylim(1e-14, 1e-2)
        ax3.set_xlim(0, 5200)
        ref_hline(ax3, 1e-6, "acceptance threshold 1e-6 m/s")
        ax3.set_xlabel("f·a of the coupled mode  (m/s)")
        ax3.set_ylabel("|f·a(coupled) − f·a(separate)|  (m/s)")
        ax3.set_title("Decoupling check: 3-component spectrum = in-plane (u1,u2)\n∪ out-of-plane (u3) spectra solved separately",
                      fontsize=9.5)
        ax3.legend(loc="upper left", fontsize=7.8)
    else:
        no_data(ax3)
    gsub = gs[1, 0:2].subgridspec(2, 2, width_ratios=[1, 0.025])
    if R.tmesh is not None and R.tfield is not None:
        fpath = os.path.join(R.dir, "transmission_fields.dat")
        hp, hg = read_header_values(fpath, "fa_pass"), read_header_values(fpath, "fa_gap")
        tm, tf = R.tmesh, R.tfield
        cmap = cmap_from(BLUE_RAMP, "blue_seq")
        from matplotlib.patches import Circle
        nc = read_header_values(os.path.join(R.dir, "transmission_sh.dat"), "ncell")
        ncell = int(nc[0]) if nc else 0
        last = None
        for r, (cr, ci, lab) in enumerate(((2, 3, "f·a = %.0f m/s (pass band): wave transmitted" % (hp[0] if hp else 0)),
                                            (4, 5, "f·a = %.0f m/s (complete gap): evanescent decay" % (hg[0] if hg else 0)))):
            ax = fig.add_subplot(gsub[r, 0])
            amp = 20 * np.log10(np.maximum(np.hypot(tf[:, cr], tf[:, ci]), 1e-12))
            last = ax.tripcolor(tf[:, 0], tf[:, 1], tm["tri"], amp, shading="gouraud", cmap=cmap, vmin=-100, vmax=10)
            for jc in range(ncell):
                ax.add_patch(Circle((jc + 0.5, 0.0), R.mesh_info.get("dA", 0.83333) / 2, fc=SURF, ec=AXIS, lw=0.6))
            ax.set_xlim(tf[:, 0].min(), tf[:, 0].max())
            ax.set_ylim(tf[:, 1].min(), tf[:, 1].max())
            ax.set_aspect("equal", adjustable="box")
            ax.grid(False)
            ax.set_yticks([])
            ax.set_xlabel("x / a  (SH plane wave incident from the left)" if r == 1 else "")
            ax.set_title("|u3| in dB re incident wave, " + lab, fontsize=9)
        cax = fig.add_subplot(gsub[:, 1])
        cb = fig.colorbar(last, cax=cax)
        cb.set_label("20 log₁₀|u3| (dB)", color=INK2)
        cb.outline.set_visible(False)
    else:
        no_data(fig.add_subplot(gs[1, 0:2]))
    ax = fig.add_subplot(gs[1, 2])
    if R.trans is not None:
        t = R.trans
        ax.semilogy(t[:, 0], np.maximum(np.abs(t[:, 3]), 1e-17), color=SLOT[0], lw=1.6)
        ax.set_ylim(1e-15, 1e-1)
        ax.set_xlim(0, fmax)
        ref_hline(ax, 1e-3, "acceptance threshold 1e-3")
        ax.set_xlabel("f·a  (m/s)")
        ax.set_ylabel("| |R|² + |T|² − 1 |")
        ax.set_title("Accuracy of the SH transmission model: energy conservation\n"
                     "(rises towards the diffraction cut-off f·a = c_T)", fontsize=9.5)
    else:
        no_data(ax)
    return fig


def shade_sh(ax, R, o1X, o2X, o2G, fmax, labels):
    ax.axhspan(o1X, o2X, color="#e9f2fc", lw=0, zorder=0.6)
    if R.complete:
        ax.axhspan(R.complete[0][0], R.complete[0][1], color=GAPBOTH, lw=0, zorder=0.7)
    ax.axhspan(o2G, fmax, color="#e9f2fc", lw=0, zorder=0.6)
    if labels:
        ax.text(-113, R.complete[0][1] + 25,
                "complete gap (all polarizations, dark band): %.1f – %.1f m/s" % R.complete[0], fontsize=8, color=INK,
                va="bottom", ha="left", zorder=5)
        ax.text(5, 0.5 * (o1X + R.complete[0][0]), "out-of-plane ΓX stop band from band 1(X) = %.1f m/s" % o1X,
                fontsize=8, color=INK, va="center", ha="right")
        ax.text(5, min(0.5 * (o2G + fmax), fmax - 80), "above band 2(Γ) = %.1f m/s" % o2G, fontsize=8, color=INK,
                va="center", ha="right")


# ----------------------------------------------------------------------------- driver
def build_figures(R, newfig):
    checks = compute_checks(R)
    figs = [fig_summary(R, checks, newfig), fig_model(R, newfig), fig_bands(R, newfig),
            fig_modes(R, newfig), fig_verification(R, newfig), fig_cross(R, newfig)]
    return figs, checks


DESIGN_DPI = 100.0     # figures are laid out for this dpi, independent of the user's rcParams


def _figure_factory(mode):
    if mode == "pyplot":
        import matplotlib.pyplot as plt

        def newfig(**kw):
            kw.setdefault("dpi", DESIGN_DPI)
            try:
                return plt.figure(layout="constrained", **kw)
            except TypeError:
                return plt.figure(constrained_layout=True, **kw)
        return newfig
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    def newfig(**kw):
        kw.setdefault("dpi", DESIGN_DPI)
        try:
            f = Figure(layout="constrained", **kw)
        except TypeError:
            f = Figure(constrained_layout=True, **kw)
        FigureCanvasAgg(f)
        return f
    return newfig


def _tk_available():
    try:
        import tkinter
        root = tkinter.Tk()
        root.withdraw()
        root.destroy()
        return True
    except Exception:
        return False


def _open_with_system_viewer(paths):
    opened = 0
    for p in paths:
        try:
            if sys.platform.startswith("win"):
                os.startfile(p)  # noqa
            elif sys.platform == "darwin":
                subprocess.Popen(["open", p])
            else:
                subprocess.Popen(["xdg-open", p], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            opened += 1
        except Exception:
            break
    if not opened:
        print("   no image viewer could be started: open the PNG files in %s" % os.path.dirname(paths[0]))


def show_tk(figs, titles, window_title):
    import tkinter as tk
    import warnings
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    try:
        from matplotlib.backends.backend_tkagg import NavigationToolbar2Tk
    except ImportError:
        NavigationToolbar2Tk = None
    warnings.filterwarnings("ignore", message=".*constrained_layout not applied.*")

    class FitCanvas(FigureCanvasTkAgg):
        """Scales the figure like an image: the dpi follows the window size so that the
        figure keeps the size in inches it was designed for (layout and fonts stay intact)."""

        def __init__(self, figure, master):
            self._design = tuple(figure.get_size_inches())
            FigureCanvasTkAgg.__init__(self, figure, master=master)

        def resize(self, event):
            if event.width < 120 or event.height < 120:      # hidden tab: ignore
                return
            dpi = max(40.0, min(event.width / self._design[0], event.height / self._design[1]))
            try:
                self.figure.set_dpi(dpi)
            except Exception:
                pass
            FigureCanvasTkAgg.resize(self, event)

    root = tk.Tk()
    root.title(window_title)
    sw, sh = root.winfo_screenwidth(), root.winfo_screenheight()
    w, h = int(min(1600, 0.94 * sw)), int(min(1000, 0.88 * sh))
    root.geometry("%dx%d+%d+%d" % (w, h, max(0, (sw - w) // 2), max(0, (sh - h) // 3)))
    nb = ttk.Notebook(root)
    nb.pack(fill=tk.BOTH, expand=True)
    for fig, title in zip(figs, titles):
        frame = ttk.Frame(nb)
        nb.add(frame, text="  %s  " % title)
        canvas = FitCanvas(fig, master=frame)
        if NavigationToolbar2Tk is not None:
            tb = NavigationToolbar2Tk(canvas, frame)
            tb.update()
            tb.pack(side=tk.BOTTOM, fill=tk.X)
        canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)
        canvas.draw()

    def on_close():
        root.quit()
        root.destroy()
    root.protocol("WM_DELETE_WINDOW", on_close)
    root.bind("<Escape>", lambda e: on_close())
    print("   result window opened (one tab per figure) - close it to finish.")
    root.mainloop()


def main(results_dir=None, show=True, verbose=True, dpi=150, figdir=None):
    rdir = os.path.abspath(results_dir or os.path.join(HERE, "results"))
    if not os.path.isfile(os.path.join(rdir, "bands_GX.dat")):
        print("No results found in %s - run run_all.py first." % rdir)
        return 1
    apply_style()
    mode = "agg"
    if show:
        if _tk_available():
            mode = "tk"
        else:
            # no Tk: use whatever GUI backend matplotlib finds (Qt, GTK, wx, macOS) if any
            import matplotlib.pyplot  # noqa: F401  (resolves the default backend)
            bk = matplotlib.get_backend().lower()
            non_interactive = {"agg", "cairo", "pdf", "pgf", "ps", "svg", "template"}
            mode = "agg-open" if bk in non_interactive else "pyplot"
    newfig = _figure_factory("pyplot" if mode == "pyplot" else "agg")
    R = Results(rdir)
    figs, checks = build_figures(R, newfig)
    fdir = os.path.abspath(figdir) if figdir else os.path.join(rdir, "figures")
    if not os.path.isdir(fdir):
        os.makedirs(fdir)
    paths = []
    for fig, fn in zip(figs, FIG_FILES):
        p = os.path.join(fdir, fn)
        fig.savefig(p, dpi=dpi)
        paths.append(p)
    lines = write_summary(R, checks, os.path.join(rdir, "summary.txt"))
    if verbose:
        print("\n" + "\n".join(lines))
        print("Figures saved in %s" % fdir)
    title = "Phononic crystal band gap study - holes in steel, d/a = %.4f (Laude, Fig. 6.12)" % \
            R.mesh_info.get("dA", 0.83333)
    if mode == "tk":
        show_tk(figs, TAB_TITLES, title)
    elif mode == "pyplot":
        import matplotlib.pyplot as plt
        for fig, t in zip(figs, TAB_TITLES):
            try:
                fig.canvas.manager.set_window_title(t)
            except Exception:
                pass
        print("   %d result windows opened - close them to finish." % len(figs))
        plt.show()
    elif mode == "agg-open":
        print("   no GUI toolkit for matplotlib (tkinter missing: e.g. 'sudo apt install python3-tk');"
              " opening the PNG files with the system image viewer instead.")
        _open_with_system_viewer(paths)
    return 0 if all(c["status"] in ("PASS", "WARN", "N/A") for c in checks) else 2


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=None, help="results directory (default: ./results)")
    ap.add_argument("--no-show", action="store_true", help="only save the figures, do not open a window")
    ap.add_argument("--dpi", type=float, default=150, help="resolution of the saved PNG files (default 150)")
    ap.add_argument("--figdir", default=None, help="folder for the PNG files (default: <results>/figures)")
    a = ap.parse_args()
    sys.exit(main(a.results, show=not a.no_show, dpi=a.dpi, figdir=a.figdir))
