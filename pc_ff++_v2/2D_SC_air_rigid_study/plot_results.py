#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_results.py -- figures and verification summary for the 2D sonic-crystal study
(square lattice of rigid cylinders in air, d/a = 0.85; V. Laude, "Phononic
Crystals", Section 4.2.1, Fig. 4.8).

Reads the files written by the FreeFem++ scripts into results/ and builds:

  0  Summary        headline band gap + verification checklist (PASS/WARN/FAIL)
  1  Model & mesh   crystal geometry, FE mesh, mesh quality, mesh & material tables
  2  Band structure band diagram M-G-X-M vs. the book's data, Brillouin zone, gap table
  3  Bloch modes    pressure fields of the first bands at the X and M points
  4  Verification   mesh convergence, exact empty-lattice test, eigen-solver residuals,
                    difference to the book's data, long-wavelength (homogenisation) limit
  5  Cross-checks   transmission through a finite crystal, energy balance,
                    pressure-field maps, band-gap map versus d/a

The figures are saved as PNG files in results/figures/ and the checklist in
results/summary.txt. They are then shown in ONE window with one tab per figure
(Tk); without Tk, matplotlib windows are used; without any GUI, the PNG files are
opened with the system image viewer.

Usage:  python plot_results.py [--results DIR] [--no-show]
"""

import argparse
import math
import os
import subprocess
import sys

import numpy as np
import matplotlib

HERE = os.path.dirname(os.path.abspath(__file__))
BOOK_DATA = os.path.join(HERE, "..", "2D_SC", "bs2d_sc_sq_air_rigid.dat")
STEEL_FILE = os.path.join(HERE, "..", "constants", "steel.isolid")
AIR_FILE = os.path.join(HERE, "..", "constants", "air.fluid")

# ----------------------------------------------------------------------------- style
INK, INK2 = "#191919", "#666666"           # primary / secondary text
GRID, AXIS, SURF = "#e7e7e7", "#c2c2c2", "#ffffff"
NEUTRAL = "#9c9c9c"                         # de-emphasised series
GAPFILL = "#e2e2e2"                         # complete band gap (neutral wash, as in the book)
SOLID = "#b4b4b4"                           # rigid cylinders in geometry sketches
SLOT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
STATUS = {"PASS": ("#0aac23", "#ffffff"), "WARN": ("#fbb315", "#0b0b0b"),
          "FAIL": ("#dc3c3d", "#ffffff"), "N/A": ("#c2c2c2", "#0b0b0b")}
BLUE_RAMP = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
             "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
DIVERGING = ["#0e3d7e", "#2370cd", "#84b9f3", "#efefef", "#f4a3a3", "#e0393a", "#8c1717"]

BOOK_GAP = (160.0, 228.0)          # gap drawn in the book's Fig. 4.8 (rounded values)
EXP_GAP_NORM = (0.475, 0.67)       # Miyashita experiment, a/lambda (book p. 108)
EXP_GAP_KHZ = (6.8, 9.5)           # Miyashita experiment, kHz for a = 24 mm
EXP_A = 0.024                      # lattice constant of the experiment (m)
Z_ACRYLIC = 3.27e6                 # Plexiglas impedance quoted in the book, Sec. 4.1.1 (N.s/m^3)

TAB_TITLES = ["Summary", "Model & mesh", "Band structure", "Bloch modes",
              "Verification", "Cross-checks"]
FIG_FILES = ["0_summary.png", "1_model_mesh.png", "2_band_structure.png",
             "3_bloch_modes.png", "4_verification.png", "5_cross_checks.png"]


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


# ----------------------------------------------------------------------------- readers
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


def load_book_bands(path):
    """Book data file: blocks separated by blank lines (1 blank = next k, 2 = next direction).
    Columns kx ky kz f(Hz) for a = 1 micrometre. Returns rows seg, ik, kx, ky, f*a (m/s)."""
    if not os.path.isfile(path):
        return None
    rows, seg, ik, blanks, started = [], 0, 0, 0, False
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
            rows.append((seg, ik, float(s[0]), float(s[1]), float(s[3]) * 1.0e-6))
    return np.array(rows)


def path_x(seg, kx, ky):
    """Abscissa of the book's layout M(-1) - Gamma(0) - X(1) - M(2), equal segment lengths."""
    seg = np.asarray(seg)
    return np.where(seg == 0, 2.0 * kx, np.where(seg == 1, -2.0 * kx, 1.0 + 2.0 * ky))


class Results(object):
    """All data needed by the figures, with derived quantities."""

    def __init__(self, rdir):
        self.dir = rdir
        j = lambda n: os.path.join(rdir, n)
        self.mesh_info = read_kv(j("mesh_info.txt"))
        self.mat = read_kv(j("material_info.txt"))
        self.run = read_kv(j("bs_run_info.txt"))
        self.hom = read_kv(j("homogenization.txt"))
        self.timing = read_kv(j("timing.txt"))
        self.mesh = read_msh(j("mesh.msh")) if os.path.isfile(j("mesh.msh")) else None
        self.bands = load_table(j("bands.dat"))
        self.longwave = load_table(j("longwave.dat"))
        self.conv = load_table(j("convergence.dat"))
        self.empty = load_table(j("empty_lattice.dat"))
        self.trans = load_table(j("transmission.dat"))
        self.gapmap = load_table(j("gap_map.dat"))
        self.book = load_book_bands(BOOK_DATA)
        self.air_raw = read_two_value_file(AIR_FILE)
        self.steel_raw = read_two_value_file(STEEL_FILE)
        self.modes = {}
        for tag in ("X", "M"):
            p = j("modes_%s.dat" % tag)
            if os.path.isfile(p):
                self.modes[tag] = (np.array(read_header_values(p, "fa_m_per_s")),
                                   np.loadtxt(p, comments="#", ndmin=2))
        self.tmesh = read_msh(j("transmission_mesh.msh")) if os.path.isfile(j("transmission_mesh.msh")) else None
        self.tfield = load_table(j("transmission_fields.dat"))
        self.c_air = self.mat.get("c_air_m_s", float("nan"))
        self._derive()

    # .......................................................................
    def _derive(self):
        self.gap = None
        if self.bands is not None:
            b = self.bands
            b1, b2 = b[b[:, 4] == 1], b[b[:, 4] == 2]
            i1, i2 = np.argmax(b1[:, 5]), np.argmin(b2[:, 5])
            self.gap = {"lo": b1[i1, 5], "hi": b2[i2, 5],
                        "lo_k": (b1[i1, 2], b1[i1, 3]), "hi_k": (b2[i2, 2], b2[i2, 3])}
            self.gap["width"] = self.gap["hi"] - self.gap["lo"]
            self.gap["mid"] = 0.5 * (self.gap["hi"] + self.gap["lo"])
            self.gap["ratio"] = self.gap["width"] / self.gap["mid"]
        # book data gap
        self.book_gap = None
        if self.book is not None:
            bk = self.book_sorted()
            self.book_gap = (bk[:, 0].max(), bk[:, 1].min())
        # mesh geometry
        self.mq = mesh_quality(self.mesh) if self.mesh is not None else None
        # convergence / Richardson reference
        self.conv_ref = convergence_reference(self.conv) if self.conv is not None else None

    def bands_by_k(self, col=5):
        """keys (nk_total, 4: seg ik kx ky) and values (nk_total, nb) of column col
        (5 = f*a, 6 = |Im lambda|/|lambda|, 7 = residual), bands sorted by frequency."""
        b = self.bands
        keys, vals = [], []
        nbmin = None
        for s in np.unique(b[:, 0]):
            bs = b[b[:, 0] == s]
            for ik in np.unique(bs[:, 1]):
                r = bs[bs[:, 1] == ik]
                r = r[np.argsort(r[:, 4])]
                keys.append(r[0, :4])
                vals.append(r[:, col])
                nbmin = len(r) if nbmin is None else min(nbmin, len(r))
        return np.array(keys), np.array([v[:nbmin] for v in vals])

    def book_sorted(self):
        bk = self.book
        out = []
        for s in np.unique(bk[:, 0]):
            for ik in np.unique(bk[bk[:, 0] == s, 1]):
                m = (bk[:, 0] == s) & (bk[:, 1] == ik)
                out.append(np.sort(bk[m, 4]))
        n = min(len(o) for o in out)
        return np.array([o[:n] for o in out])


def read_two_value_file(path):
    """Book material files: alternating comment / value lines."""
    vals = []
    if os.path.isfile(path):
        with open(path) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("%"):
                    continue
                try:
                    vals.append(float(line.split()[0]))
                except ValueError:
                    pass
    return vals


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


def convergence_reference(conv):
    """Richardson extrapolation of the cylinder-refinement study (study 2, P2, nni doubling)."""
    cols = {"lo": 10 + 12, "hi": 10 + 7}    # band 1 at M (fM1), band 2 at X (fX2)
    s2 = conv[conv[:, 0] == 2]
    s2 = s2[np.argsort(s2[:, 3])]
    ref = {}
    for key, c in cols.items():
        if len(s2) < 3:
            ref[key] = (s2[-1, c], float("nan"), float("nan")) if len(s2) else (float("nan"),) * 3
            continue
        f1, f2, f3 = s2[-3, c], s2[-2, c], s2[-1, c]
        r = s2[-1, 3] / s2[-2, 3]                       # refinement ratio (2)
        p_obs = math.log(abs((f1 - f2) / (f3 - f2))) / math.log(r) if f3 != f2 else float("nan")
        p_use = p_obs if 1.0 < p_obs < 3.0 else 2.0
        fref = f3 + (f3 - f2) / (r ** p_use - 1.0)
        ref[key] = (fref, p_obs, abs(f3 - fref) / abs(fref))
    return ref


# ----------------------------------------------------------------------------- checks
def compute_checks(R):
    """List of dicts: name, value, criterion, status."""
    checks = []

    def add(name, value, crit, ok, warn=False):
        st = "PASS" if ok else ("WARN" if warn else "FAIL")
        if ok is None:
            st = "N/A"
        checks.append({"name": name, "value": value, "crit": crit, "status": st})

    nev = int(R.run.get("nev", 0)) if R.run else 0
    if R.run:
        add("Eigen-solver converged at every k-point",
            "%d / %d eigenpairs at all %d k-points" % (int(R.run["nconv_min"]), nev, 3 * int(R.run["nk_per_segment"])),
            "all requested", int(R.run["nconv_min"]) == nev)
        add("Eigen-pair residuals", "max %.1e" % R.run["max_residual"], "< 1e-6",
            R.run["max_residual"] < 1e-6)
        add("Real spectrum (Hermitian problem)", "max |Im λ|/|λ| = %.1e" % R.run["max_imag_rel"], "< 1e-8",
            R.run["max_imag_rel"] < 1e-8)
    else:
        add("Band-structure run", "missing results", "", None)

    if R.bands is not None:
        keys, fa = R.bands_by_k()
        g = (keys[:, 2] == 0) & (keys[:, 3] == 0)
        zero = np.abs(fa[g, 0]).max()
        add("Single zero-frequency mode at Γ, no spurious modes",
            "|f·a| = %.1e m/s, next %.1f m/s, min f·a = %.1e" % (zero, fa[g, 1].min(), fa.min()),
            "|f·a| < 0.01, all ≥ 0", zero < 0.01 and fa[g, 1].min() > 1.0 and fa.min() > -0.01)
        lo_at_M = np.allclose(R.gap["lo_k"], (0.5, 0.5))
        hi_at_X = np.allclose(R.gap["hi_k"], (0.5, 0.0))
        add("Gap edges at high-symmetry points",
            "band-1 max at %s, band-2 min at %s" % ("M" if lo_at_M else str(R.gap["lo_k"]),
                                                    "X" if hi_at_X else str(R.gap["hi_k"])),
            "sampled exactly", lo_at_M and hi_at_X, warn=True)

    if R.empty is not None:
        e = empty_lattice_errors(R)
        p1 = e[1]["order"]
        p2 = e[2]["order"]
        add("Exact solution (empty lattice): convergence order",
            "P1 h^%.2f, P2 h^%.2f (finest P2 error %.1e)" % (p1, p2, e[2]["err"][-1]),
            "P1 ≈ h², P2 ≈ h⁴ (theory)", 1.7 < p1 < 2.3 and 3.4 < p2 < 4.6)

    if R.conv is not None and R.conv_ref is not None and R.mesh_info:
        nnb, nni = int(R.mesh_info["nnb"]), int(R.mesh_info["nni"])
        prod = R.conv[(R.conv[:, 0] == 3) & (R.conv[:, 2] == nnb) & (R.conv[:, 3] == nni)]
        if len(prod):
            elo = abs(prod[0, 22] - R.conv_ref["lo"][0]) / R.conv_ref["lo"][0]
            ehi = abs(prod[0, 17] - R.conv_ref["hi"][0]) / R.conv_ref["hi"][0]
            add("Discretisation error of gap edges (production mesh)",
                "lower %.3f %%, upper %.3f %%" % (100 * elo, 100 * ehi), "< 0.05 %",
                max(elo, ehi) < 5e-4, warn=max(elo, ehi) < 2e-3)
        p_lo, p_hi = R.conv_ref["lo"][1], R.conv_ref["hi"][1]
        add("Observed order, cylinder refinement",
            "lower edge %.2f, upper edge %.2f" % (p_lo, p_hi), "≈ 2 (polygonal circle)",
            1.7 < p_lo < 2.3 and 1.7 < p_hi < 2.3, warn=True)
        s3 = R.conv[R.conv[:, 0] == 3]
        if len(s3) >= 2 and len(prod):
            fin = s3[np.argmax(s3[:, 2])]
            bulk = max(abs(prod[0, 22] - fin[22]) / fin[22], abs(prod[0, 17] - fin[17]) / fin[17])
            add("Bulk-mesh error at production resolution", "%.4f %%" % (100 * bulk), "< 0.01 %",
                bulk < 1e-4, warn=True)

    if R.bands is not None and R.book is not None:
        dev = book_deviation(R)
        if dev is not None:
            add("Agreement with the book's FEM data (same k-points)",
                "max |Δf|/f = %.2f %% (bands 1-6)" % (100 * dev["max"]), "< 0.5 %", dev["max"] < 5e-3,
                warn=dev["max"] < 2e-2)
    if R.gap is not None:
        dlo = (R.gap["lo"] - BOOK_GAP[0]) / BOOK_GAP[0]
        dhi = (R.gap["hi"] - BOOK_GAP[1]) / BOOK_GAP[1]
        add("Band gap vs book Fig. 4.8 (160-228 m/s, drawn)",
            "%.1f-%.1f m/s (%+.1f %%, %+.1f %%)" % (R.gap["lo"], R.gap["hi"], 100 * dlo, 100 * dhi),
            "within 1 %", max(abs(dlo), abs(dhi)) < 0.01, warn=True)
        c = R.c_air
        elo = (R.gap["lo"] / c - EXP_GAP_NORM[0]) / EXP_GAP_NORM[0]
        ehi = (R.gap["hi"] / c - EXP_GAP_NORM[1]) / EXP_GAP_NORM[1]
        add("Band gap vs experiment (Miyashita, a/λ 0.475-0.67)",
            "a/λ %.3f-%.3f (%+.1f %%, %+.1f %%)" % (R.gap["lo"] / c, R.gap["hi"] / c, 100 * elo, 100 * ehi),
            "within 5 % (measurement)", max(abs(elo), abs(ehi)) < 0.05, warn=True)

    if R.longwave is not None and R.hom:
        lw = R.longwave
        ceff = R.hom["c_eff_m_s"]
        v0 = [lw[lw[:, 0] == dd][np.argmin(lw[lw[:, 0] == dd][:, 1]), 3] for dd in (0, 1)]
        err = max(abs(v - ceff) / ceff for v in v0)
        iso = abs(R.hom["Ixx"] - R.hom["Iyy"]) / R.hom["Ixx"]
        add("Long-wavelength limit vs homogenisation",
            "c(k→0) %.3f / %.3f m/s vs c_eff %.3f m/s" % (v0[0], v0[1], ceff), "< 0.01 %",
            err < 1e-4 and iso < 1e-6, warn=err < 1e-3)

    if R.trans is not None and R.bands is not None:
        t = R.trans
        ebal = np.abs(t[:, 3]).max()
        add("Transmission: energy conservation |R|²+|T|² = 1", "max error %.1e" % ebal, "< 1e-3", ebal < 1e-3,
            warn=ebal < 1e-2)
        keys, fa = R.bands_by_k()
        X = (keys[:, 0] == 0) & np.isclose(keys[:, 2], 0.5)
        G = (keys[:, 0] == 0) & (keys[:, 2] == 0)
        b1X, b2X, b2G = fa[X, 0][0], fa[X, 1][0], fa[G, 1][0]
        TdB = 10 * np.log10(np.maximum(t[:, 1], 1e-300))
        inside = (t[:, 0] > 1.03 * b1X) & (t[:, 0] < 0.97 * b2X)
        passb = (t[:, 0] > 1.03 * b2X) & (t[:, 0] < 0.97 * b2G)
        ok = inside.any() and TdB[inside].max() < -20 and passb.any() and TdB[passb].max() > -3
        add("Transmission stop band = ΓX gap of the band structure",
            "T ≤ %.0f dB inside %.0f-%.0f m/s, recovers to %.2f dB above"
            % (TdB[inside].max() if inside.any() else float("nan"), b1X, b2X,
               TdB[passb].max() if passb.any() else float("nan")),
            "< -20 dB inside, > -3 dB above", ok, warn=False)
    return checks


def empty_lattice_errors(R):
    d = R.empty
    c = R.c_air
    G = np.array([(m, n) for m in range(-6, 7) for n in range(-6, 7)], float)
    out = {}
    for o in (1, 2):
        do = d[d[:, 0] == o]
        lv = np.unique(do[:, 1])
        ndofs, errs = [], []
        for nb in lv:
            dl = do[do[:, 1] == nb]
            emax = 0.0
            for s in np.unique(dl[:, 4]):
                for ik in np.unique(dl[dl[:, 4] == s, 5]):
                    m = (dl[:, 4] == s) & (dl[:, 5] == ik)
                    rows = dl[m]
                    k = rows[0, 6:8]
                    exact = np.sort(c * np.hypot(k[0] + G[:, 0], k[1] + G[:, 1]))
                    nbnd = min(8, len(rows))
                    fe, ex = rows[:nbnd, 9], exact[:nbnd]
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
    keys, fa = R.bands_by_k()
    bk = R.book_sorted()
    if bk.shape[0] != fa.shape[0]:
        return None
    nb = min(6, bk.shape[1], fa.shape[1])
    ours, ref = fa[:, :nb], bk[:, :nb]
    rel = np.where(ref > 1.0, (ours - ref) / np.where(ref > 1.0, ref, 1.0), np.nan)
    return {"rel": rel, "max": np.nanmax(np.abs(rel)), "keys": keys}


def write_summary(R, checks, path):
    lines = ["2D sonic crystal: rigid cylinders in air, square lattice, d/a = %.2f" % R.mesh_info.get("dA", 0.85),
             "Book: V. Laude, Phononic Crystals, Sec. 4.2.1, Fig. 4.8", ""]
    if R.gap:
        g = R.gap
        lines += ["Complete band gap (bands 1-2): f*a = %.3f -> %.3f m/s" % (g["lo"], g["hi"]),
                  "  width %.3f m/s, mid-gap %.3f m/s, gap/mid-gap = %.2f %%" % (g["width"], g["mid"], 100 * g["ratio"]),
                  "  normalised a/lambda = %.4f -> %.4f" % (g["lo"] / R.c_air, g["hi"] / R.c_air),
                  "  for a = 24 mm (Miyashita): %.2f -> %.2f kHz" % (g["lo"] / EXP_A / 1e3, g["hi"] / EXP_A / 1e3)]
        if R.conv_ref:
            lines.append("  Richardson-extrapolated (mesh-converged): %.3f -> %.3f m/s"
                         % (R.conv_ref["lo"][0], R.conv_ref["hi"][0]))
        lines.append("")
    lines.append("Verification checklist:")
    for c in checks:
        lines.append("  [%-4s] %s: %s   (criterion: %s)" % (c["status"], c["name"], c["value"], c["crit"]))
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    return lines


# ----------------------------------------------------------------------------- helpers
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


def mode_field(data, i):
    """Complex Bloch-mode values at vertices, rotated so that Re is maximal, scaled to max 1."""
    p = data[:, 2 + 2 * i] + 1j * data[:, 3 + 2 * i]
    phi = 0.5 * np.angle(np.sum(p * p))
    pr = np.real(p * np.exp(-1j * phi))
    m = np.abs(pr).max()
    return pr / m if m > 0 else pr


def k_label(seg_kx_ky):
    kx, ky = seg_kx_ky
    names = {(0.0, 0.0): "Γ", (0.5, 0.0): "X", (0.5, 0.5): "M"}
    return names.get((round(kx, 6), round(ky, 6)), "(%.3f, %.3f)" % (kx, ky))


def draw_disks(ax, centers, r, fc=SOLID, ec="none", lw=0.0, z=3):
    from matplotlib.patches import Circle
    for (cx, cy) in centers:
        ax.add_patch(Circle((cx, cy), r, fc=fc, ec=ec, lw=lw, zorder=z))


def no_data(ax, msg="no data (script not run or failed)"):
    ax.set_axis_off()
    ax.text(0.5, 0.5, msg, transform=ax.transAxes, ha="center", va="center", color=INK2)


# ----------------------------------------------------------------------------- figures
def fig_summary(R, checks, newfig):
    fig = newfig(figsize=(15, 9))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.22, 1.0], width_ratios=[1.25, 1.0])
    ax0 = fig.add_subplot(gs[0, :])
    ax0.set_axis_off()
    ax0.text(0.0, 1.0, "2D sonic crystal: rigid cylinders in air, square lattice, d/a = %.2f"
             % R.mesh_info.get("dA", 0.85), transform=ax0.transAxes, fontsize=12, color=INK2, va="top")
    if R.gap:
        g = R.gap
        ax0.text(0.0, 0.62, "Complete band gap   %.1f – %.1f m/s  (f·a)" % (g["lo"], g["hi"]),
                 transform=ax0.transAxes, fontsize=24, color=INK, va="top", fontweight="bold")
        ax0.text(0.0, 0.08,
                 "gap / mid-gap = %.1f %%    ·    a/λ = %.3f – %.3f    ·    %.2f – %.2f kHz for a = 24 mm "
                 "(Miyashita experiment: %.1f – %.1f kHz)    ·    book Fig. 4.8: %.0f – %.0f m/s"
                 % (100 * g["ratio"], g["lo"] / R.c_air, g["hi"] / R.c_air, g["lo"] / EXP_A / 1e3,
                    g["hi"] / EXP_A / 1e3, EXP_GAP_KHZ[0], EXP_GAP_KHZ[1], BOOK_GAP[0], BOOK_GAP[1]),
                 transform=ax0.transAxes, fontsize=9.5, color=INK2, va="bottom")
    # checklist
    ax = fig.add_subplot(gs[1, 0])
    ax.set_axis_off()
    npass = sum(c["status"] == "PASS" for c in checks)
    ax.set_title("Verification checklist: %d of %d checks passed" % (npass, len(checks)))
    n = max(len(checks), 1)
    h = min(0.068, 0.97 / n)
    y = 0.965
    for c in checks:
        pill(ax, 0.0, y - 0.012, c["status"])
        ax.text(0.085, y, c["name"], transform=ax.transAxes, va="center", ha="left", fontsize=8.6, color=INK)
        ax.text(0.085, y - 0.027, c["value"] + "     criterion: " + c["crit"], transform=ax.transAxes,
                va="center", ha="left", fontsize=7.6, color=INK2)
        y -= h
        ax.plot([0, 1], [y + 0.02] * 2, transform=ax.transAxes, color=GRID, lw=0.6)
    # compact band diagram
    axb = fig.add_subplot(gs[1, 1])
    if R.bands is not None:
        draw_band_diagram(axb, R, compact=True)
    else:
        no_data(axb)
    # run information
    info = []
    if R.mesh_info:
        info.append("FreeFem++ %s · P2 elements · %d DOFs (nnb=%d, nni=%d)"
                    % (str(R.mesh_info.get("freefem_version", "?")), int(R.mesh_info["ndof_P2_periodic"]),
                       int(R.mesh_info["nnb"]), int(R.mesh_info["nni"])))
    if R.timing:
        info.append("wall time: " + ", ".join("%s %.0f s" % (k, v) for k, v in R.timing.items()
                                              if isinstance(v, float)))
    ax0.text(1.0, 1.0, "\n".join(info), transform=ax0.transAxes, fontsize=8, color=INK2, va="top", ha="right")
    return fig


def draw_band_diagram(ax, R, compact=False, show_book=True, fmax=600.0):
    keys, fa = R.bands_by_k()
    order = []
    for s, rev in ((1, True), (0, False), (2, False)):        # M->G, G->X, X->M
        idx = np.where(keys[:, 0] == s)[0]
        order.extend(idx[::-1] if rev else idx)
    order = np.array(order)
    xs = path_x(keys[order, 0], keys[order, 2], keys[order, 3])
    g = R.gap
    ax.axhspan(g["lo"], g["hi"], color=GAPFILL, lw=0, zorder=0)
    for b in range(fa.shape[1]):
        ax.plot(xs, fa[order, b], color=SLOT[0], lw=1.6 if compact else 2.0, zorder=3,
                label="This work: FreeFem++ P2, %d DOFs" % int(R.mesh_info.get("ndof_P2_periodic", 0))
                if b == 0 else None)
    if show_book and R.book is not None:
        bk = R.book
        sel = (bk[:, 1] % 3 == 0) & (bk[:, 4] < fmax)
        ax.plot(path_x(bk[sel, 0], bk[sel, 2], bk[sel, 3]), bk[sel, 4], ls="none", marker="o",
                ms=4.2 if compact else 5, mfc="none", mec=SLOT[1], mew=1.1, zorder=4,
                label="Book data (2D_SC/bs2d_sc_sq_air_rigid.dat)")
    ax.set_xlim(-1, 2)
    ax.set_ylim(0, fmax)
    ax.set_xticks([-1, 0, 1, 2])
    ax.set_xticklabels(["M", "Γ", "X", "M"])
    ax.grid(axis="x", color=AXIS, lw=0.8)
    ax.set_ylabel("Reduced frequency  f·a = ωa/2π  (m/s)")
    ax.set_xlabel("Reduced wavenumber ka/2π  (segments of equal length, as in the book)")
    ax.text(0.5, 0.5 * (g["lo"] + g["hi"]),
            "complete band gap\n%.1f – %.1f m/s  (gap/mid-gap %.1f %%)" % (g["lo"], g["hi"], 100 * g["ratio"]),
            ha="center", va="center", fontsize=8.5 if compact else 9.5, color=INK, zorder=5,
            bbox=dict(boxstyle="round,pad=0.3", fc=SURF, ec="none", alpha=0.85))
    ax.legend(loc="lower right", fontsize=7.8 if compact else 8.5)
    ax.set_title("Band structure (Fig. 4.8)" if compact else
                 "Band structure along M–Γ–X–M, square lattice of rigid cylinders in air, d/a = 0.85")
    return xs, fa, order


def fig_model(R, newfig):
    fig = newfig(figsize=(15, 9))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 0.95])
    dA = R.mesh_info.get("dA", 0.85)
    # (a) crystal and unit cell
    ax = fig.add_subplot(gs[0, 0])
    from matplotlib.patches import Rectangle
    cs = [(i, j) for i in range(-2, 3) for j in range(-2, 3)]
    draw_disks(ax, cs, dA / 2)
    ax.add_patch(Rectangle((-0.5, -0.5), 1, 1, fill=False, ec=SLOT[0], lw=2.0, zorder=5))
    ax.annotate("", xy=(-1.0, 2.62), xytext=(-2.0, 2.62),
                arrowprops=dict(arrowstyle="<->", color=INK, lw=1.0))
    ax.text(-1.5, 2.68, "a", ha="center", va="bottom", color=INK, fontsize=10)
    ax.annotate("", xy=(dA / 2, 0), xytext=(-dA / 2, 0), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.0),
                zorder=6)
    ax.text(0, 0.05, "d", ha="center", va="bottom", color=INK, fontsize=10, zorder=6)
    ax.text(0.5, 2.68, "air (host fluid) between the cylinders", color=INK2, fontsize=8.5, ha="left", va="bottom")
    ax.text(0.55, 0.55, "unit cell", color=INK, fontsize=8.5, zorder=6)
    ax.set_xlim(-2.6, 2.6)
    ax.set_ylim(-2.6, 3.0)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("Crystal: rigid cylinders (gray) in air, d/a = %.2f\nfilling fraction πd²/4a² = %.4f"
                 % (dA, math.pi * dA ** 2 / 4))
    # (b) mesh with boundary roles
    ax = fig.add_subplot(gs[0, 1])
    if R.mesh is not None:
        m = R.mesh
        ax.triplot(m["pts"][:, 0], m["pts"][:, 1], m["tri"], color=INK2, lw=0.35)
        roles = [((1, 3), SLOT[0], "periodic pair: bottom ↔ top (labels 1, 3)"),
                 ((2, 4), SLOT[1], "periodic pair: right ↔ left (labels 2, 4)"),
                 ((5,), SLOT[2], "rigid wall ∂p/∂n = 0 (label 5)")]
        for labs, col, name in roles:
            sel = np.isin(m["elabel"], labs)
            segs = m["pts"][m["edges"][sel]]
            first = True
            for sgm in segs:
                ax.plot(sgm[:, 0], sgm[:, 1], color=col, lw=2.4, solid_capstyle="butt",
                        label=name if first else None, zorder=4)
                first = False
        ax.set_aspect("equal")
        ax.set_xlim(-0.55, 0.55)
        ax.set_ylim(-0.75, 0.55)
        ax.legend(loc="lower center", fontsize=7.6, ncol=1, handlelength=1.6)
        ax.grid(False)
        ax.set_xticks([-0.5, 0, 0.5])
        ax.set_yticks([-0.5, 0, 0.5])
        ax.set_title("Finite-element mesh of the unit cell (air only)\n%d triangles, %d vertices, P2 → %d DOFs"
                     % (len(m["tri"]), len(m["pts"]), int(R.mesh_info.get("ndof_P2_periodic", 0))))
    else:
        no_data(ax)
    # (c) element size map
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
        ax.set_title("Element size: refined along the curved rigid wall\n(nnb = %d points per side, nni = %d on the cylinder)"
                     % (int(R.mesh_info["nnb"]), int(R.mesh_info["nni"])))
    else:
        no_data(ax)
    # (d) quality histogram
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
    # (e) mesh properties
    ax = fig.add_subplot(gs[1, 1])
    if R.mesh_info and R.mq is not None:
        mi, q = R.mesh_info, R.mq
        c = R.c_air
        rows = [
            ("Mesher", "buildmesh (Delaunay) via CrystalMesh2D()"),
            ("Boundary points", "%d per cell side, %d on the cylinder" % (mi["nnb"], mi["nni"])),
            ("Vertices / triangles", "%d / %d  (%d boundary edges)" % (mi["nv"], mi["nt"], mi["nbe"])),
            ("Finite element", "P2 Lagrange (6 nodes / triangle), periodic"),
            ("Degrees of freedom", "%d  (P1 would give %d)" % (mi["ndof_P2_periodic"], mi["ndof_P1_periodic"])),
            ("Matrix size / nnz", "%d / %d non-zeros" % (R.run.get("matrix_size", 0), R.run.get("matrix_nnz", 0))),
            ("Element size h_T", "%.4f / %.4f / %.4f a  (min / mean / max)" % (q["h"].min(), q["h"].mean(), q["h"].max())),
            ("Air area", "%.6f a²  (exact %.6f, %+.3f %%)" % (
                mi["air_area_mesh"], mi["air_area_exact"],
                100 * (mi["air_area_mesh"] / mi["air_area_exact"] - 1))),
            ("Cylinder perimeter", "%.5f a  (exact %.5f, %+.4f %%)" % (
                mi["hole_perimeter_mesh"], mi["hole_perimeter_exact"],
                100 * (mi["hole_perimeter_mesh"] / mi["hole_perimeter_exact"] - 1))),
            ("Filling fraction", "%.5f  (exact %.5f)" % (1 - mi["air_area_mesh"], mi["fill_fraction_exact"])),
            ("Resolution λ / h_max", "%.1f elements at 600 m/s, %.1f at the gap top" % (
                c / 600.0 / q["h"].max(), c / R.gap["hi"] / q["h"].max()) if R.gap else "-"),
        ]
        table(ax, rows, "Mesh properties", lab_w=0.34)
    else:
        no_data(ax)
    # (f) material & model
    ax = fig.add_subplot(gs[1, 2])
    if R.mat:
        rho, B, c = R.mat["rho_air_kg_m3"], R.mat["B_air_Pa"], R.mat["c_air_m_s"]
        Zair = rho * c
        zr = Z_ACRYLIC / Zair
        rows = [
            ("Host fluid", "air  (../constants/air.fluid)"),
            ("Density ρ", "%.4f kg/m³" % rho),
            ("Bulk modulus B", "%.3g Pa" % B),
            ("Speed of sound c", "%.2f m/s  (c = √(B/ρ))" % c),
            ("Impedance Z", "%.1f Pa·s/m  (Z = ρc)" % Zair),
            ("Cylinders", "rigid (sound-hard), not meshed, ∂p/∂n = 0"),
            ("Rigid check, acrylic", "Z ratio %.0f → |R|² = %.5f" % (zr, ((zr - 1) / (zr + 1)) ** 2)),
        ]
        if len(R.steel_raw) >= 2:
            zs = R.steel_raw[0] * R.steel_raw[1] / Zair
            rows.append(("Rigid check, steel", "Z ratio %.2g → |R|² = %.6f  (steel.isolid)" % (zs, ((zs - 1) / (zs + 1)) ** 2)))
        rows += [
            ("Lattice", "square, d/a = %.2f (scale-free: f·a)" % R.mesh_info.get("dA", 0.85)),
            ("Experiment", "Miyashita 2002: acrylic, a = 24 mm, r = 10.2 mm"),
            ("Wave equation", "∇·(ρ⁻¹∇p) + ω² B⁻¹ p = 0   (book eq. 4.3)"),
            ("Bloch theorem", "p = p̃(x)·exp(i k·x), p̃ periodic   (eq. 4.25)"),
            ("Eigen-solver", "ARPACK shift-invert, %d pairs / k, tol %.0e" % (int(R.run.get("nev", 0)),
                                                                             R.run.get("eig_tol", 0))),
        ]
        table(ax, rows, "Material & model", lab_w=0.33)
    else:
        no_data(ax)
    return fig


def fig_bands(R, newfig):
    fig = newfig(figsize=(15, 9))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.0, 0.85], height_ratios=[1.0, 1.15])
    ax = fig.add_subplot(gs[:, 0:2])
    if R.bands is None:
        no_data(ax)
        return fig
    xs, fa, order = draw_band_diagram(ax, R)
    # experimental gap bracket (Miyashita) at the right edge
    c = R.c_air
    lo, hi = EXP_GAP_NORM[0] * c, EXP_GAP_NORM[1] * c
    ax.plot([1.97, 1.97], [lo, hi], color=INK, lw=3.0, solid_capstyle="butt", zorder=6)
    ax.text(1.93, 0.5 * (lo + hi), "measured gap\n(Miyashita) ▸", ha="right", va="center",
            fontsize=8, color=INK, zorder=6)
    # band numbers just right of X, where bands 3 and 4 have separated (bands 1-5 as in the book)
    iL = order[np.argmin(np.abs(xs - 1.2))]
    for b in range(5):
        ax.text(1.2, fa[iL, b] + 5, str(b + 1), ha="center", va="bottom", fontsize=9, color=INK2, zorder=6,
                bbox=dict(boxstyle="round,pad=0.1", fc=SURF, ec="none", alpha=0.8))
    # Brillouin zone
    axz = fig.add_subplot(gs[0, 2])
    from matplotlib.patches import Rectangle, Polygon
    axz.add_patch(Rectangle((-0.5, -0.5), 1, 1, fill=False, ec=INK2, lw=1.0))
    axz.add_patch(Polygon([(0, 0), (0.5, 0), (0.5, 0.5)], closed=True, fc=SLOT[0], alpha=0.12, ec="none"))
    for (p0, p1) in (((0.5, 0.5), (0, 0)), ((0, 0), (0.5, 0)), ((0.5, 0), (0.5, 0.5))):
        axz.annotate("", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="-|>", color=SLOT[0], lw=2.0))
    for (x, y, s, ha, va) in ((0, 0, "Γ", "right", "top"), (0.5, 0, "X", "left", "top"),
                              (0.5, 0.5, "M", "left", "bottom")):
        axz.text(x + (0.03 if ha == "left" else -0.03), y + (0.03 if va == "bottom" else -0.03), s,
                 ha=ha, va=va, fontsize=11, color=INK)
    axz.set_xlim(-0.62, 0.68)
    axz.set_ylim(-0.62, 0.62)
    axz.set_aspect("equal")
    axz.set_xlabel("k_x a / 2π")
    axz.set_ylabel("k_y a / 2π")
    axz.set_title("First Brillouin zone, irreducible part and path\n(%d k-points per segment, book sampling)"
                  % int(R.run.get("nk_per_segment", 50)))
    # gap table
    axt = fig.add_subplot(gs[1, 2])
    g = R.gap
    rows = [
        ("Lower edge (band 1 max, at %s)" % k_label(g["lo_k"]), "%.3f m/s" % g["lo"]),
        ("Upper edge (band 2 min, at %s)" % k_label(g["hi_k"]), "%.3f m/s" % g["hi"]),
        ("Width / mid-gap", "%.3f / %.3f m/s" % (g["width"], g["mid"])),
        ("Gap-to-mid-gap ratio", "%.2f %%" % (100 * g["ratio"])),
        ("Normalised a/λ = f·a/c", "%.4f – %.4f" % (g["lo"] / c, g["hi"] / c)),
        ("For a = 24 mm (experiment)", "%.2f – %.2f kHz" % (g["lo"] / EXP_A / 1e3, g["hi"] / EXP_A / 1e3)),
    ]
    if R.conv_ref:
        rows.append(("Mesh-converged (Richardson)", "%.3f – %.3f m/s" % (R.conv_ref["lo"][0], R.conv_ref["hi"][0])))
    if R.book_gap:
        rows.append(("Book data file (coarser mesh)", "%.3f – %.3f m/s" % R.book_gap))
    rows += [("Book Fig. 4.8 (drawn, rounded)", "%.0f – %.0f m/s (0.466 – 0.665)" % BOOK_GAP),
             ("Experiment (Miyashita 2002)", "%.1f – %.1f kHz (a/λ %.3f – %.2f)" % (EXP_GAP_KHZ + EXP_GAP_NORM))]
    table(axt, rows, "Complete band gap", lab_w=0.50, fs=8.2)
    return fig


def fig_modes(R, newfig):
    fig = newfig(figsize=(15, 7.2))
    if not R.modes or R.mesh is None:
        no_data(fig.add_subplot(111))
        return fig
    nm = min(len(v[0]) for v in R.modes.values())
    nm = min(nm, 6)
    gs = fig.add_gridspec(2, nm + 1, width_ratios=[1] * nm + [0.06])
    cmap = cmap_from(DIVERGING, "blue_gray_red")
    tri = R.mesh["tri"]
    dA = R.mesh_info.get("dA", 0.85)
    from matplotlib.patches import Circle
    last = None
    for r, tag in enumerate(("X", "M")):
        if tag not in R.modes:
            continue
        fr, data = R.modes[tag]
        for i in range(nm):
            ax = fig.add_subplot(gs[r, i])
            val = mode_field(data, i)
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
            ax.set_title("%s · band %d\nf·a = %.1f m/s" % (tag, i + 1, fr[i]), fontsize=9)
    cax = fig.add_subplot(gs[:, nm])
    cb = fig.colorbar(last, cax=cax)
    cb.set_label("Re p (normalised); white disk = rigid cylinder", color=INK2)
    cb.outline.set_visible(False)
    fig.suptitle("Bloch modes: real part of the pressure field p = p̃(x)·exp(i k·x) at the X point (top) and "
                 "M point (bottom), global phase chosen to maximise Re p", x=0.01, ha="left", fontsize=10.5,
                 color=INK, fontweight="bold")
    return fig


def fig_verification(R, newfig):
    fig = newfig(figsize=(15, 9.2))
    gs = fig.add_gridspec(2, 3)
    # (a,b) mesh convergence of the gap edges
    for col, (key, c, name) in enumerate((("lo", 22, "lower gap edge: band 1 at M"),
                                           ("hi", 17, "upper gap edge: band 2 at X"))):
        ax = fig.add_subplot(gs[0, col])
        if R.conv is None or R.conv_ref is None:
            no_data(ax)
            continue
        cv, ref = R.conv, R.conv_ref[key][0]
        series = [((1, 1), SLOT[0], "o", "P1, uniform refinement (book ratio nni = 2.4 nnb)"),
                  ((1, 2), SLOT[1], "s", "P2, uniform refinement (book ratio)"),
                  ((2, 2), SLOT[2], "^", "P2, cylinder boundary only (nnb = 40)"),
                  ((3, 2), NEUTRAL, "D", "P2, bulk only (nni fixed): floor = cylinder error")]
        for (st, od), col_, mk, lab in series:
            s = cv[(cv[:, 0] == st) & (cv[:, 1] == od)]
            s = s[np.argsort(s[:, 6])]
            err = np.abs(s[:, c] - ref) / ref
            keep = err > 0
            if st == 2:          # the last level is (nearly) the reference itself
                keep &= s[:, 3] < s[:, 3].max()
            ax.loglog(s[keep, 6], err[keep], color=col_, marker=mk, ms=6, mec=SURF, mew=1.2, label=lab)
        nnb, nni = int(R.mesh_info.get("nnb", 20)), int(R.mesh_info.get("nni", 192))
        ymin = ax.get_ylim()[0]
        ax.set_ylim(ymin / 4.0, None)
        prod = cv[(cv[:, 0] == 3) & (cv[:, 2] == nnb) & (cv[:, 3] == nni)]
        if len(prod):
            e = abs(prod[0, c] - ref) / ref
            ax.loglog(prod[0, 6], e, ls="none", marker="*", ms=16, mfc=INK, mec=SURF, mew=1.2, zorder=6,
                      label="production mesh (used for all plots)")
            ax.annotate("production mesh: %.3f %%" % (100 * e), (prod[0, 6], e), xytext=(0.97, 0.05),
                        textcoords="axes fraction", fontsize=8, color=INK, ha="right", va="bottom",
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8, shrinkB=7))
        book = cv[(cv[:, 0] == 1) & (cv[:, 1] == 2) & (cv[:, 2] == 20)]
        if len(book):
            e = abs(book[0, c] - ref) / ref
            ax.annotate("book mesh (nnb 20, nni 48): %.2f %%" % (100 * e), (book[0, 6], e), xytext=(0.03, 0.05),
                        textcoords="axes fraction", fontsize=8, color=INK, ha="left", va="bottom",
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8, shrinkB=4))
        ax.set_xlabel("number of degrees of freedom N")
        ax.set_ylabel("relative error vs Richardson reference")
        ax.set_title("Mesh convergence, %s\nreference %.4f m/s (Richardson extrapolation, order %.2f)"
                     % (name, ref, R.conv_ref[key][1]))
        if col == 0:
            ax.legend(loc="upper right", fontsize=7.3)
    # (c) empty lattice
    ax = fig.add_subplot(gs[0, 2])
    if R.empty is not None:
        e = empty_lattice_errors(R)
        for o, col_, mk in ((1, SLOT[0], "o"), (2, SLOT[1], "s")):
            ax.loglog(e[o]["ndof"], e[o]["err"], color=col_, marker=mk, ms=6, mec=SURF, mew=1.2,
                      label="P%d: observed order h^%.2f" % (o, e[o]["order"]))
        slope_line(ax, e[1]["ndof"][-1] * 1.3, e[1]["err"][-1] * 0.8, 1.0, "∝ N⁻¹ (h²)", x_span=3.0)
        slope_line(ax, e[2]["ndof"][-1] * 1.3, e[2]["err"][-1] * 0.8, 2.0, "∝ N⁻² (h⁴)", x_span=3.0)
        ax.set_xlim(None, max(e[1]["ndof"][-1], e[2]["ndof"][-1]) * 30)
        ax.set_xlabel("number of degrees of freedom N")
        ax.set_ylabel("max relative error, bands 1-8, all k")
        ax.set_title("Code verification: empty lattice (exact solution)\nf·a = c|k + G|a/2π, same Bloch code")
        ax.legend(loc="lower left", fontsize=7.8)
    else:
        no_data(ax)
    # (d) eigen-solver residuals along the path
    ax = fig.add_subplot(gs[1, 0])
    if R.bands is not None:
        keys, resv = R.bands_by_k(7)
        imv = R.bands_by_k(6)[1]
        nb = resv.shape[1]
        res, imr = resv.max(axis=1), imv.max(axis=1)
        x = path_x(keys[:, 0], keys[:, 2], keys[:, 3])
        o = np.argsort(x, kind="stable")
        ax.semilogy(x[o], res[o], color=SLOT[0], marker="o", ms=3.5, lw=1.4, label="max relative residual of the %d pairs" % nb)
        ax.semilogy(x[o], imr[o], color=SLOT[1], marker="s", ms=3.5, lw=1.4, label="max |Im λ| / |λ|  (must be ~0)")
        ax.set_xlim(-1, 2)
        ax.set_xticks([-1, 0, 1, 2])
        ax.set_xticklabels(["M", "Γ", "X", "M"])
        ax.set_ylim(1e-17, 1e-4)
        ref_hline(ax, 1e-6, "acceptance threshold 1e-6")
        ax.set_ylabel("dimensionless")
        ax.set_title("Eigen-solver accuracy at every k-point\n‖(A−σM)x − (λ−σ)Mx‖ / (|λ−σ|‖Mx‖)")
        ax.legend(loc="lower left", fontsize=7.8)
    else:
        no_data(ax)
    # (e) deviation from the book data
    ax = fig.add_subplot(gs[1, 1])
    dev = book_deviation(R) if (R.bands is not None and R.book is not None) else None
    if dev is not None:
        keys = dev["keys"]
        x = path_x(keys[:, 0], keys[:, 2], keys[:, 3])
        o = []
        for s, rev in ((1, True), (0, False), (2, False)):
            idx = np.where(keys[:, 0] == s)[0]
            o.extend(idx[::-1] if rev else idx)
        o = np.array(o)
        rel = 100 * dev["rel"]
        hd = {}
        for bnd in range(rel.shape[1] - 1, -1, -1):
            if bnd >= 2:
                hd[2] = ax.plot(x[o], rel[o, bnd], color=NEUTRAL, lw=1.0, label="bands 3–6 (higher bands: larger error)")[0]
            else:
                hd[bnd] = ax.plot(x[o], rel[o, bnd], color=SLOT[bnd], lw=2.0, marker="os"[bnd], ms=3.2,
                                  label="band %d (forms the gap)" % (bnd + 1))[0]
        handles = [hd[k] for k in sorted(hd)]
        ax.axhline(0, color=AXIS, lw=0.8)
        ax.set_xlim(-1, 2)
        ax.set_xticks([-1, 0, 1, 2])
        ax.set_xticklabels(["M", "Γ", "X", "M"])
        ax.set_ylabel("(this work − book data) / book data  (%)")
        ax.set_title("Difference to the book's FEM data, same k-points\n"
                     "(= error of the book's coarser mesh, nni = 48)")
        ax.legend(handles=handles, loc="lower left", fontsize=7.8)
    else:
        no_data(ax, "book data file not found")
    # (f) long-wavelength limit
    ax = fig.add_subplot(gs[1, 2])
    if R.longwave is not None and R.hom:
        lw = R.longwave
        for dd, col_, mk, lab in ((0, SLOT[0], "o", "band 1 along ΓX"), (1, SLOT[1], "s", "band 1 along ΓM")):
            s = lw[lw[:, 0] == dd]
            ax.semilogx(s[:, 1], s[:, 3], color=col_, marker=mk, ms=6, mec=SURF, mew=1.2, label=lab)
        ax.set_ylim(250, 270)
        ref_hline(ax, R.hom["c_eff_m_s"], "c_eff = c_air/√α = %.3f m/s (homogenisation)" % R.hom["c_eff_m_s"],
                  va="top", ha="left")
        ax.text(0.02, 0.30, "tortuosity α = %.4f (porosity %.4f)\nc_air = %.2f m/s\nisotropy |I_xx − I_yy|/I_xx = %.1e"
                % (R.hom["tortuosity"], R.hom["porosity_phi"], R.c_air,
                   abs(R.hom["Ixx"] - R.hom["Iyy"]) / R.hom["Ixx"]),
                transform=ax.transAxes, fontsize=7.8, color=INK2, va="top")
        ax.set_xlabel("reduced wavenumber ka/2π")
        ax.set_ylabel("phase velocity ω/k  (m/s)")
        ax.set_title("Long-wavelength limit: slope of band 1 at Γ\nvs independent homogenisation (cell problem)")
        ax.legend(loc="lower left", fontsize=7.8)
    else:
        no_data(ax)
    return fig


def fig_cross(R, newfig):
    fig = newfig(figsize=(15, 9.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1.0], width_ratios=[0.62, 1.0, 1.15])
    have = R.trans is not None and R.bands is not None
    fmax = 320.0
    keys, fa = R.bands_by_k() if R.bands is not None else (None, None)
    b1X = b2X = b2G = None
    if have:
        sel = keys[:, 0] == 0
        kx = keys[sel, 2]
        X = sel & np.isclose(keys[:, 2], 0.5)
        G = sel & (keys[:, 2] == 0)
        b1X, b2X, b2G = fa[X, 0][0], fa[X, 1][0], fa[G, 1][0]
    # (a) bands along Gamma-X
    ax1 = fig.add_subplot(gs[0, 0])
    if have:
        for b in range(fa.shape[1]):
            ax1.plot(kx, fa[sel, b], color=SLOT[0], lw=2.0)
        shade_gaps(ax1, R, b1X, b2X, b2G, labels=False)
        ax1.set_xlim(0, 0.5)
        ax1.set_ylim(0, fmax)
        ax1.set_xticks([0, 0.25, 0.5])
        ax1.set_xticklabels(["Γ", "0.25", "X"])
        ax1.set_xlabel("ka/2π along ΓX")
        ax1.set_ylabel("f·a  (m/s)")
        ax1.set_title("Bands along ΓX")
    else:
        no_data(ax1)
    # (b) transmission
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1 if have else None)
    if have:
        t = R.trans
        TdB = 10 * np.log10(np.maximum(t[:, 1], 1e-300))
        shade_gaps(ax2, R, b1X, b2X, b2G, labels=True)
        ax2.plot(TdB, t[:, 0], color=SLOT[0], lw=2.0)
        ax2.set_xlim(-110, 8)
        ax2.set_ylim(0, fmax)
        ax2.set_xlabel("transmission |T|²  (dB)")
        ncell = read_header_values(os.path.join(R.dir, "transmission.dat"), "ncell")
        ax2.set_title("Transmission through %d rows of cylinders, normal incidence (ΓX)\n"
                      "independent harmonic computation vs band structure" % (int(ncell[0]) if ncell else 8))
        plt_setp_hide_ylabels(ax2)
    else:
        no_data(ax2)
    # (c) gap map
    ax3 = fig.add_subplot(gs[0, 2])
    if R.gapmap is not None:
        draw_gap_map(ax3, R)
    else:
        no_data(ax3)
    # (d) field maps
    gsub = gs[1, 0:2].subgridspec(2, 2, width_ratios=[1, 0.025])
    if R.tmesh is not None and R.tfield is not None:
        fpath = os.path.join(R.dir, "transmission_fields.dat")
        hp, hg = read_header_values(fpath, "fa_pass"), read_header_values(fpath, "fa_gap")
        fpass = hp[0] if hp else float("nan")
        fgap = hg[0] if hg else float("nan")
        tm, tf = R.tmesh, R.tfield
        cmap = cmap_from(BLUE_RAMP, "blue_seq")
        last = None
        for r, (cr, ci, lab) in enumerate(((2, 3, "f·a = %.0f m/s (pass band): wave transmitted" % fpass),
                                            (4, 5, "f·a = %.0f m/s (complete gap): evanescent decay" % fgap))):
            ax = fig.add_subplot(gsub[r, 0])
            amp = 20 * np.log10(np.maximum(np.hypot(tf[:, cr], tf[:, ci]), 1e-12))
            last = ax.tripcolor(tf[:, 0], tf[:, 1], tm["tri"], amp, shading="gouraud", cmap=cmap,
                                vmin=-100, vmax=10)
            from matplotlib.patches import Circle
            hdr2 = read_header_values(os.path.join(R.dir, "transmission.dat"), "ncell")
            ncell = int(hdr2[0]) if hdr2 else 0
            for jc in range(ncell):
                ax.add_patch(Circle(((jc + 0.5), 0.0), R.mesh_info.get("dA", 0.85) / 2, fc=SOLID, ec="none"))
            ax.set_xlim(tf[:, 0].min(), tf[:, 0].max())
            ax.set_ylim(tf[:, 1].min(), tf[:, 1].max())
            ax.set_aspect("equal", adjustable="box")
            ax.grid(False)
            ax.set_yticks([])
            ax.set_xlabel("x / a  (plane wave incident from the left)" if r == 1 else "")
            ax.set_title("|p| in dB re incident wave, " + lab, fontsize=9)
        cax = fig.add_subplot(gsub[:, 1])
        cb = fig.colorbar(last, cax=cax)
        cb.set_label("20 log₁₀|p| (dB)", color=INK2)
        cb.outline.set_visible(False)
    else:
        no_data(fig.add_subplot(gs[1, 0:2]))
    # (e) energy balance
    ax = fig.add_subplot(gs[1, 2])
    if R.trans is not None:
        t = R.trans
        ax.semilogy(t[:, 0], np.maximum(np.abs(t[:, 3]), 1e-17), color=SLOT[0], lw=1.6)
        ax.set_ylim(1e-15, 1e-1)
        ax.set_xlim(0, fmax)
        ref_hline(ax, 1e-3, "acceptance threshold 1e-3", va="bottom")
        ax.set_xlabel("f·a  (m/s)")
        ax.set_ylabel("| |R|² + |T|² − 1 |")
        ax.set_title("Accuracy of the transmission model: energy conservation\n"
                     "(rises near the diffraction cut-off f·a = c, evanescent orders)")
    else:
        no_data(ax)
    return fig


def plt_setp_hide_ylabels(ax):
    for lbl in ax.get_yticklabels():
        lbl.set_visible(False)


def shade_gaps(ax, R, b1X, b2X, b2G, labels):
    g = R.gap
    ax.axhspan(b1X, b2X, color=SLOT[0], alpha=0.10, lw=0, zorder=0)
    ax.axhspan(g["lo"], g["hi"], color=GAPFILL, lw=0, zorder=0.5)
    ax.axhspan(b2G, 320, color=SLOT[0], alpha=0.10, lw=0, zorder=0)
    if labels:
        ax.text(5, 0.5 * (g["lo"] + g["hi"]), "complete band gap\n%.1f – %.1f m/s" % (g["lo"], g["hi"]),
                fontsize=8, color=INK, va="center", ha="right")
        ax.text(5, 0.5 * (b1X + g["lo"]), "ΓX stop band starts at band 1(X) = %.1f m/s" % b1X, fontsize=8,
                color=INK, va="center", ha="right")
        ax.text(5, min(0.5 * (b2G + 320), 312), "above band 2(Γ) = %.1f m/s: bands 3–4\ncannot be excited at normal incidence"
                % b2G, fontsize=8, color=INK, va="center", ha="right")


def draw_gap_map(ax, R):
    gm = R.gapmap
    dAs = np.unique(gm[:, 0])
    nb = int(gm[:, 4].max())
    lo = {}
    hi = {}
    for d in dAs:
        s = gm[gm[:, 0] == d]
        for b in range(1, nb):
            r1 = s[s[:, 4] == b]
            r2 = s[s[:, 4] == b + 1]
            if len(r1) and len(r2):
                lo.setdefault(b, []).append(r1[0, 6])
                hi.setdefault(b, []).append(r2[0, 5])
    others = []
    for b in sorted(lo):
        L, H = np.array(lo[b]), np.array(hi[b])
        m = (H - L) > 0.01 * 0.5 * (H + L)          # real gaps only (> 1 % of mid-gap)
        if not np.any(m):
            continue
        if b > 1:
            others.append("bands %d–%d at d/a = %s" % (b, b + 1, ", ".join("%.2f" % v for v in dAs[m])))
            continue
        ax.fill_between(dAs, L, H, where=m, color=SLOT[0], alpha=0.18, lw=0, interpolate=False)
        ax.plot(dAs[m], L[m], color=SLOT[0], lw=1.6, marker="o", ms=5, mec=SURF, mew=1.0)
        ax.plot(dAs[m], H[m], color=SLOT[0], lw=1.6, marker="o", ms=5, mec=SURF, mew=1.0,
                label="complete gap between bands 1 and 2")
    # band edges 1/2 over the whole range (context), labelled directly
    ax.plot(dAs, lo[1], color=NEUTRAL, lw=1.0, zorder=1)
    ax.plot(dAs, hi[1], color=NEUTRAL, lw=1.0, zorder=1)
    ax.text(dAs[0], lo[1][0] + 6, "band 1 maximum", color=INK2, fontsize=7.8, va="bottom")
    ax.text(dAs[0], hi[1][0] - 6, "band 2 minimum", color=INK2, fontsize=7.8, va="top")
    dA = R.mesh_info.get("dA", 0.85)
    ax.axvline(dA, color=INK2, lw=1.5, ls=(0, (6, 4)))
    ax.text(dA - 0.01, 330, "this design\nd/a = %.2f" % dA, color=INK2, fontsize=8, ha="right", va="top")
    ax.set_xlim(0.05, 1.0)
    ax.set_ylim(0, 350)
    if others:
        ax.text(0.02, 0.02, "other complete gaps (> 1 % of mid-gap) above this range:\n" + "; ".join(others),
                transform=ax.transAxes, ha="left", va="bottom", fontsize=7.3, color=INK2)
    ax.set_xlabel("cylinder diameter / lattice constant  d/a")
    ax.set_ylabel("f·a  (m/s)")
    ax.set_title("Design map: complete band gap vs d/a\n(coarser mesh, about ±0.1 %%; first %d bands checked)" % (nb - 1))
    ax.legend(loc="upper left", fontsize=7.8)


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
    if not os.path.isfile(os.path.join(rdir, "bands.dat")):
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
    title = "Sonic crystal band gap study - rigid cylinders in air, d/a = %.2f (Laude, Fig. 4.8)" % \
            R.mesh_info.get("dA", 0.85)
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
