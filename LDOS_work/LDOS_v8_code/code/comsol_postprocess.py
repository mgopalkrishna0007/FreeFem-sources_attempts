#!/usr/bin/env python3
"""
comsol_postprocess.py  --  COMSOL exports  ->  strain-projected LDOS, broadband acoustic Purcell factor F, and T1.
Companion code of "Phonon LDOS for displacement and strain coupling", revision 8 (Sec. XII).

TWO ROUTES (they compute the same quantity, Steps 16-24 of the notes):

  forced  Study 2 (Frequency Domain, Floquet periodicity) swept over the Bloch vector k and the frequency f.
          For every (k, f) export one column per channel with
                Y = -imag(response) * freq / (F0 * delta^2)          (delta^2 -> 1 for a single point load)
          where response = sum_a w_a [u_a(r+) - u_a(r-)] for a force dipole (Table III of the notes).
          The script forms n = 4 * sum_channels Y and averages over k.

  eigen   Study 1 (Eigenfrequency, Floquet periodicity) swept over k.  For every (k, mode) export the
          eigenfrequency and the strain components at the emitter site (solid.eXX, ..., tensor shear),
          or the displacement components (u, v, w) for the displacement LDOS.
          Set "Scaling of eigenvectors = Mass matrix" in the Eigenvalue Solver, OR also export the modal
          mass  m = intop(solid.rho*(abs(u)^2+abs(v)^2+abs(w)^2))  in a column, and the script normalises.
          The script builds S_x, S_y for the SiV (any of the four <111> orientations, any model axes),
          broadens each mode with a chosen line shape, and averages over k.

THE k-GRID MUST COVER THE WHOLE BRILLOUIN ZONE, OR HALF OF IT (k and -k are equivalent by time reversal).
The irreducible wedge is NOT enough for a projected LDOS (Sec. VI of the notes; Nikolaev et al. 2009).
The script unfolds k -> -k automatically and refuses grids that do not then tile the zone uniformly.

BULK REFERENCE (denominator of F), one of:
  --bulk FILE          same route on a plain (hole-free) cell of the same material, same mesh and k-grid (best)
  --bulk-iso rho,vl,vt analytic isotropic continuum
  --bulk-cubic C11,C12,C44,rho   analytic cubic continuum (Christoffel integration; use for Si and diamond)

EXAMPLES
  python comsol_postprocess.py eigen  --crystal modes.csv --a 534e-9 --dims 2 --fq 46e9 --fwin 2e9 \
         --lineshape gauss --width 0.3e9 --bulk-cubic 1079e9,124e9,578e9,3515 --orient 111 --T1bulk 27e-9
  python comsol_postprocess.py forced --crystal Y.csv --a 534e-9 --dims 2 --ycols Y_Sx,Y_Sy --bulk Yplain.csv --fq 46e9
  python comsol_postprocess.py selftest          (runs test_postprocess.py)

All frequencies in the files are in Hz; LDOS values are per unit ANGULAR frequency (s/kg), as in the notes.
"""
import argparse, os, re, sys
import numpy as np

HBAR = 1.054571817e-34
KB = 1.380649e-23

# ============================================================================ reading COMSOL tables
def _to_number(tok):
    """parse a COMSOL number: '1.2E-5', '1.2E-5+3.4E-6i', '-3i', 'NaN'"""
    t = tok.strip().strip('"')
    if t == "":
        return np.nan
    try:
        return complex(float(t), 0.0)
    except ValueError:
        pass
    t2 = t.replace(" ", "").replace("I", "i").replace("J", "j")
    if t2.endswith("i") or t2.endswith("j"):
        try:
            return complex(t2[:-1] + "j") if not t2[:-1].endswith(("+", "-")) else complex(t2[:-1] + "1j")
        except ValueError:
            pass
    raise ValueError(f"cannot parse number '{tok}'")

def read_comsol_table(path):
    """Read a COMSOL table export (.csv or .txt). Header lines start with '%'; the last one holds the
    column names. Separators: comma, semicolon, tab or whitespace. Returns (names, complex array)."""
    names, rows = None, []
    with open(path, "r", encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("%"):
                names = s.lstrip("%").strip()
                continue
            rows.append(s)
    if not rows:
        raise ValueError(f"{path}: no data rows")
    sep = "," if "," in rows[0] else (";" if ";" in rows[0] else ("\t" if "\t" in rows[0] else None))
    data = np.array([[_to_number(t) for t in (r.split(sep) if sep else r.split())] for r in rows])
    if names is None:
        raise ValueError(f"{path}: no '%' header line with column names")
    cols = [c.strip().strip('"') for c in (names.split(sep) if sep else re.split(r"\s{2,}|\t", names))]
    if len(cols) != data.shape[1]:
        raise ValueError(f"{path}: {len(cols)} column names but {data.shape[1]} data columns")
    return cols, data

def find_col(cols, key, required=True):
    """case-insensitive match: exact, then 'starts with', then 'contains' (units in brackets ignored)"""
    base = [re.sub(r"\(.*?\)", "", c).strip().lower() for c in cols]
    k = key.lower()
    for test in (lambda b: b == k, lambda b: b.startswith(k), lambda b: k in b):
        hit = [i for i, b in enumerate(base) if test(b)]
        if len(hit) == 1:
            return hit[0]
        if len(hit) > 1:
            raise ValueError(f"column '{key}' is ambiguous: {[cols[i] for i in hit]}")
    if required:
        raise ValueError(f"column '{key}' not found in {cols}")
    return None

# ============================================================================ Brillouin-zone grid
class KGridError(RuntimeError):
    pass

def reduced_k(K, a, units):
    """K: [N, dims] Bloch vectors as exported; a: lattice constants per dim. Returns reduced kappa in (-1/2, 1/2]."""
    if units == "radm":
        kap = K * np.asarray(a)[None, :] / (2 * np.pi)
    elif units == "reduced":
        kap = K.copy()
    elif units == "pi_over_a":
        kap = K / 2.0
    else:
        raise ValueError(units)
    kap = kap - np.floor(kap + 0.5)          # -> [-1/2, 1/2)
    kap[np.isclose(kap, -0.5, atol=1e-9)] = 0.5
    return kap

def unfold_bz(kap, tol=1e-6):
    """Time-reversal unfolding k -> -k and a uniformity check.
    Returns (src, info): src[j] is the index of the k-point in the data that supplies grid point j of the
    full zone (directly or through -k). Raises KGridError if the unfolded set does not tile the zone."""
    M = 1.0 / tol
    key = np.round(kap * M).astype(np.int64)
    half = int(round(0.5 * M))
    def canon(kk):
        kk = kk.copy()
        kk[kk == -half] = half
        return tuple(kk)
    table = {}
    for i, kk in enumerate(key):
        table.setdefault(canon(kk), i)
    for i, kk in enumerate(key):
        table.setdefault(canon(-kk), i)
    pts = np.array(list(table.keys()), dtype=np.int64)
    dims = pts.shape[1]
    Ns, ok = [], True
    for d in range(dims):
        u = np.unique(pts[:, d]).astype(float) / M
        n = len(u)
        Ns.append(n)
        if n > 1:
            gaps = np.diff(np.r_[u, u[0] + 1.0])
            ok &= np.allclose(gaps, 1.0 / n, atol=10 * tol)
    total = int(np.prod(Ns))
    frac = len(pts) / total
    if not ok or len(pts) != total:
        raise KGridError(
            f"the k-points (after adding -k) cover {len(pts)} of the {total} points of a uniform "
            f"{' x '.join(map(str, Ns))} grid (fraction {frac:.3f}), or the spacing is not uniform.\n"
            "A projected (direction- or strain-) LDOS needs the whole Brillouin zone or one half of it "
            "(e.g. ky > 0). The irreducible wedge / a band-structure path is NOT enough: symmetry-related "
            "k-points give different |s|^2 for the same operator (Sec. VI of the notes).")
    src = np.array([table[tuple(p)] for p in pts])
    return src, dict(N=Ns, npoints=len(pts), ndata=len(key))

# ============================================================================ SiV operators and frames
R111 = np.array([[-1, -1, 2], [-1, 1, 0], [1, 1, 1]], float)
R111 /= np.linalg.norm(R111, axis=1)[:, None]          # rows: defect x, y, z in crystal axes (Meesala frame)
ORIENT_OPS = {"111": np.diag([1., 1., 1.]), "1-1-1": np.diag([1., -1., -1.]),
              "-11-1": np.diag([-1., 1., -1.]), "-1-11": np.diag([-1., -1., 1.])}   # C2 rotations of the cube

def D_channels(d, f):
    """S_x = d(exx-eyy) + f ezx ; S_y = -2d exy + f eyz  as symmetric tensors in the DEFECT frame (S = D_ij e_ij)"""
    Dx = np.zeros((3, 3)); Dx[0, 0] = d; Dx[1, 1] = -d; Dx[0, 2] = Dx[2, 0] = f / 2
    Dy = np.zeros((3, 3)); Dy[0, 1] = Dy[1, 0] = -d; Dy[1, 2] = Dy[2, 1] = f / 2
    return Dx, Dy

def parse_axes(s):
    """'1,1,0;-1,1,0;0,0,1' -> rows = model x, y, z axes in crystal coordinates (normalised)"""
    A = np.array([[float(v) for v in row.split(",")] for row in s.split(";")])
    A /= np.linalg.norm(A, axis=1)[:, None]
    if not np.allclose(A @ A.T, np.eye(3), atol=1e-8):
        raise ValueError("model axes must be orthogonal")
    return A

def D_in_model(D, orient, A):
    """D (defect frame) -> crystal frame -> model frame.   S = tr(D eps_defect),
    eps_defect = R eps_crystal R^T, eps_crystal = A^T eps_model A  =>  D_model = A R^T D R A^T"""
    R = R111 @ ORIENT_OPS[orient].T
    Dc = R.T @ D @ R
    return A @ Dc @ A.T, Dc

# ============================================================================ analytic bulk (Christoffel)
def _directions(nth=120, nph=240):
    x, wx = np.polynomial.legendre.leggauss(nth)
    ph = (np.arange(nph) + 0.5) * 2 * np.pi / nph
    ct, pg = np.meshgrid(x, ph, indexing="ij"); st = np.sqrt(1 - ct**2)
    k = np.stack([st * np.cos(pg), st * np.sin(pg), ct], -1).reshape(-1, 3)
    w = (wx[:, None] * np.full(nph, 2 * np.pi / nph)[None, :]).reshape(-1)
    return k, w

def bulk_angular(C11, C12, C44, rho, Dlist_crystal, e_disp=None):
    """Returns sum over operators of Int dOmega sum_p |D_ij k_i e_j|^2 / v_p^5   (strain), and
    Int dOmega sum_p |e_disp . e_p|^2 / v_p^3 (displacement) -- crystal frame."""
    k, w = _directions()
    G = np.einsum("ni,nj->nij", k, k) * (C12 + C44)
    for i in range(3):
        G[:, i, i] = C11 * k[:, i]**2 + C44 * (1 - k[:, i]**2)
    ev, e = np.linalg.eigh(G)
    v = np.sqrt(ev / rho)
    IS = sum(np.sum(w[:, None] * np.einsum("ni,ij,njp->np", k, D, e)**2 / v**5) for D in Dlist_crystal)
    Iu = None if e_disp is None else np.sum(w[:, None] * np.einsum("i,nip->np", e_disp, e)**2 / v**3)
    return IS, Iu

def bulk_ldos(omega, kind, params, Dlist_crystal=None, e_disp=None):
    """n_bulk(omega) per unit angular frequency, per unit mass normalisation (s/kg), as in Step 20"""
    if kind == "iso":
        rho, vl, vt = params
        C11, C44 = rho * vl**2, rho * vt**2
        C12 = C11 - 2 * C44
    else:
        C11, C12, C44, rho = params
    IS, Iu = bulk_angular(C11, C12, C44, rho, Dlist_crystal or [], e_disp)
    if e_disp is not None:
        return omega**2 / (8 * np.pi**3 * rho) * Iu
    return omega**4 / (8 * np.pi**3 * rho) * IS

# ============================================================================ line shapes
def lineshape(omega, wn, kind, width, eta=None):
    """unit-area line shape in angular frequency. width = FWHM (lorentz) or sigma (gauss), rad/s, or
    None with Q: FWHM = wn/Q. kind 'lossfactor' reproduces COMSOL's (1+i eta) loss-factor response exactly."""
    x = omega[:, None] - wn[None, :]
    if kind == "gauss":
        s = width
        return np.exp(-0.5 * (x / s)**2) / (np.sqrt(2 * np.pi) * s)
    if kind == "lorentz":
        g = width / 2
        return (g / np.pi) / (x**2 + g**2)
    if kind == "lossfactor":
        w2 = wn[None, :]**2
        return (2 * omega[:, None] / np.pi) * np.imag(1.0 / (w2 * (1 - 1j * eta) - omega[:, None]**2))
    raise ValueError(kind)

# ============================================================================ the two routes
def _kcols(cols, dims):
    names = ["kx", "ky", "kz"][:dims]
    return [find_col(cols, n) for n in names]

def route_forced(path, a, dims, kunits, ycols=None, rawcols=None, F0=1.0, delta=1.0, freq_col="freq"):
    """-> f (Hz, sorted), n(f) BZ-averaged (s/kg), per-k array n_k[f, kgrid] for convergence checks"""
    cols, data = read_comsol_table(path)
    kc = _kcols(cols, dims)
    fc = find_col(cols, freq_col)
    K = data[:, kc].real
    f = data[:, fc].real
    if ycols:
        Y = sum(data[:, find_col(cols, c)].real for c in ycols)
    elif rawcols:
        Y = sum(-np.imag(data[:, find_col(cols, c)]) * f / (F0 * delta**2) for c in rawcols)
    else:
        raise ValueError("give --ycols (Y already formed in COMSOL) or --rawcols (complex response)")
    n_raw = 4.0 * Y
    fscale = np.max(np.abs(f))
    fkey = np.round(f / fscale * 1e9).astype(np.int64)        # frequencies equal to 1 part in 1e9
    fk_u, f_first = np.unique(fkey, return_index=True)
    fu = f[f_first]
    kap = reduced_k(K, a, kunits)
    kkey = [tuple(r) for r in np.round(kap * 1e6).astype(np.int64)]
    kuniq = sorted(set(kkey))
    kindex = {kk: i for i, kk in enumerate(kuniq)}
    table = np.full((len(fu), len(kuniq)), np.nan)
    fi = np.searchsorted(fk_u, fkey)
    for r in range(len(f)):
        table[fi[r], kindex[kkey[r]]] = n_raw[r]
    if np.isnan(table).any():
        raise ValueError(f"{path}: not every k-point has every frequency ({np.isnan(table).sum()} missing)")
    kap_u = np.array(kuniq, float) / 1e6
    src, info = unfold_bz(kap_u)
    n_k = table[:, src]
    return fu, n_k.mean(axis=1), n_k, kap_u[src], info

def route_eigen(path, a, dims, kunits, omega, lshape, width=None, Q=None, eta=None, d=1.3, f=-0.25,
                orient="111", axes=None, quantity="siv", disp_dir=(1, 0, 0), strain_cols=None,
                freq_col="freq", mass_col=None, site_col=None):
    """-> dict site -> (n(omega) BZ-averaged, n_k[omega, kgrid]); also returns info"""
    cols, data = read_comsol_table(path)
    kc = _kcols(cols, dims)
    fc = find_col(cols, freq_col)
    K = data[:, kc].real
    wn = 2 * np.pi * data[:, fc].real
    A = np.eye(3) if axes is None else axes
    if quantity == "siv":
        names = strain_cols or ["eXX", "eYY", "eZZ", "eXY", "eYZ", "eXZ"]
        e = [data[:, find_col(cols, n)] for n in names]
        exx, eyy, ezz, exy, eyz, exz = e
        E = np.array([[exx, exy, exz], [exy, eyy, eyz], [exz, eyz, ezz]])     # [3,3,rows], model frame
        Dx, Dy = D_channels(d, f)
        orients = list(ORIENT_OPS) if orient == "avg" else [orient]
        w2 = np.zeros(len(wn))
        for o in orients:
            for D in (Dx, Dy):
                Dm, _ = D_in_model(D, o, A)
                s = np.einsum("ij,ijr->r", Dm, E)
                w2 += np.abs(s)**2 / len(orients)
    else:
        names = strain_cols or ["u", "v", "w"]
        U = np.array([data[:, find_col(cols, n)] for n in names])
        e_d = np.asarray(disp_dir, float); e_d /= np.linalg.norm(e_d)
        w2 = np.abs(np.einsum("i,ir->r", e_d, U))**2
    if mass_col:
        m = data[:, find_col(cols, mass_col)].real
        w2 = w2 / m                              # |s|^2 of a mode scales with its modal mass
    sites = data[:, find_col(cols, site_col)].real.round().astype(int) if site_col else np.zeros(len(wn), int)
    kap = reduced_k(K, a, kunits)
    kkey = [tuple(r) for r in np.round(kap * 1e6).astype(np.int64)]
    kuniq = sorted(set(kkey))
    kmap = {kk: i for i, kk in enumerate(kuniq)}
    kindex = np.array([kmap[kk] for kk in kkey])
    kap_u = np.array(kuniq, float) / 1e6
    src, info = unfold_bz(kap_u)
    out = {}
    for st in np.unique(sites):
        sel = sites == st
        if lshape == "lorentz" and width is None:     # FWHM = wn/Q per mode
            x = omega[:, None] - wn[sel][None, :]; g = wn[sel][None, :] / Q / 2
            L = (g / np.pi) / (x**2 + g**2)
        else:
            L = lineshape(omega, wn[sel], lshape, width, eta)
        contrib = L * w2[sel][None, :]
        per_k = np.zeros((len(omega), len(kuniq)))
        np.add.at(per_k.T, kindex[sel], contrib.T)
        n_k = per_k[:, src]
        out[int(st)] = (n_k.mean(axis=1), n_k)
    info["wn"] = wn; info["kindex"] = kindex; info["kap_u"] = kap_u; info["src"] = src
    return out, info

# ============================================================================ checks
def subgrid_change(n_k, kap):
    """k-grid convergence indicator: average over the even-index subgrid vs the full grid"""
    M = np.round(kap * 1e6).astype(np.int64)
    sel = np.ones(len(kap), bool)
    for d in range(kap.shape[1]):
        u = np.unique(M[:, d]); idx = np.searchsorted(u, M[:, d])
        if len(u) >= 4 and len(u) % 2 == 0:
            sel &= (idx % 2 == 0)
    if sel.all():
        return None
    full = n_k.mean(axis=1); sub = n_k[:, sel].mean(axis=1)
    return np.abs(sub - full) / np.maximum(np.abs(full), 1e-300)

def resolution_check(info, omega_q, width_omega, dims):
    """Nikolaev's rule: line width must exceed the frequency step between neighbouring k-points (~ |v_g| dk)"""
    wn, kidx, kap = info["wn"], info["kindex"], info["kap_u"]
    near = np.abs(wn - omega_q) < 0.1 * omega_q
    if near.sum() < 4:
        return None
    # sort modes by frequency at each k; band index = rank
    order = {}
    for r in np.where(near)[0]:
        order.setdefault(kidx[r], []).append(wn[r])
    step = []
    keys = {tuple(np.round(kap[i] * 1e6).astype(np.int64)): i for i in range(len(kap))}
    for d in range(dims):
        u = np.unique(np.round(kap[:, d] * 1e6)); dk = (u[1] - u[0]) if len(u) > 1 else None
        if dk is None:
            continue
        for kk, i in keys.items():
            nb = list(kk); nb[d] += int(dk); nb = tuple(nb)
            if nb in keys and i in order and keys[nb] in order:
                A = np.sort(order[i]); B = np.sort(order[keys[nb]]); m = min(len(A), len(B))
                if m:
                    step.extend(np.abs(A[:m] - B[:m]))
    if not step:
        return None
    return float(np.median(step))

# ============================================================================ command line
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("route", choices=["forced", "eigen", "selftest"])
    p.add_argument("--crystal", help="COMSOL export for the phononic-crystal cell")
    p.add_argument("--crystal-half", help="forced route: same run at half the damping (extrapolation 2n(e/2)-n(e))")
    p.add_argument("--bulk", help="same-route export for a plain cell (bulk reference)")
    p.add_argument("--bulk-half", help="forced route: plain cell at half the damping")
    p.add_argument("--bulk-iso", help="rho,vl,vt (SI)")
    p.add_argument("--bulk-cubic", help="C11,C12,C44,rho (SI)")
    p.add_argument("--a", required=False, help="lattice constant(s) in m: 'a' or 'ax,ay[,az]'")
    p.add_argument("--dims", type=int, default=2, help="number of periodic directions (2 for a slab)")
    p.add_argument("--kunits", default="radm", choices=["radm", "reduced", "pi_over_a"])
    p.add_argument("--fq", type=float, help="emitter transition frequency (Hz)")
    p.add_argument("--fwin", type=float, default=None, help="half-width of the analysis window (Hz)")
    p.add_argument("--nf", type=int, default=201, help="eigen route: number of output frequencies")
    p.add_argument("--freq-col", default="freq")
    # forced
    p.add_argument("--ycols", help="comma list of Y columns (-imag(.)*freq/(F0*delta^2)), one per channel")
    p.add_argument("--rawcols", help="comma list of complex response columns; with --F0 and --delta")
    p.add_argument("--F0", type=float, default=1.0)
    p.add_argument("--delta", type=float, default=1.0)
    # eigen
    p.add_argument("--quantity", default="siv", choices=["siv", "disp"])
    p.add_argument("--disp-dir", default="1,0,0")
    p.add_argument("--strain-cols", help="eigen: column names in the order XX,YY,ZZ,XY,YZ,XZ (or u,v,w)")
    p.add_argument("--mass-col", help="eigen: column with the modal mass int(rho|u|^2) if not mass-normalised")
    p.add_argument("--bulk-mass-col", help="eigen: modal-mass column in the bulk file (if not mass-normalised)")
    p.add_argument("--site-col", help="eigen: integer column labelling several sites in one file")
    p.add_argument("--lineshape", default="gauss", choices=["gauss", "lorentz", "lossfactor"])
    p.add_argument("--width", type=float, help="Hz: sigma (gauss) or FWHM (lorentz)")
    p.add_argument("--Q", type=float, help="lorentz with FWHM = f_n/Q (Klotz)")
    p.add_argument("--eta", type=float, help="lossfactor line shape")
    p.add_argument("--d", type=float, default=1.3, help="SiV d (any unit; only f/d matters for F)")
    p.add_argument("--f", type=float, default=-0.25, help="SiV f (same unit as d)")
    p.add_argument("--orient", default="111", choices=list(ORIENT_OPS) + ["avg"])
    p.add_argument("--model-axes", default="1,0,0;0,1,0;0,0,1",
                   help="model x;y;z axes in crystal coordinates, e.g. '1,1,0;-1,1,0;0,0,1'")
    # T1
    p.add_argument("--T1bulk", type=float, help="single-phonon bulk T1 at fq and the same temperature (s)")
    p.add_argument("--Gres", type=float, default=0.0, help="residual rate (1/s), Eq. (T1site)")
    p.add_argument("--out", default="ldos_out", help="output prefix")
    args = p.parse_args(argv)

    if args.route == "selftest":
        here = os.path.dirname(os.path.abspath(__file__))
        sys.path.insert(0, here)
        import test_postprocess
        return test_postprocess.run_all()

    a = [float(x) for x in args.a.split(",")]
    a = (a * args.dims)[:args.dims] if len(a) == 1 else a[:args.dims]
    A = parse_axes(args.model_axes)
    log = []
    def say(*s):
        t = " ".join(str(x) for x in s); print(t); log.append(t)

    # ---------------------------------------------------------------- crystal
    if args.route == "forced":
        ycols = args.ycols.split(",") if args.ycols else None
        raw = args.rawcols.split(",") if args.rawcols else None
        fH, n_c, n_k, kap, info = route_forced(args.crystal, a, args.dims, args.kunits, ycols, raw,
                                               args.F0, args.delta, args.freq_col)
        say(f"crystal: {info['ndata']} k-points in file -> {info['npoints']} after k->-k unfolding "
            f"(grid {' x '.join(map(str, info['N']))}); {len(fH)} frequencies")
        if args.crystal_half:
            fH2, n_c2, _, _, _ = route_forced(args.crystal_half, a, args.dims, args.kunits, ycols, raw,
                                              args.F0, args.delta, args.freq_col)
            n_c = 2 * n_c2 - n_c
            say("damping extrapolation 2 n(eps/2) - n(eps) applied to the crystal (Step 11)")
        omega = 2 * np.pi * fH
        conv = subgrid_change(n_k, kap)
    else:
        fq = args.fq
        fw = args.fwin or 0.15 * fq
        fH = np.linspace(fq - fw, fq + fw, args.nf)
        omega = 2 * np.pi * fH
        width = None if args.width is None else 2 * np.pi * args.width
        res, info = route_eigen(args.crystal, a, args.dims, args.kunits, omega, args.lineshape, width, args.Q,
                                args.eta, args.d, args.f, args.orient, A, args.quantity,
                                [float(x) for x in args.disp_dir.split(",")],
                                args.strain_cols.split(",") if args.strain_cols else None,
                                args.freq_col, args.mass_col, args.site_col)
        say(f"crystal: {info['ndata']} k-points in file -> {info['npoints']} after k->-k unfolding "
            f"(grid {' x '.join(map(str, info['N']))}); sites: {sorted(res)}")
        if not args.mass_col:
            say("reminder: modes are assumed mass-normalised (Eigenvalue Solver -> Scaling of eigenvectors = Mass matrix)")
        st = sorted(res)[0]
        n_c, n_k = res[st]
        conv = subgrid_change(n_k, info["kap_u"][info["src"]])
        lw = (width if width is not None else (2 * np.pi * fq / args.Q if args.Q else
              (args.eta * 2 * np.pi * fq if args.eta else None)))
        step = resolution_check(info, 2 * np.pi * fq, lw, args.dims)
        if step is not None and lw is not None:
            ratio = lw / step
            say(f"resolution: line width / k-step frequency spacing = {ratio:.2f} "
                f"({'OK' if ratio >= 1 else 'TOO SMALL: refine the k-grid or widen the line (Nikolaev Eq. 11)'})")

    # ---------------------------------------------------------------- bulk reference
    Dx, Dy = D_channels(args.d, args.f)
    if args.bulk:
        if args.route == "forced":
            fb, n_b, n_bk, _, ib = route_forced(args.bulk, a, args.dims, args.kunits, ycols, raw,
                                                args.F0, args.delta, args.freq_col)
            if args.bulk_half:
                _, n_b2, _, _, _ = route_forced(args.bulk_half, a, args.dims, args.kunits, ycols, raw,
                                                args.F0, args.delta, args.freq_col)
                n_b = 2 * n_b2 - n_b
            n_b = np.interp(fH, fb, n_b)
        else:
            rb, ib = route_eigen(args.bulk, a, args.dims, args.kunits, omega, args.lineshape, width, args.Q,
                                 args.eta, args.d, args.f, args.orient, A, args.quantity,
                                 [float(x) for x in args.disp_dir.split(",")],
                                 args.strain_cols.split(",") if args.strain_cols else None,
                                 args.freq_col, args.bulk_mass_col, None)
            n_b = rb[0][0]
        say("bulk reference: same route on the plain cell")
    elif args.bulk_iso or args.bulk_cubic:
        kind = "iso" if args.bulk_iso else "cubic"
        params = [float(x) for x in (args.bulk_iso or args.bulk_cubic).split(",")]
        orients = list(ORIENT_OPS) if args.orient == "avg" else [args.orient]
        if args.quantity == "siv":
            Dc = [D_in_model(D, orients[0], A)[1] for D in (Dx, Dy)]
            n_b = bulk_ldos(omega, kind, params, Dc)
        else:
            e_d = np.array([float(x) for x in args.disp_dir.split(",")]); e_d /= np.linalg.norm(e_d)
            n_b = bulk_ldos(omega, kind, params, None, A.T @ e_d)
        if args.route == "eigen" and args.lineshape == "gauss" and width is not None:
            # broaden the analytic omega^p law with the same Gaussian (exact moments)
            s = width
            p_ = 4 if args.quantity == "siv" else 2
            corr = 1 + 6 * (s / omega)**2 + 3 * (s / omega)**4 if p_ == 4 else 1 + (s / omega)**2
            n_b = n_b * corr
        say(f"bulk reference: analytic {kind} continuum")
    else:
        raise SystemExit("give a bulk reference: --bulk, --bulk-iso or --bulk-cubic")

    F = n_c / n_b
    T1 = None
    if args.T1bulk:
        T1 = 1.0 / (F / args.T1bulk + args.Gres)

    # ---------------------------------------------------------------- report
    if args.fq:
        iq = np.argmin(np.abs(fH - args.fq))
        say(f"at f = {fH[iq]/1e9:.4f} GHz:  n_crystal = {n_c[iq]:.4e},  n_bulk = {n_b[iq]:.4e},  F = {F[iq]:.4g}"
            + (f",  T1_local = {T1[iq]*1e9:.4g} ns" if T1 is not None else ""))
        win = np.abs(fH - args.fq) <= (args.fwin or 0.02 * args.fq) / 4
        if win.sum() > 2:
            say(f"F over +-{(args.fwin or 0.02*args.fq)/4/1e9:.3g} GHz: min {F[win].min():.4g}, max {F[win].max():.4g} "
                f"(golden rule needs this to be smooth, Step 31)")
        if conv is not None:
            say(f"k-grid convergence indicator (half-density subgrid vs full) at fq: {conv[iq]*100:.2f} %")
    hdr = "f_Hz,n_crystal,n_bulk,F" + (",T1_local_s" if T1 is not None else "")
    cols = [fH, n_c, n_b, F] + ([T1] if T1 is not None else [])
    np.savetxt(args.out + "_F.csv", np.column_stack(cols), delimiter=",", header=hdr, comments="")
    open(args.out + "_summary.txt", "w").write("\n".join(log) + "\n")
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 1, figsize=(5, 5), sharex=True)
        ax[0].semilogy(fH / 1e9, n_c, label="crystal (BZ average)"); ax[0].semilogy(fH / 1e9, n_b, label="bulk")
        ax[0].set_ylabel("projected LDOS (s/kg)"); ax[0].legend(fontsize=8)
        ax[1].semilogy(fH / 1e9, np.maximum(F, 1e-12)); ax[1].set_ylabel("F = n / n_bulk"); ax[1].set_xlabel("f (GHz)")
        if args.fq:
            for x in ax: x.axvline(args.fq / 1e9, color="k", lw=0.6, ls=":")
        plt.tight_layout(); plt.savefig(args.out + "_F.png", dpi=150); plt.close()
    except Exception as exc:          # plotting is optional
        print("plot skipped:", exc)
    print(f"wrote {args.out}_F.csv, {args.out}_summary.txt, {args.out}_F.png")
    return 0

if __name__ == "__main__":
    try:
        sys.exit(main())
    except KGridError as e:
        print("k-GRID ERROR:", e); sys.exit(2)
