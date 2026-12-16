#!/usr/bin/env python3
"""ldos_post.py -- post-processing library of the FreeFem++ LDOS study (holes in steel, d/a = 0.8333).

Implements the zone-averaged projected LDOS of the LDOS notes (rev. 8):
    n_S(r0, w) = < sum_nu |S[u_nu,k](r0)|^2 delta(w - w_nu,k) >_BZ          (Eq. 29)
from the per-mode data written by ldos_eigen.edp, and the frequency-domain estimator
    n_S(r0, w) = (2 w / pi) < Im g_S(k, w + i eps) >_BZ                    (Eqs. 16, 23, 30)
from ldos_forced.edp.  Bulk references: the analytic isotropic continuum in 2D (in-plane
propagation, k_z = 0; derived in the report) and in 3D (Eq. 27 of the notes, via the v8 code),
and the plain (hole-free) cell computed by the same code path (route 3, Step 27).

Units: FreeFem++ internal units (a = 1 um, rho in 1e3 kg/m^3, C in 1e11 Pa, omega in 1e10 rad/s).
f*a [m/s] = FASCALE * omega.  2D LDOS values are per unit length along z (mass per unit length
normalisation); F = n / n_bulk is dimensionless and unit free.
"""
import glob, os, sys
import numpy as np
import pandas as pd
import scipy.sparse as sps

HERE = os.path.dirname(os.path.abspath(__file__))
V8 = os.path.normpath(os.path.join(HERE, "..", "..", "LDOS_work", "LDOS_v8_code", "code"))
if V8 not in sys.path:
    sys.path.insert(0, V8)
sys.dont_write_bytecode = True       # do not leave __pycache__ in LDOS_work/
import comsol_postprocess as cp     # noqa: E402  (tested v8 code: SiV operators, bulk Christoffel, k-grid check)

FASCALE = 1.0e4 / (2.0 * np.pi)
# steel.const in internal units (rho 1e3 kg/m^3, C 1e11 Pa)
RHO, C11, C12, C44 = 7.78, 2.64, 0.96, 0.84
CL, CT = np.sqrt(C11 / RHO), np.sqrt(C44 / RHO)
A_LAT = 1.0
R_HOLE = 0.83333 / 2.0

EIG_COLS = ("ik kxred kyred kzred band fa site u0r u0i u1r u1i u2r u2i exxr exxi eyyr eyyi ezzr ezzi "
            "exyr exyi eyzr eyzi exzr exzi").split()
INFO_COLS = "ik ix iy kxred kyred kzred nconv fa_lowest fa_highest max_residual max_imag_rel max_cluster max_overlap".split()
FORCED_COLS = "ik kxred kyred kzred fa eps site ch reg img".split()


def fa2w(fa):
    return np.asarray(fa) / FASCALE


def w2fa(w):
    return np.asarray(w) * FASCALE


# ============================================================================ operators
def siv_D(orient="111", d=1.3, f=-0.25, axes=None):
    """SiV strain channels S_x, S_y (Eq. 20) in the model frame (x=[100], y=[010], z=hole axis)."""
    Dx, Dy = cp.D_channels(d, f)
    A = np.eye(3) if axes is None else axes
    return cp.D_in_model(Dx, orient, A)[0], cp.D_in_model(Dy, orient, A)[0]


def operator_set():
    """name -> list of (kind, payload): kind 'u' with a unit vector, or 'D' with a strain tensor.
    The weight of an operator is the sum over its list (channels add, Eq. 25)."""
    ops = {"ux": [("u", np.array([1., 0, 0]))], "uy": [("u", np.array([0, 1., 0]))],
           "uz": [("u", np.array([0, 0, 1.]))]}
    ops["u"] = ops["ux"] + ops["uy"] + ops["uz"]
    Dx, Dy = siv_D("111")
    ops["SiVx"] = [("D", Dx)]
    ops["SiVy"] = [("D", Dy)]
    ops["SiV"] = [("D", Dx), ("D", Dy)]
    avg = []
    for o in cp.ORIENT_OPS:                               # average over the four <111> orientations
        a, b = siv_D(o)
        avg += [("Dw", (a, 0.25)), ("Dw", (b, 0.25))]
    ops["SiVavg"] = avg
    ops["trace"] = [("D", np.eye(3))]
    return ops


OPS = operator_set()
MIRROR_Z = np.diag([1.0, 1.0, -1.0])


def mode_arrays(df):
    U = np.stack([df[f"u{i}r"].values + 1j * df[f"u{i}i"].values for i in range(3)], axis=1)
    e = {c: df[c + "r"].values + 1j * df[c + "i"].values for c in ("exx", "eyy", "ezz", "exy", "eyz", "exz")}
    E = np.empty((len(df), 3, 3), complex)
    E[:, 0, 0], E[:, 1, 1], E[:, 2, 2] = e["exx"], e["eyy"], e["ezz"]
    E[:, 0, 1] = E[:, 1, 0] = e["exy"]
    E[:, 1, 2] = E[:, 2, 1] = e["eyz"]
    E[:, 0, 2] = E[:, 2, 0] = e["exz"]
    return U, E


def op_weight(U, E, op, mirror=False):
    """|S|^2 summed over the channels of operator `op`; mirror=True applies the z-mirror sigma_z to the
    operator (D -> M D M, u_z -> -u_z), which gives the weight of the partner mode at -kz."""
    w = np.zeros(len(U))
    for kind, p in OPS[op]:
        if kind == "u":
            e = MIRROR_Z @ p if mirror else p
            w += np.abs(U @ e) ** 2
        else:
            if kind == "Dw":
                D, scale = p
            else:
                D, scale = p, 1.0
            Dm = MIRROR_Z @ D @ MIRROR_Z if mirror else D
            w += scale * np.abs(np.einsum("ij,nij->n", Dm, E)) ** 2
    return w


# ============================================================================ loading
def _meta(path):
    with open(path) as fh:
        line = fh.readline()
    t = line.replace("#", "").split()
    meta = {}
    for i in range(1, len(t) - 1, 2):
        meta[t[i]] = t[i + 1]
    return meta


class EigData:
    """per-mode data of one ldos_eigen.edp run (all parts)."""

    def __init__(self, resdir, tag, sites_file=None):
        files = sorted(glob.glob(os.path.join(resdir, f"eig_{tag}_p*.dat")))
        if not files:
            raise FileNotFoundError(f"no eig_{tag}_p*.dat in {resdir}")
        self.meta = _meta(files[0])
        self.nk = int(self.meta["nk"])
        self.zone = self.meta["zone"]
        self.kzred = float(self.meta["kzred"])
        self.df = pd.concat([pd.read_csv(f, sep=r"\s+", comment="#", names=EIG_COLS) for f in files],
                            ignore_index=True)
        ifiles = sorted(glob.glob(os.path.join(resdir, f"eiginfo_{tag}_p*.dat")))
        self.info = pd.concat([pd.read_csv(f, sep=r"\s+", comment="#", names=INFO_COLS) for f in ifiles],
                              ignore_index=True)
        jfiles = sorted(glob.glob(os.path.join(resdir, f"sitejump_{tag}_p*.dat")))
        J = [pd.read_csv(f, sep=r"\s+", comment="#", names="site name x y num den".split()) for f in jfiles]
        self.jump = pd.concat(J).groupby(["site", "name", "x", "y"], as_index=False)[["num", "den"]].sum()
        self.sites = list(self.jump.sort_values("site")["name"])
        self.site_xy = {r.name: (r.x, r.y) for r in self.jump.itertuples()}
        kx = self.df.kxred.values
        ky = self.df.kyred.values
        self.df["ix"] = np.rint((kx + 0.5) * self.nk - 0.5).astype(int)
        self.df["iy"] = np.rint((ky + 0.5) * self.nk - 0.5).astype(int)
        self.nkpt = len(self.info)
        self.tag = tag

    def site_index(self, name):
        return self.sites.index(name)

    def coverage_ok(self, fa_top):
        """every k-point has computed modes above fa_top (no missing modes below fa_top)"""
        return bool((self.info.fa_highest > fa_top).all()), float(self.info.fa_highest.min())

    def nbands_below(self, fa_top):
        """number of bands (sorted index) whose minimum over k is below fa_top"""
        g = self.df[self.df.site == 0]
        bmin = g.groupby("band").fa.min()
        return int((bmin < fa_top).sum())

    def grid(self, site, op, nb, symmetrize_kz=True, top=None):
        """full-zone grid arrays E[nk,nk,nb] (omega, internal units) and W[nk,nk,nb] (weights) for one site.
        half zone (ky>0) data are unfolded with time reversal (kz = 0) or time reversal x sigma_z (kz>0);
        for kz>0 the weights returned are w_D + w_D' (the +kz and -kz slices together)."""
        nk = self.nk
        g = self.df[(self.df.site == self.site_index(site)) & (self.df.band <= nb)]
        U, Em = mode_arrays(g)
        wD = op_weight(U, Em, op)
        if self.kzred != 0.0 and symmetrize_kz:
            wM = op_weight(U, Em, op, mirror=True)
        else:
            wM = wD
        E = np.full((nk, nk, nb), np.nan)
        W = np.full((nk, nk, nb), np.nan)
        ix, iy, b = g.ix.values, g.iy.values, g.band.values - 1
        om = fa2w(g.fa.values)
        tot = wD + wM if (self.kzred != 0.0 and symmetrize_kz) else wD
        E[ix, iy, b] = om
        W[ix, iy, b] = tot
        if self.zone == "half":
            jx, jy = nk - 1 - ix, nk - 1 - iy
            E[jx, jy, b] = om
            W[jx, jy, b] = tot if self.kzred == 0.0 else (wM + wD if symmetrize_kz else wM)
        if np.isnan(E).any():
            if top is None:
                raise ValueError(f"{self.tag}: incomplete grid for site {site} with {nb} bands "
                                 f"({np.isnan(E).sum()} missing values) -- raise -nev/-famax or use fewer bands")
            E, W = fill_missing(E, W, top)
        return E, W


def fill_missing(E, W, top):
    """Bands that leave the written frequency range at some k (above -famax): the missing corners are
    set far above the analysis range (and their weight to 0).  This is exact below `top` (internal
    omega) provided no grid square that touches a missing corner has another corner below `top`
    (checked here; otherwise an error is raised)."""
    nk = E.shape[0]
    miss = np.isnan(E)
    big = 1e3 * np.nanmax(E)
    Ef = np.where(miss, big, E)
    Wf = np.where(miss, 0.0, W)
    # squares (i,j)-(i+1,j+1) with a missing corner: smallest finite corner value must exceed top
    Er = np.where(miss, np.inf, E)
    mn = np.minimum.reduce([Er, np.roll(Er, -1, 0), np.roll(Er, -1, 1), np.roll(np.roll(Er, -1, 0), -1, 1)])
    ms = miss | np.roll(miss, -1, 0) | np.roll(miss, -1, 1) | np.roll(np.roll(miss, -1, 0), -1, 1)
    if np.any(ms & (mn < top)):
        raise ValueError("missing modes inside the analysis range: raise -famax/-nev")
    return Ef, Wf


# ============================================================================ BZ integration
def tri_matrix(E, edges):
    """Linear triangle method in 2D (bins): E[nk,nk,nb] band frequencies on the full periodic grid.
    Returns a sparse matrix T (nbins x nk*nk*nb) such that  n_bin = T @ W.ravel()  is the exact
    bin average (1/dw) int_bin <sum_b W_b delta(w - w_b)>_BZ dw of the piecewise-linear interpolation
    of w_b(k) and W_b(k) on the triangles (each grid square split in two)."""
    nk, _, nb = E.shape
    idx = np.arange(nk * nk * nb).reshape(nk, nk, nb)
    i, j = np.meshgrid(np.arange(nk), np.arange(nk), indexing="ij")
    ip, jp = (i + 1) % nk, (j + 1) % nk
    tris = []
    for (a, b, c) in (((i, j), (ip, j), (ip, jp)), ((i, j), (ip, jp), (i, jp))):
        tris.append(np.stack([idx[a[0], a[1], :], idx[b[0], b[1], :], idx[c[0], c[1], :]], axis=-1).reshape(-1, 3))
    tri = np.concatenate(tris, axis=0)                  # [ntri, 3] global corner indices
    Ef = E.reshape(-1)
    ec = Ef[tri]
    order = np.argsort(ec, axis=1)
    tri = np.take_along_axis(tri, order, axis=1)
    ec = np.take_along_axis(ec, order, axis=1)
    e1, e2, e3 = ec[:, 0], ec[:, 1], ec[:, 2]
    AT = 1.0 / (2.0 * nk * nk)                          # BZ fraction of one triangle
    dw = np.diff(edges)
    nbins = len(edges) - 1
    lo = np.clip(np.searchsorted(edges, e1, side="left") - 1, 0, nbins)
    hi = np.clip(np.searchsorted(edges, e3, side="right"), -1, nbins - 1)
    cnt = np.maximum(hi - lo + 1, 0)
    sel = cnt > 0
    tsel = np.repeat(np.nonzero(sel)[0], cnt[sel])
    first = np.repeat(lo[sel], cnt[sel])
    offs = np.arange(cnt[sel].sum()) - np.repeat(np.cumsum(cnt[sel]) - cnt[sel], cnt[sel])
    m = first + offs                                    # bin index
    ok = (m >= 0) & (m < nbins)
    tsel, m = tsel[ok], m[ok]
    c_lo = _cum_coeffs(edges[m], e1[tsel], e2[tsel], e3[tsel])
    c_hi = _cum_coeffs(edges[m + 1], e1[tsel], e2[tsel], e3[tsel])
    vals = AT * (c_hi - c_lo) / dw[m][:, None]          # [npairs, 3]
    rows = np.repeat(m, 3)
    cols = tri[tsel].reshape(-1)
    T = sps.coo_matrix((vals.reshape(-1), (rows, cols)), shape=(nbins, nk * nk * nb)).tocsr()
    return T


def _cum_coeffs(w, e1, e2, e3):
    """coefficients (per corner) of I(w) = int_T Theta(w - e(k)) W(k) dA / A_T for linear e and W
    (corners sorted e1<=e2<=e3).  Region A: sub-triangle at corner 1; region B: total minus the
    sub-triangle at corner 3; above e3: (1/3,1/3,1/3)."""
    tiny = 1e-300
    e21, e31, e32 = e2 - e1, e3 - e1, e3 - e2
    c = np.zeros((len(w), 3))
    above = w >= e3
    c[above] = 1.0 / 3.0
    A = (w > e1) & (w < e2)
    t2 = np.where(A, (w - e1) / np.maximum(e21, tiny), 0.0)
    t3 = np.where(A, (w - e1) / np.maximum(e31, tiny), 0.0)
    f = t2 * t3 / 3.0
    c[A, 0] = (f * (3.0 - t2 - t3))[A]
    c[A, 1] = (f * t2)[A]
    c[A, 2] = (f * t3)[A]
    B = (w >= e2) & (w < e3) & ~above
    u1 = np.where(B, (e3 - w) / np.maximum(e31, tiny), 0.0)
    u2 = np.where(B, (e3 - w) / np.maximum(e32, tiny), 0.0)
    g = u1 * u2 / 3.0
    c[B, 0] = (1.0 / 3.0 - g * u1)[B]
    c[B, 1] = (1.0 / 3.0 - g * u2)[B]
    c[B, 2] = (1.0 / 3.0 - g * (3.0 - u1 - u2))[B]
    return c


def _subtet(P):
    """P[n,4,4]: barycentric coordinates (rows = 4 vertices of a sub-tetrahedron, columns = corners).
    Returns the per-corner coefficients of (1/V_T) int_sub W dV = |det P| * mean of the vertex values."""
    vol = np.abs(np.linalg.det(P))
    return vol[:, None] * P.mean(axis=1)


def _tet_cum(w, e, wt=None):
    """I(w)/V_T = (1/V_T) int_T Theta(w - e(k)) W(k) dV for linear e and W on a tetrahedron (corners sorted,
    e[:,0] <= ... <= e[:,3]), as per-corner coefficients c[:,4] (I/V_T = sum_i c_i W_i).
    The region e < w is a sub-tetrahedron at corner 1 (e1<w<=e2), a prism split into three tetrahedra
    (e2<w<=e3) or the tetrahedron minus a sub-tetrahedron at corner 4 (e3<w<e4); every piece is described
    by barycentric coordinates, so degenerate corner energies are harmless."""
    n = len(w)
    e1, e2, e3, e4 = e[:, 0], e[:, 1], e[:, 2], e[:, 3]
    c = np.zeros((n, 4))
    c[w >= e4] = 0.25
    I4 = np.eye(4)

    def pt(i, j, f):            # point on edge i->j at fraction f (arrays)
        P = np.zeros((len(f), 4))
        P[:, i] = 1 - f
        P[:, j] = f
        return P
    A = np.nonzero((w > e1) & (w <= e2) & (w < e4))[0]
    if len(A):
        wa = w[A]
        f12 = (wa - e1[A]) / (e2[A] - e1[A]); f13 = (wa - e1[A]) / (e3[A] - e1[A]); f14 = (wa - e1[A]) / (e4[A] - e1[A])
        P = np.stack([np.tile(I4[0], (len(A), 1)), pt(0, 1, f12), pt(0, 2, f13), pt(0, 3, f14)], axis=1)
        c[A] = _subtet(P)
    B = np.nonzero((w > e2) & (w <= e3) & (w < e4))[0]
    if len(B):
        wb = w[B]
        p13 = pt(0, 2, (wb - e1[B]) / (e3[B] - e1[B])); p14 = pt(0, 3, (wb - e1[B]) / (e4[B] - e1[B]))
        p23 = pt(1, 2, (wb - e2[B]) / (e3[B] - e2[B])); p24 = pt(1, 3, (wb - e2[B]) / (e4[B] - e2[B]))
        c1 = np.tile(I4[0], (len(B), 1)); c2 = np.tile(I4[1], (len(B), 1))
        # prism (1, p13, p14) - (2, p23, p24) = 3 tetrahedra
        c[B] = (_subtet(np.stack([c1, p13, p14, c2], 1)) + _subtet(np.stack([p13, p14, c2, p23], 1))
                + _subtet(np.stack([p14, c2, p23, p24], 1)))
    C = np.nonzero((w > e3) & (w < e4))[0]
    if len(C):
        wc_ = w[C]
        f41 = (e4[C] - wc_) / (e4[C] - e1[C]); f42 = (e4[C] - wc_) / (e4[C] - e2[C]); f43 = (e4[C] - wc_) / (e4[C] - e3[C])
        P = np.stack([np.tile(I4[3], (len(C), 1)), pt(3, 0, f41), pt(3, 1, f42), pt(3, 2, f43)], axis=1)
        c[C] = 0.25 - _subtet(P)
    return c


def tet_matrix(E3, edges, dkz):
    """dkz: uniform slice spacing (float) or the array of the nz slice positions k_z (non-uniform allowed)"""
    return _tet_matrix(E3, edges, dkz)


def _tet_matrix(E3, edges, dkz):
    """Linear tetrahedron method in 3D (bins) on a grid E3[nk, nk, nz, nb] (kx, ky periodic over the
    zone, kz a uniform, non-periodic set of slices spaced dkz).  Returns T (nbins x nk*nk*nz*nb) with
        T @ W.ravel() = (1/dw) int_bin dw  int dkz < sum_b W_b delta(w - w_b) >_BZ(kx,ky)
    over the kz range spanned by the slices (each cube = 1/nk^2 of the zone times dkz, 6 tetrahedra
    around its main diagonal)."""
    nk, _, nz, nb = E3.shape
    idx = np.arange(nk * nk * nz * nb).reshape(nk, nk, nz, nb)
    i, j, l = np.meshgrid(np.arange(nk), np.arange(nk), np.arange(nz - 1), indexing="ij")
    ip, jp, lp_ = (i + 1) % nk, (j + 1) % nk, l + 1
    corner = {0: (i, j, l), 1: (ip, j, l), 2: (i, jp, l), 3: (ip, jp, l),
              4: (i, j, lp_), 5: (ip, j, lp_), 6: (i, jp, lp_), 7: (ip, jp, lp_)}
    tets = []
    for q in ((0, 1, 3, 7), (0, 1, 5, 7), (0, 2, 3, 7), (0, 2, 6, 7), (0, 4, 5, 7), (0, 4, 6, 7)):
        cs = [idx[corner[c][0], corner[c][1], corner[c][2], :] for c in q]
        tets.append(np.stack(cs, axis=-1).reshape(-1, 4))
    tet = np.concatenate(tets, axis=0)
    Ef = E3.reshape(-1)
    ec = Ef[tet]
    order = np.argsort(ec, axis=1)
    tet = np.take_along_axis(tet, order, axis=1)
    ec = np.take_along_axis(ec, order, axis=1)
    if np.ndim(dkz) == 0:
        layer_dz = np.full(nz - 1, float(dkz))
    else:
        layer_dz = np.diff(np.asarray(dkz, float))
        assert len(layer_dz) == nz - 1 and np.all(layer_dz > 0)
    # layer index of every tetrahedron (same ordering as the construction above: 6 blocks of (i, j, l))
    lay = np.tile(np.repeat(l.reshape(-1), nb), 6)        # rows are ordered (i, j, l, band) inside each block
    VTt = layer_dz[lay] / (6.0 * nk * nk)
    dw = np.diff(edges)
    nbins = len(edges) - 1
    lo = np.clip(np.searchsorted(edges, ec[:, 0], side="left") - 1, 0, nbins)
    hi = np.clip(np.searchsorted(edges, ec[:, 3], side="right"), -1, nbins - 1)
    cnt = np.maximum(hi - lo + 1, 0)
    sel = cnt > 0
    T = sps.csr_matrix((nbins, nk * nk * nz * nb))
    ids = np.nonzero(sel)[0]
    for chunk in np.array_split(ids, max(1, len(ids) // 200000 + 1)):
        cc = cnt[chunk]
        tsel = np.repeat(chunk, cc)
        offs = np.arange(cc.sum()) - np.repeat(np.cumsum(cc) - cc, cc)
        m = np.repeat(lo[chunk], cc) + offs
        ok = (m >= 0) & (m < nbins)
        tsel, m = tsel[ok], m[ok]
        c_lo = _tet_cum(edges[m], ec[tsel], None)
        c_hi = _tet_cum(edges[m + 1], ec[tsel], None)
        vals = VTt[tsel][:, None] * (c_hi - c_lo) / dw[m][:, None]
        T = T + sps.coo_matrix((vals.reshape(-1), (np.repeat(m, 4), tet[tsel].reshape(-1))),
                               shape=(nbins, nk * nk * nz * nb)).tocsr()
    return T


def gauss_ldos(E, W, omega, sigma):
    """<sum_b W delta(w - w_b)>_BZ with a Gaussian of standard deviation sigma (internal units)"""
    e = E.reshape(-1)
    w = W.reshape(-1)
    nk2 = E.shape[0] * E.shape[1]
    out = np.zeros(len(omega))
    for s in range(0, len(omega), 400):
        x = omega[s:s + 400, None] - e[None, :]
        out[s:s + 400] = (np.exp(-0.5 * (x / sigma) ** 2) @ w) / (np.sqrt(2 * np.pi) * sigma * nk2)
    return out


def cfreq_ldos(E, W, omega, eps):
    """the line shape of the forced route: (2w/pi) < sum_b W Im[1/(w_b^2 - (w + i eps)^2)] >_BZ"""
    e = E.reshape(-1)
    w = W.reshape(-1)
    nk2 = E.shape[0] * E.shape[1]
    z = (omega + 1j * eps) ** 2
    return 2 * omega / np.pi * (np.imag(1.0 / (e[None, :] ** 2 - z[:, None])) @ w) / nk2


def wedge_ldos_gauss(df_site, op, nk, omega, sigma):
    """WRONG shortcut kept for the demonstration (Step 22b): irreducible-wedge average with the
    multiplicities of the DOS (8 inside the wedge, 4 on the diagonal)."""
    U, Em = mode_arrays(df_site)
    w = op_weight(U, Em, op)
    ix = np.rint((df_site.kxred.values + 0.5) * nk - 0.5).astype(int)
    iy = np.rint((df_site.kyred.values + 0.5) * nk - 0.5).astype(int)
    mult = np.where(ix == iy, 4.0, 8.0)
    om = fa2w(df_site.fa.values)
    tot = (mult * w)
    x = omega[:, None] - om[None, :]
    norm = mult[df_site.band.values == 1].sum()
    return (np.exp(-0.5 * (x / sigma) ** 2) @ tot) / (np.sqrt(2 * np.pi) * sigma * norm)


# ============================================================================ bulk references
def _theta_int(D, nth=256):
    """int_0^2pi dtheta |D_ij khat_i e_j|^2 for the three polarisations of an isotropic solid with
    k in the plane (k_z = 0): L (e = khat), T_in (e = z x khat), T_out (e = z)."""
    th = (np.arange(nth) + 0.5) * 2 * np.pi / nth
    k = np.stack([np.cos(th), np.sin(th), 0 * th], 1)
    eT = np.stack([-np.sin(th), np.cos(th), 0 * th], 1)
    ez = np.tile([0., 0., 1.], (nth, 1))
    out = []
    for e in (k, eT, ez):
        out.append(np.sum(np.abs(np.einsum("ni,ij,nj->n", k, D, e)) ** 2) * 2 * np.pi / nth)
    return out          # L, T_in, T_out


def bulk2d(omega, op, rho=RHO, cl=CL, ct=CT):
    """analytic 2D LDOS (k_z = 0, per unit length, per unit angular frequency) of an isotropic solid:
         n_e(w) = 1/(4 pi^2 rho) sum_p (w / v_p^2) int dtheta |e.e_p|^2
         n_S(w) = 1/(4 pi^2 rho) sum_p (w^3 / v_p^4) int dtheta |D_ij khat_i e_p,j|^2"""
    omega = np.asarray(omega, float)
    out = np.zeros_like(omega)
    for kind, p in OPS[op]:
        if kind == "u":
            e = p / np.linalg.norm(p)
            # L: int cos^2 = pi |e_inplane|^2 ; T_in: pi |e_inplane|^2 ; T_out: 2 pi e_z^2
            ein = e[0] ** 2 + e[1] ** 2
            out += omega / (4 * np.pi ** 2 * rho) * (np.pi * ein / cl ** 2 + np.pi * ein / ct ** 2 + 2 * np.pi * e[2] ** 2 / ct ** 2)
        else:
            D, scale = (p if kind == "Dw" else (p, 1.0))
            L, Ti, To = _theta_int(D)
            out += scale * omega ** 3 / (4 * np.pi ** 2 * rho) * (L / cl ** 4 + (Ti + To) / ct ** 4)
    return out


def bulk3d(omega, op, rho=RHO, cl=CL, ct=CT):
    """analytic 3D LDOS of the isotropic continuum (Eq. 27 of the notes) via the v8 Christoffel code"""
    omega = np.asarray(omega, float)
    out = np.zeros_like(omega)
    for kind, p in OPS[op]:
        if kind == "u":
            out += cp.bulk_ldos(omega, "iso", (rho, cl, ct), None, p)
        else:
            D, scale = (p if kind == "Dw" else (p, 1.0))
            out += scale * cp.bulk_ldos(omega, "iso", (rho, cl, ct), [D])
    return out


# ============================================================================ forced route
def load_forced(resdir, tag):
    files = sorted(glob.glob(os.path.join(resdir, f"forced_{tag}_p*.dat")))
    if not files:
        raise FileNotFoundError(f"no forced_{tag}_p*.dat in {resdir}")
    meta = _meta(files[0])
    df = pd.concat([pd.read_csv(f, sep=r"\s+", comment="#", names=FORCED_COLS) for f in files], ignore_index=True)
    return df, meta


def forced_ldos(df):
    """BZ average of (2w/pi) Im g for every (site, channel, fa, eps); returns a DataFrame with n and the
    extrapolation 2 n(eps/2) - n(eps)."""
    df = df.copy()
    df["n"] = 2 * fa2w(df.fa) / np.pi * df.img
    g = df.groupby(["site", "ch", "fa", "eps"], as_index=False).agg(n=("n", "mean"), nk=("n", "size"))
    rows = []
    for (s, ch, fa), h in g.groupby(["site", "ch", "fa"]):
        h = h.sort_values("eps")
        if len(h) != 2:
            continue
        n_half, n_full = h.n.values[0], h.n.values[1]
        rows.append(dict(site=s, ch=ch, fa=fa, eps=h.eps.values[1], n_eps=n_full, n_eps2=n_half,
                         n_extrap=2 * n_half - n_full, nk=h.nk.values[0]))
    return pd.DataFrame(rows)


# ============================================================================ maps
def load_maps(resdir, tag):
    files = sorted(glob.glob(os.path.join(resdir, f"maps_{tag}_p*.dat")))
    tot = None
    nkd = 0
    for f in files:
        lines = [ln for ln in open(f) if not ln.startswith("#")]
        npm, nbins, binw, nq, nkdone = lines[0].split()
        npm, nbins, nq, nkdone = int(npm), int(nbins), int(nq), int(nkdone)
        binw = float(binw)
        xy = np.array([[float(v) for v in ln.split()] for ln in lines[1:1 + npm]])
        acc = np.array([[float(v) for v in ln.split()] for ln in lines[1 + npm:1 + npm + nq * nbins]])
        acc = acc.reshape(nq, nbins, npm)
        tot = acc if tot is None else tot + acc
        nkd += nkdone
    qnames = None
    with open(files[0]) as fh:
        fh.readline()
        qnames = fh.readline().replace("# quantities:", "").split()
    return dict(xy=xy, acc=tot, nk=nkd, binw=binw, nbins=nbins, q=qnames)
