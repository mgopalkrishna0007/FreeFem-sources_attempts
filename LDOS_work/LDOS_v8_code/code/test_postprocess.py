"""test_postprocess.py -- tests of comsol_postprocess.py on synthetic COMSOL-format exports with known answers.
Run:  python test_postprocess.py      (or: python comsol_postprocess.py selftest)

T1  COMSOL number/table parsing (complex numbers written as 1.2E-5+3.4E-6i, '%' headers)
T2  empty lattice of cubic SILICON, model axes x||[110], y||[-110], z||[001], SiV [111]: eigen route vs the
    analytic cubic bulk -> F must be 1 (tests per-cell normalisation, plain BZ mean, frame rotations)
T3  empty lattice, displacement LDOS -> F = 1
T4  3-D finite-element phononic crystal (fe3d.py): script vs direct evaluation, full zone, half zone,
    un-normalised modes + mass column, wedge-only grid must be refused
T5  forced route (loss-factor responses generated from the same modes, COMSOL sign) equals the eigen route
    with the 'lossfactor' line shape
T6  2-D periodic (slab) grid with k in units of pi/a: half zone = full zone; wedge refused
"""
import os, sys, tempfile, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import comsol_postprocess as cp

TMP = tempfile.mkdtemp(prefix="ldos_test_")
results = []
def check(name, ok, detail=""):
    results.append((name, ok)); print(f"[{'PASS' if ok else 'FAIL'}] {name}  {detail}", flush=True)

def fmt(z):
    z = complex(z)
    if abs(z.imag) == 0:
        return f"{z.real:.12E}"
    return f"{z.real:.12E}{'+' if z.imag >= 0 else '-'}{abs(z.imag):.12E}i"

def write_comsol(path, names, cols):
    with open(path, "w") as fh:
        fh.write("% Model:              synthetic_test.mph\n% Version:            COMSOL 6.3\n")
        fh.write("% " + ",".join(names) + "\n")
        for row in zip(*cols):
            fh.write(",".join(fmt(v) for v in row) + "\n")

# --------------------------------------------------------------------------- T1
def t1():
    names = ["kx (rad/m)", "freq (Hz)", "solid.eXY (1)"]
    vals = [np.array([0.5, -1.25e6]), np.array([4.6e10, 4.7e10]), np.array([1.2e-5 + 3.4e-6j, -2e-7 - 1e-9j])]
    p = os.path.join(TMP, "t1.csv"); write_comsol(p, names, vals)
    cols, data = cp.read_comsol_table(p)
    ok = cols == names and np.allclose(data[:, 2], vals[2]) and cp.find_col(cols, "eXY") == 2 \
        and cp.find_col(cols, "freq") == 1 and abs(cp._to_number("-3i") + 3j) < 1e-15
    check("T1 parse COMSOL table and complex numbers", ok)

# --------------------------------------------------------------------------- empty lattice generator
def empty_lattice(C11, C12, C44, rho, a, A, N, fmin, fmax, quantity, path):
    """plane-wave modes of a homogeneous cubic medium in a cubic cell of side a (model frame rows of A in
    crystal coords); midpoint k-grid N^3 over the full zone; only modes with fmin<f<fmax are written."""
    g = (np.arange(N) + 0.5) / N - 0.5
    kred = np.array(list(itertools.product(g, g, g)))
    G = np.array(list(itertools.product(range(-3, 4), repeat=3)), float)
    rows = []
    for kr in kred:
        q = 2 * np.pi / a * (kr[None, :] + G)               # model frame
        qc = q @ A                                          # crystal comps: q_c = A^T q_m
        qn = np.linalg.norm(qc, axis=1); keep = qn > 0
        kh = qc[keep] / qn[keep, None]
        Gm = np.einsum("ni,nj->nij", kh, kh) * (C12 + C44)
        for i in range(3):
            Gm[:, i, i] = C11 * kh[:, i]**2 + C44 * (1 - kh[:, i]**2)
        ev, e = np.linalg.eigh(Gm)
        f = np.sqrt(ev / rho) * qn[keep, None] / (2 * np.pi)
        for p in range(3):
            sel = (f[:, p] > fmin) & (f[:, p] < fmax)
            if not sel.any():
                continue
            qm = q[keep][sel]; em = e[sel, :, p] @ A.T     # e_m = A e_c
            norm = 1 / np.sqrt(rho * a**3)
            for qq, ee, ff in zip(qm, em, f[sel, p]):
                if quantity == "siv":
                    eps = 0.5j * (np.outer(qq, ee) + np.outer(ee, qq)) * norm
                    rows.append([*(kr * 2 * np.pi / a), ff, eps[0, 0], eps[1, 1], eps[2, 2], eps[0, 1], eps[1, 2], eps[0, 2]])
                else:
                    rows.append([*(kr * 2 * np.pi / a), ff, *(ee * norm)])
    rows = np.array(rows, complex).T
    names = ["kx", "ky", "kz", "freq (Hz)"] + (["solid.eXX", "solid.eYY", "solid.eZZ", "solid.eXY", "solid.eYZ", "solid.eXZ"]
                                              if quantity == "siv" else ["u", "v", "w"])
    write_comsol(path, names, list(rows))
    return rows.shape[1]

def t2_t3():
    Si = (165.7e9, 63.9e9, 79.6e9, 2329.0)
    a = 1e-6
    A = cp.parse_axes("1,1,0;-1,1,0;0,0,1")
    p = os.path.join(TMP, "empty_siv.csv")
    nrow = empty_lattice(*Si, a, A, 20, 1.2e9, 6.0e9, "siv", p)
    out = os.path.join(TMP, "t2")
    cp.main(["eigen", "--crystal", p, "--a", str(a), "--dims", "3", "--fq", "3.5e9", "--fwin", "0.6e9",
             "--lineshape", "gauss", "--width", "0.35e9", "--bulk-cubic", ",".join(map(str, Si)),
             "--orient", "111", "--model-axes", "1,1,0;-1,1,0;0,0,1", "--out", out])
    dat = np.loadtxt(out + "_F.csv", delimiter=",", skiprows=1)
    F = dat[:, 3]; dev = np.max(np.abs(F - 1))
    check("T2 empty Si lattice, rotated axes, SiV[111]: F = 1", dev < 0.03, f"(max |F-1| = {dev:.2e}, {nrow} rows)")
    # sensitivity: the same data with the WRONG model axes must not give F = 1
    out2 = os.path.join(TMP, "t2wrong")
    cp.main(["eigen", "--crystal", p, "--a", str(a), "--dims", "3", "--fq", "3.5e9", "--fwin", "0.6e9",
             "--lineshape", "gauss", "--width", "0.35e9", "--bulk-cubic", ",".join(map(str, Si)),
             "--orient", "1-1-1", "--model-axes", "1,0,0;0,1,0;0,0,1", "--out", out2])
    Fw = np.loadtxt(out2 + "_F.csv", delimiter=",", skiprows=1)[:, 3]
    check("T2b wrong axes/orientation is detected (F != 1)", np.max(np.abs(Fw - 1)) > 0.05,
          f"(max |F-1| = {np.max(np.abs(Fw-1)):.3f})")
    p3 = os.path.join(TMP, "empty_u.csv")
    empty_lattice(*Si, a, A, 20, 1.2e9, 6.0e9, "disp", p3)
    out3 = os.path.join(TMP, "t3")
    cp.main(["eigen", "--crystal", p3, "--a", str(a), "--dims", "3", "--fq", "3.5e9", "--fwin", "0.6e9",
             "--quantity", "disp", "--disp-dir", "1,0,0", "--lineshape", "gauss", "--width", "0.35e9",
             "--bulk-cubic", ",".join(map(str, Si)), "--model-axes", "1,1,0;-1,1,0;0,0,1", "--out", out3])
    Fu = np.loadtxt(out3 + "_F.csv", delimiter=",", skiprows=1)[:, 3]
    check("T3 empty Si lattice, displacement along model x = [110]: F = 1", np.max(np.abs(Fu - 1)) < 0.03,
          f"(max |F-1| = {np.max(np.abs(Fu-1)):.2e})")

# --------------------------------------------------------------------------- finite-element crystal
def fe_data(n=4, ninc=2, Nk=6, contrast=20.0, homogeneous=False, kz_plane=None):
    from fe3d import Cell
    lam = np.ones((n, n, n)); mu = np.ones((n, n, n)); rho = np.ones((n, n, n))
    if not homogeneous:
        a0 = (n - ninc) // 2; sl = slice(a0, a0 + ninc)
        lam[sl, sl, sl] = contrast; mu[sl, sl, sl] = contrast; rho[sl, sl, sl] = contrast
    cell = Cell(n, lam, mu, rho)
    L = n * cell.h
    g = (np.arange(Nk) + 0.5) / Nk - 0.5
    kred = np.array(list(itertools.product(g, g, g)))
    if kz_plane is not None:                   # a time-reversal-invariant plane (kz = 0 or 1/2)
        kred = np.array([[x, y, kz_plane] for x in g for y in g])
    site = (1, 1, 1) if not homogeneous else (0, 0, 0)
    E = {}
    for a_ in range(3):
        for b_ in range(a_, 3):
            D = np.zeros((3, 3)); D[a_, b_] += 0.5; D[b_, a_] += 0.5
            E[(a_, b_)] = D
    recs = []
    for kr in kred:
        k = 2 * np.pi / L * kr
        w, W = cell.modes(k)
        st = {key: cell.strain_op(W, k, site, D) for key, D in E.items()}
        for m in range(len(w)):               # midpoint grid: no Gamma point, so no zero modes
            recs.append([*k, w[m] / (2 * np.pi), st[(0, 0)][m], st[(1, 1)][m], st[(2, 2)][m],
                         st[(0, 1)][m], st[(1, 2)][m], st[(0, 2)][m]])
    return np.array(recs, complex), L

def direct_n(recs, omega, kind, width=None, eta=None, d=1.3, f=-0.25):
    Dx, Dy = cp.D_channels(d, f)
    Dmx, _ = cp.D_in_model(Dx, "111", np.eye(3)); Dmy, _ = cp.D_in_model(Dy, "111", np.eye(3))
    exx, eyy, ezz, exy, eyz, exz = [recs[:, i] for i in range(4, 10)]
    Et = np.array([[exx, exy, exz], [exy, eyy, eyz], [exz, eyz, ezz]])
    w2 = np.abs(np.einsum("ij,ijr->r", Dmx, Et))**2 + np.abs(np.einsum("ij,ijr->r", Dmy, Et))**2
    wn = 2 * np.pi * recs[:, 3].real
    nk = len(np.unique(np.round(recs[:, :3].real, 9), axis=0))
    return (cp.lineshape(omega, wn, kind, width, eta) * w2[None, :]).sum(1) / nk

NAMES = ["kx", "ky", "kz", "freq (Hz)", "solid.eXX", "solid.eYY", "solid.eZZ", "solid.eXY", "solid.eYZ", "solid.eXZ"]

def t4_t5():
    recs, L = fe_data()
    bulk, _ = fe_data(homogeneous=True)
    fmax = recs[:, 3].real.max()
    fq = 0.35 * fmax; fw = 0.1 * fmax
    omega = 2 * np.pi * np.linspace(fq - fw, fq + fw, 201)
    width = 0.02 * fmax
    ref = direct_n(recs, omega, "gauss", 2 * np.pi * width)
    refb = direct_n(bulk, omega, "gauss", 2 * np.pi * width)
    pf = os.path.join(TMP, "fe_full.csv"); write_comsol(pf, NAMES, list(recs.T))
    pb = os.path.join(TMP, "fe_bulk.csv"); write_comsol(pb, NAMES, list(bulk.T))
    common = ["--a", str(L), "--dims", "3", "--fq", str(fq), "--fwin", str(fw), "--lineshape", "gauss",
              "--width", str(width)]
    o = os.path.join(TMP, "t4full")
    cp.main(["eigen", "--crystal", pf, "--bulk", pb, *common, "--out", o])
    dat = np.loadtxt(o + "_F.csv", delimiter=",", skiprows=1)
    e1 = np.max(np.abs(dat[:, 1] / ref - 1)); e2 = np.max(np.abs(dat[:, 3] / (ref / refb) - 1))
    check("T4a FE crystal, full zone: script = direct BZ average", e1 < 1e-8 and e2 < 1e-8,
          f"(n: {e1:.1e}, F: {e2:.1e})")
    # half zone kz > 0
    half = recs[recs[:, 2].real > 0]
    ph = os.path.join(TMP, "fe_half.csv"); write_comsol(ph, NAMES, list(half.T))
    o = os.path.join(TMP, "t4half")
    cp.main(["eigen", "--crystal", ph, "--bulk", pb, *common, "--out", o])
    dh = np.loadtxt(o + "_F.csv", delimiter=",", skiprows=1)
    e3 = np.max(np.abs(dh[:, 1] / ref - 1))
    check("T4b half zone (kz>0) unfolded by k->-k equals the full zone", e3 < 1e-8, f"({e3:.1e})")
    # un-normalised modes plus a mass column
    rng = np.random.default_rng(3)
    c = rng.uniform(0.2, 5.0, len(recs))
    scaled = recs.copy(); scaled[:, 4:10] *= c[:, None]
    pm = os.path.join(TMP, "fe_mass.csv")
    write_comsol(pm, NAMES + ["modal mass"], list(scaled.T) + [c**2])
    o = os.path.join(TMP, "t4mass")
    cp.main(["eigen", "--crystal", pm, "--bulk", pb, *common, "--mass-col", "modal mass", "--out", o])
    dm = np.loadtxt(o + "_F.csv", delimiter=",", skiprows=1)
    e4 = np.max(np.abs(dm[:, 1] / ref - 1))
    check("T4c modes not mass-normalised + modal-mass column", e4 < 1e-8, f"({e4:.1e})")
    # irreducible wedge must be refused
    kk = recs[:, :3].real
    wedge = recs[(kk[:, 0] >= kk[:, 1]) & (kk[:, 1] >= kk[:, 2]) & (kk[:, 2] > 0)]
    pw = os.path.join(TMP, "fe_wedge.csv"); write_comsol(pw, NAMES, list(wedge.T))
    try:
        cp.main(["eigen", "--crystal", pw, "--bulk", pb, *common, "--out", os.path.join(TMP, "t4w")])
        check("T4d irreducible-wedge grid is refused", False)
    except cp.KGridError as exc:
        check("T4d irreducible-wedge grid is refused", True, "(KGridError raised)")
    # ------------------------------------------------------------------ T5 forced route
    eta = 0.04
    freqs = np.linspace(fq - fw, fq + fw, 41)
    Dx, Dy = cp.D_channels(1.3, -0.25)
    Dx, _ = cp.D_in_model(Dx, "111", np.eye(3)); Dy, _ = cp.D_in_model(Dy, "111", np.eye(3))   # the dipole weights a user
    exx, eyy, ezz, exy, eyz, exz = [recs[:, i] for i in range(4, 10)]                           # would enter in COMSOL
    Et = np.array([[exx, exy, exz], [exy, eyy, eyz], [exz, eyz, ezz]])
    sx = np.einsum("ij,ijr->r", Dx, Et); sy = np.einsum("ij,ijr->r", Dy, Et)
    wn = 2 * np.pi * recs[:, 3].real
    kkey = np.round(recs[:, :3].real, 9)
    ku, kinv = np.unique(kkey, axis=0, return_inverse=True)
    rows = []
    for ik, kv in enumerate(ku):
        sel = kinv.ravel() == ik
        for fr in freqs:
            om = 2 * np.pi * fr
            g = lambda s: np.sum(np.abs(s[sel])**2 / (wn[sel]**2 * (1 - 1j * eta) - om**2))
            # COMSOL phasors are complex conjugates of ours: response_COMSOL = conj(g) * F0 * delta^2
            rows.append([*kv, fr, np.conj(g(sx)), np.conj(g(sy))])
    rows = np.array(rows, complex).T
    pY = os.path.join(TMP, "forced_raw.csv")
    write_comsol(pY, ["kx", "ky", "kz", "freq (Hz)", "resp_Sx", "resp_Sy"], list(rows))
    o = os.path.join(TMP, "t5")
    cp.main(["forced", "--crystal", pY, "--rawcols", "resp_Sx,resp_Sy", "--a", str(L), "--dims", "3",
             "--fq", str(fq), "--bulk", pY, "--out", o])
    dY = np.loadtxt(o + "_F.csv", delimiter=",", skiprows=1)
    refY = direct_n(recs, 2 * np.pi * dY[:, 0], "lossfactor", eta=eta)
    e5 = np.max(np.abs(dY[:, 1] / refY - 1))
    check("T5 forced route (raw COMSOL-sign responses) = eigen sum with loss-factor line shape", e5 < 1e-8,
          f"({e5:.1e})")

def t6():
    """2-D periodic grid (a slab: only kx, ky exported), k given in units of pi/a: full = half; wedge refused"""
    recs, L = fe_data(Nk=8, kz_plane=0.0)     # a slice that is mapped onto itself by k -> -k
    two = np.delete(recs, 2, axis=1).copy()
    two[:, :2] = two[:, :2].real / (np.pi / L)                     # k in units of pi/a
    names2 = ["kx", "ky", "freq (Hz)"] + NAMES[4:]
    fmax = two[:, 2].real.max(); fq = 0.35 * fmax; fw = 0.1 * fmax
    common = ["--a", str(L), "--dims", "2", "--kunits", "pi_over_a", "--fq", str(fq), "--fwin", str(fw),
              "--lineshape", "gauss", "--width", str(0.02 * fmax), "--bulk-iso", "1,1.7,1"]
    pf = os.path.join(TMP, "slab_full.csv"); write_comsol(pf, names2, list(two.T))
    ph = os.path.join(TMP, "slab_half.csv"); write_comsol(ph, names2, list(two[two[:, 1].real > 0].T))
    of, oh = os.path.join(TMP, "t6f"), os.path.join(TMP, "t6h")
    cp.main(["eigen", "--crystal", pf, *common, "--out", of]); cp.main(["eigen", "--crystal", ph, *common, "--out", oh])
    nf = np.loadtxt(of + "_F.csv", delimiter=",", skiprows=1)[:, 1]; nh = np.loadtxt(oh + "_F.csv", delimiter=",", skiprows=1)[:, 1]
    e = np.max(np.abs(nh / nf - 1))
    kk = two[:, :2].real
    pw = os.path.join(TMP, "slab_wedge.csv"); write_comsol(pw, names2, list(two[(kk[:, 0] >= kk[:, 1]) & (kk[:, 1] > 0)].T))
    try:
        cp.main(["eigen", "--crystal", pw, *common, "--out", os.path.join(TMP, "t6w")]); refused = False
    except cp.KGridError:
        refused = True
    check("T6 2-D (slab) grid, k in pi/a: half zone = full zone; wedge refused", e < 1e-8 and refused, f"({e:.1e})")

def run_all():
    t1(); t2_t3(); t4_t5(); t6()
    nf = sum(1 for _, ok in results if not ok)
    print(f"\n{len(results) - nf} passed, {nf} failed  (temporary files in {TMP})")
    with open(os.path.join(HERE, "results_postprocess_tests.txt"), "w") as fh:
        fh.write("\n".join(f"[{'PASS' if ok else 'FAIL'}] {n}" for n, ok in results) + "\n")
    return 0 if nf == 0 else 1

if __name__ == "__main__":
    sys.exit(run_all())
