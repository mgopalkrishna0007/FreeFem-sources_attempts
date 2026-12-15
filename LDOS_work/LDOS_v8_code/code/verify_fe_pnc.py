"""verify_fe_pnc.py -- full pipeline on a 3-D finite-element phononic crystal (simple-cubic lattice of heavy, stiff cubes).
   Brillouin-zone-averaged displacement and strain-projected LDOS at chosen sites, the bulk reference on the same mesh,
   the Purcell factor F(r, w), and a frequency-domain (dipole) cross-check with direct linear solves."""
import numpy as np, sys, time, itertools
sys.path.insert(0, '.')
from fe3d import Cell, homogeneous_modes
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

n, ninc, rho_i, st_i = 6, 3, 20.0, 20.0
lam = np.ones((n, n, n)); mu = np.ones((n, n, n)); rho = np.ones((n, n, n))
a0 = (n-ninc)//2; sl = slice(a0, a0+ninc)
lam[sl, sl, sl] = st_i; mu[sl, sl, sl] = st_i; rho[sl, sl, sl] = rho_i
cell = Cell(n, lam, mu, rho)
d, f = 1.0, -0.25/1.3
Dx = np.zeros((3, 3)); Dx[0, 0] = d; Dx[1, 1] = -d; Dx[0, 2] = Dx[2, 0] = f/2
Dy = np.zeros((3, 3)); Dy[0, 1] = Dy[1, 0] = -d; Dy[1, 2] = Dy[2, 1] = f/2
sites = {"A: inside inclusion (2,2,2)": (2, 2, 2), "B: matrix, cell corner (0,0,0)": (0, 0, 0),
         "C: inclusion face (1,2,2)": (1, 2, 2), "D: matrix between inclusions (5,2,2)": (5, 2, 2)}
line = [(i, 2, 2) for i in range(n)]                       # for the T1 map along x
allsites = list(dict.fromkeys(list(sites.values())+line))

Nk = 8
g = ((np.arange(Nk)+0.5)/Nk*2-1)*np.pi/n                     # midpoint grid, zone is [-pi/L, pi/L), L = n h
ks = [np.array([kx, ky, kz]) for kx in g for ky in g for kz in g if kz > 0]
wb = np.linspace(0, 1.3, 131); wc = 0.5*(wb[1:]+wb[:-1]); dw = wb[1]-wb[0]
H_dos = np.zeros(len(wc)); H_u = {s: np.zeros(len(wc)) for s in allsites}; H_s = {s: np.zeros(len(wc)) for s in allsites}
# frequency-domain cross-check (direct solves) at site D
w_fd = [0.30, 0.38, 0.62, 0.95]; eps_fd = (0.02, 0.01)
fd = {(w, e): 0j for w in w_fd for e in eps_fd}; ms = {(w, e): 0j for w in w_fd for e in eps_fd}
sD = sites["D: matrix between inclusions (5,2,2)"]
t0 = time.time()
for ik, k in enumerate(ks):
    w, W = cell.modes(k)
    H_dos += np.histogram(w, wb)[0]
    for s in allsites:
        u = cell.disp_at(W, k, s)
        H_u[s] += np.histogram(w, wb, weights=(np.abs(u)**2).sum(0)/3.0)[0]
        sx = cell.strain_op(W, k, s, Dx); sy = cell.strain_op(W, k, s, Dy)
        H_s[s] += np.histogram(w, wb, weights=np.abs(sx)**2+np.abs(sy)**2)[0]
    # frequency-domain: force couple realising S_x at site D, read out with the same stencil; direct solve
    sxD = cell.strain_op(W, k, sD, Dx)
    N = 3*n**3
    fvec = np.zeros(N, complex); rd = np.zeros(N, complex)   # readout functional r^H u = S_x[u]; source = adjoint = r
    for a in range(3):
        sh = [0, 0, 0]; sh[a] = 1
        for sgn in (+1, -1):
            nd = cell.node(sD[0]+sgn*sh[0], sD[1]+sgn*sh[1], sD[2]+sgn*sh[2])
            ph = np.exp(1j*(k[a]*sgn)*cell.h)
            for b in range(3):
                rd[3*nd+b] += np.conj(Dx[a, b]*sgn*ph/(2*cell.h))      # S = sum r^* u
    MW = cell.mass[:, None]*W
    Kd = (MW*(w**2)[None, :])@MW.conj().T                    # stiffness matrix K(k) rebuilt from its modes
    for wq in w_fd:
        for e in eps_fd:
            z = (wq+1j*e)**2
            A = Kd - z*np.diag(cell.mass)
            x = np.linalg.solve(A, rd)                        # response to the adjoint (dipole) source
            fd[(wq, e)] += np.vdot(rd, x)                     # g_S = r^H A^-1 r
            ms[(wq, e)] += np.sum(np.abs(sxD)**2/(w**2-z))
    if ik % 32 == 0: P(f"k {ik+1}/{len(ks)}  elapsed {time.time()-t0:.0f} s")
nk = len(ks)
dos = H_dos/(nk*dw)                                           # modes per cell per unit w
nu = {s: H_u[s]/(nk*dw) for s in allsites}; ns = {s: H_s[s]/(nk*dw) for s in allsites}

# ---- bulk reference: homogeneous matrix material on the same mesh, same stencils, dense k-grid
Nb = 96; gb = ((np.arange(Nb)+0.5)/Nb*2-1)*np.pi
Hb_u = np.zeros(len(wc)); Hb_s = np.zeros(len(wc)); Hb_dos = np.zeros(len(wc)); nb = 0
for kz in gb[gb > 0]:
    KX, KY = np.meshgrid(gb, gb, indexing='ij')
    kk = np.stack([KX.ravel(), KY.ravel(), np.full(KX.size, kz)], 1)
    w, e = homogeneous_modes(kk, 1.0, 1.0, 1.0); nb += len(kk)
    sk = np.sin(kk)                                           # central difference over 2h: sin(k h)/h
    sx = np.abs(np.einsum('ma,ab,mbp->mp', sk, Dx, e))**2+np.abs(np.einsum('ma,ab,mbp->mp', sk, Dy, e))**2
    Hb_s += np.histogram(w.ravel(), wb, weights=sx.ravel())[0]
    Hb_u += np.histogram(w.ravel(), wb, weights=(np.abs(e)**2).sum(1).ravel()/3.0)[0]
    Hb_dos += np.histogram(w.ravel(), wb)[0]
nbu = Hb_u/(nb*dw); nbs = Hb_s/(nb*dw); dosb = Hb_dos/(nb*dw)*n**3   # per PnC-cell volume

zero = (dos == 0) & (wc > 0.3) & (wc < 1.0)
runs = []; i0 = None                                        # contiguous runs of empty bins = gaps
for i, z in enumerate(zero):
    if z and i0 is None: i0 = i
    if (not z) and i0 is not None: runs.append((i0, i-1)); i0 = None
if i0 is not None: runs.append((i0, len(zero)-1))
gaps = [(wc[a]-dw/2, wc[b]+dw/2) for a, b in runs]
P("\ncomplete gaps on the %d-point half-zone grid (units v_t/h; cell L = %d h): " % (nk, n) + ", ".join(f"{a:.2f}-{b:.2f}" for a, b in gaps))
glo, ghi = max(gaps, key=lambda g: g[1]-g[0])
P(f"main gap: {glo:.2f} ... {ghi:.2f}; pass band between the gaps at {gaps[0][1]:.2f}-{glo:.2f}" if len(gaps) > 1 else f"main gap: {glo:.2f} ... {ghi:.2f}")
band = [(0.15, 0.25), (0.30, 0.36), (0.43, 0.48), (0.50, 0.77), (0.80, 0.95), (1.00, 1.20)]
P("\n=== Purcell factor F = n(site)/n(bulk), averaged over frequency windows ===")
P("window        | " + " | ".join(f"{k[:1]} disp   strain" for k in sites))
for lo, hi in band:
    m = (wc > lo) & (wc < hi)
    row = []
    for s in sites.values():
        row.append(f"{nu[s][m].sum()/nbu[m].sum():6.3f} {ns[s][m].sum()/nbs[m].sum():7.3f}")
    P(f"{lo:.2f}-{hi:.2f}   | " + " | ".join(row))
P("\n=== T1,local / T1,bulk = 1/F (strain coupling) along the line (i,2,2), window 0.30-0.36 (below the gaps) and 0.80-0.95 (above) ===")
for lo, hi in ((0.30, 0.36), (0.80, 0.95)):
    m = (wc > lo) & (wc < hi)
    P(f"{lo:.2f}-{hi:.2f}: " + "  ".join(f"i={s[0]}: {nbs[m].sum()/max(ns[s][m].sum(),1e-300):7.2f}" for s in line))
P("\n=== frequency-domain dipole solve (complex frequency w+i eps) versus eigenmode sum, site D, channel S_x ===")
for wq in w_fd:
    v = {e: 2*wq/np.pi*(fd[(wq, e)]/nk).imag for e in eps_fd}; vm = {e: 2*wq/np.pi*(ms[(wq, e)]/nk).imag for e in eps_fd}
    ex = 2*v[eps_fd[1]]-v[eps_fd[0]]
    P(f"w={wq:.2f}: direct solve eps=0.02: {v[0.02]:.4e}, eps=0.01: {v[0.01]:.4e}, extrapolated: {ex:.4e}; mode sum (eps=0.01): {vm[0.01]:.4e}; |solve-modes|/modes = {abs(v[0.01]-vm[0.01])/abs(vm[0.01]):.1e}")
np.savez("fe_pnc_data.npz", wc=wc, dos=dos, dosb=dosb, nbu=nbu, nbs=nbs, **{f"u{i}": nu[s] for i, s in enumerate(sites.values())}, **{f"s{i}": ns[s] for i, s in enumerate(sites.values())})

# ---- figure
fig, ax = plt.subplots(2, 1, figsize=(3.45, 4.3), sharex=True)
ax[0].plot(wc, dos, color="#1f77b4", lw=1.0, label="phononic crystal"); ax[0].plot(wc, dosb, color="gray", lw=0.9, ls="--", label="bulk matrix")
ax[0].set_ylabel("DOS (modes per cell per unit $\\omega$)", fontsize=6.5); ax[0].legend(fontsize=6, frameon=False)
cols = ["#d62728", "#2ca02c", "#ff7f0e", "#9467bd"]
for (lab, s), c in zip(sites.items(), cols):
    Fv = np.where(nbs > 0, ns[s]/np.maximum(nbs, 1e-300), np.nan)
    Fv[Fv <= 0] = np.nan
    ax[1].semilogy(wc, Fv, color=c, lw=0.9, label=lab.split(":")[0]+":"+lab.split(":")[1].split("(")[0])
ax[1].axhline(1, color="k", lw=0.5, ls=":")
for x in ax:
    for (ga, gb) in gaps: x.axvspan(ga, gb, color="gray", alpha=0.15)
    x.tick_params(labelsize=7)
ax[1].set_ylabel("strain Purcell factor $F$", fontsize=7); ax[1].set_xlabel("$\\omega h/v_t$", fontsize=7); ax[1].set_ylim(1e-3, 30); ax[1].set_xlim(0.1, 1.3)
ax[1].legend(fontsize=5.2, frameon=False, ncol=2, loc="lower right")
plt.tight_layout(); plt.savefig("figD_fe_pnc.pdf"); plt.close()
P(f"total time {time.time()-t0:.0f} s")
open("results_fe_pnc.txt", "w").write("\n".join(out))
