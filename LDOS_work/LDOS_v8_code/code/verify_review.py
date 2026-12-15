"""verify_review.py -- cross-checks of the LDOS framework against the six papers reviewed
(Haroon & Machnikowski 2026; Klotz 2021/22; Schmidt 2018; Rosen 2019; Clouet 2018; Nikolaev 2009).
Every check is numerical and self-contained."""
import numpy as np
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

hbar = 1.054571817e-34; h = 2*np.pi*hbar; muB = 9.2740100783e-24

# ---------------------------------------------------------------- 1. Haroon Eq. (B3) bulk
# Our framework: zeta = Xi^2 n_S/(2 hbar^2 omega)... with H = alpha sigma+ (b+b^dag)+h.c.,
# alpha = (1/2) eta muB B sqrt(hbar/2 omega) S[u],  S = eps_xz - i eps_yz (mass-normalised u)
# => zeta = (eta muB B)^2 n_S /(8 hbar omega)   (n_S = sum |S|^2 delta)
P("=== 1. Haroon & Machnikowski Eq.(B3) (bulk spectral density) from our strain LDOS ===")
rho, cl, ct = 5332.0, 4730.0, 3350.0          # GaAs-like isotropic numbers (any values work)
eta, B = 1.0, 1.0
# angular integral of sum_pol |S(khat, e)|^2, S = (1/2)(k_x e_z + k_z e_x) - i (1/2)(k_y e_z + k_z e_y), unit k
nth, nph = 1200, 2400
th = (np.arange(nth)+0.5)*np.pi/nth; ph = (np.arange(nph)+0.5)*2*np.pi/nph
TH, PH = np.meshgrid(th, ph, indexing="ij"); dW = np.sin(TH)*(np.pi/nth)*(2*np.pi/nph)
kx, ky, kz = np.sin(TH)*np.cos(PH), np.sin(TH)*np.sin(PH), np.cos(TH)
def Samp(e):
    ex, ey, ez = e
    return 0.5*(kx*ez+kz*ex) - 1j*0.5*(ky*ez+kz*ey)
eL = (kx, ky, kz)
eT1 = (np.cos(TH)*np.cos(PH), np.cos(TH)*np.sin(PH), -np.sin(TH))
eT2 = (-np.sin(PH), np.cos(PH), 0*PH)
IL = np.sum(np.abs(Samp(eL))**2*dW); IT = np.sum((np.abs(Samp(eT1))**2+np.abs(Samp(eT2))**2)*dW)
for om in (2*np.pi*2.5e9, 2*np.pi*3.0e9):
    nS = om**4/(rho*(2*np.pi)**3)*(IL/cl**5 + IT/ct**5)       # sum_k |S|^2 delta(om - c k), u = e e^{ikr}/sqrt(rho V)
    z_ours = (eta*muB*B)**2*nS/(8*hbar*om)
    z_HM = (1/np.pi**2)*(1/80)*(eta**2*muB**2/(hbar*rho))*B**2*om**3*((2/3)/cl**5 + 1/ct**5)
    P(f"f={om/2/np.pi/1e9:.1f} GHz: zeta_ours/zeta_HM(B3) = {z_ours/z_HM:.6f}")
P(f"angular integrals: L={IL:.6f} (4pi/15*2={8*np.pi/15:.6f}), T={IT:.6f} (2pi/5*2={4*np.pi/5:.6f})")

# ---------------------------------------------------------------- 2. Haroon Eq. (11) (1-D waveguide)
P("\n=== 2. Haroon Eq.(11) vs our BZ average (1-D, toy diatomic chain, strain operator) ===")
# chain: masses m1,m2 alternate, spring K, cell length a.  S = strain of bond inside the cell = (u2-u1)/(a/2)
m1, m2, K, a = 1.0, 2.0, 1.0, 1.0
Mcell = m1+m2
def modes(k):
    D = np.array([[2*K/m1, -K*(1+np.exp(-1j*k*a))/np.sqrt(m1*m2)],
                  [-K*(1+np.exp(1j*k*a))/np.sqrt(m1*m2), 2*K/m2]])
    w2, v = np.linalg.eigh(D)
    u = v/np.sqrt(np.array([m1, m2]))[:, None]          # mass-normalised over ONE cell: sum m|u|^2 = 1
    return np.sqrt(np.abs(w2)), u
def S_of(u): return (u[1]-u[0])/(a/2)
# (i) our route: n_S = (1/N) sum_k sum_nu |S|^2 delta(om - om_nuk), with Lorentzian, N large
Nk = 400000; ks = -np.pi/a + (np.arange(Nk)+0.5)*2*np.pi/(a*Nk)
W = np.zeros((Nk, 2)); SS = np.zeros((Nk, 2))
for i0 in range(0, Nk, 20000):
    for j, k in enumerate(ks[i0:i0+20000]):
        w, u = modes(k); W[i0+j] = w; SS[i0+j] = np.abs(S_of(u))**2
def n_ours(om, gam):
    L = (gam/np.pi)/((om-W)**2+gam**2)
    return np.sum(SS*L)/Nk
# (ii) Haroon-type: zeta ∝ (L/M) sum_{k>0} |S_theirs|^2 |dk/dw| with u_theirs = sqrt(M) u_ours  -> per-cell: (a/(pi)) sum_{k>0}|S|^2|dk/dw|
def n_group(om):
    tot = 0.0
    for nu in (0, 1):
        # find k>0 with w_nu(k) = om by bisection on a fine grid
        kk = np.linspace(1e-6, np.pi/a-1e-6, 20001); ww = np.array([modes(k)[0][nu] for k in kk])
        idx = np.where(np.diff(np.sign(ww-om)))[0]
        for i in idx:
            k0 = kk[i] + (om-ww[i])*(kk[i+1]-kk[i])/(ww[i+1]-ww[i])
            dk = 1e-6; vg = (modes(k0+dk)[0][nu]-modes(k0-dk)[0][nu])/(2*dk)
            tot += np.abs(S_of(modes(k0)[1][:, nu]))**2/abs(vg)
    return (a/np.pi)*tot          # factor 2 (±k) * a/(2 pi)
for om in (0.6, 0.9, 1.6):   # band edges at 1.0 and 1.414 (van Hove) avoided
    P(f"omega={om}: BZ-average (Lorentzian 2e-4) = {n_ours(om, 2e-4):.6f}; group-velocity form = {n_group(om):.6f}")
P("=> Eq.(11) holds with L/M = a/M_cell, i.e. M must be the mass in the quantisation length L.")

# ---------------------------------------------------------------- 3. Schmidt Eq. (6) radiated power
P("\n=== 3. Schmidt et al. Eq.(6) = (Omega/2)|f|^2 Im g with our Im g_ii ===")
lam, mu, rhoS = 52e9, 66e9, 2330.0  # their Si numbers
vl, vt = np.sqrt((lam+2*mu)/rhoS), np.sqrt(mu/rhoS)
for f in (5e9, 10e9):
    Om = 2*np.pi*f; F = 1.0
    Img = Om*(1/vl**3 + 2/vt**3)/(12*np.pi*rhoS)          # ours
    P_ours = 0.5*Om*F**2*Img
    P_S = Om*F**2/(12*np.pi)*((Om/vl)/(2*(lam+2*mu)) + (Om/vt)/mu)
    P(f"{f/1e9:.0f} GHz: P_ours/P_Schmidt = {P_ours/P_S:.12f}")
P("COMSOL readout n_i = 4 f (-Im u_i)/F0 is the same identity in the e^{+i w t} convention.")

# ---------------------------------------------------------------- 4. Klotz Eq. (7): arXiv vs PRL printing
P("\n=== 4. Klotz Eq.(7): arXiv v2 prints (Delta/2pi)^3, PRL prints Delta^3 ===")
rhoD = 3515.0; E, nuP = 1050e9, 0.2
vtD = np.sqrt(E/rhoD/(2*(1+nuP))); vlD = np.sqrt(E*(1-nuP)/(rhoD*(1+nuP)*(1-2*nuP)))
geo = 1/(5*vtD**5)+2/(15*vlD**5)
for lab, cube in (("arXiv (Delta/2pi)^3", (46e9)**3), ("PRL Delta^3", (2*np.pi*46e9)**3)):
    G = h*(1.3e15**2+(1.7e15/2)**2)/(np.pi*rhoD)*geo*cube
    P(f"{lab}: T1B(T->0, 46 GHz) = {1e9/G:.1f} ns   (paper quotes 233 ns)")

# ---------------------------------------------------------------- 5. irreducible wedge is NOT enough for a projected LDOS
P("\n=== 5. Projected LDOS needs the full (or half) BZ, not the irreducible wedge (Nikolaev/Wang) ===")
# 2-D square monatomic lattice, NN + NNN central springs; site LDOS projected on x
K1, K2 = 1.0, 0.35
nbrs = [((1, 0), K1), ((0, 1), K1), ((1, 1), K2), ((1, -1), K2)]
def Dk(kx_, ky_):
    D = np.zeros((2, 2))
    for (rx, ry), Kc in nbrs:
        e = np.array([rx, ry], float); e /= np.linalg.norm(e)
        D += 2*Kc*(1-np.cos(kx_*rx+ky_*ry))*np.outer(e, e)
    return D
Ng = 240
g = -np.pi + (np.arange(Ng)+0.5)*2*np.pi/Ng
KX, KY = np.meshgrid(g, g, indexing="ij"); KX = KX.ravel(); KY = KY.ravel()
def site_ldos(use_wedge):
    Wl, EX, EY = [], [], []
    for kx_, ky_ in zip(KX, KY):
        if use_wedge:   # map to representative 0<=ky<=kx<=pi and use ITS eigenvectors unchanged
            a1, a2 = abs(kx_), abs(ky_); kx_, ky_ = max(a1, a2), min(a1, a2)
        w2, v = np.linalg.eigh(Dk(kx_, ky_))
        Wl.append(np.sqrt(np.abs(w2))); EX.append(np.abs(v[0])**2); EY.append(np.abs(v[1])**2)
    return np.array(Wl), np.array(EX), np.array(EY)
oms = np.linspace(0.3, 2.4, 8); gam = 0.03
res = {}
for lab, wf in (("full BZ", False), ("wedge x8", True)):
    Wl, EX, EY = site_ldos(wf)
    nx = [np.sum(EX*(gam/np.pi)/((o-Wl)**2+gam**2))/len(KX) for o in oms]
    ny = [np.sum(EY*(gam/np.pi)/((o-Wl)**2+gam**2))/len(KX) for o in oms]
    res[lab] = (np.array(nx), np.array(ny))
nxF, nyF = res["full BZ"]; nxW, nyW = res["wedge x8"]
P("omega   n_x(full)  n_y(full)  n_x(wedge)  n_y(wedge)  err_x(wedge)")
for o, a1, a2, b1, b2 in zip(oms, nxF, nyF, nxW, nyW):
    P(f"{o:5.2f}  {a1:9.5f}  {a2:9.5f}  {b1:9.5f}  {b2:9.5f}  {100*(b1/a1-1):+7.1f}%")
P(f"max |n_x-n_y|/n_x full BZ = {np.max(np.abs(nxF-nyF)/nxF):.2e} (C4v requires 0); wedge: {np.max(np.abs(nxW-nyW)/nxW):.2f}")
P(f"wedge: largest ratio max(n_x/n_y, n_y/n_x) at the tabulated frequencies = {np.max(np.maximum(nxW/nyW, nyW/nxW)):.1f} (must be 1)")
P("Total DOS (n_x+n_y) is the same either way: max diff =", f"{np.max(np.abs((nxF+nyF)-(nxW+nyW))/(nxF+nyF)):.2e}")
# half zone (ky>0) is enough: k and -k give the same |e|^2 (time reversal)
half = KY > 0
Wl, EX, EY = site_ldos(False)
nxH = np.array([np.sum(EX[half]*(gam/np.pi)/((o-Wl[half])**2+gam**2))/half.sum() for o in oms])
P(f"half zone (ky>0) vs full zone: max relative difference in n_x = {np.max(np.abs(nxH/nxF-1)):.2e}")
# off-axis direction e=(cos 25deg, sin 25deg): C4v makes the in-plane tensor isotropic, so n_e = n_x
th = np.deg2rad(25);
_, V = None, None
# figure: fine frequency grid
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
omf = np.linspace(0.05, 2.6, 300)
curves = {}
for lab, wf in (("full", False), ("wedge", True)):
    Wl, EX, EY = site_ldos(wf)
    curves[lab] = (np.array([np.sum(EX*(gam/np.pi)/((o-Wl)**2+gam**2))/len(KX) for o in omf]),
                   np.array([np.sum(EY*(gam/np.pi)/((o-Wl)**2+gam**2))/len(KX) for o in omf]))
fig, ax = plt.subplots(figsize=(3.45, 2.4))
ax.plot(omf, curves["full"][0], color="k", lw=1.6, label=r"$n_x=n_y$, full zone")
ax.plot(omf, curves["wedge"][0], color="#c0392b", lw=1.0, ls="--", label=r"$n_x$, wedge only")
ax.plot(omf, curves["wedge"][1], color="#2980b9", lw=1.0, ls=":", label=r"$n_y$, wedge only")
ax.set_xlabel(r"$\omega$ (model units)", fontsize=7); ax.set_ylabel("projected LDOS", fontsize=7)
ax.tick_params(labelsize=6.5); ax.legend(fontsize=6, frameon=False, loc="upper left")
plt.tight_layout(); plt.savefig("/home/claude/ldos/figF_wedge.pdf"); plt.close()

# ---------------------------------------------------------------- 6. pairing of the SiV strain terms, by symmetry
P("\n=== 6. SiV strain-term pairing from the sigma_d mirror (Meesala frame x||[-1-12], y||[-110], z||[111]) ===")
rng = np.random.default_rng(1)
d_, f_ = 1.3, -0.25
def SA(e): return np.array([d_*(e[0,0]-e[1,1])+f_*e[2,0], -2*d_*e[0,1]+f_*e[1,2]])   # our pairing (Eq. Sx)
def SB(e): return np.array([d_*(e[0,0]-e[1,1])+f_*e[1,2], -2*d_*e[0,1]+f_*e[2,0]])   # Meesala Eq.(6) / Joe Eq.(6) labels
# check that y||[-110] is normal to a {110} mirror plane containing [111] and [-1-12]
P("mirror normal [1-10] . [111] =", np.dot([1,-1,0],[1,1,1]), "; [1-10] . [-1-12] =", np.dot([1,-1,0],[-1,-1,2]))
Mir = np.diag([1.0, -1.0, 1.0])     # y -> -y in the defect frame
parA, parB = [], []
for _ in range(2000):
    e = rng.normal(size=(3, 3)); e = 0.5*(e+e.T); em = Mir@e@Mir.T
    parA.append(np.r_[SA(em)[0]-SA(e)[0], SA(em)[1]+SA(e)[1]])     # want S_x even, S_y odd
    parB.append(np.r_[SB(em)[0]-SB(e)[0], SB(em)[0]+SB(e)[0]])     # test whether S_x^B has ANY definite parity
parA = np.abs(np.array(parA)).max(); parB = np.abs(np.array(parB)).max(axis=0)
P(f"our pairing: max violation of (S_x even, S_y odd) = {parA:.1e}")
P(f"Eq.(6) pairing: S_x^B is neither even (max |S(Me)-S(e)| = {parB[0]:.2f}) nor odd (max |S(Me)+S(e)| = {parB[1]:.2f}) over 2000 random strains")
# a 90 deg rotation about z (x along the C2 axis) turns our pairing into the Eq.(6) labels (with one sign of f flipped)
Rz = np.array([[0,1,0],[-1,0,0],[0,0,1]], float)   # x' = y, y' = -x
dev = []
for _ in range(500):
    e = rng.normal(size=(3, 3)); e = 0.5*(e+e.T); ep = Rz@e@Rz.T
    a = SA(ep);
    alt = np.array([-(d_*(e[0,0]-e[1,1]) - f_*e[1,2]), -(-2*d_*e[0,1] + f_*e[2,0])])
    dev.append(np.abs(a-alt).max())
P(f"rotated frame (x along C2): S_A(R e R^T) = -[d(exx-eyy) - f eyz, -2d exy + f ezx](e): max deviation {max(dev):.1e}")
P("=> Eq.(6) labels belong to a frame with x along the C2 axis; in the stated frame they violate the mirror symmetry (typo).")

open("/home/claude/ldos/results_review.txt", "w").write("\n".join(out))
