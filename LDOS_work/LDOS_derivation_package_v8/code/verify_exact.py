"""verify_exact.py -- revision 7: independent checks of the items that were open.
 (the exact-dynamics test of the golden rule is in verify_quantum.py)
 B. Single damped mode: Gamma = 4 g^2/kappa  (Kepesidis Eq. 18 factor)
 C. Anisotropic (cubic) bulk strain / displacement LDOS for diamond and silicon; bulk T1; effective d
 D. In-gap LDOS of a FINITE crystal between lossless-crystal / absorbing leads: exp(-kappa L) law
"""
import numpy as np
from scipy.linalg import eigh, solve_banded
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# =============================================================== (chain parameters used in D)
m1, m2, K1, K2, a = 1.0, 2.5, 3.0, 1.7, 1.0
def chain(N):
    n = 2*N
    M = np.array([m1 if i % 2 == 0 else m2 for i in range(n)])
    K = np.zeros((n, n))
    for i in range(n):
        j = (i+1) % n; k = K1 if i % 2 == 0 else K2
        K[i, i] += k; K[j, j] += k; K[i, j] -= k; K[j, i] -= k
    return M, K
M, K = chain(400); Mih = 1/np.sqrt(M)
srt = np.sort(np.sqrt(np.clip(eigh(K*Mih[:, None]*Mih[None, :], eigvals_only=True), 0, None)))
ig = np.argmax(np.diff(srt)); w_edge_lo, w_edge_hi = srt[ig], srt[ig+1]
P(f"diatomic chain: acoustic band top = {w_edge_lo:.4f}, optical band bottom = {w_edge_hi:.4f}")

# =============================================================== B
P("\n=== B. Emitter + one damped mode: exact decay rate vs 4 g^2/kappa ===")
for g, kap in ((0.01, 1.0), (0.005, 0.3)):
    H = np.array([[0.0, g], [g, -0.5j*kap]])
    lam = np.linalg.eigvals(H)
    Gam = -2*lam.imag.max()               # slow (emitter-like) eigenvalue
    P(f"g={g}, kappa={kap}: exact Gamma={Gam:.6e}, 4g^2/kappa={4*g*g/kap:.6e}, Kepesidis Eq.(18) form g^2/kappa={g*g/kap:.6e}")

# =============================================================== C
P("\n=== C. Cubic-anisotropic bulk LDOS (Christoffel integration) ===")
hbar = 1.054571817e-34; kB = 1.380649e-23
def Ctensor(c11, c12, c44):
    C = np.zeros((3, 3, 3, 3))
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    C[i, j, k, l] = c12*(i == j)*(k == l) + c44*((i == k)*(j == l)+(i == l)*(j == k)) \
                        + (c11-c12-2*c44)*(i == j == k == l)
    return C
xg, wg = np.polynomial.legendre.leggauss(120)
phis = (np.arange(240)+0.5)*2*np.pi/240
def sphere_avg(fun):
    tot = 0.0
    for ct_, wt in zip(xg, wg):
        st = np.sqrt(1-ct_**2)
        for ph in phis:
            tot += wt*(2*np.pi/240)*fun(np.array([st*np.cos(ph), st*np.sin(ph), ct_]))
    return tot                               # integral over the full solid angle
def bulk(C, rho, Dlist):
    """returns (I_disp, [I_strain per D]) with I = int dOmega sum_p W_p / v_p^n  (n=3 disp trace, n=5 strain)"""
    def fun(n):
        G = np.einsum('ijkl,j,l->ik', C, n, n)/rho
        v2, e = np.linalg.eigh(G); v = np.sqrt(v2)
        vals = [np.sum(1/v**3)]
        for D in Dlist:
            A = (n @ D @ e)**2                # |D_ij n_i e_j|^2 for the three branches
            vals.append(np.sum(A/v**5))
        return np.array(vals)
    return sphere_avg(fun)
R = np.array([[-1, -1, 2]/np.sqrt(6), [-1, 1, 0]/np.sqrt(2), [1, 1, 1]/np.sqrt(3)])   # rows: defect x,y,z in crystal axes
def Dxy(d, f):
    Dx = np.zeros((3, 3)); Dx[0, 0] = d; Dx[1, 1] = -d; Dx[0, 2] = Dx[2, 0] = f/2
    Dy = np.zeros((3, 3)); Dy[0, 1] = Dy[1, 0] = -d; Dy[1, 2] = Dy[2, 1] = f/2
    return R.T @ Dx @ R, R.T @ Dy @ R
def T1_bulk(C, rho, d_Hz, f_Hz, nu):
    w_ = 2*np.pi*nu
    Dx, Dy = Dxy(2*np.pi*d_Hz, 2*np.pi*f_Hz)
    I = bulk(C, rho, [Dx, Dy])
    nS = w_**4/((2*np.pi)**3*rho)*(I[1]+I[2])
    return 1/(np.pi*hbar*nS/w_), I
rho_d = 3515.0
C_d = Ctensor(1079e9, 124e9, 578e9)
# isotropic self-test (c11-c12 = 2 c44) against the closed form
vt, vl = 12.0e3, 18.0e3
C_iso = Ctensor(rho_d*vl**2, rho_d*(vl**2-2*vt**2), rho_d*vt**2)
T_iso, _ = T1_bulk(C_iso, rho_d, 1.3e15, -0.25e15, 46e9)
dw, fw, w_ = 2*np.pi*1.3e15, 2*np.pi*0.25e15, 2*np.pi*46e9
T_cf = 1/(2*hbar*(dw**2+fw**2/4)*w_**3/(np.pi*rho_d)*(1/(5*vt**5)+2/(15*vl**5)))
P(f"self-test isotropic medium: Christoffel integration {T_iso*1e9:.3f} ns vs closed form (C5) {T_cf*1e9:.3f} ns")
for nu in (46e9, 48e9, 50e9):
    T, I = T1_bulk(C_d, rho_d, 1.3e15, -0.25e15, nu)
    P(f"diamond (c11,c12,c44 = 1079,124,578 GPa), [111] defect, d=1.3, f=-0.25 PHz, {nu/1e9:.0f} GHz: T1(T->0) = {T*1e9:.1f} ns")
T46, I46 = T1_bulk(C_d, rho_d, 1.3e15, -0.25e15, 46e9)
Tp, _ = T1_bulk(C_d, rho_d, 1.3e15, +0.25e15, 46e9)
Tf0, _ = T1_bulk(C_d, rho_d, 1.3e15, 0.0, 46e9)
Tk, _ = T1_bulk(C_d, rho_d, 1.3e15, -1.7e15, 46e9)
Tkp, _ = T1_bulk(C_d, rho_d, 1.3e15, +1.7e15, 46e9)
P(f"channel balance n_Sx/n_Sy = {I46[1]/I46[2]:.4f} (1 by symmetry)")
P(f"sensitivity to f at 46 GHz: f=0: {Tf0*1e9:.1f} ns; f=-0.25: {T46*1e9:.1f}; f=+0.25: {Tp*1e9:.1f}; f=-1.7: {Tk*1e9:.1f}; f=+1.7: {Tkp*1e9:.1f} ns")
# Voigt isotropic comparison
Gv = (1079e9-124e9+3*578e9)/5; Kv = (1079e9+2*124e9)/3
vtV, vlV = np.sqrt(Gv/rho_d), np.sqrt((Kv+4*Gv/3)/rho_d)
T_V = 1/(2*hbar*(dw**2+fw**2/4)*w_**3/(np.pi*rho_d)*(1/(5*vtV**5)+2/(15*vlV**5)))
P(f"Voigt-isotropic diamond (v_t={vtV:.0f}, v_l={vlV:.0f} m/s): {T_V*1e9:.1f} ns ; anisotropic/Voigt = {T46/T_V:.3f}")
P(f"Klotz isotropic choice (E=1050 GPa, nu=0.2: v_t=11156, v_l=18218): 26.3 ns ; anisotropic/Klotz-isotropic = {T46*1e9/26.3:.2f}")
# effective susceptibility implied by measurements
P("-- effective dynamic susceptibility implied by measured bulk rates (f/d kept at -0.19):")
for name, nu, Tmeas in (("Jahnke 1/(101 ns), Delta=2.4 K*kB/h=50 GHz", 50e9, 101e-9),
                        ("Kuruma 34 ns at 4.4 K, 46 GHz", 46e9, 34e-9/np.tanh(hbar*2*np.pi*46e9/(2*kB*4.4))),
                        ("Kuruma 34 ns at 4.4 K, 50 GHz", 50e9, 34e-9/np.tanh(hbar*2*np.pi*50e9/(2*kB*4.4)))):
    T, _ = T1_bulk(C_d, rho_d, 1.3e15, -0.25e15, nu)
    P(f"   {name}: measured T1^0 = {Tmeas*1e9:.0f} ns, first principles {T*1e9:.1f} ns, rate ratio {Tmeas/T:.2f}, d_eff = {1.3/np.sqrt(Tmeas/T):.2f} PHz/strain")
# silicon displacement and strain LDOS: anisotropy factor
rho_s = 2329.0; C_s = Ctensor(165.7e9, 63.9e9, 79.6e9)
Is = bulk(C_s, rho_s, [np.diag([1.0, 0, 0])])
Gs = (165.7e9-63.9e9+3*79.6e9)/5; Ks = (165.7e9+2*63.9e9)/3
vts, vls = np.sqrt(Gs/rho_s), np.sqrt((Ks+4*Gs/3)/rho_s)
P(f"silicon (165.7, 63.9, 79.6 GPa): displacement-LDOS trace, anisotropic/Voigt-isotropic = {Is[0]/(4*np.pi*(1/vls**3+2/vts**3)):.3f}")
E_u, nu_u = 170e9, 0.27
vtu, vlu = np.sqrt(E_u/(2*rho_s*(1+nu_u))), np.sqrt(E_u*(1-nu_u)/(rho_s*(1+nu_u)*(1-2*nu_u)))
P(f"silicon, the user's isotropic model (E=170 GPa, nu=0.27: v_t={vtu:.0f}, v_l={vlu:.0f}): anisotropic/model displacement LDOS = {Is[0]/(4*np.pi*(1/vlu**3+2/vtu**3)):.3f}")
P(f"silicon strain LDOS (eps_xx along [100]): anisotropic/Voigt = {Is[1]/(4*np.pi*(1/(5*vls**5)+2/(15*vts**5))):.3f}")

# =============================================================== D
P("\n=== D. In-gap LDOS of a finite lossless crystal between absorbing leads ===")
wq = 0.5*(w_edge_lo+w_edge_hi)
cq = ((K1+K2-m1*wq**2)*(K1+K2-m2*wq**2)-K1**2-K2**2)/(2*K1*K2)
kappa = np.arccosh(abs(cq))
P(f"gap centre w={wq:.4f}: complex band cos(qa)={cq:.4f} -> kappa*a = {kappa:.4f}")
def ldos_centre(Nc, NL=6000, eta=4e-3, Kl=3.0, ml=1.0):
    n = 2*NL+2*Nc
    mass = np.concatenate((np.full(NL, ml), np.tile([m1, m2], Nc), np.full(NL, ml)))
    spr = np.zeros(n-1, complex)
    for i in range(n-1):
        if i < NL-1 or i >= NL+2*Nc: spr[i] = Kl*(1-1j*eta)          # lossy lead springs
        elif i == NL-1 or i == NL+2*Nc-1: spr[i] = K2                 # contact springs
        else: spr[i] = K1 if (i-NL) % 2 == 0 else K2                  # lossless crystal
    diag = -wq**2*mass.astype(complex)
    diag[:-1] += spr; diag[1:] += spr
    ab = np.zeros((3, n), complex); ab[1] = diag; ab[0, 1:] = -spr; ab[2, :-1] = -spr
    j = NL+Nc - (Nc % 2)                                              # an m1 site at the centre
    f = np.zeros(n, complex); f[j] = 1.0
    u = solve_banded((1, 1), ab, f)
    return 2*wq/np.pi*u[j].imag
Ncs = np.array([4, 8, 12, 16, 20, 24, 28])
ld = np.array([ldos_centre(nc) for nc in Ncs])
slope = np.polyfit(Ncs, np.log(ld), 1)[0]
for nc, v in zip(Ncs, ld): P(f"   N_cells={nc:2d}: centre LDOS = {v:.3e}")
P(f"fitted d ln(LDOS)/dN = {slope:.4f} ; prediction -kappa*a = {-kappa:.4f}")
ld2 = ldos_centre(16, eta=2e-3)
P(f"independence of the lead loss: N=16, eta=4e-3 -> {ld[3]:.3e}; eta=2e-3 -> {ld2:.3e}")
fig, ax = plt.subplots(figsize=(3.45, 2.2))
ax.semilogy(Ncs, ld, 'o', ms=3.5, label="finite crystal, lossless, absorbing leads")
ax.semilogy(Ncs, ld[0]*np.exp(-kappa*(Ncs-Ncs[0])), 'k--', lw=0.8, label=r"$\propto e^{-\kappa a N}$ (complex band)")
ax.set_xlabel("number of cells $N$ (emitter at centre)", fontsize=7); ax.set_ylabel("in-gap LDOS at centre", fontsize=7)
ax.tick_params(labelsize=7); ax.legend(fontsize=6, frameon=False)
plt.tight_layout(); plt.savefig("figE_gap.pdf"); plt.close()
open("results_exact.txt", "w").write("\n".join(out))
