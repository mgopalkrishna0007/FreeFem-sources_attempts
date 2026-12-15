"""verify_primary.py -- checks against the PRIMARY papers (Meesala, Klotz PRL, Kepesidis, Jahnke), revision 5"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

hbar = 1.054571817e-34; kB = 1.380649e-23; h = 2*np.pi*hbar
rho = 3515.0
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
def coth(x): return 1/np.tanh(x)
def speeds(E, nu):
    return np.sqrt(E/rho/(2*(1+nu))), np.sqrt(E*(1-nu)/(rho*(1+nu)*(1-2*nu)))
ct, cl = speeds(1050e9, 0.2)
P(f"Klotz velocities (E=1050 GPa, nu=0.2): c_t={ct:.0f}, c_l={cl:.0f} m/s")

# ---- 1. Klotz published Eq.(7): (T1^B)^-1 = h[a^2+(b/2)^2]/(pi rho)(1/(5vt^5)+2/(15vl^5)) Delta^3 coth(hbar Delta/2kT)
def klotz7(a_Hz, b_Hz, nuGS, T, vt=ct, vl=cl):
    D = 2*np.pi*nuGS
    return h*(a_Hz**2+(b_Hz/2)**2)/(np.pi*rho)*(1/(5*vt**5)+2/(15*vl**5))*D**3*coth(hbar*D/(2*kB*T))
P("\n=== 1. Klotz PRL Eq.(7) as printed in the published PRL ===")
G = klotz7(1.3e15, 1.7e15, 46e9, 1e-3); P(f"T1B0 (46 GHz, T->0) = {1e9/G:.1f} ns   (PRL: 233 ns)")
G = klotz7(1.3e15, 1.7e15, 72e9, 9.5);  P(f"T1B (72 GHz, 9.5 K) = {1e9/G:.2f} ns  (paper: 11 ns)")
s = (klotz7(1.3e15, 1.7e15, 87e9, 17.0)-klotz7(1.3e15, 1.7e15, 87e9, 8.0))/9.0
P(f"Eq.(7) bulk slope at 87 GHz, 8-17 K: {s/1e6:.1f} x1e6 1/(s K)  (PRL Fig.4b: 15 +- 1 MHz/K)")
s46 = (klotz7(1.3e15, 1.7e15, 46e9, 20)-klotz7(1.3e15, 1.7e15, 46e9, 6))/14
P(f"Eq.(7) bulk slope at 46 GHz: {s46/1e6:.2f} x1e6 1/(s K); Kuruma 0.68 MHz/K x 2pi = {0.68*2*np.pi:.2f}")

# ---- 2. first principles (= Kepesidis C5)
def fp(d_Hz, f_Hz, nuGS, vt, vl):
    w = 2*np.pi*nuGS; dw = 2*np.pi*d_Hz; fw = 2*np.pi*f_Hz
    G = 2*hbar*(dw**2+fw**2/4)*w**3/(np.pi*rho)*(1/(5*vt**5)+2/(15*vl**5))
    return 1e9/G
v = 1.8e4
P("\n=== 2. First-principles bulk T1(T->0), formula = Kepesidis (C5) ===")
a1 = fp(1.3e15, 0.25e15, 46e9, ct, cl); a2 = fp(1.3e15, 0.25e15, 46e9, v/np.sqrt(2), v)
a3 = fp(1.3e15, 1.7e15, 46e9, ct, cl); a4 = fp(1.0e15, 0.0, 50e9, v/np.sqrt(2), v); a5 = fp(1.0e15, 0.0, 45e9, v/np.sqrt(2), v)
P(f"Meesala d=1.3, f=-0.25 PHz, Klotz velocities, 46 GHz: {a1:.1f} ns")
P(f"same, Kepesidis velocities: {a2:.1f} ns")
P(f"Klotz inputs d=1.3, 'beta'=1.7 PHz, Klotz velocities, 46 GHz: {a3:.1f} ns")
P(f"Kepesidis g=1 PHz (f=0), 50 GHz: {a4:.1f} ns;  45 GHz: {a5:.1f} ns -> Gamma/2pi = {1e3/(2*np.pi*a5):.2f} MHz (quoted 1.78)")
P(f"ratio Klotz Eq.(7)/first principles, same inputs: {233.8/a3:.2f}  (4 pi = {4*np.pi:.2f})")

# ---- 3. Jahnke
P("\n=== 3. Jahnke (primary) ===")
P("1/gamma+ = 101 (exp(2.4/T)-1) ns -> spontaneous amplitude 1/(101 ns)")
for nu in (46e9, 50e9):
    x = hbar*2*np.pi*nu/(2*kB)
    P(f"slope 9.9 MHz/K at {nu/1e9:.0f} GHz -> T1^0 ~ {1e9/(0.0099e9*x):.0f} ns")

# ---- 4. Meesala
P("\n=== 4. Meesala (primary) ===")
P("Eq.(4) with (2),(A4): Delta = sqrt(lam^2+4[d(exx-eyy)+f ezx]^2+4[-2d exy+f eyz]^2); printed Eqs.(6),(7) swap the f labels.")
P("f_gs = -250 THz/strain (App. B4); Klotz beta = -1.7 PHz equals Meesala (t_par,u - t_par,g).")

# ---- figure
vals = [a1, a2, a4, 101.0, 34*coth(hbar*2*np.pi*46e9/(2*kB*4.4)),
        1e9/(2*np.pi*0.68e6*hbar*2*np.pi*46e9/(2*kB)), 1e9/klotz7(1.3e15, 1.7e15, 46e9, 1e-3)]
labels = ["first principles: Meesala $d,f$,\nKlotz velocities (46 GHz)", "first principles: Meesala $d,f$,\nKepesidis velocities (46 GHz)",
          "Kepesidis (C5), $g$=2$\\pi\\,$1 PHz\n(50 GHz)", "Jahnke: 1/(101 ns) amplitude", "Kuruma bulk $T_1$(4.4 K)$\\times$coth",
          "Kuruma bulk slope (assumed $\\Gamma/2\\pi$)", "Klotz Eq.(7), published"]
cols = ["#c0392b", "#e67e22", "#e67e22", "#27ae60", "#27ae60", "#27ae60", "#2980b9"]
fig, ax = plt.subplots(figsize=(3.45, 2.7))
ypos = np.arange(len(vals))[::-1]
ax.barh(ypos, vals, color=cols, height=0.62)
ax.set_xscale("log"); ax.set_xlim(8, 700)
ax.set_yticks(ypos); ax.set_yticklabels(labels, fontsize=5.3)
ax.set_xlabel(r"bulk diamond $T_1(T\!\to\!0)$ (ns)", fontsize=7); ax.tick_params(axis='x', labelsize=7)
for yy, vv in zip(ypos, vals): ax.text(vv*1.08, yy, f"{vv:.0f}", va="center", fontsize=6)
plt.tight_layout(); plt.savefig("figB_audit.pdf"); plt.close()
P("Figure B values (ns):", [round(float(x), 1) for x in vals])
open("results_primary.txt", "w").write("\n".join(out))
