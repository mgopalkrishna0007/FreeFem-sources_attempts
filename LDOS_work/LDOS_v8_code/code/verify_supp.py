"""verify_supp.py -- checks of the user-supplied excerpts (rev. 4)"""
import numpy as np, itertools
hbar=1.054571817e-34; kB=1.380649e-23
out=[]
def P(*a):
    s=" ".join(str(x) for x in a); print(s); out.append(s)
rho=3515.0

# ---------------- A. Klotz published Eq.(7) as supplied, with the supplied constants
P("=== A. Klotz Eq.(7) as supplied ===")
E=1050e9; nu=0.2
ct_f=np.sqrt(E/(2*rho*(1+nu))); cl_f=np.sqrt(E*(1-nu)/(rho*(1+nu)*(1-2*nu)))
P(f"isotropic formulas: c_t={ct_f:.0f}, c_l={cl_f:.0f} m/s; supplied: c_t=11147, c_l=17543")
P(f"sqrt(c11/rho) with c11=1079 GPa = {np.sqrt(1.079e12/rho):.0f} m/s  (close to the supplied c_l)")
def eq7(ct,cl,alpha_w,beta_w,D, coupling_is_energy_over_hbar=True):
    a=hbar*alpha_w; b=hbar*beta_w
    return D**3/(2*np.pi*rho*hbar)*(a**2*(2/15/ct**5+1/15/cl**5)+b**2*(1/10/ct**5+1/15/cl**5))
D=2*np.pi*46e9; aw=2*np.pi*1.3e15; bw=2*np.pi*1.7e15
for name,(ct,cl) in (("isotropic formula speeds",(ct_f,cl_f)),("supplied speeds",(11147.,17543.))):
    G=eq7(ct,cl,aw,bw,D)
    P(f"Eq.(7) as supplied, {name}: T1B0 = {1e9/G:.1f} ns  (quoted 233 ns, FEM 209 ns)")
# what overall factor would be needed?
G=eq7(11147.,17543.,aw,bw,D); P(f"required extra factor on the rate to reach 233 ns: {G*233e-9:.3f}   (1/ that = {1/(G*233e-9):.3f})")
# isotropic angular structure of the alpha-bracket: per-channel T:L must be 3:2 for these operators
P("alpha-bracket as supplied: T:L = (2/15):(1/15) = 2:1 ;  isotropic averages need 3:2 (T 2/5 : L 4/15 per channel)")

# ---------------- B. Meesala Eq.(6) pairing vs B4 under signed axis permutations
P("\n=== B. Is Meesala Eq.(6) pairing equivalent to Eq.(B4) by an axis relabelling? ===")
rng=np.random.default_rng(3)
def Q_B4(e,d,f):   # sum of squares of the two E_g channels, B4 pairing
    return (d*(e[0,0]-e[1,1])+f*e[2,0])**2+(-2*d*e[0,1]+f*e[1,2])**2
def Q_E6(e,d,f):   # Eq.(6) pairing
    return (d*(e[0,0]-e[1,1])+f*e[1,2])**2+(-2*d*e[0,1]+f*e[2,0])**2
d,f=1.3,-1.7
found=[]
perms=list(itertools.permutations(range(3)))
for perm in perms:
    for signs in itertools.product((1,-1),repeat=3):
        R=np.zeros((3,3))
        for i,p in enumerate(perm): R[i,p]=signs[i]
        for sf in (1,-1):
            ok=True
            for _ in range(20):
                e=rng.normal(size=(3,3)); e=(e+e.T)/2
                if abs(Q_B4(R@e@R.T,d,sf*f)-Q_E6(e,d,f))>1e-9*max(1,abs(Q_E6(e,d,f))): ok=False;break
            if ok: found.append((perm,signs,sf,round(np.linalg.det(R))))
P(f"signed-permutation relabellings (48) x f-sign (2) that map B4 onto Eq.(6): {len(found)} found")
for x in found[:6]: P("   ",x)
if not found: P("   none: Eq.(6) is NOT equivalent to (B4) by any axis relabelling, even allowing f -> -f")
# is Eq.(6) equal to B4 only when cross terms vanish?
e=rng.normal(size=(3,3)); e=(e+e.T)/2
P(f"random strain: Q_B4={Q_B4(e,d,f):.4f}, Q_E6={Q_E6(e,d,f):.4f}; isotropic average difference = 0 (cross terms average out)")

# ---------------- C. Kuruma SI constants against Fig. 4b (plotted in MHz = Gamma/2pi)
P("\n=== C. Kuruma SI: Gamma/2pi = A + B*T + D*T^5 with B=0.15 MHz/K, D=8.9e-7 MHz/K^5 ===")
for T in (6,12,16,20):
    P(f"T={T:2d} K:  B*T = {0.15*T:5.2f} MHz,  D*T^5 = {8.9e-7*T**5:5.2f} MHz,  sum = {0.15*T+8.9e-7*T**5:5.2f} MHz   (Fig.4b red curve ~ 1.0, 2.2, 3.4, 5.3 MHz by eye)")
P(f"two-phonon share at 20 K: {100*8.9e-7*20**5/(0.15*20+8.9e-7*20**5):.0f}% ;  crossover T where D T^5 = B T : {(0.15/8.9e-7)**0.25:.1f} K")

# ---------------- D. Blochl tetrahedron DOS (C2-C4) validated on a simple-cubic band
P("\n=== D. Blochl tetrahedron DOS formulas (C2)-(C4) as supplied, test band E=-2(cos kx+cos ky+cos kz) ===")
def tet_dos(Es, Egrid, frac):
    e=np.sort(Es); e1,e2,e3,e4=e
    out=np.zeros_like(Egrid)
    e21,e31,e41,e32,e42,e43=e2-e1,e3-e1,e4-e1,e3-e2,e4-e2,e4-e3
    m=(Egrid>=e1)&(Egrid<e2)
    if e21>1e-14 and e31>1e-14 and e41>1e-14: out[m]=frac*3*(Egrid[m]-e1)**2/(e21*e31*e41)
    m=(Egrid>=e2)&(Egrid<e3)
    if e31>1e-14 and e41>1e-14 and e32>1e-14 and e42>1e-14:
        x=Egrid[m]-e2
        out[m]=frac*((3*e21+6*x)/(e31*e41)-3*(e31+e42)*x**2/(e32*e42*e31*e41))
    m=(Egrid>=e3)&(Egrid<=e4)
    if e41>1e-14 and e42>1e-14 and e43>1e-14: out[m]=frac*3*(e4-Egrid[m])**2/(e41*e42*e43)
    return out
N=20
k=2*np.pi*np.arange(N)/N
KX,KY,KZ=np.meshgrid(k,k,k,indexing='ij')
En=-2*(np.cos(KX)+np.cos(KY)+np.cos(KZ))
def Eat(i,j,l): return En[i%N,j%N,l%N]
# Kuhn split of a cube into 6 tetrahedra along the main diagonal (0,0,0)-(1,1,1)
corners=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1)]
tets=[]
for perm in itertools.permutations(range(3)):
    p=[(0,0,0)]; cur=[0,0,0]
    for ax in perm: cur[ax]=1; p.append(tuple(cur))
    tets.append(p)
Eg=np.linspace(-6.05,6.05,1201)
dos=np.zeros_like(Eg); frac=1.0/(6*N**3)
for i in range(N):
    for j in range(N):
        for l in range(N):
            for t in tets:
                Es=np.array([Eat(i+c[0],j+c[1],l+c[2]) for c in t])
                dos+=tet_dos(Es,Eg,frac)
dE=Eg[1]-Eg[0]
P(f"tetrahedron DOS integrates to {np.sum(dos)*dE:.4f} (expected 1)")
# reference: fine histogram
Nf=140; kf=2*np.pi*np.arange(Nf)/Nf
KXf,KYf,KZf=np.meshgrid(kf,kf,kf,indexing='ij'); Ef=-2*(np.cos(KXf)+np.cos(KYf)+np.cos(KZf))
hist,edges=np.histogram(Ef.ravel(),bins=120,range=(-6,6),density=True); cent=0.5*(edges[1:]+edges[:-1])
ref=np.interp(Eg,cent,hist)
mask=(np.abs(Eg)<5.0)
P(f"max |tetrahedron - histogram| / max(DOS) on |E|<5 : {np.max(np.abs(dos[mask]-ref[mask]))/np.max(ref):.3f}  (histogram noise ~ few %)")
P(f"DOS at band centre E=0: tetrahedron {np.interp(0,Eg,dos):.4f}, histogram {np.interp(0,cent,hist):.4f}  (literature simple-cubic value ~0.1155)")
open("results_supp.txt","w").write("\n".join(out))
