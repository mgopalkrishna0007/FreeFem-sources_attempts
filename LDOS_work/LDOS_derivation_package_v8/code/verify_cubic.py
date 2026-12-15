"""verify_cubic.py -- bulk displacement and strain LDOS of a CUBIC crystal by Christoffel integration over directions.
   n_S^bulk(w) = w^4/(8 pi^3 rho) * sum_p Int dOmega |D_ij khat_i e^p_j|^2 / v_p(khat)^5
   n_u^bulk(w) = w^2/(8 pi^3 rho) * sum_p Int dOmega |ehat.e^p|^2 / v_p^3"""
import numpy as np
hbar=1.054571817e-34; kB=1.380649e-23
out=[]
def P(*a):
    s=" ".join(str(x) for x in a); print(s); out.append(s)

def directions(nth=240,nph=480):
    x,wx=np.polynomial.legendre.leggauss(nth)
    ph=(np.arange(nph)+0.5)*2*np.pi/nph
    ct,phg=np.meshgrid(x,ph,indexing='ij'); st=np.sqrt(1-ct**2)
    k=np.stack([st*np.cos(phg),st*np.sin(phg),ct],-1).reshape(-1,3)
    wgt=(wx[:,None]*np.full(nph,2*np.pi/nph)[None,:]).reshape(-1)
    return k,wgt
def christoffel(k,C11,C12,C44,rho):
    G=np.einsum('ni,nj->nij',k,k)*(C12+C44)
    for i in range(3): G[:,i,i]=C11*k[:,i]**2+C44*(1-k[:,i]**2)
    ev,vec=np.linalg.eigh(G)              # vec[n,:,p]
    return np.sqrt(ev/rho),vec
def angular(C11,C12,C44,rho,Dlist):
    k,wgt=directions(); v,e=christoffel(k,C11,C12,C44,rho)
    IS=[]
    for D in Dlist:
        s=np.einsum('ni,ij,njp->np',k,D,e)            # D_ij k_i e_j
        IS.append(np.sum(wgt[:,None]*s**2/v**5))
    Iu=np.sum(wgt[:,None]/v**3)/3.0                     # per Cartesian direction (cubic symmetry)
    return np.array(IS),Iu
def Dx(d,f):
    D=np.zeros((3,3)); D[0,0]=d; D[1,1]=-d; D[0,2]=D[2,0]=f/2; return D
def Dy(d,f):
    D=np.zeros((3,3)); D[0,1]=D[1,0]=-d; D[1,2]=D[2,1]=f/2; return D
R111=np.array([[-1,-1,2],[-1,1,0],[1,1,1]],float); R111/=np.linalg.norm(R111,axis=1)[:,None]   # rows: x,y,z of the defect in crystal axes
def to_crystal(D,R): return R.T@D@R
def coth(x): return 1/np.tanh(x)

mats={"diamond":(1079e9,124e9,578e9,3515.0),"silicon":(165.7e9,63.9e9,79.6e9,2329.0)}
# ---- check against the isotropic closed form (C11-C12=2C44)
C44=500e9; C12=100e9; C11=C12+2*C44; rho=3500.
(Ix,Iy),Iu=angular(C11,C12,C44,rho,[Dx(1,0.3),Dy(1,0.3)])
vl=np.sqrt(C11/rho); vt=np.sqrt(C44/rho)
exact=4*np.pi*(1+0.3**2/4)*(4/15/vl**5+2/5/vt**5)
P(f"isotropic check: I_Sx/exact={Ix/exact:.6f}, I_Sy/exact={Iy/exact:.6f}; I_u/exact={Iu/(4*np.pi/3*(1/vl**3+2/vt**3)):.6f}")

res={}
for name,(C11,C12,C44,rho) in mats.items():
    P(f"\n=== {name}: C11={C11/1e9:.1f}, C12={C12/1e9:.1f}, C44={C44/1e9:.1f} GPa, rho={rho:.0f};  anisotropy A=2C44/(C11-C12)={2*C44/(C11-C12):.3f} ===")
    for lab,R in (("defect axis [111]",R111),("defect axis [001] (cell axes)",np.eye(3))):
        d,f=1.0,-0.25/1.3
        (Ix,Iy),Iu=angular(C11,C12,C44,rho,[to_crystal(Dx(d,f),R),to_crystal(Dy(d,f),R)])
        # equivalent isotropic 'bracket': (Ix+Iy)/(4pi) per d^2
        P(f"{lab}: I_Sx={Ix:.4e}, I_Sy={Iy:.4e} (per d^2, f/d=-0.19);  sum/(4 pi)={(Ix+Iy)/(4*np.pi):.4e}")
        res[(name,lab)]=(Ix+Iy,Iu,rho)
    P(f"displacement: I_u = {Iu:.4e} -> n_u,ii^bulk = w^2 I_u/(8 pi^3 rho)")

# ---- diamond SiV bulk rate with Meesala's d, f
P("\n=== diamond SiV, anisotropic bulk rate, Gamma0 = (pi hbar/w) (n_Sx+n_Sy), d=2pi*1.3 PHz, f=2pi*(-0.25) PHz ===")
I,Iu,rho=res[("diamond","defect axis [111]")]
dw=2*np.pi*1.3e15
T0={}
for nu in (46e9,50e9):
    w=2*np.pi*nu
    nS=w**4/(8*np.pi**3*rho)*I*dw**2
    G0=np.pi*hbar/w*nS
    T0[nu]=1e9/G0
    P(f"nu={nu/1e9:.0f} GHz: T1(T->0) = {1e9/G0:.1f} ns;  T1(4.4 K) = {1e9/(G0*coth(hbar*w/(2*kB*4.4))):.1f} ns;  T1(5 K) = {1e9/(G0*coth(hbar*w/(2*kB*5.0))):.1f} ns")
# isotropic comparisons at 46 GHz
def iso(vt,vl,nu,d=1.3e15,f=0.25e15):
    w=2*np.pi*nu; dw=2*np.pi*d; fw=2*np.pi*f
    return 1e9/(2*hbar*(dw**2+fw**2/4)*w**3/(np.pi*rho)*(1/(5*vt**5)+2/(15*vl**5)))
P(f"isotropic formula, Klotz velocities (11156, 18218): {iso(11156,18218,46e9):.1f} ns; Kepesidis velocities (12728, 18000): {iso(12728,18000,46e9):.1f} ns")
# ---- effective coupling required by experiments
P("\n=== effective dynamic coupling implied by measured bulk T1 (single-phonon assumption) ===")
for lab,T,Texp,nu in (("Jahnke T1=39 ns at 5 K (50 GHz)",5.0,39.0,50e9),("Kuruma T1=34 ns at 4.4 K (46 GHz)",4.4,34.0,46e9),("Kuruma T1=34 ns at 4.4 K (50 GHz)",4.4,34.0,50e9),("Jahnke fit 1/(101 ns) as T->0 amplitude (50 GHz)",None,101.0,50e9)):
    w=2*np.pi*nu
    Tth=T0[nu]/(coth(hbar*w/(2*kB*T)) if T else 1.0)
    P(f"{lab}: theory {Tth:.1f} ns vs {Texp:.0f} ns -> rate ratio theory/exp = {Texp/Tth:.2f} -> d_eff = {1.3/np.sqrt(Texp/Tth):.2f} PHz/strain")
open("results_cubic.txt","w").write("\n".join(out))
