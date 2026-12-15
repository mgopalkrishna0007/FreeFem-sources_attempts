"""verify_quantum.py -- exact single-excitation quantum dynamics of an emitter strain-coupled to a 1-D elastic chain
   versus the golden-rule formula  Gamma = (pi Xi^2/(hbar w)) n_S(w)   (hbar = 1).
   Tests (i) the prefactor, (ii) Kepesidis Eq.(10)+(17) versus Eq.(19) for a semi-infinite beam, (iii) Markov breakdown at a band edge."""
import numpy as np
out=[]
def P(*a):
    s=" ".join(str(x) for x in a); print(s); out.append(s)

def chain(N, m=1.0, K=1.0, a=1.0, m2=None):
    """free-ended chain; returns mass-normalised modes U[:,n], frequencies w[n]"""
    masses=np.full(N,m)
    if m2 is not None: masses[1::2]=m2
    Km=np.zeros((N,N))
    for i in range(N-1):
        Km[i,i]+=K; Km[i+1,i+1]+=K; Km[i,i+1]-=K; Km[i+1,i]-=K
    Mih=1/np.sqrt(masses)
    ev,V=np.linalg.eigh(Mih[:,None]*Km*Mih[None,:])
    return np.sqrt(np.clip(ev,0,None)), Mih[:,None]*V, masses, Km

def exact_decay(w, U, j, wq, Xi, a=1.0, tmax=None, c=1.0):
    """emitter coupled to bond strain s=(u_{j+1}-u_j)/a ; RWA single-excitation sector"""
    sel=w>1e-9
    s=(U[j+1,sel]-U[j,sel])/a
    g=Xi*s/np.sqrt(2*w[sel])
    n=len(g); H=np.zeros((n+1,n+1)); H[0,0]=wq; H[0,1:]=g; H[1:,0]=g; H[np.arange(1,n+1),np.arange(1,n+1)]=w[sel]
    E,Vv=np.linalg.eigh(H); p=Vv[0,:]**2
    t=np.linspace(0,tmax,400)
    amp=(p[None,:]*np.exp(-1j*np.outer(t,E))).sum(1)
    Pe=np.abs(amp)**2
    # fit the exponential part between Pe=0.9 and 0.35
    msk=(Pe<0.9)&(Pe>0.35)
    if msk.sum()<5: return np.nan, t, Pe
    first=np.argmax(Pe<0.35) if (Pe<0.35).any() else len(t)
    msk[first:]=False
    sl=np.polyfit(t[msk],np.log(Pe[msk]),1)[0]
    return -sl, t, Pe

def nS_modesum(w,U,j,wq,eta,a=1.0):
    sel=w>1e-9; s=(U[j+1,sel]-U[j,sel])/a; gam=eta*w[sel]/2
    return np.sum(s**2*(gam/np.pi)/((wq-w[sel])**2+gam**2))

# ---------- (i) prefactor, deep inside a long chain, against the ANALYTIC infinite-chain strain LDOS
P("=== (i) exact dynamics vs golden rule, monatomic chain (N=3000), emitter at the centre bond ===")
P("   analytic bond-strain LDOS of the infinite chain: n_S = (2 w^2/(pi K a^2)) / sqrt(4K/m - w^2)")
N=3000; w,U,ms,Km=chain(N)
j=N//2
for wq in (0.3,1.0,1.4):
    nS=(2*wq**2/np.pi)/np.sqrt(4-wq**2)
    G1=np.pi*1.0/wq*nS
    vg=np.cos(np.arcsin(wq/2))
    nS_h=nS_modesum(w,U,j,wq,eta=0.01)
    for Gt in (2e-3,1e-3):
        Xi=np.sqrt(Gt/G1)
        G,t,Pe=exact_decay(w,U,j,wq,Xi,tmax=min(1.3/Gt,0.9*(N/2)/vg))
        P(f"w_q={wq:3.1f}, Gamma_GR={Gt:.1e}: Gamma_exact/Gamma_GR = {G/Gt:.3f}")
    P(f"      (a Lorentzian mode sum with loss factor eta=0.01 overestimates n_S by {100*(nS_h/nS-1):.1f}% here: non-resonant tails)")

# ---------- (ii) semi-infinite beam: Kepesidis (10)+(17) vs (19)
P("\n=== (ii) semi-infinite beam (free end), continuum regime; J = Gamma ===")
P("   Eq.(10)+(17):  J = 2 g^2 w sin^2(w x/v)/(rhoA v^3) ;   Eq.(19): J = g^2 w sin^2(w x/v)/(2 rhoA v^3)   (hbar=1)")
N=6000; w,U,ms,Km=chain(N); v=1.0; rhoA=1.0
wq=0.12
for xb in (6,10,13,17,20):     # bond j sits between sites j and j+1 -> x = j+1/2 from the free end (site 0 at x=0... free end at -1/2)
    x=xb+1.0                 # distance of bond centre from the free end (end is half a spacing beyond site 0)
    g=0.03
    J1017=2*g**2*wq*np.sin(wq*x/v)**2/(rhoA*v**3)
    J19=g**2*wq*np.sin(wq*x/v)**2/(2*rhoA*v**3)
    G,t,Pe=exact_decay(w,U,xb,wq,g,tmax=min(1.3/J1017,5000))
    P(f"x={x:4.1f}: exact Gamma={G:.3e} | (10)+(17): {J1017:.3e} (ratio {G/J1017:.3f}) | (19): {J19:.3e} (ratio {G/J19:.2f})")

# ---------- (iii) Markov breakdown near a band edge and inside a gap (diatomic chain)
P("\n=== (iii) diatomic chain (m2=2.5): band edge and gap ===")
N=3000; w,U,ms,Km=chain(N,m2=2.5)
w_ac=np.sqrt(2/2.5); w_op=np.sqrt(2/1.0); P(f"acoustic band top {w_ac:.4f}, optical band bottom {w_op:.4f}")
j=N//2
for wq,label in ((0.5,"mid acoustic band"),(w_ac-0.01,"just below band edge"),(w_ac+0.02,"just inside gap"),(1.15,"mid gap"),(1.55,"optical band")):
    nS=nS_modesum(w,U,j,wq,eta=0.004)
    Xi=0.03
    G_gr=np.pi*Xi**2/wq*nS
    G,t,Pe=exact_decay(w,U,j,wq,Xi,tmax=2500)
    P(f"{label:22s} w_q={wq:.3f}: golden rule with loss-factor LDOS (eta=0.004)={G_gr:.3e}; exact: P_e(t=2500)={Pe[-1]:.3f}, fitted Gamma={'%.3e'%G if G==G else 'no exponential decay'}")
open("results_quantum.txt","w").write("\n".join(out))
