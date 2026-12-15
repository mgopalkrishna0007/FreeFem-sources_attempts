"""verify_gap.py -- physical in-gap LDOS of a FINITE phononic crystal attached to bulk leads (1-D model).
   A diatomic segment of Nc cells sits between two long monatomic leads. The bond-strain LDOS at the centre, at a mid-gap
   frequency, is compared with exp(-kappa*Nc) from the complex band structure, and with what a loss factor would report."""
import numpy as np
out=[]
def P(*a):
    s=" ".join(str(x) for x in a); print(s,flush=True); out.append(s)
m1,m2,K=1.0,2.5,1.0; Nl=1400; w0=1.15
cosQ=1-(2*K*(m1+m2)*w0**2-m1*m2*w0**4)/(2*K**2); kappa=np.arccosh(abs(cosQ))
P(f"gap of the diatomic chain: {np.sqrt(2*K/m2):.3f} ... {np.sqrt(2*K/m1):.3f}; mid-gap w0={w0}; cos(Q)={cosQ:.3f} -> kappa = {kappa:.3f} per cell")
nbulk=(2*w0**2/(np.pi*K))/np.sqrt(4*K/m1-w0**2)          # bond-strain LDOS of the infinite monatomic lead
P(f"bulk (lead) strain LDOS at w0: {nbulk:.4f}")
P("Nc | F_true (Gaussian sigma=0.01, no tails) | exp(-kappa*Nc) scaled | F reported with loss factor eta=1e-2 | eta=1e-3")
ref=None
for Nc in (2,4,6,8,10,12,16):
    masses=np.concatenate([np.full(Nl,m1),np.tile([m1,m2],Nc),np.full(Nl,m1)]); N=len(masses)
    Km=np.zeros((N,N)); i=np.arange(N-1)
    Km[i,i]+=K; Km[i+1,i+1]+=K; Km[i,i+1]-=K; Km[i+1,i]-=K
    mi=1/np.sqrt(masses); ev,V=np.linalg.eigh(mi[:,None]*Km*mi[None,:]); w=np.sqrt(np.clip(ev,0,None)); U=mi[:,None]*V
    j=Nl+Nc-1                                              # centre bond of the crystal segment
    sel=w>1e-9; s2=(U[j+1,sel]-U[j,sel])**2; ww=w[sel]
    sig=0.01; nG=np.sum(s2*np.exp(-(w0-ww)**2/(2*sig**2))/(sig*np.sqrt(2*np.pi)))
    def lor(eta): g=eta*ww/2; return np.sum(s2*(g/np.pi)/((w0-ww)**2+g**2))
    F=nG/nbulk
    if ref is None: ref=F/np.exp(-kappa*Nc)
    P(f"{Nc:2d} | {F:.3e} | {ref*np.exp(-kappa*Nc):.3e} | {lor(1e-2)/nbulk:.3e} | {lor(1e-3)/nbulk:.3e}")
open("results_gap.txt","w").write("\n".join(out))
