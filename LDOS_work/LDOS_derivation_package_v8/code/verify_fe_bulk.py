"""verify_fe_bulk.py -- homogeneous 3-D finite-element medium (trilinear hexahedra): point-force and force-dipole LDOS
   versus the continuum bulk laws, as a function of mesh resolution and dipole offset."""
import numpy as np, sys, time
sys.path.insert(0,'.')
from fe3d import homogeneous_modes
out=[]
def P(*a):
    s=" ".join(str(x) for x in a); print(s); out.append(s)
lam,mu,rho=1.0,1.0,1.0; vt=1.0; vl=np.sqrt(3.0); d,f=1.0,-0.25/1.3
N=176
g=(np.arange(N)+0.5)/N*2*np.pi-np.pi
gz=g[g>0]
Om=np.array([0.15,0.2,0.3,0.4,0.5,0.6,0.8])
offs=[1,2,3,4]                                   # dipole offset delta in units of h
acc_u=np.zeros(len(Om)); acc_e={m:np.zeros(len(Om)) for m in offs}; acc_s={m:np.zeros(len(Om)) for m in offs}
# resolvent check at one frequency
w0=0.4; etas=(0.10,0.05); epss=(0.02,0.01)
resH={e:[0j,0j] for e in etas}; resM={e:[0j,0j] for e in epss}
Dx=np.zeros((3,3)); Dx[0,0]=d; Dx[1,1]=-d; Dx[0,2]=Dx[2,0]=f/2
Dy=np.zeros((3,3)); Dy[0,1]=Dy[1,0]=-d; Dy[1,2]=Dy[2,1]=f/2
t0=time.time(); ntot=0
for kz in gz:
    KX,KY=np.meshgrid(g,g,indexing='ij')
    k=np.stack([KX.ravel(),KY.ravel(),np.full(KX.size,kz)],1)
    w,e=homogeneous_modes(k,lam,mu,rho)          # w[M,3], e[M,3,3]
    ntot+=len(k)
    ex2=np.abs(e[:,0,:])**2
    for i,O in enumerate(Om): acc_u[i]+=np.sum(ex2[w<O])
    for e_ in etas: resH[e_][0]+=np.sum(ex2/(w**2*(1-1j*e_)-w0**2))
    for e_ in epss: resM[e_][0]+=np.sum(ex2/(w**2-(w0+1j*e_)**2))
    for m in offs:
        sk=2*np.sin(k*m/2)/m                      # central-difference symbol along each axis  [M,3]
        s1=np.abs(sk[:,0,None]*e[:,0,:])**2       # S = d_x u_x
        sx=np.abs(np.einsum('ma,ab,mbp->mp',sk,Dx,e))**2+np.abs(np.einsum('ma,ab,mbp->mp',sk,Dy,e))**2
        for i,O in enumerate(Om):
            acc_e[m][i]+=np.sum(s1[w<O]); acc_s[m][i]+=np.sum(sx[w<O])
        if m==2:
            for e_ in etas: resH[e_][1]+=np.sum(s1/(w**2*(1-1j*e_)-w0**2))
            for e_ in epss: resM[e_][1]+=np.sum(s1/(w**2-(w0+1j*e_)**2))
norm=1.0/(ntot*rho)                               # (1/N) sum_k ... / m
P(f"k-points: {ntot} (half zone), time {time.time()-t0:.0f} s")
P("\n=== cumulative LDOS  N(Omega)=Int_0^Omega n dw : finite elements / continuum ===")
P("Omega*h/vt | elems per shear wavelength | displacement | strain d_x u_x, delta=1h, 2h, 3h, 4h | SiV-type (both channels), delta=1h, 2h")
for i,O in enumerate(Om):
    cu=O**3/(18*np.pi**2*rho)*(1/vl**3+2/vt**3)
    ce=O**5/(10*np.pi**2*rho)*(1/(5*vl**5)+2/(15*vt**5))
    cs=2*O**5/(10*np.pi**2*rho)*(d*d+f*f/4)*(4/(15*vl**5)+2/(5*vt**5))
    P(f"{O:5.2f} | {2*np.pi/O:5.1f} | {acc_u[i]*norm/cu:6.3f} | "+" ".join(f"{acc_e[m][i]*norm/ce:6.3f}" for m in offs)+" | "+" ".join(f"{acc_s[m][i]*norm/cs:6.3f}" for m in (1,2)))
P("\n=== frequency-domain (resolvent) route at w=0.4: (2w/pi) Im g divided by the continuum value ===")
cu=w0**2/(6*np.pi**2)*(1/vl**3+2/vt**3); ce=w0**4/(2*np.pi**2)*(1/(5*vl**5)+2/(15*vt**5))
def val(r): return 2*w0/np.pi*(r*norm).imag
P("damping model                         | displacement | strain d_x u_x (delta=2h)")
for e_ in etas: P(f"loss factor  K(1-i eta), eta={e_:5.3f}     | {val(resH[e_][0])/cu:6.3f}       | {val(resH[e_][1])/ce:6.3f}")
P(f"   extrapolated  2 n(eta/2) - n(eta)   | {(2*val(resH[etas[1]][0])-val(resH[etas[0]][0]))/cu:6.3f}       | {(2*val(resH[etas[1]][1])-val(resH[etas[0]][1]))/ce:6.3f}")
for e_ in epss: P(f"complex freq (w+i eps)^2, eps={e_:5.3f}   | {val(resM[e_][0])/cu:6.3f}       | {val(resM[e_][1])/ce:6.3f}")
P(f"   extrapolated  2 n(eps/2) - n(eps)   | {(2*val(resM[epss[1]][0])-val(resM[epss[0]][0]))/cu:6.3f}       | {(2*val(resM[epss[1]][1])-val(resM[epss[0]][1]))/ce:6.3f}")
P("(same resonant linewidth for eta=0.10 and eps=0.02: FWHM = eta*w = 2*eps = 0.04)")
open("results_fe_bulk.txt","w").write("\n".join(out))
