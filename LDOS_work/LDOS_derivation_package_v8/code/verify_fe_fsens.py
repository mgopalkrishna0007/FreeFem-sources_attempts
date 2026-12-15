"""verify_fe_fsens.py -- sensitivity of the strain Purcell factor F to the ratio f/d, on the 3-D FE phononic crystal."""
import numpy as np, sys
sys.path.insert(0,'.')
from fe3d import Cell, homogeneous_modes
out=[]
def P(*a):
    s=" ".join(str(x) for x in a); print(s,flush=True); out.append(s)
n,ninc=6,3
lam=np.ones((n,n,n)); mu=np.ones((n,n,n)); rho=np.ones((n,n,n)); a0=(n-ninc)//2; sl=slice(a0,a0+ninc)
lam[sl,sl,sl]=20; mu[sl,sl,sl]=20; rho[sl,sl,sl]=20
cell=Cell(n,lam,mu,rho)
fs=[0.0,-0.25/1.3,-1.7/1.3]
def ops(f):
    Dx=np.zeros((3,3)); Dx[0,0]=1; Dx[1,1]=-1; Dx[0,2]=Dx[2,0]=f/2
    Dy=np.zeros((3,3)); Dy[0,1]=Dy[1,0]=-1; Dy[1,2]=Dy[2,1]=f/2
    return Dx,Dy
sites={"A":(2,2,2),"B":(0,0,0),"C":(1,2,2),"D":(5,2,2)}
Nk=8; g=((np.arange(Nk)+0.5)/Nk*2-1)*np.pi/n
ks=[np.array([kx,ky,kz]) for kx in g for ky in g for kz in g if kz>0]
wins=[(0.30,0.36),(0.80,0.95)]
acc={(s,f,i):0.0 for s in sites for f in fs for i in range(len(wins))}
for k in ks:
    w,W=cell.modes(k)
    for s,ijk in sites.items():
        for f in fs:
            Dx,Dy=ops(f); v=np.abs(cell.strain_op(W,k,ijk,Dx))**2+np.abs(cell.strain_op(W,k,ijk,Dy))**2
            for i,(lo,hi) in enumerate(wins): acc[(s,f,i)]+=v[(w>lo)&(w<hi)].sum()
Nb=64; gb=((np.arange(Nb)+0.5)/Nb*2-1)*np.pi; accb={(f,i):0.0 for f in fs for i in range(len(wins))}; nb=0
for kz in gb[gb>0]:
    KX,KY=np.meshgrid(gb,gb,indexing='ij'); kk=np.stack([KX.ravel(),KY.ravel(),np.full(KX.size,kz)],1)
    w,e=homogeneous_modes(kk,1.0,1.0,1.0); nb+=len(kk); sk=np.sin(kk)
    for f in fs:
        Dx,Dy=ops(f); v=np.abs(np.einsum('ma,ab,mbp->mp',sk,Dx,e))**2+np.abs(np.einsum('ma,ab,mbp->mp',sk,Dy,e))**2
        for i,(lo,hi) in enumerate(wins): accb[(f,i)]+=v[(w>lo)&(w<hi)].sum()
P("strain Purcell factor F at four sites for three values of f/d (defect axis = cell z axis)")
for i,(lo,hi) in enumerate(wins):
    P(f"window {lo:.2f}-{hi:.2f}:")
    for f in fs:
        P(f"   f/d={f:+.2f}: "+"  ".join(f"{s}: {(acc[(s,f,i)]/len(ks))/(accb[(f,i)]/nb):6.3f}" for s in sites))
open("results_fe_fsens.txt","w").write("\n".join(out))
