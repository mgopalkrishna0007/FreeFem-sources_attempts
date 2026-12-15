"""fe3d.py -- minimal 3-D finite-element (trilinear hexahedra, lumped mass) elastic solver on a periodic cubic cell with Bloch
   (Floquet) boundary conditions. Used as an independent stand-in for a COMSOL unit-cell model."""
import numpy as np, itertools
corners=np.array(list(itertools.product((0,1),repeat=3)),float)          # 8 local nodes, coordinates in units of h
def element_matrices():
    gp=np.array([-1,1])/np.sqrt(3)
    Kl=np.zeros((8,3,8,3)); Km=np.zeros((8,3,8,3))
    sg=2*corners-1
    for xi in gp:
        for et in gp:
            for ze in gp:
                X=np.array([xi,et,ze])
                dN=np.zeros((8,3))
                for p in range(8):
                    for a in range(3):
                        t=sg[p,a]                          # d/dx of (1+s x')/2 with x'=2x-1 equals s
                        for b in range(3):
                            if b!=a: t*=(1+sg[p,b]*X[b])/2.0
                        dN[p,a]=t
                wgt=1.0/8.0                                # unit cube, 8 Gauss points
                Kl+=wgt*np.einsum('pa,qb->paqb',dN,dN)
                Km+=wgt*(np.einsum('pc,qc->pq',dN,dN)[:,None,:,None]*np.eye(3)[None,:,None,:]+np.einsum('pb,qa->paqb',dN,dN))
    return Kl,Km
KL,KM=element_matrices()

def homogeneous_modes(kvec,lam,mu,rho,h=1.0):
    """one node per cell: returns w[M,3], e[M,3,3] (columns = polarisations) for Bloch vectors kvec[M,3] (rad per h)"""
    Ke=(lam*KL+mu*KM)*h                                    # stiffness scales as h for a cube of side h
    E=np.exp(1j*kvec@corners.T*h)                          # [M,8]
    Kk=np.einsum('mp,paqb,mq->mab',E.conj(),Ke,E)
    Kk=0.5*(Kk+Kk.conj().transpose(0,2,1))
    ev,vec=np.linalg.eigh(Kk/(rho*h**3))
    return np.sqrt(np.clip(ev,0,None)),vec

class Cell:
    """periodic n x n x n mesh with per-element lam, mu, rho"""
    def __init__(s,n,lam,mu,rho,h=1.0):
        s.n=n; s.h=h; s.lam=lam; s.mu=mu; s.rho=rho
        idx=np.arange(n**3).reshape(n,n,n)
        el=np.array(list(itertools.product(range(n),repeat=3)))
        s.conn=np.zeros((len(el),8),int)
        for p,c in enumerate(corners.astype(int)):
            s.conn[:,p]=idx[(el[:,0]+c[0])%n,(el[:,1]+c[1])%n,(el[:,2]+c[2])%n]
        s.el=el
        m=np.zeros(n**3)
        for p in range(8): np.add.at(m,s.conn[:,p],rho.reshape(-1)*h**3/8)
        s.mass=np.repeat(m,3)
        s.Ke=(lam.reshape(-1)[:,None,None,None,None]*KL+mu.reshape(-1)[:,None,None,None,None]*KM)*h    # [ne,8,3,8,3]
        s.rows=(3*s.conn[:,:,None,None,None]+np.arange(3)[None,None,:,None,None])+0*s.conn[:,None,None,:,None]+0*np.arange(3)[None,None,None,None,:]
        s.cols=(3*s.conn[:,None,None,:,None]+np.arange(3)[None,None,None,None,:])+0*s.conn[:,:,None,None,None]+0*np.arange(3)[None,None,:,None,None]
        s.pos=np.array(list(itertools.product(range(n),repeat=3)),float)*h
    def node(s,i,j,k): return (i%s.n)*s.n*s.n+(j%s.n)*s.n+(k%s.n)
    def modes(s,k):
        """Bloch-periodic gauge u(r)=exp(i k.r) w(r); returns w (rad/s), W[dof,mode] with W^H M W = 1 (mass normalised over the cell)"""
        ph=np.exp(1j*corners@k*s.h)                         # [8]
        fac=ph.conj()[:,None,None,None]*ph[None,None,:,None]
        N=3*s.n**3
        K=np.zeros((N,N),complex)
        np.add.at(K,(s.rows.reshape(-1),s.cols.reshape(-1)),(s.Ke*fac[None]).reshape(-1))
        K=0.5*(K+K.conj().T)
        mi=1/np.sqrt(s.mass)
        ev,V=np.linalg.eigh(mi[:,None]*K*mi[None,:])
        return np.sqrt(np.clip(ev,0,None)),mi[:,None]*V
    def disp_at(s,W,k,ijk,shift=(0,0,0)):
        """mode displacement (all modes) at node ijk + shift (in nodes), including the Bloch phase of the shift"""
        i,j,l=ijk; sh=np.array(shift)
        nd=s.node(i+sh[0],j+sh[1],l+sh[2])
        return W[3*nd:3*nd+3,:]*np.exp(1j*(k@sh)*s.h)       # [3,modes]
    def strain_op(s,W,k,ijk,D,m=1):
        """S = D_ab * (central difference of u_b along a over 2 m h) at node ijk; returns s[modes]"""
        out=0
        for a in range(3):
            sh=[0,0,0]; sh[a]=m
            du=(s.disp_at(W,k,ijk,sh)-s.disp_at(W,k,ijk,[-x for x in sh]))/(2*m*s.h)   # [3,modes] : d_a u_b
            out=out+np.einsum('b,bn->n',D[a],du)
        return out
