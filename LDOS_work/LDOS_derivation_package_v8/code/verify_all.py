"""
verify_all.py  --  numerical verification suite for the LDOS / strain-LDOS / T1 derivation.
Produces: results.txt (all numbers quoted in the PDF), figA_toy.pdf, figB_audit.pdf
"""
import numpy as np, json, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
hbar=1.054571817e-34; kB=1.380649e-23; h=2*np.pi*hbar
out=[]
def P(*a):
    s=" ".join(str(x) for x in a); print(s); out.append(s)

# ---------------------------------------------------------------- 1. angular averages (isotropic bulk)
P("=== 1. Isotropic-bulk angular averages  <|D_ij k_i e_j|^2>  (Monte Carlo vs analytic) ===")
rng=np.random.default_rng(0); N=2_000_000
kh=rng.normal(size=(N,3)); kh/=np.linalg.norm(kh,axis=1)[:,None]
tmp=np.where(np.abs(kh[:,[0]])<0.9,np.array([[1,0,0]]),np.array([[0,1,0]]))
e1=np.cross(kh,tmp); e1/=np.linalg.norm(e1,axis=1)[:,None]; e2=np.cross(kh,e1)
def Dx(a,b):
    D=np.zeros((3,3)); D[0,0]=a; D[1,1]=-a; D[0,2]=D[2,0]=b/2; return D
def Dy(a,b):
    D=np.zeros((3,3)); D[0,1]=D[1,0]=-a; D[1,2]=D[2,1]=b/2; return D
def avgA(D,e): return np.mean(np.einsum('ni,ij,nj->n',kh,D,e)**2)
res={}
for name,D,exp in (("x-channel alpha-part",Dx(1,0),(4/15,2/5)),("y-channel alpha-part",Dy(1,0),(4/15,2/5)),
                   ("x-channel beta-part ",Dx(0,1),(1/15,1/10)),("y-channel beta-part ",Dy(0,1),(1/15,1/10))):
    L=avgA(D,kh); T=avgA(D,e1)+avgA(D,e2)
    P(f"{name}:  L = {L:.4f} (exact {exp[0]:.4f})   T(sum of 2) = {T:.4f} (exact {exp[1]:.4f})")

# ---------------------------------------------------------------- 2. bulk rate formula vs Kepesidis Eq.(C5)
P("\n=== 2. My bulk strain-LDOS rate  vs  Kepesidis et al. Eq.(C5)/(16)  (hbar=1 form) ===")
def n_bulk(w,rho,vl,vt,AL,AT): return w**4/(2*np.pi**2*rho)*(AL/vl**5+AT/vt**5)
def gamma_mine(chi_w, w, rho, vl, vt, chans=2):
    # Gamma(T=0) = pi*hbar*chi^2*n_S/w per channel; E_g-channels have AL=4/15, AT=2/5 (alpha part)
    return chans*np.pi*hbar*chi_w**2*n_bulk(w,rho,vl,vt,4/15,2/5)/w
def gamma_kepesidis_C5(g, w, rho, vl, vt):
    return hbar*(g**2+g**2)/(np.pi*rho)*(1/(5*vt**5)+2/(15*vl**5))*w**3
rho=3515.0
v=1.8e4; vl=v; vt=v/np.sqrt(2)
g=2*np.pi*1e15; w=2*np.pi*50e9
Gm=gamma_mine(g,w,rho,vl,vt); Gk=gamma_kepesidis_C5(g,w,rho,vl,vt)
P(f"inputs: rho=3515, v_l=1.8e4, v_t=v/sqrt2, g1=g2=2pi*1 PHz, Delta=2pi*50 GHz")
P(f"mine   : Gamma = {Gm:.4e} 1/s -> Gamma/2pi = {Gm/2/np.pi/1e6:.3f} MHz  -> T1(T->0) = {1e9/Gm:.1f} ns")
P(f"C5     : Gamma = {Gk:.4e} 1/s -> ratio mine/C5 = {Gm/Gk:.6f}")
C = 2*(1/(5*(vt/v)**5)+2/15)    # 'C' constant of Kepesidis Eq.(16)
P(f"constant C = {C:.3f} (Kepesidis quote C~2.5)")
P("Kepesidis quote Gamma_ph/2pi ~ 1.78 MHz (and measured ~1.6 MHz, Jahnke) ; this evaluation gives",f"{Gm/2/np.pi/1e6:.2f} MHz")

# ---------------------------------------------------------------- 3. prefactor audit against Klotz
P("\n=== 3. Klotz et al. (PRL 128,153602 / arXiv:2107.14648) bulk-limit audit ===")
E=1050e9; nu=0.2
ct=np.sqrt(E/rho/(2*(1+nu))); cl=np.sqrt(E*(1-nu)/(rho*(1+nu)*(1-2*nu)))
P(f"c_t={ct:.0f} m/s, c_l={cl:.0f} m/s  (E=1050 GPa, nu=0.2, rho=3515)")
alpha=1.3e15; beta=1.7e15          # PHz/strain, cycles per second (Meesala)
def klotz_arxiv_eq7(nuGS,T,omega3=False):
    w=2*np.pi*nuGS
    br=(1/(5*ct**5)+2/(15*cl**5))
    x = w**3 if omega3 else nuGS**3
    rate=h*(alpha**2+(beta/2)**2)/(np.pi*rho)*br*x/np.tanh(hbar*w/(2*kB*T))
    return 1/rate
for nuGS,T in ((46e9,1e-3),(72e9,9.5)):
    P(f"arXiv Eq.7 as printed (Delta/2pi)^3 : nuGS={nuGS/1e9:.0f} GHz, T={T:g} K -> T1B = {klotz_arxiv_eq7(nuGS,T)*1e9:10.1f} ns")
    P(f"arXiv Eq.7 with Delta^3 instead      : nuGS={nuGS/1e9:.0f} GHz, T={T:g} K -> T1B = {klotz_arxiv_eq7(nuGS,T,True)*1e9:10.2f} ns")
P("Klotz quotes: T1B^0 = 233 ns (analytic, 46 GHz, T->0) ; T1B = 11 ns (72 GHz, 9.5 K).")
# user-supplied 'published' Eq.7
def user_eq7(a_E,b_E,D): return D**3/(2*np.pi*rho*hbar)*(a_E**2*(2/15/ct**5+1/15/cl**5)+b_E**2*(1/10/ct**5+1/15/cl**5))
Gu=user_eq7(hbar*2*np.pi*alpha,hbar*2*np.pi*beta,2*np.pi*46e9)
P(f"user-supplied 'published Eq.7' (alpha=2pi*1.3 PHz as energy/hbar): T1B0 = {1e9/Gu:.1f} ns   (not 233 ns)  ; alpha-bracket T:L ratio = 2:1, but isotropic averaging gives 3:2")
# mine with Meesala numbers
w46=2*np.pi*46e9
for chans in (1,2):
    # full operators: alpha and beta parts (beta-part = (beta/2)^2 * same angular structure)
    chi2=(2*np.pi)**2*(alpha**2+(beta/2)**2)
    G=chans*np.pi*hbar*chi2*n_bulk(w46,rho,cl,ct,4/15,2/5)/w46
    P(f"mine (d,f as h*Hz): {chans} channel(s), 46 GHz, T->0 : T1 = {1e9/G:.1f} ns")
G2=2*np.pi*hbar*(2*np.pi)**2*(alpha**2+(beta/2)**2)*n_bulk(w46,rho,cl,ct,4/15,2/5)/w46/2
Gmine=G
P(f"ratio (Klotz 233 ns)/(mine 2 channels) = {233.0/(1e9/Gmine):.2f}   (4*pi = {4*np.pi:.2f})")
def coth(x): return 1/np.tanh(x)
for T in (7.0,25.0):
    P(f"Klotz T1B0=233 ns -> T1B({T:g} K, 46 GHz) = {233/coth(hbar*w46/(2*kB*T)):.1f} ns   (Klotz text: bulk T1 between 10 ns and 40 ns for 25 K ... 7 K)")

# ---------------------------------------------------------------- 4. experimental benchmarks
P("\n=== 4. Experimental benchmarks for the bulk T->0 single-phonon time ===")
for nuGS in (46e9,50e9):
    w=2*np.pi*nuGS
    x=hbar*w/(2*kB)       # K
    G0 = 2*np.pi*0.68e6 * x     # slope B=0.68 MHz/K, assuming plotted 'MHz' = Gamma/2pi
    P(f"Kuruma bulk slope B=0.68 MHz/K (Gamma/2pi units), nu_GS={nuGS/1e9:.0f} GHz: hbar*Delta/2kB = {x:.2f} K -> Gamma0 = {G0:.3e} 1/s -> T1(T->0) ~ {1e9/G0:.0f} ns")
    P(f"Kuruma bulk T1=34 ns at 4.4 K, nu_GS={nuGS/1e9:.0f} GHz -> T1(T->0) = T1*coth = {34*coth(hbar*w/(2*kB*4.4)):.0f} ns")
P(f"Jahnke bare decay (as quoted in Kepesidis) Gamma_ph/2pi ~ 1.6 MHz -> T1(T->0) ~ {1e9/(2*np.pi*1.6e6):.0f} ns")
P("check of unit reading: Kuruma Fig.4b bulk average ~6 'MHz' vs T1~27 ns:  1/(2 pi*27 ns) = %.2f MHz (vs 1/27ns = %.1f MHz)"%(1e-6/(2*np.pi*27e-9),1e-6/27e-9))

# ---------------------------------------------------------------- 5. toy chain checks
P("\n=== 5. Toy-chain checks (1-D diatomic periodic chain, 48 cells) ===")
Nc=48; m1,m2,K1,K2,a=1.0,2.5,3.0,1.7,1.0; n=2*Nc
M=np.diag([m1 if i%2==0 else m2 for i in range(n)])
Km=np.zeros((n,n))
for i in range(n):
    j=(i+1)%n; k=K1 if i%2==0 else K2
    Km[i,i]+=k; Km[j,j]+=k; Km[i,j]-=k; Km[j,i]-=k
def resp(w,src,eta): 
    A=(1-1j*eta)*Km-w**2*M; f=np.zeros(n,complex); f[src]=1.0; return np.linalg.solve(A,f)
def floq(w,kk,src,eta):
    Kc=np.zeros((2,2),complex); Kc[0,0]=Kc[1,1]=K1+K2
    Kc[0,1]=-K1-K2*np.exp(-1j*kk); Kc[1,0]=-K1-K2*np.exp(1j*kk)
    A=(1-1j*eta)*Kc-w**2*np.diag([m1,m2]); f=np.zeros(2,complex); f[src]=1.0; return np.linalg.solve(A,f)
ks=2*np.pi*np.arange(Nc)/Nc
mx=0
for w in (0.3,1.1,2.6):
    for s in (0,1):
        d=abs(resp(w,s,0.02)[s]-np.mean([floq(w,k,s,0.02)[s] for k in ks])); mx=max(mx,d)
P(f"Floquet-average identity: max |single-cell response - <Floquet responses>_k| = {mx:.2e}")
Mih=np.diag(1/np.sqrt(np.diag(M))); ev,Vs=np.linalg.eigh(Mih@Km@Mih); U=Mih@Vs; wa=np.sqrt(np.clip(ev,0,None))
site=1; j=1
cands=[i for i in range(1,n-1) if wa[i]>0.5]; idx0=cands[11]; w0=wa[idx0]
cl_=[i for i in range(n) if abs(wa[i]-w0)<1e-7]
def strain_g(w,eta):
    A=(1-1j*eta)*Km-w**2*M; f=np.zeros(n,complex); f[(j+1)%n]=1/a; f[j]=-1/a
    u=np.linalg.solve(A,f); return (u[(j+1)%n]-u[j])/a
for eta in (1e-3,1e-4):
    ws=np.linspace(w0-0.01,w0+0.01,6001)
    nl=np.array([2*w/np.pi*resp(w,site,eta)[site].imag for w in ws])
    ns=np.array([2*w/np.pi*strain_g(w,eta).imag for w in ws])
    A1=np.trapezoid(nl,ws); S1=sum(U[site,c]**2 for c in cl_)
    A2=np.trapezoid(ns,ws); S2=sum(abs((U[(j+1)%n,c]-U[j,c])/a)**2 for c in cl_)
    P(f"eta={eta:g}: displacement area {A1:.6f} vs sum|u|^2 {S1:.6f} (err {100*(A1/S1-1):.2f}%);  strain area {A2:.6f} vs sum|s|^2 {S2:.6f} (err {100*(A2/S2-1):.2f}%)")
    if eta==1e-3:
        half=nl.max()/2; ab=ws[nl>half]; P(f"   FWHM numeric {ab[-1]-ab[0]:.3e} vs eta*w0 = {eta*w0:.3e}")
        P(f"   predicted tail loss (2/pi)*gamma/W = {100*(2/np.pi)*(eta*w0/2)/0.01:.2f}%")

# ------------- Figure A: toy-chain LDOS, resolvent vs mode sum (zoom)
eta=2e-3
wg=np.linspace(0.30,0.80,3000)
nu_res=np.array([2*w/np.pi*resp(w,site,eta)[site].imag for w in wg])
ne_res=np.array([2*w/np.pi*strain_g(w,eta).imag for w in wg])
def lor(w,wk): g=eta*wk/2; return (g/np.pi)/((w-wk)**2+g**2)
sel=wa>1e-6
nu_sum=np.array([np.sum(U[site,sel]**2*lor(w,wa[sel])) for w in wg])
sdisp=(U[(j+1)%n,:]-U[j,:])/a
ne_sum=np.array([np.sum(np.abs(sdisp[sel])**2*lor(w,wa[sel])) for w in wg])
fig,ax=plt.subplots(2,1,figsize=(3.45,3.6),sharex=True)
ax[0].plot(wg,nu_res,color="#1f77b4",lw=1.6,label=r"resolvent $(2\omega/\pi)\,\mathrm{Im}\,g$")
ax[0].plot(wg,nu_sum,color="k",ls=(0,(2,2)),lw=0.8,label=r"mode sum $\sum_\alpha|u_\alpha|^2L_\alpha$")
ax[0].set_ylabel(r"$n_u$ (displacement)",fontsize=7); ax[0].legend(fontsize=5.5,loc="upper right",frameon=False,bbox_to_anchor=(1.0,1.02))
ax[1].plot(wg,ne_res,color="#1f77b4",lw=1.6); ax[1].plot(wg,ne_sum,color="k",ls=(0,(2,2)),lw=0.8)
ax[1].set_ylabel(r"$n_\varepsilon$ (bond strain)",fontsize=7); ax[1].set_xlabel(r"$\omega$ (toy units)",fontsize=7)
for x in ax: x.tick_params(labelsize=7)
plt.tight_layout(); plt.savefig("figA_toy.pdf"); plt.close()
P(f"\nFigure A max relative difference resolvent vs mode-sum (0.30<w<0.80): displacement {np.max(np.abs(nu_res-nu_sum))/np.max(nu_res):.2e}, strain {np.max(np.abs(ne_res-ne_sum))/np.max(ne_res):.2e}")

# ------------- Figure B: prefactor audit (horizontal bars, log scale)
w50=2*np.pi*50e9
G_kep=gamma_kepesidis_C5(2*np.pi*1e15,w50,rho,v,v/np.sqrt(2))
labels=["this formula, Meesala $d,f$ (46 GHz)","Kepesidis (C5), $g$=2$\\pi$ 1 PHz (50 GHz)","Jahnke measured bare rate","Kuruma bulk $T_1$(4.4 K)$\\times$coth","Kuruma bulk slope (assumed $\\Gamma/2\\pi$)","Klotz analytic (quoted)"]
vals=[1e9/Gmine,1e9/G_kep,1e9/(2*np.pi*1.6e6),34*coth(hbar*w46/(2*kB*4.4)),1e9/(2*np.pi*0.68e6*hbar*w46/(2*kB)),233.0]
cols=["#c0392b","#e67e22","#27ae60","#27ae60","#27ae60","#2980b9"]
fig,ax=plt.subplots(figsize=(3.45,2.4))
ypos=np.arange(len(vals))[::-1]
ax.barh(ypos,vals,color=cols,height=0.62)
ax.set_xscale("log"); ax.set_xlim(8,600)
ax.set_yticks(ypos); ax.set_yticklabels(labels,fontsize=6)
ax.set_xlabel(r"bulk diamond $T_1(T\!\to\!0)$ (ns)",fontsize=7); ax.tick_params(axis='x',labelsize=7)
for yy,vv in zip(ypos,vals): ax.text(vv*1.08,yy,f"{vv:.0f}",va="center",fontsize=6)
plt.tight_layout(); plt.savefig("figB_audit.pdf"); plt.close()
P("\nFigure B values (ns):",[round(float(x),1) for x in vals])
open("results.txt","w").write("\n".join(out))

# ---------------------------------------------------------------- 6. bulk-calibrated T1 versus Purcell factor (Sec. VIII)
P("\n=== 6. T1,local from a known bulk T1 and a Purcell factor F (illustrative numbers) ===")
T1b=27e-9          # s, single-phonon bulk time (Kuruma bulk average)
G1=1/T1b
for Gres in (0.0,1e5,1e6,3e6):
    for F in (1.0,0.5,0.1,0.056,0.01):
        T1=1/(F*G1+Gres)
        P(f"Gamma_res={Gres:8.1e} 1/s, F={F:5.3f}: T1,local = {T1*1e9:9.1f} ns")
Fs=np.logspace(-3,1,300)
fig,ax=plt.subplots(figsize=(3.45,2.5))
for Gres,col in ((0.0,"#1f77b4"),(1e5,"#2ca02c"),(1e6,"#ff7f0e"),(3e6,"#d62728")):
    T1=1/(Fs*G1+Gres)*1e9
    lab=r"$\Gamma_{\rm res}=0$" if Gres==0 else rf"$\Gamma_{{\rm res}}=10^{{{int(np.round(np.log10(Gres)))}}}$"+r" s$^{-1}$" if Gres in (1e5,1e6) else r"$\Gamma_{\rm res}=3\times10^{6}$ s$^{-1}$"
    ax.loglog(Fs,T1,color=col,lw=1.3,label=lab)
ax.axvline(1.0,color="gray",lw=0.6,ls=":")
ax.set_xlabel(r"Purcell factor $F$ (local/bulk strain LDOS)",fontsize=7)
ax.set_ylabel(r"$T_{1,\rm local}$ (ns), $T_{1,\rm bulk}^{(1\mathrm{-ph})}=27$ ns",fontsize=6.5)
ax.tick_params(labelsize=7); ax.legend(fontsize=5.5,frameon=False,loc="upper right")
plt.tight_layout(); plt.savefig("figC_T1vsF.pdf"); plt.close()

# other-frequency / temperature scaling of the bulk rate (strain: p=3)
w1=2*np.pi*50e9; w2=2*np.pi*55e9
ratio=(w2/w1)**3*coth(hbar*w2/(2*kB*4.4))/coth(hbar*w1/(2*kB*4.4))
P(f"bulk-rate scaling 50 -> 55 GHz at 4.4 K (strain, p=3): x{ratio:.3f}")
ratioT=coth(hbar*w1/(2*kB*10.0))/coth(hbar*w1/(2*kB*4.4))
P(f"bulk-rate scaling 4.4 K -> 10 K at 50 GHz: x{ratioT:.3f}")
# bulk DOS identity: rho * n_tr^bulk = g(w)
w=2*np.pi*50e9; vlx,vtx=1.8218e4,1.1156e4
n_tr=3*w**2/(6*np.pi**2*3515)*(1/vlx**3+2/vtx**3); g=w**2/(2*np.pi**2)*(1/vlx**3+2/vtx**3)
P(f"bulk DOS identity rho*n_tr = g(w): {3515*n_tr:.6e} vs {g:.6e}")
open("results.txt","w").write("\n".join(out))
