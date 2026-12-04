"""Linear wavemaker theory for the L-layer non-hydrostatic model (interface/box q).
Units: g=1, h=1 unless given. Time factor e^{-i w t}, modes e^{i k x}."""
import numpy as np
from scipy.optimize import brentq
g=1.0
def Phi(k,D):   # real k
    s=0.0
    for d in D:
        x=k*d/2; s+=2*np.arctanh(x if x<1 else 1/x) if x!=1 else 50.
    return s
def Psi(kap,D): return sum(2*np.arctan(kap*d/2) for d in D)
def modes(w,D):
    """complex wavenumbers: propagating (real>0) and evanescent (i*kappa); vectorised scan"""
    Darr=np.array(D,float); out=[]
    def PhiV(k):
        x=np.outer(k,Darr)/2; x=np.where(x>1,1/x,x); return (2*np.arctanh(np.minimum(x,1-1e-15))).sum(1)
    f=lambda k: w**2-g*k*np.tanh(Phi(k,D))
    ks=np.concatenate([np.linspace(1e-6,2/Darr.min()*0.999999,4000),np.linspace(2/Darr.min()*1.000001,1e4,40000)])
    vals=w**2-g*ks*np.tanh(PhiV(ks)); idx=np.where(np.sign(vals[:-1])!=np.sign(vals[1:]))[0]
    for i in idx:
        if abs(vals[i]-vals[i+1])<1e3: out.append(brentq(f,ks[i],ks[i+1]))
    fe=lambda kap: w**2+g*kap*np.tan(Psi(kap,D))
    kap=np.concatenate([np.linspace(1e-6,50,200000),np.logspace(np.log10(50),7,200000)])
    P=(2*np.arctan(np.outer(kap,Darr)/2)).sum(1); val=w**2+g*kap*np.tan(P)
    idx=np.where((np.sign(val[:-1])!=np.sign(val[1:])) & (np.abs(np.cos(P[:-1]))>1e-3) & (np.floor(P[:-1]/np.pi+0.5)==np.floor(P[1:]/np.pi+0.5)))[0]
    for i in idx: out.append(1j*brentq(fe,kap[i],kap[i+1]))
    return out
def profile(k,w,D):
    """mode with P_L=1, W_L=0: returns eta, u_k (layer means)"""
    L=len(D); P=np.zeros(L+1,complex); Wt=np.zeros(L+1,complex); P[L]=1
    for j in range(L,0,-1):
        x=k*D[j-1]/2; ap=(P[j]+Wt[j])*(1+x)/(1-x); am=(P[j]-Wt[j])*(1-x)/(1+x)
        P[j-1]=(ap+am)/2; Wt[j-1]=(ap-am)/2
    u=np.array([k*(P[j-1]+P[j])/(2*w) for j in range(1,L+1)])
    return P[0]/g, u, P, Wt
def paddle_profile(D,kind):
    z=np.concatenate([[0],-np.cumsum(D)])  # interfaces, top=0
    if kind=='piston': return np.ones(len(D))
    # flap hinged at bottom, displacement (z+h)/h ; layer mean
    h=sum(D); return np.array([((z[j]+h)+(z[j+1]+h))/2/h for j in range(len(D))])
def transfer(w,D,kind='piston',X0=1.0):
    ks=modes(w,D); L=len(D)
    if len(ks)!=L: raise RuntimeError('found %d modes, expected %d: %s'%(len(ks),L,ks))
    M=np.zeros((L,L),complex); E=np.zeros(L,complex)
    for n,k in enumerate(ks):
        eta,u,_,_=profile(k,w,D); M[:,n]=u; E[n]=eta
    U=-1j*w*X0*paddle_profile(D,kind)
    A=np.linalg.solve(M,U)
    return ks, A, E      # eta(x)=sum A_n E_n e^{i k_n x}
def havelock(kh,kind='piston'):
    if kind=='piston': return 4*np.sinh(kh)**2/(2*kh+np.sinh(2*kh))
    return 4*np.sinh(kh)*(kh*np.sinh(kh)-np.cosh(kh)+1)/(kh*(2*kh+np.sinh(2*kh)))
def k_exact(w,h=1.0): return brentq(lambda k: w**2-g*k*np.tanh(k*h),1e-9,w**2/g+50)
if __name__=='__main__':
    for L in (1,2,3,4):
        D=[1/L]*L
        for khe in (0.5,1.,2.,3.,5.):
            w=np.sqrt(khe*np.tanh(khe))
            try:
                ks,A,E=transfer(w,D,'piston'); kr=[k for k in ks if abs(k.imag)<1e-12][0]
                print('L=%d kh_ex=%.1f  k_model=%.4f  a/X0=%.4f  Havelock=%.4f  evanescent kappa:'%(L,khe,kr.real,abs(A[0]*E[0]),havelock(khe)), np.round([k.imag for k in ks[1:]],3))
            except Exception as ex: print('L=%d kh=%.1f'%(L,khe),ex)
