"""Periodic 1D Klein-Kramers, m=T=1. Q(g)=<f,(-L)^-1 f> by block elimination in Hermite order (continued fraction)."""
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.integrate import quad
def ops(V,M,Ng=4096):
    x=np.arange(Ng)*2*np.pi/Ng; w=np.exp(-V(x)); Z=w.mean(); r=np.sqrt(w/Z)
    # orthonormal real Fourier basis in L2(dx/2pi); phi = u / r , derivative on u : r d(u/r)
    B=[np.ones(Ng)];dB=[np.zeros(Ng)]
    for k in range(1,M+1):
        B+= [np.sqrt(2)*np.cos(k*x),np.sqrt(2)*np.sin(k*x)]; dB+=[-k*np.sqrt(2)*np.sin(k*x),k*np.sqrt(2)*np.cos(k*x)]
    B=np.array(B);dB=np.array(dB)
    lw=np.log(w); dlr=np.fft.irfft(1j*np.arange(Ng//2+1)*np.fft.rfft(lw))/2   # (ln r)'
    D=B@(dB-B*dlr).T/Ng     # D[i,j]=<B_i,(d - (ln r)')B_j>
    return x,B,r,D
def Q(g,D,fv,N,odd=False):
    """odd=False: f(x) with coefficient vector fv; odd=True: returns <v,(-L)^-1 v>=D"""
    n=D.shape[0];I=np.eye(n);K=g*(N+1)*I
    top=0 if odd else 1
    for m in range(N,0,-1):
        K=g*m*I+(m+1)*D.T@cho_solve(cho_factor(K),D)
        if m==1: K1=K
    if odd:   # v = h_1 ; K1 phi1 + D (phi0) ..., need full n=0,1 coupling: g phi1 - D phi0 + 2D^T K2^-1 D phi1 = u0 , D^T phi1 = 0
        A=np.block([[K1,-D],[D.T,np.zeros((n,n))]]); b=np.concatenate([fv,np.zeros(n)])
        s=np.linalg.lstsq(A,b,rcond=1e-13)[0]; return fv@s[:n]
    K0=D.T@cho_solve(cho_factor(K1),D)
    s=np.linalg.lstsq(K0,fv,rcond=1e-12)[0]; return fv@s
def setup(V,f,M=24):
    x,B,r,D=ops(V,M); w=r**2; fx=f(x)-(f(x)*w).mean(); fv=(B*(fx*r)).mean(1); one=(B*r).mean(1)
    Qh=fv@np.linalg.lstsq(D.T@D,fv,rcond=1e-12)[0]; return D,fv,one,Qh,(fx**2*w).mean()
