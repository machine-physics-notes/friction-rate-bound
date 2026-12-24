import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy.special import erfc
# 1D circle, V=sum a_k cos kx + b_k sin kx ; phi=u e^{-V/2}; -L = g n - a^dag D + a D^*
def fgrid(co,x):
    n=len(co)//2; return sum(co[2*k]*np.cos((k+1)*x)+co[2*k+1]*np.sin((k+1)*x) for k in range(n))
def dgrid(co,x):
    n=len(co)//2; return sum((k+1)*(-co[2*k]*np.sin((k+1)*x)+co[2*k+1]*np.cos((k+1)*x)) for k in range(n))
class Circ:
    def __init__(s,v,f,K=20):
        G=512;x=np.arange(G)*2*np.pi/G;s.v=np.array(v,float);s.fc=np.array(f,float)
        s.k=k=np.arange(-K,K+1);ft=lambda h:np.fft.fft(h)/G
        V=fgrid(s.v,x);w=np.exp(-V);s.Zx=w.mean()*2*np.pi;F=fgrid(s.fc,x);s.m=(F*w).sum()/w.sum()
        c=ft(dgrid(s.v,x)/2);W=c[(k[:,None]-k[None,:])%G]
        s.D=np.diag(1j*k)+W;s.Dh=s.D.conj().T
        n=np.sqrt(w.sum()/G)
        s.f=ft((F-s.m)*np.exp(-V/2))[k%G]/n; s.e=ft(np.exp(-V/2))[k%G]/n
        s.e/=np.linalg.norm(s.e)
        s.P=np.outer(s.e,s.e.conj()); s.I=np.eye(len(k))
        s.Qh=(s.f.conj()@np.linalg.solve(s.Dh@s.D+s.P,s.f)).real
    def Q(s,g,N=None,odd=False,andersen=False):
        N=N or int(40+30/g+0*g)
        rate=lambda n:g*(1 if andersen else n)
        S=rate(N)*s.I.astype(complex)
        for n in range(N-1,0,-1):
            S=rate(n)*s.I+(n+1)*s.Dh@np.linalg.solve(S,s.D)
        if odd: # f = p : D(g); full p-correlation incl. n=0 coupling: S1 + D (0)^-1 D* => project out: solve joint
            return s._odd(S)
        S0=s.Dh@np.linalg.solve(S,s.D)
        return (s.f.conj()@np.linalg.solve(S0+s.P,s.f)).real
    def _odd(s,S1):
        M=len(s.k);A=np.block([[s.P,s.Dh],[-s.D,S1]]);r=np.concatenate([0*s.e,s.e])
        return (r.conj()@np.linalg.solve(A,r)).real
    def Ql(s,nq=60,G=1500):
        # Reeb-tree: Ql = (1/Z') sum_components int Phi_C^2 e^E / J_C dE  (flux on a tree = charge below)
        x=(np.arange(G)+.5)*2*np.pi/G;h=2*np.pi/G;V=fgrid(s.v,x);f=fgrid(s.fc,x)-s.m
        Zp=np.sqrt(2*np.pi)*s.Zx
        ext=np.where((V-np.roll(V,1))*(V-np.roll(V,-1))>=0)[0]
        cr=np.unique(np.round(np.sort(V[ext]),9))
        xs,ws=np.polynomial.legendre.leggauss(nq);tot=0.
        edges=[(a,b) for a,b in zip(cr[:-1],cr[1:]) if b-a>1e-7]
        t=.5*(xs+1);tw=.5*ws
        # map clustering at both ends: E=a+(b-a)*(3t^2-2t^3)
        for a,b in edges:
            for ti,wi in zip(t,tw):
                E=a+(b-a)*(3*ti**2-2*ti**3);we=wi*(b-a)*6*ti*(1-ti)
                r=V<E
                if r.all() or not r.any(): continue
                i0=np.where(~r)[0][0];rr=np.roll(r,-i0);VV=np.roll(V,-i0);ff=np.roll(f,-i0)
                q=np.sqrt(np.maximum(E-VV,0));lab=np.cumsum(np.diff(np.r_[0,rr.astype(int)])==1)*rr
                ch=ff*np.exp(-VV)*np.sqrt(2*np.pi)*(1-erfc(q))*h;J=2*np.sqrt(2)*q*h
                Ph=np.bincount(lab,ch*rr)[1:];Jc=np.bincount(lab,J)[1:]
                tot+=we*np.exp(E)*np.sum(Ph**2/Jc)
        top=V.max()
        # above top: E=top+y^2 ; flux = charge above
        y,wy=np.polynomial.legendre.leggauss(200);Y=5.5;y=(y+1)/2;wy=wy/2;Yv=Y*y**1.5;wy=wy*Y*1.5*y**.5
        for yi,wi in zip(Yv,wy):
            E=top+yi**2;q=np.sqrt(E-V)
            Ph=np.sum(f*np.exp(-V)*erfc(q))*np.sqrt(2*np.pi)*h;J=2*np.sqrt(2)*q.sum()*h
            tot+=wi*2*yi*np.exp(E)*Ph**2/J
        return tot/Zp
