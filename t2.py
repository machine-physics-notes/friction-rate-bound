"""Double well A cos 2x on the circle, f = sin x (odd between the wells: barrier crossing). Checks Theorem 1, the slope and the two-sided bounds of Theorem 2.
Here k_TST is the harmonic value (frequency at the bottom of the well); turnover.py uses the exact one."""
import numpy as np
from spec1d import *
from multiprocessing import Pool
from scipy.integrate import quad
def Ql(A):
    Z=quad(lambda x:np.exp(-A*np.cos(2*x)),0,2*np.pi)[0]*np.sqrt(2*np.pi)
    n=6000;th=(np.arange(n)+.5)/n
    def FS(E):   # one well around x=pi/2
        a=np.arccos(E/A)/2; h=np.pi/2-a; x=np.pi/2+h*np.sin(np.pi*(th-.5)); j=h*np.cos(np.pi*(th-.5))*np.pi/n
        p=np.sqrt(np.maximum(2*(E-A*np.cos(2*x)),1e-300)); return 2*np.sum(np.sin(x)/p*j),2*np.sum(p*j)
    s=np.linspace(0,1,3001)[1:-1]; E=-A+2*A*(1-(1-s)**3); F,S=np.array([FS(e) for e in E]).T
    g=F*np.exp(-E); J=np.concatenate([[0],np.cumsum((g[1:]+g[:-1])/2*np.diff(E))])+g[0]*(E[0]+A)
    return 2*np.trapezoid(J**2/(S*np.exp(-E)),E)/Z
def run(a):
    A,g=a; D,fv,one,Qh,f2=setup(lambda x:A*np.cos(2*x),np.sin,M=30); N=int(60+80/g); h=1e-3   # slope d ln Q/d ln g from two close frictions
    return A,g,Q(g,D,fv,N),Qh,f2,np.log(Q(g*np.exp(h),D,fv,N)/Q(g*np.exp(-h),D,fv,N))/(2*h)
if __name__=='__main__':
    G=np.exp(np.linspace(np.log(.02),np.log(40),39)); As=(1.,2.5,4.); ql={A:Ql(A) for A in As}
    with Pool(4) as p: R=p.map(run,[(A,g) for A in As for g in G],chunksize=1)
    for A in As:
        r=np.array([x for x in R if x[0]==A]); g,q,Qh,f2=r[:,1],r[:,2],r[0,3],r[0,4]; b=g*Qh+ql[A]/g; rat=q/b; i=rat.argmax()
        kT=2*np.sqrt(4*A)/(2*np.pi)*np.exp(-2*A)   # TST escape rate from a well (two exits)
        print(f'barrier {2*A}T  min Q/bound {rat.min():.6f}  max {rat.max():.4f} at g={g[i]:.3f}; slope range {r[:,5].min():.4f} {r[:,5].max():.4f}')
        for k in range(0,39,4): print(f'   g={g[k]:7.3f}  k/k_TST exact {f2/q[k]/2/kT:.4f}   interpolation {f2/b[k]/2/kT:.4f}  ratio {rat[k]:.4f}')
        # Theorem 2, all pairs of frictions
        lg=np.log(g); s=r[:,5]; worst=[1e9,1e9]
        for a in range(39):
            c=lg-lg[a]; lo=1/(np.cosh(c)-s[a]*np.sinh(c)); hi=np.cosh(c)+s[a]*np.sinh(c); m=np.abs(c)>1e-9; y=q/q[a]
            worst=[min(worst[0],(y/lo)[m].min()),min(worst[1],(hi/y)[m].min())]
        print(f'   Theorem 2: Q(g e^c)/Q(g) over its lower bound, at least {worst[0]:.7f}; upper bound over Q(g e^c)/Q(g), at least {worst[1]:.7f}')
