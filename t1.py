import numpy as np,sys
from spec1d import *
from multiprocessing import Pool
from scipy.integrate import quad
# case A: V=A cos x , f=cos x (one well per period, orbits above barrier both directions)
def QlA(A):
    Z=quad(lambda x:np.exp(-A*np.cos(x)),0,2*np.pi)[0]*np.sqrt(2*np.pi)
    m=quad(lambda x:np.cos(x)*np.exp(-A*np.cos(x)),0,2*np.pi)[0]*np.sqrt(2*np.pi)/Z
    th=(np.arange(4000)+.5)/4000
    def FS(E):   # both signs of p ; F=2 int (f-m)/|p| dx , S=2 int |p| dx ; well at x=pi
        if E<A:
            a=np.arccos(E/A)            # allowed a<x<2pi-a
            u=(np.pi-a)*np.sin(np.pi*(th-.5)); x=np.pi+u; j=(np.pi-a)*np.cos(np.pi*(th-.5))*np.pi/4000
        else: x=2*np.pi*th; j=np.full(4000,2*np.pi/4000)
        p=np.sqrt(np.maximum(2*(E-A*np.cos(x)),1e-300)); return 2*np.sum((np.cos(x)-m)/p*j),2*np.sum(p*j)
    # grid in E refined at separatrix
    s=np.linspace(0,1,1501)[1:-1]
    Eb=-A+2*A*(1-(1-s)**3); Ea=A+30*s**3
    E=np.concatenate([Eb,Ea]); FSv=np.array([FS(e) for e in E]); F,S=FSv.T
    g=F*np.exp(-E); J=np.concatenate([[0],np.cumsum((g[1:]+g[:-1])/2*np.diff(E))]); J+=g[0]*(E[0]+A)
    tail=np.concatenate([np.cumsum(((g[1:]+g[:-1])/2*np.diff(E))[::-1])[::-1],[0]])+g[-1]   # integral from E to infinity
    k=np.argmax(np.abs(J)); print('flux mismatch at peak',J[k]/tail[k]+1)
    J=np.where(E<E[k],J,-tail)
    return np.trapezoid(J**2/(S*np.exp(-E)),E)/Z, abs(J[-1])/abs(J).max()
def run(a):
    A,g=a; D,fv,one,Qh,f2=setup(lambda x:A*np.cos(x),np.cos,M=20 if A<4 else 28)
    N=int(60+60/g); return A,g,Q(g,D,fv,N),Q(g,D,fv,int(1.5*N)),Qh
if __name__=='__main__':
    J=[(A,g) for A in (0.5,2.,5.) for g in (.03,.1,.3,.6,1,1.7,3,10,30)]
    ql={A:QlA(A) for A in (0.5,2.,5.)}; print('Ql, leftover flux',ql)
    with Pool(4) as p:
        for A,g,q,q2,Qh in p.map(run,J,chunksize=1):
            b=g*Qh+ql[A][0]/g; print(f'A={A} g={g:6.2f} Q={q2:.8g} conv={q/q2-1:+.1e} bound={b:.8g} Q/bound={q2/b:.6f}')
