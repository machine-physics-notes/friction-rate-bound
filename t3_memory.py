"""Where does it stop? Friction with memory: kernel g*c*exp(-c t). Double well A cos 2x, f=sin x. Test Q >= g Qh + Ql/g, which fails here.
Ql is the weak-friction limit of the dynamics with memory (basis M=7, 30 levels; the 46.4 of the page is the converged value of referee/t3b.py)."""
import numpy as np
from scipy.linalg import lu_factor,lu_solve
from scipy.integrate import quad,solve_ivp
from multiprocessing import Pool
from spec1d import setup,Q
A=1.0
def Qmem(g,c,M=7,Np=30,Nk=None):
    D,fv,one,Qh,f2=setup(lambda x:A*np.cos(2*x),np.sin,M=M); n=len(D); sel=None
    Nk=Nk or 16
    I=np.eye(n); a=np.diag(np.sqrt(np.arange(1,Np+1)),1)   # lowering operator on p levels 0..Np
    # -L = c k  - A0 - A1 ; A0 = sum: raises p with D, lowers with -D^T ; A1 = sqrt(gc)(z d_p - p d_z)
    A0=np.kron(a.T,D)-np.kron(a,D.T); low=np.kron(a,I); N=A0.shape[0]; J=np.sqrt(g*c)
    K=c*(Nk+1)*np.eye(N)-A0
    for k in range(Nk,-1,-1):
        # z d_p : lowers p, z level k-1->k factor sqrt(k) (and k+1->k); p d_z: lowers z, raises p;  coupling A1 = J( a_p a_z^+  - a_p^+ a_z )
        X=lu_solve(lu_factor(K),low)              # K_{k+1}^{-1} a_p
        K=c*k*np.eye(N)-A0+J*J*(k+1)*low.T@X
    b=np.zeros(N); b[:n]=fv
    return b@np.linalg.lstsq(K,b,rcond=1e-11)[0],Qh,f2
def Ql(c):
    Z=quad(lambda x:np.exp(-A*np.cos(2*x)),0,2*np.pi)[0]*np.sqrt(2*np.pi)
    s=np.linspace(0,1,161)[1:-1]; E=-A+2*A*(1-(1-s)**3); F=[];S=[]
    for e in E:
        a=np.arccos(e/A)/2; h=np.pi/2-a; th=(np.arange(4000)+.5)/4000; xq=np.pi/2+h*np.sin(np.pi*(th-.5))
        T=2*np.sum(h*np.cos(np.pi*(th-.5))*np.pi/4000/np.sqrt(2*(e-A*np.cos(2*xq)))); m=1024; u=np.arange(m//2)*T/m
        X=solve_ivp(lambda t,y:[y[1],2*A*np.sin(2*y[0])],[0,T/2],[a,0.],t_eval=u,rtol=1e-8,atol=1e-10,method='DOP853').y
        ph=np.concatenate([X[1],-X[1]]); xh=np.concatenate([X[0],np.pi-X[0]])
        F.append(np.sin(xh).mean()*T); P=np.fft.fft(ph)/m; w=2*np.pi*np.fft.fftfreq(m,T/m); S.append(T*np.sum(abs(P)**2*c*c/(c*c+w*w)))
    F=np.array(F);S=np.array(S); g=F*np.exp(-E); J=np.concatenate([[0],np.cumsum((g[1:]+g[:-1])/2*np.diff(E))])+g[0]*(E[0]+A)
    return 2*np.trapezoid(J**2/(S*np.exp(-E)),E)/Z
def job(a): return a,Qmem(*a)
if __name__=='__main__':
    D,fv,one,Qh,f2=setup(lambda x:A*np.cos(2*x),np.sin,M=7)
    print(f'control, very short memory (c = 200) against the memoryless solver: Q = {Qmem(1.,200.,Nk=6)[0]:.4f} and {Q(1.,D,fv,30):.4f}',flush=True)
    from t2 import Ql as Ql0; print(f'control, weak-friction limit with c = 1e6 against the memoryless one: Ql = {Ql(1e6):.4f} and {Ql0(A):.4f}',flush=True)
    cs=(.3,1.,3.);ql={c:Ql(c) for c in cs}; print('weak-friction limit with memory:',', '.join(f'c = {c}: Ql = {v:.4f}' for c,v in ql.items()),flush=True)
    G=(.3,1.,3.,10.)
    with Pool(4) as p:
        for (g,c),(q,Qh,f2) in p.imap(job,[(g,c) for c in cs for g in G]): print(f'c={c} g={g} Q={q:.6g} sum={g*Qh+ql[c]/g:.6g} ratio={q/(g*Qh+ql[c]/g):.4f}',flush=True)
