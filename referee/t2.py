# adversarial search: minimise slack of C1, C2 (Q and D) over V (3 harmonics), f (3 harmonics), g, c
import sys
from core import *
from scipy.optimize import differential_evolution
from multiprocessing import Pool
def slack(z,kind):
    v=z[:6];f=z[6:12]/ (np.linalg.norm(z[6:12])+1e-9);g=np.exp(z[12]);c=z[13]
    C=Circ(v,f,14)
    N=int(40+20/g)
    if kind=='C1': return C.Q(g,N)/(g*C.Qh+C.Ql(16,300)/g)-1
    odd=kind[-1]=='D';h=1e-3
    q=lambda x:C.Q(g*np.exp(x),int(40+20/(g*np.exp(x))),odd)
    a,b,m,p=q(-h),q(h),q(0),q(c);s=(np.log(b)-np.log(a))/2/h
    if kind.startswith('S'): return 1-abs(s)
    r=p/m
    if kind.startswith('L'): return r*(np.cosh(c)-s*np.sinh(c))-1
    return (np.cosh(c)+s*np.sinh(c))/r-1
def run(a):
    kind,seed=a
    B=[(-2.5,2.5)]*6+[(-1,1)]*6+[(-1.5,2)]+[(.5,1.5) if seed%2 else (-1.5,-.5)]
    import time;t0=time.time()
    cb=lambda x,convergence:time.time()-t0>70
    r=differential_evolution(slack,B,args=(kind,),popsize=4,maxiter=400,seed=seed,polish=False,callback=cb,tol=1e-12)
    return kind,seed,r.fun,r.nfev,np.round(r.x,3).tolist()
if __name__=='__main__':
    ks=sys.argv[1].split(',')
    with Pool(8) as p:
        for o in p.imap(run,[(k,s) for k in ks for s in range(8//len(ks))]): print(o,flush=True)
