from core import *
from scipy.optimize import differential_evolution
from multiprocessing import Pool
import time
def L(z):
    C=Circ(z[:4],z[4:8]/(np.linalg.norm(z[4:8])+1e-9),12);h=.03;q=[np.log(C.Q(np.exp(z[8]+x),int(40+20/np.exp(z[8])))) for x in(-h,0,h)]
    s=(q[2]-q[0])/2/h;return (q[0]+q[2]-2*q[1])/h**2/(1-s*s)+10*max(0,abs(s)-.5)
def run(s):
    t=time.time();r=differential_evolution(L,[(-6,6)]*4+[(-1,1)]*4+[(-1.5,2)],seed=s,popsize=6,maxiter=500,polish=False,callback=lambda x,convergence:time.time()-t>70);return -r.fun,np.round(r.x,2).tolist()
if __name__=='__main__':
    with Pool(8) as p:
        for o in p.imap(run,range(8)): print('max concavity ratio (1=lower bound) with |s|<.5:',o,flush=True)
