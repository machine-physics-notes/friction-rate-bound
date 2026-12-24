import t6mc,numpy as np
from t6 import Qm
from core import *
from multiprocessing import Pool
def job(s): return t6mc.sim((10,.3,.05,150,100+s))
if __name__=='__main__':
    for c in(1.,.3): print('memory c',c,'gQ at small g',[(g,round(g*Qm(g,c,N,8),4)) for g,N in((1,40),(.3,60),(.1,70))],'Q/g large',[(g,round(Qm(g,c,40,8)/g,4)) for g in(100,400)],flush=True)
    with Pool(8) as P: v=np.array(P.map(job,range(32)))
    print('MC T=150 dt=.05',v.mean(),'+-',v.std()/np.sqrt(31))
