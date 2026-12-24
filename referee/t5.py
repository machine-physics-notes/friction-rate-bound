from core import *
from scipy.optimize import minimize_scalar,brentq
def R(A):
    c=Circ([A,0],[1,0],14 if A<5 else 24);L=c.Ql(100,4000)
    h=lambda lg:c.Q(np.exp(lg),N=int(60+40/np.exp(lg)))
    r=minimize_scalar(h,bounds=(np.log(.01+.1*min(A,1)),1.5),method='bounded',options=dict(xatol=1e-3))
    return r.fun/(2*np.sqrt(c.Qh*L)),np.exp(r.x),r.fun,c.Qh,L
for A in(.03,.05,.1,.15,.2,.3,.5,1,2,5,10): 
    r=R(A);print(A,'ratio %.4f g* %.4f Qmin %.5f Qh %.4f Ql %.3e'%r,'Ql/A^1.5 %.4f'%(r[4]/A**1.5),flush=True)
print('threshold ratio=3 at A=',brentq(lambda A:R(A)[0]-3,.03,1,xtol=1e-4))
