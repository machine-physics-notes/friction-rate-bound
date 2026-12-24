# C7: Andersen (full resampling, rate g): |s|<=1, C1 with Smoluchowski Qh and Ql replaced by its implied upper estimate U = g0 Q(g0) - g0^2 Qh (stronger test)
from core import *
r=np.random.default_rng(3);ms=9;mr=9
for t in range(60):
    C=Circ(r.normal(size=6)*1.5,r.normal(size=6),14);gs=np.geomspace(.3,12,9);q=np.array([C.Q(g,260,andersen=True) for g in gs]);q2=C.Q(.3,340,andersen=True)
    s=np.diff(np.log(q))/np.diff(np.log(gs));ms=min(ms,(1-abs(s)).min());mr=min(mr,(q[1:]/(gs[1:]*C.Qh+(gs[0]*q[0]-gs[0]**2*C.Qh)/gs[1:])).min())
    if t<3: print('conv',q[0],q2,'Q/g',q[-1]/gs[-1],'Qh',C.Qh)
print('Andersen: min 1-|s|',ms,' min Q/(gQh+U/g), U=g0Q(g0)-g0^2 Qh >= Ql',mr)
