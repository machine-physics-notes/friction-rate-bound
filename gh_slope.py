"""Grote-Hynes with K^(l)=g c/(c+l): claim |d ln k/d ln g| > 1  <=>  3 l^2 + 2 c l < w^2 (w=1). Brute check by finite differences."""
import numpy as np
from scipy.optimize import brentq
lam=lambda g,c:brentq(lambda l:l*l+g*c*l/(c+l)-1,1e-14,1.)
bad=0;n=0;rng=np.random.default_rng(1)
for _ in range(20000):
    c=10**rng.uniform(-2,3);g=10**rng.uniform(-2,3);h=1e-4
    s=(np.log(lam(g*np.exp(h),c))-np.log(lam(g*np.exp(-h),c)))/(2*h); l=lam(g,c); m=1-3*l*l-2*c*l
    if abs(abs(s)-1)>1e-5: n+=1; bad+=((abs(s)>1)!=(m>0))
print('tested',n,'mismatches',bad)
for c in (1.,10.,100.): print('c',c,'slope at g=3,10,100',[round((np.log(lam(g*1.0001,c))-np.log(lam(g/1.0001,c)))/(2*np.log(1.0001)),4) for g in (3.,10.,100.)])
