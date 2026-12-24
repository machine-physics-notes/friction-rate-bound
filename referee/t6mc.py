# independent check: trajectory simulation of the memory model (BAOAB-like splitting), two time steps
import numpy as np,sys
from multiprocessing import Pool
def sim(a):
    g,c,dt,T,seed=a;r=np.random.default_rng(seed);n=20000
    x=r.uniform(0,2*np.pi,n)
    for _ in range(200):
        y=x+r.normal(0,1.2,n);A=r.random(n)<np.exp(np.cos(2*x)-np.cos(2*y));x=np.where(A,y,x)
    p=r.normal(size=n);z=r.normal(size=n);w=np.sqrt(g*c);co,si=np.cos(w*dt/2),np.sin(w*dt/2);e=np.exp(-c*dt);b=np.sqrt(1-e*e)
    f0=np.sin(x);I=.5*f0*f0;m=int(T/dt)
    for i in range(m):
        p+=dt/2*2*np.sin(2*x);x+=dt/2*p
        p,z=co*p+si*z,co*z-si*p; z=e*z+b*r.normal(size=n); p,z=co*p+si*z,co*z-si*p
        x+=dt/2*p;p+=dt/2*2*np.sin(2*x)
        I+=f0*np.sin(x)*(1 if i<m-1 else .5)
    return I.mean()*dt
if __name__=='__main__':
    with Pool(8) as P:
        for g,c,T,ref in((10,.3,70,13.76),(5,1,50,8.851)):
            for dt in(.05,.025):
                if dt==.025 and T>60: T=60
                v=P.map(sim,[(g,c,dt,T,s) for s in range(8)]);print(g,c,dt,'MC',np.mean(v),'+-',np.std(v)/np.sqrt(7),'claimed',ref,flush=True)
