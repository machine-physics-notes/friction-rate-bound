"""Direct simulation (no shared code): exponential memory friction, V=cos 2x, T=m=1. Q = int C_f dt with f = sin x, from Var of the time integral (Green-Kubo-Helfand)."""
import numpy as np,sys
def go(g,c,seed,n=6000,dt=.02,tmax=None,mem=True):
    r=np.random.default_rng(seed); tmax=tmax or 1500.
    x=r.uniform(0,2*np.pi,n)
    for _ in range(400):
        y=x+r.normal(0,1.5,n); a=r.random(n)<np.exp(np.cos(2*x)-np.cos(2*y)); x=np.where(a,y,x)
    p=r.normal(size=n); z=r.normal(size=n); J=np.sqrt(g*c); th=J*dt/2; C,S=np.cos(th),np.sin(th)
    e=np.exp(-c*dt); s=np.sqrt(1-e*e); I=np.zeros(n); N=int(tmax/dt); acc=[];T=[]
    for k in range(1,N+1):
        p+=dt/2*2*np.sin(2*x); x+=dt/2*p
        p,z=C*p+S*z,C*z-S*p; z=e*z+s*r.normal(size=n); p,z=C*p+S*z,C*z-S*p
        x+=dt/2*p; p+=dt/2*2*np.sin(2*x); I+=np.sin(x)*dt
        if k%(N//10)==0: acc.append((I**2).mean()/2); T.append(k*dt)
    T=np.array(T);acc=np.array(acc); return np.polyfit(T[3:],acc[3:],1)[0]
if __name__=='__main__':
    from multiprocessing import Pool
    # time step 0.025; run times 300, 500, 900, 700; values of the spectral code: c = 1: g = 5 8.851, g = 10 17.974, g = 20 39.129; c = 0.3: g = 20 30.219
    P=[(5.,1.,300.),(10.,1.,500.),(20.,1.,900.),(20.,.3,700.)]
    J=[(g,c,s,1500,.025,t) for g,c,t in P for s in range(6)]
    with Pool(4) as p: R=p.starmap(go,J,chunksize=1)
    for i,(g,c,t) in enumerate(P): q=np.array(R[6*i:6*i+6]); print('c',c,'g',g,'Q sim',q.mean().round(3),'+-',(q.std(ddof=1)/6**.5).round(3))
