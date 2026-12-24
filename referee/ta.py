# (a) lower bound attained: harmonic level 4 with f(x,p) even; D in a field; best approach by position observables
from core import *
from scipy.linalg import eig
from numpy.polynomial import hermite_e as He
n=4 # states |j,k> = x-level j, p-level k, j+k=4 ; even k=0,2,4, odd 1,3
A=np.zeros((5,5))
for k in range(5):
    j=n-k
    if j>0: A[k+1,k]=np.sqrt((k+1)*j)
    if k>0: A[k-1,k]=-np.sqrt(k*(j+1))
S=np.diag(np.arange(5.));ev=[0,2,4];od=[1,3]
P=S[np.ix_(ev,ev)];Aoe=A[np.ix_(od,ev)];Kk=Aoe.T@np.diag([1,1/3])@Aoe
w,v=eig(P,Kk);i=[i for i in range(3) if np.isfinite(w[i]) and 1e-6<w[i].real<1e6][0];u=v[:,i].real;f=np.zeros(5);f[ev]=P@u;kap=w[i].real
print('P=',np.diag(P),'K=',Kk,'kappa',kap,'f coeffs on h4(x),h2(x)h2(p),h4(p):',f[ev]/f[4])
q=lambda g:f@np.linalg.solve(g*S-A,f) if 1 else 0
for g0 in(.5,2.):
    h=1e-4;s=(np.log(q(g0*np.exp(h)))-np.log(q(g0*np.exp(-h))))/2/h
    print('g0',g0,'s',round(s,5),[(c,round(q(g0*np.exp(c))/q(g0)*(np.cosh(c)-s*np.sinh(c)),10)) for c in(-2,-1,.5,1,3)])
# position observables: max of  Lambda=-(ln Q)''/(1-s^2)  (1 = lower bound saturated locally)
def Lam(q,g,h=.02):
    a,b,c=[np.log(q(g*np.exp(x))) for x in(-h,0,h)];s=(c-a)/2/h;return -(a+c-2*b)/h**2/(1-s*s),s
for m in(3,5,9,21): # f=He_m in harmonic well
    d=m+1;Am=np.zeros((d,d))
    for k in range(d):
        j=m-k
        if j>0: Am[k+1,k]=np.sqrt((k+1)*j)
        if k>0: Am[k-1,k]=-np.sqrt(k*(j+1))
    Sm=np.diag(np.arange(d)*1.);qq=lambda g:np.linalg.inv(g*Sm-Am)[0,0]
    b=max((Lam(qq,g)[0],g,Lam(qq,g)[1]) for g in np.geomspace(.02,60,150));print('harmonic He',m,'max local concavity',b)
