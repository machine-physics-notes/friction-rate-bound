# robust ED eigenvalue (integral-operator power iteration); redo C3. Also Ql with memory by orbit spectra (C6)
from core import *
from t3fun import lam
from scipy.linalg import eigh
from scipy.special import ellipk,ellipe
def lamED(H,n=200000):
    t=np.linspace(0,1,n+1);E=H*(1-(1-t)**2);Em=(E[1:]+E[:-1])/2;h=np.diff(E);k=Em/H
    J=8*np.sqrt(2*H)/2*(ellipe(k)-(1-k)*ellipk(k));T=4*ellipk(k)/np.sqrt(2*H);u=1-k
    for _ in range(60):
        F=np.cumsum(T*np.exp(-Em)*u*h);G=F/(J*np.exp(-Em))*h;v=np.cumsum(G[::-1])[::-1]-G/2;l=u.max()/v.max();u=v/v.max()
    return l
for H in(1,3,5,8,12):
    C=Circ([0,0,H/2,0],[0,1],24);o=C.k%2!=0;D=C.D[np.ix_(o,o)]
    ls=eigh(D.conj().T@D,eigvals_only=True)[0];le=lamED(H);wb=np.sqrt(2*H);r1=[];r2=[]
    gs=(.01,.05,.2,.5,1,2,4,8,20) if H<9 else (.05,.2,.5,1,2,4,8)
    for g in gs:
        x=g/2/wb;l=lam(C,g,o,int(60+(20 if g>.02 else 10)/g));r1.append(round(1/l/(g/ls+1/(g*le)),3));r2.append(round(1/l/(g/ls*(np.sqrt(1+x*x)+x)/(2*x)+1/(g*le)),3))
    print('H',H,'lamED/g %.5g lamSm*g %.5g'%(le,ls),'\n g',gs,'\n ED+Smol',[float(a) for a in r1],'\n ED+Kramers',[float(a) for a in r2],flush=True)
# memory Ql: J_eff = T sum |p_k|^2 c^2/(c^2+(k w)^2), V=cos2x (depth 2), f=sin x
from t6 import Qm
C=Circ([0,0,1,0],[0,1]);H=2.
def Qlm(c,nq=80,nt=2048):
    from scipy.special import ellipj
    xs,ws=np.polynomial.legendre.leggauss(nq);t=(xs+1)/2;tot=0
    x=(np.arange(4000)+.5)/4000*np.pi-np.pi/2;h=np.pi/4000 # well coordinate y, V=-1+2 sin^2 y, f=cos y
    for ti,wi in zip(t,ws/2):
        e=H*(3*ti**2-2*ti**3);we=wi*H*6*ti*(1-ti);m=e/H;Tp=4*ellipk(m)/np.sqrt(2*H)
        s=np.arange(nt)/nt*Tp;p=np.sqrt(2*e)*ellipj(np.sqrt(2*H)*s,m)[1]
        P=np.abs(np.fft.fft(p)/nt)**2;w=2*np.pi/Tp*np.fft.fftfreq(nt,1/nt)
        J=Tp*np.sum(P*(c*c/(c*c+w*w) if c else 1))
        V=H*np.sin(x)**2;q=np.sqrt(np.maximum(e-V,0))
        Ph=np.sum(np.cos(x)*np.exp(1-V)*np.sqrt(2*np.pi)*(1-erfc(q)))*h
        tot+=we*2*np.exp(e-1)*Ph**2/J
    return tot/(np.sqrt(2*np.pi)*C.Zx)
print('Ql memoryless check',Qlm(0),'(1.78597)')
for c in(1.,.3): 
    L=Qlm(c,160);print('c',c,'Ql(mem)',L,'bound with it at g=5,10,20,40',[round(g*C.Qh+L/g,3) for g in(5,10,20,40)])
