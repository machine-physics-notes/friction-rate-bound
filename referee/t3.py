# C3: symmetric two-well circle V=-(H/2)cos2x... exact slowest relaxation lam(g) vs energy-diffusion and Smoluchowski eigenvalues
from core import *
from scipy.linalg import eigh,eigh_tridiagonal
from scipy.special import ellipk
def lam(C,g,o,N):
    D=C.D[np.ix_(o,o)];Dh=D.conj().T;I=np.eye(o.sum());mu=0.
    def S0(mu):
        S=(g*N-mu)*I+0j
        for n in range(N-1,0,-1): S=(g*n-mu)*I+(n+1)*Dh@np.linalg.solve(S,D)
        return Dh@np.linalg.solve(S,D)
    for _ in range(40):              # fixed point: smallest eig of S0(mu)=mu
        m=eigh(S0(mu),eigvals_only=True,subset_by_index=[0,0])[0]
        if abs(m-mu)<1e-10*m: break
        mu=m
    return mu
def lamED(H,n=6000):
    # one well of V=(H/2)(1-cos2y): E in(0,H): -(J e^-E u')'=lam T e^-E u, u(H)=0, T=J'
    y=(np.arange(4000)+.5)/4000*np.pi/2
    t=np.linspace(0,1,n+1);E=H*(1-(1-t)**2);Em=(E[1:]+E[:-1])/2
    def J(e): # 4 int_0^{yt} sqrt(2(e-V)); sub sin y=sqrt(e/H) sin th
        k=e/H;th=y;return 4*np.sqrt(2*e)*np.sum(np.cos(th)**2*np.sqrt(e/H)*0+np.cos(th)*np.cos(th)*np.sqrt(k)/np.sqrt(1-k*np.sin(th)**2))*(y[1]-y[0])
    Je=np.array([J(e) for e in Em]);JE=np.array([0]+[J(e) for e in E[1:-1]])
    T=4*ellipk(np.minimum(E[1:-1]/H,1-1e-15))/np.sqrt(2*H)
    h=np.diff(E);c=Je*np.exp(-Em)/h               # links between nodes
    w=np.empty(n);w[1:]=T*np.exp(-E[1:-1])*(h[1:]+h[:-1])/2;w[0]=2*np.pi/np.sqrt(2*H)*h[0]/2
    d=c.copy();d[1:]+=c[:-1];s=1/np.sqrt(w)
    return eigh_tridiagonal(d*s*s,-c[:-1]*s[1:]*s[:-1],select='i',select_range=(0,0))[0][0]
for H in(.5,1,2,3,5,8):
    C=Circ([0,0,H/2,0],[0,1],20);o=C.k%2!=0;D=C.D[np.ix_(o,o)]
    ls=eigh(D.conj().T@D,eigvals_only=True)[0];le=lamED(H);wb=np.sqrt(2*H);tst=2*np.sqrt(2*H)/(2*np.pi)*2*np.exp(-H)
    out=[]
    for g in(.05,.1,.2,.5,1,2,4,8,20):
        l=lam(C,g,o,int(60+20/g));kr=np.sqrt(1+g*g/4/wb**2)-g/2/wb
        out.append((g,round((1/l)/(g/ls+1/(g*le)),4),round((1/l)/(1/(ls/g*(1))*0+g/ls*(1/kr)/(g/wb)+1/(g*le)),4)))
    print('H',H,'lamED/g %.5g lamSm*g %.5g'%(le,ls),'\n   (g, ratio to ED+Smol, ratio to ED+Kramers):',out,flush=True)
