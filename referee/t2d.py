# 2D torus, nonseparable V, blocks by n=n1+n2, optional uniform field B, anisotropic Gamma; check C1,C2,|s|
from core import *
import time
K=3;k=np.arange(-K,K+1);G=32;x=np.arange(G)*2*np.pi/G;X,Y=np.meshgrid(x,x,indexing='ij')
kk=[(i,j) for i in k for j in k];M=len(kk)
def setup(V,Vx,Vy,F):
    w=np.exp(-V);F=F-(F*w).sum()/w.sum();ft=lambda h:np.fft.fft2(h)/G**2
    def T(h): c=ft(h);return np.array([[c[(a[0]-b[0])%G,(a[1]-b[1])%G] for b in kk] for a in kk])
    D=[np.diag([1j*a[q] for a in kk])+T(d/2) for q,d in((0,Vx),(1,Vy))]
    n=np.sqrt(w.mean());v=lambda h:np.array([ft(h)[a[0]%G,a[1]%G] for a in kk])/n
    e=v(np.exp(-V/2));return D,v(F*np.exp(-V/2)),np.outer(e,e.conj())/np.vdot(e,e)
def Q(st,g,B,Gam,N):
    D,f,P=st;I=np.eye(M)
    def Bl(n):
        X=np.diag([g*(Gam[0]*j+Gam[1]*(n-j)) for j in range(n+1)]).astype(float)
        for j in range(n+1):
            if j<n: X[j+1,j]-=B*np.sqrt((j+1)*(n-j))
            if j>0: X[j-1,j]+=B*np.sqrt(j*(n-j+1))
        return np.kron(X,I).astype(complex)
    S=Bl(N)
    for n in range(N,0,-1):
        u1=np.zeros((n+1,n));u2=np.zeros((n+1,n))
        for j in range(n): u1[j+1,j]=np.sqrt(j+1);u2[j,j]=np.sqrt(n-j)
        U=np.kron(u1,D[0])+np.kron(u2,D[1]);S=Bl(n-1)+U.conj().T@np.linalg.solve(S,U)
    return (f.conj()@np.linalg.solve(S+P,f)).real
def main():
    c,s=np.cos,np.sin
    V=.8*c(X)+.6*c(Y)+.9*c(X-Y)+.4*s(X+Y);Vx=-.8*s(X)-.9*s(X-Y)+.4*c(X+Y);Vy=-.6*s(Y)+.9*s(X-Y)+.4*c(X+Y)
    st=setup(V,Vx,Vy,c(X)+.5*s(Y)-.7*s(X+Y))
    for B,Gam in((0,(1,1)),(0,(1,4)),(3,(1,1)),(3,(1,4))):
        t=time.time();gs=[.6*1.5**i for i in range(7)];q=np.array([Q(st,g,B,Gam,10) for g in gs]);q8=Q(st,.6,B,Gam,8)
        D,f,P=st;Qh=(f.conj()@np.linalg.solve(D[0].conj().T@D[0]/Gam[0]+D[1].conj().T@D[1]/Gam[1]+P,f)).real
        g=np.array(gs);sl=np.diff(np.log(q))/np.log(1.5)
        print('B',B,'Gam',Gam,'Q',np.round(q,4),'N8 at .6: %.4f'%q8,'secant s',np.round(sl,3),'\n  stronger-C1 ratio (Ql->g0Q(g0))',np.round(q/(g*Qh+0*g),3),'gQ',np.round(g*q,3),'log-convexity-type check min over triples:',min((q[i-1]+q[i+1])/(q[i]*2*c(0)) for i in range(1,6)),round(time.time()-t,1),flush=True)
main()
