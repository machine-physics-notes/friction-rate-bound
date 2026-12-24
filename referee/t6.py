# C6 memory kernel. V=cos2x, f=sin x. blocks by N=n_p+n_z
from core import *
import time
def Qm(g,c,N,K):
    C=Circ([0,0,1,0],[0,1],K);o=(C.k%2!=0);D=C.D[np.ix_(o,o)];Dh=D.conj().T;M=o.sum();I=np.eye(M);f=C.f[o]
    w=np.sqrt(g*c)
    def B(n): # states (np=j,nz=n-j)
        X=np.diag([c*(n-j) for j in range(n+1)]).astype(float)
        for j in range(n+1):
            if j>0: X[j-1,j]-=w*np.sqrt(j*(n-j+1))      # az^+ ap
            if j<n: X[j+1,j]+=w*np.sqrt((j+1)*(n-j))    # ap^+ az
        return X
    S=np.kron(B(N)+1e-0*0*np.eye(N+1),I).astype(complex)
    for n in range(N,0,-1):
        up=np.zeros((n+1,n))
        for j in range(n): up[j+1,j]=np.sqrt(j+1)
        U=np.kron(up,D);W=np.kron(up.T,Dh)
        S=np.kron(B(n-1),I)+W@np.linalg.solve(S,U)
    return (f.conj()@np.linalg.solve(S,f)).real
if __name__=='__main__':
    C=Circ([0,0,1,0],[0,1]);L=C.Ql(120,6000);print('Qh',C.Qh,'Ql',L)
    for g,ref in((5,8.851),(10,17.974),(20,39.129),(40,83.06)):
        q=[Qm(g,1.,N,K) for N,K in((16,8),(24,8),(24,12),(30,10))]
        s=np.log(Qm(g*1.02,1.,24,8)/Qm(g/1.02,1.,24,8))/2/np.log(1.02)
        print(g,'c=1',np.round(q,4),'claimed',ref,'local s %.4f'%s,'C1 bound %.3f'%(g*C.Qh+L/g),flush=True)
    print('c=.3 g=10',[Qm(10,.3,N,K) for N,K in((20,8),(30,8),(30,12),(36,10))],'bound',10*C.Qh+L/10)
