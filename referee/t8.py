# (i) 2D harmonic + field, polynomial basis exact: f=|x|^2-2 and f=x1^2-x2^2, B; (ii) 2D nonseparable torus with field; (iii) random matrices
from core import *
from scipy.optimize import differential_evolution
def lad(n): return np.diag(np.sqrt(np.arange(1,n)),1)
n=3;a=lad(n);I=np.eye(n)
def op(m,i): 
    r=np.eye(1)
    for j in range(4): r=np.kron(r,m if j==i else I)
    return r
b1,b2,a1,a2=[op(a,i) for i in range(4)]  # b: x ladders, a: p ladders (unit harmonic: D=b)
lev=sum(op(np.diag(np.arange(n)),i) for i in range(4)).diagonal()
ix=np.where(np.abs(lev-2)<1e-9)[0]
def Lm(g,B,w2=1.0,G=(1,1)): # -L on level 2, isotropic wells
    L=(a1.T@b1-b1.T@a1)*1+(a2.T@b2-b2.T@a2)-g*(G[0]*a1.T@a1+G[1]*a2.T@a2)+B*(a1.T@a2-a2.T@a1)
    return -L[np.ix_(ix,ix)]
e=np.zeros(81);e[0]=1
r2=((b1.T@b1.T+b2.T@b2.T)@e)[ix];d2=((b1.T@b1.T-b2.T@b2.T)@e)[ix]   # x^2-1 = sqrt2 h2 = b^+2 |0>
Q=lambda f,g,B:f@np.linalg.lstsq(Lm(g,B),f,rcond=None)[0]
for B in(0,1,3):
    for g in(.05,1,3,30):
        q=Q(r2,g,B);Qov=2*(g*g+B*B)/g;Ql=2*(1+B*B)
        print('r^2 B',B,'g',g,'Q',round(q,5),'formula 2(g+(1+B^2)/g)',round(2*(g+(1+B*B)/g),5),'| field-overdamped Q + Ql/g =',round(Qov+Ql/g,5))
for B in(0,.5,2): print('x1^2-x2^2 B',B,[(g,'Q',round(Q(d2,g,B),4),'gQ',round(g*Q(d2,g,B),4)) for g in(.001,.01,.1,1,10,100)])
# (iii) adversarial: random skew A (no parity), PSD S with kernel, dims 6
def qs(z,ret=False):
    d=5;A=np.zeros((d,d));iu=np.triu_indices(d,1);A[iu]=z[:10];A-=A.T
    R=z[10:25].reshape(3,5);S=R.T@R;f=z[25:30];g=np.exp(z[30])
    u=np.linalg.solve(g*S+A+1e-10*np.eye(d),f);us=np.linalg.solve(g*S-A+1e-10*np.eye(d),f)
    return 1-abs(g*us@S@u/(f@u))
r=differential_evolution(qs,[(-1,1)]*30+[(-2,2)],seed=1,maxiter=400,popsize=5);print('min 1-|s| over skew A, sym S(rank3), no parity:',r.fun)
# non-self-adjoint S counterexample
J=np.array([[0,0,0],[0,0,1],[0,-1,0.]]);S=np.array([[1,2,0],[-2,1,0],[0,0,1.]])
q=lambda g:np.linalg.solve(g*S+J,np.eye(3))[0,0]
print('nonselfadjoint S: gQ:',[(g,round(g*q(g),4)) for g in(1e-3,.1,1,10,1000)])
