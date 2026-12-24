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
