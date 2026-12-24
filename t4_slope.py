"""Slope d ln Q/d ln g with memory in the friction, kernel g c exp(-c t), c = 0.3 and 1, double well cos 2x.  Without memory a slope beyond 1 is impossible.
"basis change": largest change of Q when the basis is made larger (the printed Q are from the larger basis)."""
import numpy as np, t3_memory as t
from multiprocessing import Pool
def f(a):
    A,g,c,M,Np,Nk=a; t.A=A; return t.Qmem(g,c,M,Np,Nk)[0]
if __name__=='__main__':
    G=(5.,10.,20.,40.,80.); C=(.3,1.)
    L=[(1.,g,c,*b) for b in ((7,24,16),(8,30,24)) for c in C for g in G]
    with Pool(4) as p: q=np.array(p.map(f,L,chunksize=1)).reshape(2,2,5)
    for i,c in enumerate(C):
        print('c',c,'Q',q[1,i].round(4),'basis change',f'{np.abs(q[0,i]/q[1,i]-1).max():.5f}','slopes',(np.diff(np.log(q[1,i]))/np.diff(np.log(G))).round(3))
