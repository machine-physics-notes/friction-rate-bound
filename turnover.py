"""Where the sum rule is weak: between weak and strong friction.  Double well A cos 2x on the circle, f = sin x, barrier 2A (kT = m = 1).
Rate = <f^2>/(2Q).  k_TST = rate if every crossing of a barrier top counted as a hop (both exits of a well) = 2 exp(-A) / (sqrt(2 pi) pi I0(A)).
Prints for each barrier: the largest true rate, the largest value of the limit 1/(1/k_ED + 1/k_SD), and the largest ratio limit/true rate."""
from multiprocessing import Pool

import numpy as np
from scipy.special import i0e

from spec1d import Q, setup
from t2 import Ql

FRICTIONS = np.exp(np.linspace(np.log(.15), np.log(6), 33))


def one(a):
    A, g, M = a
    D, fv, _, Qh, f2 = setup(lambda x: A * np.cos(2 * x), np.sin, M=M)
    return Q(g, D, fv, int(60 + 90 / g)), Qh, f2


if __name__ == '__main__':
    print('barrier  true/TST  at g    limit/TST  at g    limit/true  at g    change with a larger basis')
    with Pool(4) as pool:
        for A, M in ((1., 24), (2.5, 30), (4., 34), (6., 40), (8., 46), (10., 52)):
            r = np.array(pool.map(one, [(A, g, M) for g in FRICTIONS], chunksize=2))
            r2 = np.array(pool.map(one, [(A, g, M + 10) for g in FRICTIONS[::8]], chunksize=1))
            q, Qh, f2 = r[:, 0], r[0, 1], r[0, 2]
            tst = 2 * np.exp(-2 * A) / (np.sqrt(2 * np.pi) * np.pi * i0e(A))
            true, limit = f2 / (2 * q) / tst, f2 / (2 * (FRICTIONS * Qh + Ql(A) / FRICTIONS)) / tst
            i, j, k = true.argmax(), limit.argmax(), (limit / true).argmax()
            print(f'{2 * A:4.0f} kT   {true[i]:.3f}    {FRICTIONS[i]:.2f}    {limit[j]:.3f}     {FRICTIONS[j]:.2f}    {(limit / true)[k]:.3f}       {FRICTIONS[k]:.2f}    {np.abs(r2[:, 0] / q[::8] - 1).max():.1e}', flush=True)
