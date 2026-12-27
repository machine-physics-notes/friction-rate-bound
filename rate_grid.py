"""How far does the true rate of the double well exceed the sum formula with Kramers' rate?  A finer grid.  Added on 27 December 2026.

AI-generated (model: Claude Fable 5.2, by Anthropic), not peer reviewed.  See the correction of that date at the third point of section 1 of README.md.

referee/t3b.py compares, for V = -(H/2) cos 2x and barriers H = 1, 3, 5, 8 and 12 kT, the slowest decay rate lam of the double well with the
sum formula in which the strong-friction rate is replaced by Kramers' rate for moderate to strong friction.  Its line "ED+Kramers" prints

    (1 / lam) / (1 / k_Kramers + 1 / k_ED),

a ratio that would be at least 1 if that formula were an upper limit of the rate.  The smallest value there is 0.827, at H = 3 and g = 2.
This program computes the same ratio, with the same functions, on a finer grid of barriers and frictions.

  part 1  the numbers of referee/out_t3b.txt for H = 3 again (a control: the program stops if they differ)
  part 2  the ratio for barriers from 1 to 6 kT and frictions from 0.5 to 5
  part 3  a finer grid around the smallest value of part 2
  part 4  the smallest value again with larger bases and a finer grid of energies

The functions are the referee's: Circ from referee/core.py, lam from referee/t3fun.py, and lamED, which is copied here from referee/t3b.py
because that file cannot be imported without running it.

usage: python rate_grid.py        numpy and scipy; one process; a few minutes; it writes no file
"""
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.special import ellipe, ellipk

sys.path.insert(0, str(Path(__file__).resolve().parent / 'referee'))
from core import Circ                              # noqa: E402
from t3fun import lam                              # noqa: E402


def lamED(H, n=200000):
    """Copied from referee/t3b.py: the decay rate of the energy-diffusion equation, divided by g."""
    t = np.linspace(0, 1, n + 1); E = H * (1 - (1 - t) ** 2); Em = (E[1:] + E[:-1]) / 2; h = np.diff(E); k = Em / H
    J = 8 * np.sqrt(2 * H) / 2 * (ellipe(k) - (1 - k) * ellipk(k)); T = 4 * ellipk(k) / np.sqrt(2 * H); u = 1 - k
    for _ in range(60):
        F = np.cumsum(T * np.exp(-Em) * u * h); G = F / (J * np.exp(-Em)) * h; v = np.cumsum(G[::-1])[::-1] - G / 2; l = u.max() / v.max(); u = v / v.max()
    return l


class Well:
    """One barrier: the three ingredients that do not depend on g."""

    def __init__(self, H, K=24, n=200000):
        self.H, self.C = H, Circ([0, 0, H / 2, 0], [0, 1], K)
        self.o = self.C.k % 2 != 0
        D = self.C.D[np.ix_(self.o, self.o)]
        self.ls = eigh(D.conj().T @ D, eigvals_only=True)[0]          # the strong-friction rate times g
        self.le = lamED(H, n)                                         # the weak-friction rate divided by g
        self.wb = np.sqrt(2 * H)

    def ratio(self, g, more=1):
        """The line "ED+Kramers" of referee/t3b.py; more > 1 takes more levels of velocity."""
        x = g / 2 / self.wb
        true = lam(self.C, g, self.o, more * int(60 + (20 if g > .02 else 10) / g))
        return 1 / true / (g / self.ls * (np.sqrt(1 + x * x) + x) / (2 * x) + 1 / (g * self.le))


def main():
    print('PART 1  control: H = 3 at g = 0.5, 1, 2, 4, 8 against referee/out_t3b.txt')
    w = Well(3)
    row = [round(float(w.ratio(g)), 3) for g in (.5, 1, 2, 4, 8)]
    print('  ', row, '  stored: [0.917, 0.831, 0.827, 0.898, 0.961]')
    assert row == [0.917, 0.831, 0.827, 0.898, 0.961]

    print('PART 2  the ratio (1/lam) / (1/k_Kramers + 1/k_ED); below 1 means that the true rate is higher than the formula')
    gs = [round(10 ** (-0.3 + 0.1 * j), 3) for j in range(11)]
    print('   H \\ g ' + ''.join(f'{g:8.3f}' for g in gs))
    best = (9.0, None, None)
    for H in (1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6):
        w = Well(H)
        r = [float(w.ratio(g)) for g in gs]
        print(f'  {H:5.1f}  ' + ''.join(f'{v:8.4f}' for v in r), flush=True)
        j = int(np.argmin(r))
        best = min(best, (r[j], H, gs[j]))
    print(f'  smallest: {best[0]:.4f} at H = {best[1]} and g = {best[2]}; the true rate is {100 * (1 / best[0] - 1):.1f}% higher there')

    print('PART 3  a finer grid around it: H in steps of 0.1, g in steps of 4.7%')
    fine = (9.0, None, None)
    for H in np.round(np.arange(best[1] - 0.5, best[1] + 0.501, 0.1), 1):
        if H < 0.5:
            continue
        w = Well(float(H))
        for g in best[2] * 10 ** np.arange(-0.14, 0.141, 0.02):
            fine = min(fine, (float(w.ratio(float(g))), float(H), float(g)))
    r0, H0, g0 = fine
    edge = abs(H0 - best[1]) > 0.45 or abs(np.log10(g0 / best[2])) > 0.13
    print(f'  smallest: {r0:.4f} at H = {H0:.1f} and g = {g0:.3f}; the true rate is {100 * (1 / r0 - 1):.1f}% higher there'
          f'{"   (ON THE EDGE of this grid)" if edge else "   (inside this grid)"}')
    for H in (1.0, 3.0, 5.0):
        if H != H0:
            w = Well(H)
            r = min(float(w.ratio(float(g))) for g in 10 ** np.arange(-0.3, 0.701, 0.02))
            print(f'  for comparison, the smallest over g at H = {H:.0f}: {r:.4f} ({100 * (1 / r - 1):.1f}% higher)')

    print('PART 4  the smallest value with larger bases')
    a = float(Well(H0).ratio(g0))
    b = float(Well(H0, K=36).ratio(g0))
    c = float(Well(H0).ratio(g0, more=2))
    d = float(Well(H0, n=800000).ratio(g0))
    print(f'  as above {a:.6f} | 36 Fourier modes for 24: {b:.6f} | twice the levels of velocity: {c:.6f} | four times the grid of energies: {d:.6f}')
    change = max(abs(b - a), abs(c - a), abs(d - a))
    print(f'  largest change {change:.1e}')
    assert change < 2e-4 and not edge
    print('done')


if __name__ == '__main__':
    main()
