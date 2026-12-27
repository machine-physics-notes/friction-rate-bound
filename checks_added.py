"""Three checks behind the additions of 27 December 2026 in README.md.

AI-generated (model: Claude Fable 5.2, by Anthropic), not peer reviewed.

  part 1  The two-dimensional row of section 4 (torus2d.py) with truncations that are far too crude: does its test of the sum still pass?
          torus2d.py is run unchanged except for the number K of Fourier modes in each direction and the number of velocity levels.
  part 2  The eight stored points of the referee's search for a violation of Theorem 1 (referee/out_t2.txt): the slack once more, with the
          coarse Ql of the search and with finer ones, and with a finer Q.  The stored points are rounded to three decimals, so the
          slack with the coarse Ql is close to the stored one and not equal to it.
  part 3  From the stored outputs only: how far the simulated values with memory lie from the spectral ones, and in how many of the 12
          cases of out_t3_memory.txt the sum bound still holds.

Run:  python checks_added.py     numpy and scipy; one process; a few minutes, nearly all of it in part 1.  It writes no file.
"""
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / 'referee'))


def torus(K):
    """The functions of torus2d.py with K Fourier modes in each direction."""
    src = (HERE / 'torus2d.py').read_text(encoding='utf-8')
    assert src.count('K, G = 4, 32') == 1
    space = {'__name__': 'torus2d_with_other_K'}
    exec(compile(src.replace('K, G = 4, 32', f'K, G = {K}, 32'), 'torus2d.py', 'exec'), space)
    return space


def two_dimensions(K, N):
    t = torus(K)
    X, Y, c, s = t['X'], t['Y'], np.cos, np.sin
    V = .8 * c(X) + .6 * c(Y) + .9 * c(X - Y) + .4 * s(X + Y)               # potential, derivatives and observable as in torus2d.py
    Vx, Vy = -.8 * s(X) - .9 * s(X - Y) + .4 * c(X + Y), -.6 * s(Y) + .9 * s(X - Y) + .4 * c(X + Y)
    system = t['prepare'](V, Vx, Vy, c(X) + .5 * s(Y) - .7 * s(X + Y))
    g = np.array([.6 * 1.6 ** i for i in range(6)])
    rows = []
    for B, gamma in ((0, (1, 1)), (0, (1, 4)), (3, (1, 1)), (3, (1, 4))):
        q = np.array([t['Q'](system, y, B, gamma, N) for y in g])
        D, f, P = system
        Qh = (f.conj() @ np.linalg.solve(D[0].conj().T @ D[0] / gamma[0] + D[1].conj().T @ D[1] / gamma[1] + P, f)).real
        L0 = g[0] * q[0] - g[0] ** 2 * Qh
        ratio = q[1:] / (g[1:] * Qh + L0 / g[1:])
        rows.append((B, gamma, q[0], ratio.min(), ratio.max()))
    return rows


def part1():
    print('PART 1  torus2d.py with K Fourier modes in each direction and N levels of velocity; the stored run has K = 4, N = 8')
    stored = re.findall(r'field (\d), friction \((\d), (\d)\): Q/\(g Qh \+ L0/g\) from ([0-9.]+) to ([0-9.]+);',
                        (HERE / 'out_torus2d.txt').read_text(encoding='utf-8'))
    assert len(stored) == 4
    good = None
    for K, N in ((4, 8), (2, 3), (1, 2)):
        rows = two_dimensions(K, N)
        if good is None:
            good = rows
            for (B, gamma, q0, lo, hi), st in zip(rows, stored):
                assert (str(B), str(gamma[0]), str(gamma[1]), f'{lo:.4f}', f'{hi:.4f}') == st, (rows, stored)
        for (B, gamma, q0, lo, hi), ref in zip(rows, good):
            print(f'  K = {K}, N = {N}   field {B}, friction {gamma}:   Q at g = 0.6: {q0:.4f} ({q0 / ref[2] - 1:+.1%} against K = 4, N = 8)   '
                  f'Q/(g Qh + L0/g) from {lo:.4f} to {hi:.4f}', flush=True)
    print()


def part2():
    import core
    print('PART 2  the eight stored points of referee/t2.py for Theorem 1:  slack = Q/(g Qh + Ql/g) - 1')
    print('        Ql(a, b): a points of quadrature in each stretch of energies, b points in x; the search used Ql(16, 300)')
    lines = [x for x in (HERE / 'referee' / 'out_t2.txt').read_text(encoding='utf-8').splitlines() if x.startswith("('C1'")]
    assert len(lines) == 8
    least = []
    for line in lines:
        seed = int(re.match(r"\('C1', (\d+),", line).group(1))
        stored = float(re.search(r'np\.float64\(([^)]+)\)', line).group(1))
        evaluations = int(re.search(r'\), (\d+), \[', line).group(1))
        z = np.array([float(x) for x in re.search(r'\[([^\]]+)\]\)$', line).group(1).split(',')])
        assert len(z) == 14
        v, f, g = z[:6], z[6:12] / (np.linalg.norm(z[6:12]) + 1e-9), float(np.exp(z[12]))
        C = core.Circ(v, f, 14)
        N = int(40 + 20 / g)
        q = C.Q(g, N)
        fineC = core.Circ(v, f, 28)
        fineq = fineC.Q(g, 2 * N)
        ql = {a: C.Ql(*a) for a in ((16, 300), (60, 1500), (120, 6000), (240, 24000))}
        slack = {a: q / (g * C.Qh + ql[a] / g) - 1 for a in ql}
        best = fineq / (g * fineC.Qh + ql[240, 24000] / g) - 1
        least.append(best)
        print(f'  run {seed}: g = {g:.3f}, {evaluations} evaluations, stored slack {stored:.6f} | again with Ql(16, 300) {slack[16, 300]:.6f} | '
              f'Ql(60, 1500) {slack[60, 1500]:.6f} | Ql(120, 6000) {slack[120, 6000]:.6f} | Ql(240, 24000) {slack[240, 24000]:.6f} | '
              f'that and a finer Q {best:.6f} | coarse Ql / finest Ql - 1 = {ql[16, 300] / ql[240, 24000] - 1:+.2%}', flush=True)
    print(f'  smallest slack with the finest Ql and the finer Q: {min(least):.6f};   all eight above 0: {all(x > 0 for x in least)}')
    print()


def part3():
    print('PART 3  from the stored outputs')
    spectral = {}
    for c, body in re.findall(r'c ([0-9.]+) Q \[([^\]]+)\]', (HERE / 'out_t4_slope.txt').read_text(encoding='utf-8')):
        for g, q in zip((5., 10., 20., 40., 80.), body.split()):
            spectral[float(c), g] = float(q)
    for c, g, q, err in re.findall(r'c ([0-9.]+) g ([0-9.]+) Q sim ([0-9.]+) \+- ([0-9.]+)', (HERE / 'out_sim_mem.txt').read_text(encoding='utf-8')):
        c, g, q, err = float(c), float(g), float(q), float(err)
        print(f'  simulation c = {c}, g = {g:g}: {q} +- {err};  spectral {spectral[c, g]};  apart by {(q - spectral[c, g]) / err:+.2f} standard errors')
    print(f'  the fifth value, 13.70 +- 0.07 at c = 0.3, g = 10, is quoted in referee/REPORT.md only;  spectral {spectral[0.3, 10.]};  '
          f'apart by {(13.70 - spectral[0.3, 10.]) / 0.07:+.2f} standard errors')
    ratios = [float(x) for x in re.findall(r'ratio=([0-9.]+)', (HERE / 'out_t3_memory.txt').read_text(encoding='utf-8'))]
    assert len(ratios) == 12
    print(f'  out_t3_memory.txt: the sum bound fails (ratio below 1) in {sum(r < 1 for r in ratios)} of 12 cases and holds in {sum(r >= 1 for r in ratios)}')
    print()


if __name__ == '__main__':
    part3()
    part2()
    part1()
    print('done')
