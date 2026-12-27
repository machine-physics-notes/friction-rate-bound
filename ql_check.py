"""A finer value of Ql for V = A cos x, f = cos x, and the 27 ratios of t1.py computed again with it.

AI-generated (model: Claude Fable 5.2, by Anthropic), not peer reviewed.  Added on 27 December 2026; see the correction in section 4 of README.md.

t1.py gets the weak-friction value Ql from sums with 4000 points in x for each orbit and 3000 energies.  Here the three orbit integrals are closed
forms with complete elliptic integrals (part 1 holds them against direct quadrature), and the integral over the energy is taken on a grid that
is graded towards the energy of the barrier top from both sides, in four sizes to show that it has converged (part 2):

    Ql = (1/Z) * integral over E of J(E)^2 e^E / S(E),        J(E) = integral from the bottom up to E of (F0 - m T) e^-E',
    F0 = integral of cos x over one orbit in time, T = the period, S = the action, all three for both signs of p,
    m = the mean of cos x in equilibrium, Z = the integral of e^-H over x and p.

Part 3 asks whether the stored Q itself is good enough for a ratio that is 1.00005: Q at A = 5, g = 0.03 with more Fourier modes.
Part 4 computes the 27 ratios Q/(g Qh + Ql/g) again with the finer Ql.  Q and g Qh are taken from out_t1.txt.

Run:  python ql_check.py        numpy and scipy; one process; about a minute, more on a busy machine; it reads out_t1.txt next to it and writes no file.
"""
import re
import sys
from pathlib import Path

import numpy as np
from scipy import integrate, special

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def orbit_u(u, A, below):
    """(F0, T, S) of the orbit at the distance u = |E - A| from the energy A of the barrier top (so that nothing is lost when u is tiny)."""
    w = np.sqrt(A)
    u = np.asarray(u, dtype=float)
    if below:                                            # E = A - u: the particle swings in the well; modulus k^2 = 1 - u/(2A)
        m1 = u / (2 * A)
        K, Ee = special.ellipkm1(m1), special.ellipe(1 - m1)
        T = 4 * K / w
        F0 = -(4 / w) * (2 * Ee - K)
        S = 16 * w * (Ee - m1 * K)
    else:                                                # E = A + u: it runs over the tops; modulus q^2 = 2A/(2A + u)
        m1 = u / (2 * A + u)
        q2 = 1 - m1
        q = np.sqrt(q2)
        K, Ee = special.ellipkm1(m1), special.ellipe(q2)
        T = 2 * (2 * q * K / w)
        F0 = -2 * (2 * q / w) * (K - 2 * (K - Ee) / q2)
        S = 16 * w * Ee / q
    return F0, T, S


def direct(E, A):
    """The same three integrals by adaptive quadrature in x."""
    opts = dict(limit=400, epsabs=1e-13, epsrel=1e-12)
    if E < A:
        a = np.arccos(E / A)

        def f(ph, with_cos):
            x = np.pi + (np.pi - a) * np.sin(ph)
            return (np.cos(x) if with_cos else 1.0) / np.sqrt(2 * (E - A * np.cos(x))) * (np.pi - a) * np.cos(ph)
        F0 = 2 * integrate.quad(f, -np.pi / 2, np.pi / 2, args=(True,), **opts)[0]
        T = 2 * integrate.quad(f, -np.pi / 2, np.pi / 2, args=(False,), **opts)[0]
        S = 2 * integrate.quad(lambda x: np.sqrt(np.maximum(2 * (E - A * np.cos(x)), 0)), a, 2 * np.pi - a, **opts)[0]
    else:
        F0 = 2 * integrate.quad(lambda x: np.cos(x) / np.sqrt(2 * (E - A * np.cos(x))), 0, 2 * np.pi, **opts)[0]
        T = 2 * integrate.quad(lambda x: 1 / np.sqrt(2 * (E - A * np.cos(x))), 0, 2 * np.pi, **opts)[0]
        S = 2 * integrate.quad(lambda x: np.sqrt(2 * (E - A * np.cos(x))), 0, 2 * np.pi, **opts)[0]
    return F0, T, S


def Ql(A, N):
    """Returns (Ql, relative mismatch of the two halves of the flux, which must cancel)."""
    Z = np.sqrt(2 * np.pi) * 2 * np.pi * special.i0(A)
    m = -special.i1(A) / special.i0(A)
    t = (np.arange(N) + 0.5) / N
    parts = []
    for sign, span in ((-1, 2 * A), (+1, 40.0)):         # E - A = -2A t^6 below the top, +40 t^6 above it
        u = span * t ** 6
        E = A + sign * u
        dE = span * 6 * t ** 5 / N
        F0, T, S = orbit_u(u, A, sign < 0)
        parts.append((E, dE, (F0 - m * T) * np.exp(-E), S))
    (Eb, dEb, gb, Sb), (Ea, dEa, ga, Sa) = parts
    o = np.argsort(Eb)                                   # below the top: from the bottom of the well upwards
    Eb, dEb, gb, Sb = Eb[o], dEb[o], gb[o], Sb[o]
    Jb = np.cumsum(gb * dEb) - 0.5 * gb * dEb
    Ja = -(np.cumsum((ga * dEa)[::-1])[::-1] - 0.5 * ga * dEa)
    below, above = np.sum(gb * dEb), np.sum(ga * dEa)
    q = (np.sum(Jb ** 2 * np.exp(Eb) / Sb * dEb) + np.sum(Ja ** 2 * np.exp(Ea) / Sa * dEa)) / Z
    return q, (below + above) / abs(below)


if __name__ == '__main__':
    print('PART 1  closed forms against direct quadrature, A = 5:  F0, T, S')
    worst = 0.0
    for E in (-4.0, 0.3, 4.9, 5.2, 9.0):
        u = abs(E - 5.0)
        c = [float(x) for x in orbit_u(u, 5.0, E < 5.0)]
        d = direct(E, 5.0)
        worst = max(worst, max(abs(a - b) / abs(b) for a, b in zip(c, d)))
        print(f'  E = {E:5.1f}   closed forms {c[0]:.10f} {c[1]:.10f} {c[2]:.10f}   direct {d[0]:.10f} {d[1]:.10f} {d[2]:.10f}')
    print(f'  largest relative difference {worst:.1e}')
    assert worst < 1e-9

    text = (HERE / 'out_t1.txt').read_text(encoding='utf-8')
    stored = {float(a): float(b) for a, b in re.findall(r'([0-9.]+): \(np\.float64\(([0-9.e+-]+)\)', text)}
    assert sorted(stored) == [0.5, 2.0, 5.0]
    print('PART 2  Ql on four grids of energies (20,000 to 1,280,000 points on each side of the barrier top), the value the last two point to')
    print('        if the error falls with the square of the number of points, and the value that t1.py stored')
    fine = {}
    for A in (0.5, 2.0, 5.0):
        vals = [Ql(A, N) for N in (20000, 80000, 320000, 1280000)]
        fine[A] = (16 * vals[-1][0] - vals[-2][0]) / 15
        steps = [abs(b[0] - a[0]) for a, b in zip(vals, vals[1:])]
        assert abs(vals[-1][0] / vals[-2][0] - 1) < 1e-6 and abs(vals[-1][1]) < 1e-5 and steps[2] < steps[1] / 8 < steps[0] / 64, vals
        print(f'  A = {A}:  ' + '  '.join(f'{x[0]:.10f}' for x in vals) + f'  ->  {fine[A]:.10f}   (the two halves of the flux cancel to {abs(vals[-1][1]):.0e})   '
              f'stored {stored[A]:.10f}   stored/finer - 1 = {stored[A] / fine[A] - 1:+.2e}')

    from spec1d import Q, setup
    print('PART 3  Q at A = 5, g = 0.03 with more Fourier modes (t1.py uses M = 28; it computes Q with N = 2060 and with N = 3090 levels of velocity '
          'and prints the second)')
    g = 0.03
    qs = {}
    for M, N in ((28, 2060), (28, 3090), (40, 2060), (40, 3090)):
        D, fv, one, Qh, f2 = setup(lambda x: 5.0 * np.cos(x), np.cos, M=M)
        qs[M, N] = Q(g, D, fv, N)
        print(f'  M = {M}, N = {N}:  Q = {qs[M, N]:.10f}   g Qh = {g * Qh:.10f}')
    spread = max(qs.values()) / min(qs.values()) - 1
    print(f'  largest relative difference between these {spread:.1e}')

    print('PART 4  the 27 ratios Q/(g Qh + Ql/g): as stored, and with the finer Ql')
    rows = re.findall(r'A=([0-9.]+) g=\s*([0-9.]+) Q=([0-9.e+-]+) conv=\S+ bound=([0-9.e+-]+) Q/bound=([0-9.]+)', text)
    assert len(rows) == 27
    new = []
    for A, g, q, bound, ratio in rows:
        A, g, q, bound, ratio = float(A), float(g), float(q), float(bound), float(ratio)
        assert abs(q / bound - ratio) < 2e-6
        gQh = bound - stored[A] / g
        r = q / (gQh + fine[A] / g)
        new.append((r, A, g, ratio))
        print(f'  A = {A}  g = {g:5.2f}   stored {ratio:.6f}   with the finer Ql {r:.6f}')
    lo, hi = min(new), max(new)
    print(f'  smallest: {lo[0]:.7f} at A = {lo[1]}, g = {lo[2]} (stored {lo[3]:.6f});   largest: {hi[0]:.6f} at A = {hi[1]}, g = {hi[2]};   '
          f'below 1: {sum(r[0] < 1 for r in new)} of 27')
    print('done')
