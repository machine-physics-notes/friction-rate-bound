"""Two dimensions: a potential on the torus that does not separate, with and without a magnetic field B, equal and unequal friction in the two directions.
For g > g0 Theorem 2 says that Q(g) >= g Qh + L0/g with L0 = g0 Q(g0) - g0^2 Qh >= Ql, which is more than Theorem 1.  g0 is the smallest friction used.
The solver (functions prepare and Q) is the one of referee/t2d.py; that program printed Q/(g Qh) under the name of the sum, which this one repairs."""
import numpy as np

K, G = 4, 32
k = np.arange(-K, K + 1)
x = np.arange(G) * 2 * np.pi / G
X, Y = np.meshgrid(x, x, indexing='ij')
MODES = [(i, j) for i in k for j in k]
M = len(MODES)


def prepare(V, Vx, Vy, F):
    w = np.exp(-V)
    F = F - (F * w).sum() / w.sum()
    ft = lambda h: np.fft.fft2(h) / G ** 2

    def times(h):
        c = ft(h)
        return np.array([[c[(a[0] - b[0]) % G, (a[1] - b[1]) % G] for b in MODES] for a in MODES])
    D = [np.diag([1j * a[q] for a in MODES]) + times(d / 2) for q, d in ((0, Vx), (1, Vy))]
    n = np.sqrt(w.mean())
    vec = lambda h: np.array([ft(h)[a[0] % G, a[1] % G] for a in MODES]) / n
    e = vec(np.exp(-V / 2))
    return D, vec(F * np.exp(-V / 2)), np.outer(e, e.conj()) / np.vdot(e, e)


def Q(system, g, B, gamma, N):
    D, f, P = system
    I = np.eye(M)

    def block(n):
        A = np.diag([g * (gamma[0] * j + gamma[1] * (n - j)) for j in range(n + 1)]).astype(float)
        for j in range(n + 1):
            if j < n:
                A[j + 1, j] -= B * np.sqrt((j + 1) * (n - j))
            if j > 0:
                A[j - 1, j] += B * np.sqrt(j * (n - j + 1))
        return np.kron(A, I).astype(complex)
    S = block(N)
    for n in range(N, 0, -1):
        u1, u2 = np.zeros((n + 1, n)), np.zeros((n + 1, n))
        for j in range(n):
            u1[j + 1, j], u2[j, j] = np.sqrt(j + 1), np.sqrt(n - j)
        U = np.kron(u1, D[0]) + np.kron(u2, D[1])
        S = block(n - 1) + U.conj().T @ np.linalg.solve(S, U)
    return (f.conj() @ np.linalg.solve(S + P, f)).real


if __name__ == '__main__':
    c, s = np.cos, np.sin
    V = .8 * c(X) + .6 * c(Y) + .9 * c(X - Y) + .4 * s(X + Y)
    Vx, Vy = -.8 * s(X) - .9 * s(X - Y) + .4 * c(X + Y), -.6 * s(Y) + .9 * s(X - Y) + .4 * c(X + Y)
    system = prepare(V, Vx, Vy, c(X) + .5 * s(Y) - .7 * s(X + Y))
    g = np.array([.6 * 1.6 ** i for i in range(6)])
    for B, gamma in ((0, (1, 1)), (0, (1, 4)), (3, (1, 1)), (3, (1, 4))):
        q = np.array([Q(system, y, B, gamma, 8) for y in g])
        better = Q(system, g[0], B, gamma, 10)
        D, f, P = system
        Qh = (f.conj() @ np.linalg.solve(D[0].conj().T @ D[0] / gamma[0] + D[1].conj().T @ D[1] / gamma[1] + P, f)).real
        L0 = g[0] * q[0] - g[0] ** 2 * Qh
        ratio = q[1:] / (g[1:] * Qh + L0 / g[1:])
        slope = np.diff(np.log(q)) / np.log(1.6)
        print(f'field {B}, friction {gamma}: Q/(g Qh + L0/g) from {ratio.min():.4f} to {ratio.max():.4f}; slopes {slope.min():.3f} to {slope.max():.3f}; '
              f'change of Q at g = 0.6 with ten instead of eight velocity levels {abs(better / q[0] - 1):.1e}', flush=True)
