"""Finite laminates built as in the proof of Proposition 5.2 (stages 1 to 3).

Each step uses the exact formula for a laminate of finite thickness, and the state
matrix is followed exactly. The program prints the mean of the five shear moduli,
their spread, the deviation of the bulk modulus from 24/17, and the largest residual
of relation (5.1). Floating-point arithmetic; not part of the proof. Needs numpy.
"""
import numpy as np

r2 = 2 ** 0.5
PAIRS = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
I3 = np.eye(3)


def vec(M):
    """Symmetric 3x3 matrix as a vector with six components, preserving the norm."""
    return np.array([M[i, j] * (1 if i == j else r2) for i, j in PAIRS])


j = vec(I3)
J = np.outer(j, j) / 3
C1 = 3 * J + 2 * (np.eye(6) - J)
C2 = 2 * C1


def laminate(A, C, t, n):
    """Fraction t of A and 1-t of C, normal n."""
    assert -1e-13 <= t <= 1
    N = np.array([vec((np.outer(e, n) + np.outer(n, e)) / 2) for e in I3]).T
    D = A - C
    Q = N.T @ ((1 - t) * A + t * C) @ N
    return t * A + (1 - t) * C - t * (1 - t) * D @ N @ np.linalg.solve(Q, N.T @ D)


def residual(C, S):
    """Largest entry of the difference of the two sides of (5.1)."""
    return abs(C @ vec(I3 + 9 / 7 * S) - vec((6 - 18 / 7 * np.trace(S)) * I3 + 18 / 7 * S)).max()


def stage2(s, U, rounds):
    """State s*U*U^T; the columns of U span the plane."""
    angles = (0, np.pi / 3, 2 * np.pi / 3)
    X, C, tau = np.eye(2) / 2, C1.copy(), (0.5 - s) / 1.5 / rounds
    for _ in range(rounds):
        for m in (np.array([np.cos(t), np.sin(t)]) for t in angles):
            a = 1 / (m @ np.linalg.solve(X, m))
            w, V = np.linalg.eigh(X - a * np.outer(m, m))      # rank one
            C = laminate(laminate(C1, C2, w[1], U @ V[:, 1]), C, tau / a, U @ m)
            X = X - tau * np.outer(m, m)
    return C


ph = (1 + 5 ** 0.5) / 2
AXES = np.array([[0, 1, ph], [0, 1, -ph], [1, ph, 0], [1, -ph, 0], [ph, 0, 1], [-ph, 0, 1]]) / (1 + ph * ph) ** 0.5


def stage3_tensor(rounds):
    """The final tensor."""
    return _stage3(rounds)[0]


def stage3(rounds):
    C, worst = _stage3(rounds, check=True)
    e = np.linalg.eigvalsh(C)
    return e[:5].mean() / 2, (e[4] - e[0]) / 2, e[5] / 3 - 24 / 17, worst


def _stage3(rounds, check=False):
    X, C, tau, worst = I3 / 3, C1.copy(), 1 / 12 / rounds, 0.0
    for _ in range(rounds):
        for n in AXES:
            a = 1 / (n @ np.linalg.solve(X, n))
            Z = X - a * np.outer(n, n)                          # rank two
            w, V = np.linalg.eigh(Z)
            s1, s2 = w[1], w[2]
            assert abs(w[0]) < 1e-12 and 1 / 6 - 1e-12 < s1 and s2 < 1 / 3 + 1e-12
            A = laminate(C1, stage2(s1, V[:, 1:], rounds), (s2 - s1) / (1 - 2 * s1), V[:, 2])
            if check:
                worst = max(worst, residual(A, Z))
            C = laminate(A, C, tau / a, n)
            X = X - tau * np.outer(n, n)
    assert abs(X - I3 / 6).max() < 1e-12
    if check:
        worst = max(worst, residual(C, X))
    return C, worst


if __name__ == "__main__":
    for rounds in (8, 16, 32, 64):
        print("%3d rounds: mean shear modulus %.7f, spread %.2e, K-24/17 = %.1e, residual of (5.1) %.1e"
              % ((rounds,) + stage3(rounds)))
