"""Floating-point integration of the differential equations of Section 5 (not a proof). Needs numpy.

1. The scalar equations (5.8) and (5.10).
2. The tensor equations (5.3) and (5.4) for full 6x6 matrices, without use of any symmetry.
Classical Runge-Kutta method of order four. The prints are the values of c(1/6)/2.
"""
import numpy as np

r2 = 2 ** 0.5
PAIRS = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
I3 = np.eye(3)
EZ = I3[2]


def vec(M):
    return np.array([M[i, j] * (1 if i == j else r2) for i, j in PAIRS])


BASIS = []
for i, j in PAIRS:
    M = np.zeros((3, 3))
    M[i, j] = M[j, i] = 1 if i == j else 1 / r2
    BASIS.append(M)
J = np.outer(vec(I3), vec(I3)) / 3
C1 = 3 * J + 2 * (np.eye(6) - J)
C2 = 2 * C1


def normal(n):
    return np.array([vec((np.outer(e, n) + np.outer(n, e)) / 2) for e in I3]).T


def layer(A, C, n):
    """The operator I(A, C, n) of (5.2)."""
    N, D = normal(n), A - C
    return D - D @ N @ np.linalg.solve(N.T @ A @ N, N.T @ D)


def simple(p, s):
    """The simple laminate L_p(s): fraction s of the soft phase."""
    N, D = normal(p), C1 - C2
    return s * C1 + (1 - s) * C2 - s * (1 - s) * D @ N @ np.linalg.solve(N.T @ ((1 - s) * C1 + s * C2) @ N, N.T @ D)


def rotation(n):
    """6x6 matrix of E -> Q E Q^T for a rotation Q with Q e_z = n."""
    a = np.cross(n, I3[np.argmin(abs(n))])
    a /= np.linalg.norm(a)
    Q = np.array([a, np.cross(n, a), n]).T
    return np.array([vec(Q @ M @ Q.T) for M in BASIS]).T


M_DIR = [np.array([np.cos(t), np.sin(t), 0]) for t in (0, np.pi / 3, 2 * np.pi / 3)]
ph = (1 + 5 ** 0.5) / 2
AXES = np.array([[0, 1, ph], [0, 1, -ph], [1, ph, 0], [1, -ph, 0], [ph, 0, 1], [-ph, 0, 1]]) / (1 + ph * ph) ** 0.5
ROT = [rotation(n) for n in AXES]


def rhs_K(s, K):
    return -2 / s * sum(layer(simple(np.cross(EZ, m), s), K, m) for m in M_DIR) / 3


def rhs_C(s, K, C):
    return -3 / s * sum(layer(T @ K @ T.T, C, n) for T, n in zip(ROT, AXES)) / 6


def F_g(s, g):
    return ((1 + s) * (12 * s * s - 12 * s - 35) * g * g - 12 * (4 * s * s - 4 * s - 7) * g + 224 - 112 * s) / (2 * s * (49 + 24 * s - 24 * s * s))


def F_c(s, g, c):
    D = 54 * s * s - 6 * s - 49
    return (3 * (54 * s ** 3 + 56 * s * s - 64 * s - 63) / ((s - 2) * D) * c * c + 3 * (18 * s * s - 6 * s - 7) / D * c
            + 6 * g - 36 * (s - 1) * (3 * s - 7) / D) / (5 * s)


def rk4(f, y, s0, s1, steps):
    h, s = (s1 - s0) / steps, s0
    for _ in range(steps):
        k1 = f(s, y)
        k2 = f(s + h / 2, y + h / 2 * k1)
        k3 = f(s + h / 2, y + h / 2 * k2)
        k4 = f(s + h, y + h * k3)
        y, s = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), s + h
    return y


if __name__ == "__main__":
    for steps in (50, 100, 200, 400):
        g = rk4(lambda s, y: -F_g(s, y), 2.0, 1 / 2, 1 / 3, steps)
        y = rk4(lambda s, y: np.array([-F_g(s, y[0]), -F_c(s, y[0], y[1])]), np.array([g, 2.0]), 1 / 3, 1 / 6, steps)
        K = rk4(rhs_K, C1, 1 / 2, 1 / 3, steps)
        Z = rk4(lambda s, Y: np.array([rhs_K(s, Y[0]), rhs_C(s, Y[0], Y[1])]), np.array([K, C1]), 1 / 3, 1 / 6, steps)
        e = np.linalg.eigvalsh(Z[1])
        print("%4d steps: scalar equations %.12f, tensor equations %.12f, spread of shear moduli %.1e, K-24/17 = %.1e"
              % (steps, y[1] / 2, e[:5].mean() / 2, (e[4] - e[0]) / 2, e[5] / 3 - 24 / 17))
