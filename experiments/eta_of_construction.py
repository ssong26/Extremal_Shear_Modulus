"""Floating-point value of the parameter eta for the construction of Section 5 (not a proof). Needs numpy.

The same finite laminates are filled with phases of almost equal stiffness, (K,mu)=(1,1) and (1,1+x).
In the expansion of the mean of 2*mu_* in x the third coefficient is (1/5) sum |e|^2, averaged over
phase 2, where e = a sym(R E) + b T_4:E with a=-2, b=8/7 is the first-order strain. By (4.10) it
gives H_2, the mean of |h|^2 over phase 2, and eta = 35 H_2/4.
"""
import numpy as np
import finite_laminates as fl


def mean_2mu(x, rounds):
    J = fl.J
    old = fl.C1, fl.C2
    fl.C1 = 3 * J + 2 * (np.eye(6) - J)
    fl.C2 = 3 * J + 2 * (1 + x) * (np.eye(6) - J)
    try:
        C = fl.stage3_tensor(rounds)
    finally:
        fl.C1, fl.C2 = old
    return (np.trace(C) - fl.j @ C @ fl.j / 3) / 5


def eta(rounds):
    x = 0.15 * np.cos(np.pi * (np.arange(9) + 0.5) / 9)
    c3 = np.polynomial.Polynomial.fit(x, [mean_2mu(t, rounds) for t in x], 8).convert().coef[3]
    a, b, R2, t = -2, 8 / 7, 1 / 12, 1 / 2
    H2 = (5 * c3 - a * a * (11 / 12 * R2 + t * t / 4) - 4 / 3 * a * b * R2) / b ** 2 - (11 / 21 * R2 - 3 / 35 * t * t)
    return 35 * H2 / 4


if __name__ == "__main__":
    v = {n: eta(n) for n in (4, 8, 16)}
    for n in v:
        print("%3d rounds: eta = %.6f" % (n, v[n]))
    e = 2 * v[16] - v[8]
    print("extrapolated: eta = %.4f, right side of (4.12) = %.6f" % (e, (861 + 632 * e) / (56 * (11 + 8 * e))))
