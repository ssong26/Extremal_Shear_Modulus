"""Exact checks of the algebra behind the bound M <= 319577/227848, which was
posted in a comment by the GitHub user u9lyfish under Physics Commons issue 15537
(30 December 2026). The bound is not a result of the paper; this program only
re-derives the identities on which the argument in the comment rests.

Notation of the paper: W (called G in the comment), R = I/6 - W, T4 = L(R) + h,
U^l = h^l + B^l/14.  J0 = sum_l w_l |U^l|^2,  L0 = sum_l w_l^2 |U^l|^2,
d0 = tr W^3 - (tr W^2)^2 on the soft phase (tr W = 1).
"""
from itertools import product
import sympy as sp

Q = sp.Rational
ok = True
def check(name, cond):
    global ok
    ok = ok and bool(cond)
    print(('PASS  ' if cond else 'FAIL  ') + name)
rg = range(3)
dl = lambda i, j: 1 if i == j else 0
zero = lambda e: sp.expand(e) == 0

# general trace-free symmetric fourth-order tensor (9 parameters)
c = {}
for a in range(5):
    for b in range(5 - a):
        c[(a, b, 4 - a - b)] = sp.Symbol(f'h{a}{b}{4-a-b}')
eqs = [sum(c[tuple(k + 2 * dl(i, m) for m, k in enumerate(p))] for i in rg)
       for p in product(range(3), repeat=3) if sum(p) == 2]
sol = sp.solve(eqs, list(c.values())[:6], dict=True)
if not sol or len(sol[0]) != 6:
    sol = sp.solve(eqs, list(c.values()), dict=True)
c = {k: v.subs(sol[0]) for k, v in c.items()}
def h(*idx):
    return c[tuple(idx.count(m) for m in rg)]
check('trace-free h has 9 parameters',
      len(set().union(*[sp.sympify(v).free_symbols for v in c.values()])) == 9)

# general symmetric W with trace 1
w11, w22, w12, w13, w23 = sp.symbols('w11 w22 w12 w13 w23')
W = sp.Matrix([[w11, w12, w13], [w12, w22, w23], [w13, w23, 1 - w11 - w22]])
I = sp.eye(3)

def fields(W):
    """U_{iabc} and T_{iabc} on the soft phase, R = I/6 - W."""
    R = I / 6 - W
    t = R.trace()
    def B(l, i, j, k):
        A = lambda i, j, k: Q(1, 3) * (W[i, j] * dl(k, l) + W[j, k] * dl(i, l) + W[i, k] * dl(j, l))
        a = lambda k: sum(A(m, m, k) for m in rg)
        return A(i, j, k) - Q(1, 5) * (dl(i, j) * a(k) + dl(j, k) * a(i) + dl(i, k) * a(j))
    def LR(i, j, k, l):
        s = (dl(i, j) * R[k, l] + dl(i, k) * R[j, l] + dl(i, l) * R[j, k]
             + dl(j, k) * R[i, l] + dl(j, l) * R[i, k] + dl(k, l) * R[i, j])
        s2 = dl(i, j) * dl(k, l) + dl(i, k) * dl(j, l) + dl(i, l) * dl(j, k)
        return Q(6, 7) * s / 6 - Q(3, 35) * t * Q(s2, 3)
    U = lambda i, a, b, c_: h(i, a, b, c_) + B(i, a, b, c_) / 14
    T = lambda i, a, b, c_: LR(i, a, b, c_) + h(i, a, b, c_)
    return U, T

# 1. difference of the diagonal entries of U
l1, l2 = sp.symbols('l1 l2')
lam = [l1, l2, 1 - l1 - l2]
U, _ = fields(sp.diag(*lam))
check('U_iijj - U_jjii = -(l_i - l_j)/30',
      all(zero(U(i, i, j, j) - U(j, j, i, i) + (lam[i] - lam[j]) / 30)
          for i in rg for j in rg if i != j))

# 2. rows of U: symmetric trace-free third-order tensors
check('rows of U are symmetric and trace-free',
      all(zero(sum(U(i, m, m, c_) for m in rg)) for i in rg for c_ in rg))
x, y = sp.symbols('x y')
form = sp.Matrix([[4, 1], [1, 4]])          # 3|x|^2 + (x+y)^2
a, b = sp.symbols('a b')
N = lambda a, b: (4 * a**2 + 4 * b**2 - 2 * a * b) / sp.Integer(15)
check('dual quadratic form N(a,b)', zero((sp.Matrix([[a, b]]) * form.inv() * sp.Matrix([a, b]))[0] - N(a, b)))
check('min over y of the row form is 15 x^2/4', zero((4*x**2 + 4*y**2 + 2*x*y).subs(y, -x/4) - Q(15, 4) * x**2))

# 3. weights
W0 = sp.diag(*lam)
d0 = sum(lam[i] * lam[j] * (lam[i] - lam[j])**2 for i in rg for j in range(i + 1, 3))
check('d0 = tr W^3 - (tr W^2)^2', zero(d0 - (W0**3).trace() + (W0**2).trace()**2))
oth = {0: (1, 2), 1: (0, 2), 2: (0, 1)}
v = lambda i, j: lam[j] * (lam[i] - lam[j])
s1 = sum(lam[i] * N(v(i, oth[i][0]), v(i, oth[i][1])) for i in rg)
sq = sum((lam[i] - lam[j])**2 for i in rg for j in range(i + 1, 3))
check('sum l_i N(v_i) = (4 d0 - 5 det W sum (l_i-l_j)^2)/15', zero(s1 - (4 * d0 - 5 * lam[0]*lam[1]*lam[2] * sq) / 15))
# 8 d0/15 - sum l_i N(v_i)/(1-l_i) >= 0: Jensen remainder as an explicit square
for i in rg:
    j, k = oth[i]
    p, q = lam[i] - lam[j], lam[i] - lam[k]
    rem = Q(4, 15) * (lam[j] * p**2 + lam[k] * q**2) - N(v(i, j), v(i, k)) / (1 - lam[i])
    # N(1,0)=N(0,1)=4/15; convexity: remainder = l_j l_k/(1-l_i) * N(p, -q)
    check(f'Jensen remainder, row {i+1}', sp.simplify(rem - lam[j] * lam[k] / (1 - lam[i]) * N(p, -q)) == 0)

# 4. the contraction P = W T4 and the matrix Rm = (W - 2 W^2)/15, for general W
U, T = fields(W)
P = lambda i, a, b, c_: sum(W[i, m] * T(m, a, b, c_) for m in rg)
E = lambda i, a, b, c_: sum(W[i, m] * U(m, a, b, c_) for m in rg)
Rm = (W - 2 * W**2) / 15
good = True
for i, a_, b_, c_ in product(rg, repeat=4):
    if not a_ <= b_ <= c_:
        continue
    rhs = sum(-W[i, p] * W[q, r] / 6 + dl(q, r) * Rm[i, p]
              for p, q, r in ((a_, b_, c_), (b_, c_, a_), (c_, a_, b_)))
    good = good and zero(P(i, a_, b_, c_) - E(i, a_, b_, c_) - rhs)
check('P - E = sum_cyc (-W_ia W_bc/6 + delta_bc Rm_ia)', good)
check('P_2233 - E_2233 - P_3322 + E_3322 = Rm_22 - Rm_33',
      zero(P(1,1,2,2) - E(1,1,2,2) - P(2,2,1,1) + E(2,2,1,1) - Rm[1,1] + Rm[2,2]))

# 5. Fourier side: k = p + q parallel to e_1
p1, p2, p3, q1 = sp.symbols('p1 p2 p3 q1')
pv, qv = [p1, p2, p3], [q1, -p2, -p3]
sym = lambda i, a, b, c_: sum(pv[i] * pv[m] * qv[m] * qv[a] * qv[b] * qv[c_] for m in rg)
check('symbols of P_2233 and P_3322 agree', zero(sym(1,1,2,2) - sym(2,2,1,1)))
cof = lambda M: M.adjugate().T
dev = lambda M: M - M.trace() / 3 * I
check('dev(2W^2 - W) = dev(W + 2 cof W)', (dev(2 * W**2 - W) - dev(W + 2 * cof(W))).expand() == sp.zeros(3))
t2, t3, z = sp.symbols('t2 t3 z')
M = sp.Matrix([[0, 0, 0], [0, t2, z], [0, z, t3]])
n = sp.Matrix([1, 0, 0]); g = sp.Symbol('g')
M0 = sp.Matrix([[0, 0, 0], [0, (t2 - t3) / 2, z], [0, z, (t3 - t2) / 2]])
check('dev(g nn + 2 M) = (g - tr M)(nn - I/3) + 2 M0',
      (dev(g * n * n.T + 2 * M) - (g - M.trace()) * (n * n.T - I / 3) - 2 * M0).expand() == sp.zeros(3))
# |x2-x3|^2/2 <= x2^2+x3^2 <= (4/15)|E|^2, and dev(2W^2-W) = -15 dev Rm
check('constant 15^2 * 4/15 = 60', 225 * Q(4, 15) == 60)

# 6. moments (full averages; soft phase has volume 1/2)
D = sp.Symbol('D')                          # average of d0
m2, det = Q(1, 3), Q(1, 216)
m3 = Q(1, 2) - Q(3, 2) * (Q(1, 2) - m2) + 3 * det
check('average of tr W^3 is 19/72', m3 == Q(19, 72))
S = m3 - D                                  # average of (tr W^2)^2
m4 = Q(4, 3) * m3 + S / 2 - m2 + Q(1, 12)
check('tr W^4 for trace one', zero((W0**4).trace() - Q(4,3)*(W0**3).trace() - (W0**2).trace()**2/2 + (W0**2).trace() - Q(1,6)))
X2 = 4 * m4 - 4 * m3 + m2 - (4 * S - 4 * m2 + Q(1, 2)) / 3
check('average |X|^2 = 5/36 - 2D/3', zero(X2 - Q(5, 36) + 2 * D / 3))
var = (Q(1, 2) + 2 * m2 + S) / 4 - ((Q(1, 2) + m2) / 2)**2
check('variance 53/288 - D/4', zero(var - Q(53, 288) + D / 4))
check('X part orthogonal to Hessians: 7/432 - D/2', zero(X2 - Q(2, 3) * var - Q(7, 432) + D / 2))
# 7/432 <= 60 L + D/2, L <= J - D/480, D <= 240 J  =>  7/432 <= 150 J
Jmin = Q(7, 432) / 150
check('J >= 7/64800', Jmin == Q(7, 64800) and 60 * (-Q(1, 480)) + Q(1, 2) == Q(3, 8) and 60 + Q(3, 8) * 240 == 150)

# 7. consequence for eta and the shear modulus, formulas of the paper
H1 = Q(5, 252) + 4 * Jmin
eta = 1 - Q(35, 4) * H1
mu = lambda e: (861 + 632 * e) / (56 * (11 + 8 * e))
check('eta <= 10661/12960', eta == Q(10661, 12960))
check('without the new restriction: 3557/2536', mu(1 - Q(35, 4) * Q(5, 252)) == Q(3557, 2536))
check('M <= 319577/227848', mu(eta) == Q(319577, 227848))
print('ALL PASS' if ok else 'SOME CHECK FAILED')
