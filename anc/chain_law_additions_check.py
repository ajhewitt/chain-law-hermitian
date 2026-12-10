"""Exact checks for two papers.  Parts O and H are for "Transition probabilities on orthocomplemented
projective planes" (chain_law_projective_planes.tex): Proposition 3.1 on the octonionic plane,
Remark 3.2 on octonions over subfields of R, and part (a) of Theorem 2.  Part G is for "Transition
probabilities with the chain law fix the scalars of a Hermitian space"
(chain_law_hermitian_spaces.tex): Example 3.7, an average of two transition probabilities.

Run:  python3 -I -B chain_law_additions_check.py

Part O: the octonionic plane H_3(O_Q).  Rational points in the affine chart, the join formula
        l = (1-c)^-1 (x + e - 2 x o e), the identity U_P(x) = tr(P o x) x_P, the chain law (T3),
        the reading of Gunaydin-Piron-Ruegg (7.10) as (T3), Desargues and little Desargues.
Part G: the average of the two Q(sqrt2) weights: its numbers, and whether the effects
        alpha -> alpha(P) are extreme in the effect space of the state space S.
Part H: an octonion plane of Hermitian type, H_3(C, Gamma) with C the octonions over Q(sqrt2)
        and Gamma = diag(1, sqrt2, 1): Gamma-Hermitian points, joins, the identity behind (T3) in
        F, values in [0,1] under the admissible embedding and outside it under the other one,
        and the Born ratio on the frame subplane over F.
All arithmetic is exact.
"""
from fractions import Fraction as Fr
import random

import sympy as sp

random.seed(30112026)
FAILS = []


def check(cond, msg):
    if not cond:
        FAILS.append(msg)
        print("FAIL:", msg)


# ------------------------------------------------------------------ octonions
TRIPLES = [(1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 7), (5, 6, 1), (6, 7, 2), (7, 1, 3)]
MUL = {}
for a, b, c in TRIPLES:
    for (p, q, r) in ((a, b, c), (b, c, a), (c, a, b)):
        MUL[(p, q)] = (1, r)
        MUL[(q, p)] = (-1, r)


class Oct:
    __slots__ = ("c",)

    def __init__(self, c):
        self.c = tuple(Fr(t) for t in c)

    @staticmethod
    def real(t):
        return Oct([t] + [0] * 7)

    def __add__(s, o):
        return Oct([x + y for x, y in zip(s.c, o.c)])

    def __sub__(s, o):
        return Oct([x - y for x, y in zip(s.c, o.c)])

    def scale(s, t):
        return Oct([x * t for x in s.c])

    def __mul__(s, o):
        out = [Fr(0)] * 8
        for i, x in enumerate(s.c):
            if x == 0:
                continue
            for j, y in enumerate(o.c):
                if y == 0:
                    continue
                if i == 0:
                    out[j] += x * y
                elif j == 0:
                    out[i] += x * y
                elif i == j:
                    out[0] -= x * y
                else:
                    sg, k = MUL[(i, j)]
                    out[k] += sg * x * y
        return Oct(out)

    def conj(s):
        return Oct([s.c[0]] + [-t for t in s.c[1:]])

    def norm(s):
        return sum(t * t for t in s.c)

    def __eq__(s, o):
        return s.c == o.c


ZERO, ONE = Oct.real(0), Oct.real(1)


def rand_oct(units=range(8), lo=-2, hi=2):
    return Oct([random.randint(lo, hi) if i in units else 0 for i in range(8)])


# sanity: alternative, not associative
for _ in range(20):
    x, y = rand_oct(), rand_oct()
    check((x * x) * y == x * (x * y) and (y * x) * x == y * (x * x), "octonions not alternative")
check(any((a * b) * c != a * (b * c) for a, b, c in
          ((rand_oct(), rand_oct(), rand_oct()) for _ in range(20))), "octonions associative?")


# ------------------------------------------------------------------ H_3(O)
def mat(f):
    return [[f(i, j) for j in range(3)] for i in range(3)]


def mmul(X, Y):
    return mat(lambda i, k: sum_oct(X[i][j] * Y[j][k] for j in range(3)))


def sum_oct(it):
    t = ZERO
    for x in it:
        t = t + x
    return t


def madd(X, Y):
    return mat(lambda i, j: X[i][j] + Y[i][j])


def msub(X, Y):
    return mat(lambda i, j: X[i][j] - Y[i][j])


def mscale(X, t):
    return mat(lambda i, j: X[i][j].scale(t))


def jordan(X, Y):
    return mscale(madd(mmul(X, Y), mmul(Y, X)), Fr(1, 2))


def tr(X):
    return sum(X[i][i].c[0] for i in range(3))


def meq(X, Y):
    return all(X[i][j] == Y[i][j] for i in range(3) for j in range(3))


IDM = mat(lambda i, j: ONE if i == j else ZERO)


def point(y, z):
    """The point of the affine chart: v = (1, y, z), x = v v* / |v|^2."""
    v = [ONE, y, z]
    n = 1 + y.norm() + z.norm()
    return mat(lambda i, j: (v[i] * v[j].conj()).scale(Fr(1) / n))


def join(x, e):
    c = tr(jordan(x, e))
    assert c != 1, "equal points"
    return mscale(msub(madd(x, e), mscale(jordan(x, e), 2)), Fr(1) / (1 - c))


def comp(P):
    return msub(IDM, P)


def meet(m1, m2):
    return comp(join(comp(m1), comp(m2)))


def sasaki(y, m):  # (y v m^perp) ^ m for a point y and a line m
    e = comp(m)
    return msub(join(y, e), e)


def U(P, Y):
    PY = jordan(P, Y)
    return msub(mscale(jordan(P, PY), 2), PY)


def rpoint(units):
    return point(rand_oct(units), rand_oct(units))


ALL = range(8)
QUAT = (0, 1, 2, 4)  # 1, e1, e2, e4 = e1 e2 span a quaternion subalgebra

# Part O.1: points, joins, U_P(x) = tr(P o x) x_P, and (T3)
n_t3 = 0
for _ in range(12):
    x, e, y = rpoint(ALL), rpoint(ALL), rpoint(ALL)
    for pnt in (x, e, y):
        check(meq(jordan(pnt, pnt), pnt) and tr(pnt) == 1, "O.1: not a point")
    P = comp(e)
    l = join(x, e)
    check(meq(jordan(l, l), l) and tr(l) == 2, "O.1: join is not a line")
    check(meq(jordan(l, x), x) and meq(jordan(l, e), e), "O.1: join does not contain x and e")
    xP = msub(l, e)
    check(meq(jordan(xP, xP), xP) and tr(xP) == 1, "O.1: x_P not a point")
    check(meq(jordan(xP, P), xP) and meq(jordan(xP, l), xP), "O.1: x_P not on P and on x v e")
    c = tr(jordan(x, e))
    check(tr(jordan(P, x)) == 1 - c, "O.1: tr(P o x) != 1 - c")
    check(meq(U(P, x), mscale(xP, 1 - c)), "O.1: U_P(x) != tr(P o x) x_P")
    Q = sasaki(y, P)
    check(meq(jordan(Q, Q), Q) and meq(jordan(Q, P), Q), "O.1: Q not a point on P")
    check(tr(jordan(Q, x)) == tr(jordan(P, x)) * tr(jordan(Q, xP)), "O.1: (T3) fails")
    # GPR (7.10) read as (T3): l2 = Q v l1^perp is compatible with l1 = P, and l1 ^ l2 = Q
    l2 = join(Q, comp(P))
    check(all(t == ZERO for row in jordan(comp(P), comp(l2)) for t in row), "O.1: l1, l2 not compatible")
    check(meq(meet(P, l2), Q), "O.1: l1 ^ l2 != Q")
    lhs = tr(jordan(x, P)) * tr(jordan(xP, l2))
    check(lhs == 1 - tr(jordan(x, comp(P))) - tr(jordan(x, comp(l2))) == tr(jordan(x, Q)),
          "O.1: GPR (7.10) identity")
    n_t3 += 1
print(f"Part O.1: {n_t3} random configurations in H3(O_Q): points, joins, U_P(x) = tr(P o x) x_P, "
      f"(T3) and the GPR (7.10) identity hold")


# Part O.2: Desargues and little Desargues
def desargues(units):
    O, A, B, C = (rpoint(units) for _ in range(4))
    A2, B2, C2 = (sasaki(rpoint(units), join(O, Pt)) for Pt in (A, B, C))
    X = meet(join(A, B), join(A2, B2))
    Y = meet(join(B, C), join(B2, C2))
    Z = meet(join(C, A), join(C2, A2))
    return meq(jordan(join(X, Y), Z), Z)


def little_desargues(units):
    O, A, B, C = (rpoint(units) for _ in range(4))
    A2, B2 = (sasaki(rpoint(units), join(O, Pt)) for Pt in (A, B))
    X = meet(join(A, B), join(A2, B2))
    m = join(O, X)                      # the axis passes through the centre
    Y = meet(join(B, C), m)
    C2 = meet(join(O, C), join(B2, Y))
    Z = meet(join(C, A), join(C2, A2))
    return meq(jordan(m, Z), Z)


oct_des = [desargues(ALL) for _ in range(4)]
quat_des = [desargues(QUAT) for _ in range(3)]
oct_little = [little_desargues(ALL) for _ in range(3)]
check(not all(oct_des), "O.2: Desargues held in every octonionic configuration tried")
check(all(quat_des), "O.2: Desargues failed with quaternionic coordinates")
check(all(oct_little), "O.2: little Desargues failed")
print(f"Part O.2: Desargues holds in {sum(oct_des)} of {len(oct_des)} octonionic configurations, "
      f"{sum(quat_des)} of {len(quat_des)} quaternionic ones; little Desargues in "
      f"{sum(oct_little)} of {len(oct_little)} octonionic ones")


# ------------------------------------------------------------------ Part G: the Galois average
class R2:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o):
        o = r2(o)
        return R2(s.a + o.a, s.b + o.b)

    __radd__ = __add__

    def __sub__(s, o):
        o = r2(o)
        return R2(s.a - o.a, s.b - o.b)

    def __rsub__(s, o):
        return r2(o) - s

    def __neg__(s):
        return R2(-s.a, -s.b)

    def __mul__(s, o):
        o = r2(o)
        return R2(s.a * o.a + 2 * s.b * o.b, s.a * o.b + s.b * o.a)

    __rmul__ = __mul__

    def inv(s):
        n = s.a * s.a - 2 * s.b * s.b
        return R2(s.a / n, -s.b / n)

    def __eq__(s, o):
        o = r2(o)
        return (s.a, s.b) == (o.a, o.b)


def r2(x):
    return x if isinstance(x, R2) else R2(x)


def ip(u, w):
    return u[0] * w[0] + u[1] * w[1] + u[2] * w[2]


def proj(v, basis):  # orthogonal basis
    out = [R2(0)] * 3
    for f in basis:
        t = ip(f, f).inv() * ip(f, v)
        out = [o + fi * t for o, fi in zip(out, f)]
    return out


def gs(gens):
    basis = []
    for g in gens:
        w = g
        for f in basis:
            t = ip(f, f).inv() * ip(f, g)
            w = [wi - fi * t for wi, fi in zip(w, f)]
        if any(not (wi == 0) for wi in w):
            basis.append(w)
    return basis


def born(v, basis):  # q(v)^-1 q(v_P) in Q(sqrt2)
    vp = proj(v, basis)
    return ip(v, v).inv() * ip(vp, vp)


def p_avg(v, basis):
    return born(v, basis).a


def p_pm(v, basis, sign):
    t = born(v, basis)
    return t.a, sign * t.b  # value is a + sign*b*sqrt2, returned as a pair


def rv():
    while True:
        v = [R2(random.randint(-2, 2), random.randint(-2, 2)) for _ in range(3)]
        if any(not (x == 0) for x in v):
            return v


s2 = R2(0, 1)
# the instance of the example
v = [R2(1), R2(1, 1), R2(1)]
e1, e2 = [R2(1), R2(0), R2(0)], [R2(0), R2(1), R2(0)]
P, Q = gs([e1, e2]), [e1]
vP = proj(v, P)
check(p_avg(v, Q) == Fr(5, 17) and p_avg(v, P) * p_avg(vP, Q) == Fr(6, 17), "G: 5/17 and 6/17")
# the formula 2 b b' on random instances
for _ in range(30):
    w = rv()
    B = gs([rv(), rv()])
    if len(B) < 2:
        continue
    wP = proj(w, B)
    if all(x == 0 for x in wP):
        continue
    q1 = [[x for x in B[0]]]  # a line Q inside P
    t, t2 = born(w, B), born(wP, q1)
    check(p_avg(w, q1) - p_avg(w, B) * p_avg(wP, q1) == 2 * t.b * t2.b, "G: 2bb' formula")

# the two sums, and theta(p(x,.)) = p(x,a) p(x_a,.) evaluated at b = [e1]
wa = [R2(1), s2, R2(1)]
# a = wa^perp, with an orthogonal basis
a_basis = gs([[R2(1), R2(0), R2(-1)], [R2(1), R2(-1) * s2, R2(1)]])
check(all(ip(f, wa) == 0 for f in a_basis) and len(a_basis) == 2, "G: basis of a")


def theta_at_b(u):
    ua = proj(u, a_basis)
    return p_avg(u, a_basis) * p_avg(ua, [e1])


f1, f2 = [R2(1), R2(1), R2(0)], [R2(1), R2(-1), R2(0)]
s_e = theta_at_b(e1) + theta_at_b(e2)
s_f = theta_at_b(f1) + theta_at_b(f2)
check(s_e == Fr(11, 16) and s_f == Fr(155, 272), "G: 11/16 and 155/272")
# the sums of the states themselves agree on random subspaces
for _ in range(20):
    B = gs([rv()]) if random.random() < 0.5 else gs([rv(), rv()])
    lhs = p_avg(e1, B) + p_avg(e2, B)
    rhs = p_avg(f1, B) + p_avg(f2, B)
    check(lhs == rhs, "G: p([e1],.)+p([e2],.) != p([f1],.)+p([f2],.)")
print("Part G.1: 5/17 vs 6/17, the 2bb' formula, and 11/16 vs 155/272 confirmed")

# Part G.2: the effect alpha -> alpha(a) is the midpoint of the effects of sigma+ and sigma-.
# (i) the pairs (rho+, rho-) are determined by the functions on L(V): the kernel of
#     (A, B) -> [P -> tr(A pi+(P)) + tr(B pi-(P))] is {(cI, -cI)}, by the identity
#     Q_A(X)|Y|^2 + Q_B(Y)|X|^2 = 0 (X = sigma+ w, Y = sigma- w independent over Q^6, dense).
X = sp.symbols("x1:4")
Y = sp.symbols("y1:4")
a_s = sp.symbols("a11 a12 a13 a22 a23 a33")
b_s = sp.symbols("b11 b12 b13 b22 b23 b33")


def quad(sy, Z):
    a11, a12, a13, a22, a23, a33 = sy
    M = sp.Matrix([[a11, a12, a13], [a12, a22, a23], [a13, a23, a33]])
    Zv = sp.Matrix(Z)
    return (Zv.T * M * Zv)[0]


expr = sp.expand(quad(a_s, X) * sum(t ** 2 for t in Y) + quad(b_s, Y) * sum(t ** 2 for t in X))
coeffs = sp.Poly(expr, *X, *Y).coeffs()
sol = sp.solve(coeffs, list(a_s) + list(b_s), dict=True)
kernel_ok = (len(sol) == 1)
if kernel_ok:
    s = sol[0]
    free = [sym for sym in list(a_s) + list(b_s) if sym not in s]
    vals_a = [s.get(sym, sym) for sym in a_s]
    vals_b = [s.get(sym, sym) for sym in b_s]
    kernel_ok = (len(free) == 1 and vals_a[1] == vals_a[2] == vals_a[4] == 0
                 and sp.simplify(vals_a[0] - vals_a[3]) == 0 and sp.simplify(vals_a[0] - vals_a[5]) == 0
                 and all(sp.simplify(vals_b[k] + vals_a[k]) == 0 for k in range(6)))
check(kernel_ok, "G.2: kernel is not {(cI, -cI)}")
# (ii) the states have tr rho+ = tr rho- = 1, so (cI, -cI) with c != 0 never relates two of them;
#      hence g+(alpha) = tr(rho+ pi+(a)) and g-(alpha) = tr(rho- pi-(a)) are well-defined affine maps
#      S -> [0,1], and alpha(a) = (g+(alpha) + g-(alpha))/2.  They differ at the state of [f1]:
t = born(f1, a_basis)
gp = (t.a, t.b)   # sigma+ value t.a + t.b sqrt2
gm = (t.a, -t.b)
check(t.b != 0, "G.2: g+ = g- at [f1]")
print(f"Part G.2: the kernel is {{(cI,-cI)}}; at x = [f1], g+(a) = {t.a} + ({t.b})sqrt2 and "
      f"g-(a) = {t.a} - ({t.b})sqrt2 differ, so alpha -> alpha(a) is not an extreme effect")

# ------------------------------------------------------------------ Part H: a plane of Hermitian type
# J = H_3(C, Gamma) with C the octonions over F = Q(sqrt2) and Gamma = diag(1, sqrt2, 1).
# sigma+ is admissible, sigma- is not (it makes Gamma indefinite).
class OctF:
    """Octonion over Q(sqrt2): eight R2 coefficients, same multiplication table."""
    __slots__ = ("c",)

    def __init__(self, c):
        self.c = tuple(r2(t) for t in c)

    def __add__(s, o):
        return OctF([x + y for x, y in zip(s.c, o.c)])

    def __sub__(s, o):
        return OctF([x - y for x, y in zip(s.c, o.c)])

    def scale(s, t):
        return OctF([x * t for x in s.c])

    def __mul__(s, o):
        out = [R2(0)] * 8
        for i, x in enumerate(s.c):
            if x == 0:
                continue
            for j, y in enumerate(o.c):
                if y == 0:
                    continue
                if i == 0:
                    out[j] = out[j] + x * y
                elif j == 0:
                    out[i] = out[i] + x * y
                elif i == j:
                    out[0] = out[0] - x * y
                else:
                    sg, k = MUL[(i, j)]
                    out[k] = out[k] + (x * y if sg == 1 else -(x * y))
        return OctF(out)

    def conj(s):
        return OctF([s.c[0]] + [-t for t in s.c[1:]])

    def norm(s):
        t = R2(0)
        for x in s.c:
            t = t + x * x
        return t

    def __eq__(s, o):
        return all(x == y for x, y in zip(s.c, o.c))


FZ, FO = OctF([0] * 8), OctF([1] + [0] * 7)
GAM = [R2(1), R2(0, 1), R2(1)]


def fmat(f):
    return [[f(i, j) for j in range(3)] for i in range(3)]


def fmmul(X, Y):
    out = []
    for i in range(3):
        row = []
        for k in range(3):
            t = FZ
            for j in range(3):
                t = t + X[i][j] * Y[j][k]
            row.append(t)
        out.append(row)
    return out


def fadd(X, Y):
    return fmat(lambda i, j: X[i][j] + Y[i][j])


def fsub(X, Y):
    return fmat(lambda i, j: X[i][j] - Y[i][j])


def fscale(X, t):
    return fmat(lambda i, j: X[i][j].scale(t))


def fjordan(X, Y):
    return fscale(fadd(fmmul(X, Y), fmmul(Y, X)), R2(Fr(1, 2)))


def ftr(X):
    return X[0][0].c[0] + X[1][1].c[0] + X[2][2].c[0]


def feq(X, Y):
    return all(X[i][j] == Y[i][j] for i in range(3) for j in range(3))


FID = fmat(lambda i, j: FO if i == j else FZ)


def gamma_hermitian(X):  # Gamma^-1 conj(X)^T Gamma = X, i.e. X_ij = gamma_i^-1 conj(X_ji) gamma_j
    return all(X[j][i].conj().scale(GAM[j]).scale(GAM[i].inv()) == X[i][j]
               for i in range(3) for j in range(3))


def fpoint(y, z):
    v = [FO, y, z]
    q = GAM[0] + GAM[1] * y.norm() + GAM[2] * z.norm()
    return fmat(lambda i, j: (v[i] * v[j].conj()).scale(GAM[j] * q.inv())), q


def fjoin(x, e):
    c = ftr(fjordan(x, e))
    return fscale(fsub(fadd(x, e), fscale(fjordan(x, e), R2(2))), (1 - c).inv())


def frand():
    return OctF([R2(random.randint(-1, 1), random.randint(-1, 1)) for _ in range(8)])


def in_unit(t, sign):
    s = R2(t.a, sign * t.b)
    return (r2_nonneg(s)) and r2_nonneg(1 - s)


def r2_nonneg(x):
    a, b = x.a, x.b
    if a >= 0 and b >= 0:
        return True
    if a <= 0 and b <= 0:
        return a == 0 and b == 0
    if a > 0:
        return a * a >= 2 * b * b
    return 2 * b * b >= a * a


n_h, plus_ok, minus_bad = 0, True, False
for _ in range(6):
    (x, qx), (e, qe), (y, qy) = (fpoint(frand(), frand()) for _ in range(3))
    check(all(gamma_hermitian(m) for m in (x, e, y)), "H: not Gamma-Hermitian")
    check(all(feq(fjordan(m, m), m) and ftr(m) == 1 for m in (x, e, y)), "H: not a point")
    P = fsub(FID, e)
    l = fjoin(x, e)
    check(feq(fjordan(l, l), l) and ftr(l) == 2 and feq(fjordan(l, x), x) and feq(fjordan(l, e), e),
          "H: join")
    xP = fsub(l, e)
    yP = fsub(fjoin(y, e), e)            # a point Q on the line P
    check(feq(fjordan(yP, P), yP) and ftr(yP) == 1, "H: Q not a point of P")
    tQ, tP, tPQ = ftr(fjordan(yP, x)), ftr(fjordan(P, x)), ftr(fjordan(yP, xP))
    check(tQ == tP * tPQ, "H: (T3) identity in F")
    for t in (tQ, tP, tPQ, ftr(fjordan(x, e)), ftr(fjordan(x, y))):
        plus_ok &= in_unit(t, 1)
        minus_bad |= not in_unit(t, -1)
    n_h += 1
check(plus_ok, "H: a value outside [0,1] under the admissible embedding sigma+")
check(minus_bad, "H: sigma- gave values in [0,1] throughout")
# the frame subplane L^T_F: on points from F^3, tr(x o e) is the Born ratio of h = sum gamma_i u_i v_i
for _ in range(10):
    u = [R2(1), R2(random.randint(-2, 2), random.randint(-2, 2)), R2(random.randint(-2, 2))]
    w = [R2(1), R2(random.randint(-2, 2)), R2(random.randint(-2, 2), random.randint(-2, 2))]
    xu, qu = fpoint(OctF([u[1]] + [0] * 7), OctF([u[2]] + [0] * 7))
    xw, qw = fpoint(OctF([w[1]] + [0] * 7), OctF([w[2]] + [0] * 7))
    h = GAM[0] * u[0] * w[0] + GAM[1] * u[1] * w[1] + GAM[2] * u[2] * w[2]
    check(ftr(fjordan(xu, xw)) == h * h * (qu * qw).inv(), "H: Born ratio on L^T_F")
print(f"Part H: H3(O over Q(sqrt2), diag(1,sqrt2,1)): {n_h} configurations; (T3) holds in F; "
      f"values in [0,1] under sigma+ {plus_ok}; some value outside [0,1] under sigma- {minus_bad}; "
      f"Born ratio on the frame subplane over F confirmed")

print("all checks passed" if not FAILS else f"{len(FAILS)} checks FAILED")
