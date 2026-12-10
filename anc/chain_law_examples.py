"""Exact checks for the paper "Transition probabilities with the chain law fix the scalars of a
Hermitian space" (chain_law_hermitian_spaces.tex).

Run:  python3 -I -B chain_law_examples.py

Part A checks, on Born weights p([v], P) = q(v)^-1 q(v_P) over Q, Q(i), the rational
quaternions and Q(sqrt 2) (both embeddings), conditions (T1)-(T3) and the identities that
Appendix A of the paper derives from them: the odds, their two laws, the size c, the defect E
and its law, the parallelogram law, the Born weight from the odds, and the isometry of
Corollary 3.  Part B checks the examples of Section 3.  Part C checks the elimination in the
proof of Lemma A.6 symbolically.  Nothing here checks the proof in general: in these models
the values of q are central, so the twisted involution of Theorem 1 (ii) is not exercised.
All arithmetic is exact (fractions, and Q(sqrt 2) as pairs of fractions).
"""
from fractions import Fraction as Fr
import itertools
import random

import sympy as sp

random.seed(20261129)
FAILS = []


def check(cond, msg):
    if not cond:
        FAILS.append(msg)
        print("FAIL:", msg)


# ---------------------------------------------------------------- scalars
class Quat:
    """Rational quaternion a + b i + c j + d k; Q and Q(i) are its subrings."""
    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a, self.b, self.c, self.d = Fr(a), Fr(b), Fr(c), Fr(d)

    def __add__(s, o):
        o = lift(o)
        return Quat(s.a + o.a, s.b + o.b, s.c + o.c, s.d + o.d)

    __radd__ = __add__

    def __neg__(s):
        return Quat(-s.a, -s.b, -s.c, -s.d)

    def __sub__(s, o):
        return s + (-lift(o))

    def __rsub__(s, o):
        return lift(o) - s

    def __mul__(s, o):
        o = lift(o)
        return Quat(s.a * o.a - s.b * o.b - s.c * o.c - s.d * o.d,
                    s.a * o.b + s.b * o.a + s.c * o.d - s.d * o.c,
                    s.a * o.c - s.b * o.d + s.c * o.a + s.d * o.b,
                    s.a * o.d + s.b * o.c - s.c * o.b + s.d * o.a)

    def __rmul__(s, o):
        return lift(o) * s

    def conj(s):
        return Quat(s.a, -s.b, -s.c, -s.d)

    def norm(s):
        return s.a * s.a + s.b * s.b + s.c * s.c + s.d * s.d

    def inv(s):
        n = s.norm()
        assert n != 0
        return Quat(s.a / n, -s.b / n, -s.c / n, -s.d / n)

    def __eq__(s, o):
        o = lift(o)
        return (s.a, s.b, s.c, s.d) == (o.a, o.b, o.c, o.d)

    def is_zero(s):
        return s == 0

    def central(s):
        return s.b == s.c == s.d == 0

    def __repr__(s):
        return f"({s.a}+{s.b}i+{s.c}j+{s.d}k)"


def lift(x):
    return x if isinstance(x, Quat) else Quat(x)


class R2:
    """a + b*sqrt(2) with a, b rational; the involution is the identity."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o):
        o = r2(o)
        return R2(s.a + o.a, s.b + o.b)

    __radd__ = __add__

    def __neg__(s):
        return R2(-s.a, -s.b)

    def __sub__(s, o):
        return s + (-r2(o))

    def __rsub__(s, o):
        return r2(o) - s

    def __mul__(s, o):
        o = r2(o)
        return R2(s.a * o.a + 2 * s.b * o.b, s.a * o.b + s.b * o.a)

    __rmul__ = __mul__

    def conj(s):  # the involution of D: identity
        return s

    def inv(s):
        n = s.a * s.a - 2 * s.b * s.b
        assert n != 0
        return R2(s.a / n, -s.b / n)

    def __eq__(s, o):
        o = r2(o)
        return (s.a, s.b) == (o.a, o.b)

    def is_zero(s):
        return s == 0

    def central(s):
        return True

    def sigma(s, sign):  # the embedding sqrt2 -> sign*sqrt2, as an element of Q(sqrt2)
        return R2(s.a, sign * s.b)

    def __repr__(s):
        return f"({s.a}+{s.b}r2)"


def r2(x):
    return x if isinstance(x, R2) else R2(x)


def r2_positive(x):
    """Exact sign of a + b sqrt2 > 0 (as a real number, sqrt2 > 0)."""
    a, b = x.a, x.b
    if a >= 0 and b >= 0:
        return a > 0 or b > 0
    if a <= 0 and b <= 0:
        return False
    if a > 0:  # b < 0: a > -b sqrt2  iff a^2 > 2 b^2
        return a * a > 2 * b * b
    return 2 * b * b > a * a  # a < 0 < b


# ---------------------------------------------------------------- the space D^n
class Space:
    """Right D-vector space D^n with the diagonal form <u,w> = sum u_k* d_k w_k."""

    def __init__(self, diag, unit, rand_scalar):
        self.d = diag
        self.n = len(diag)
        self.one = unit
        self.rs = rand_scalar

    def ip(self, u, w):
        t = self.one * 0
        for uk, dk, wk in zip(u, self.d, w):
            t = t + uk.conj() * dk * wk
        return t

    def q(self, v):
        return self.ip(v, v)

    def add(self, u, w):
        return [x + y for x, y in zip(u, w)]

    def sub(self, u, w):
        return [x - y for x, y in zip(u, w)]

    def scal(self, v, lam):  # v * lam (right multiplication)
        return [x * lam for x in v]

    def zero(self, v):
        return all(x.is_zero() for x in v)

    def rvec(self):
        while True:
            v = [self.rs() for _ in range(self.n)]
            if not self.zero(v):
                return v

    def gram_schmidt(self, gens):
        basis = []
        for g in gens:
            w = g
            for f in basis:
                w = self.sub(w, self.scal(f, self.q(f).inv() * self.ip(f, g)))
            if not self.zero(w):
                basis.append(w)
        return basis

    def proj(self, v, basis):
        out = [self.one * 0 for _ in range(self.n)]
        for f in basis:
            out = self.add(out, self.scal(f, self.q(f).inv() * self.ip(f, v)))
        return out

    def born(self, v, basis):
        """D-valued Born weight q(v)^-1 q(v_P), P spanned by the orthogonal basis."""
        return self.q(v).inv() * self.q(self.proj(v, basis))


def rand_rat(lo=-3, hi=3):
    return Fr(random.randint(lo, hi), random.choice([1, 1, 2, 3]))


def rand_quat():
    return Quat(*(rand_rat() for _ in range(4)))


def rand_gauss():
    return Quat(rand_rat(), rand_rat())


def rand_q():
    return Quat(rand_rat())


def rand_r2():
    return R2(rand_rat(), rand_rat())


def nonzero(rs):
    while True:
        x = rs()
        if not x.is_zero():
            return x


# ---------------------------------------------------------------- Part A
def phi_value(x, model):
    """phi of a central value; returns (exact value in Q or Q(sqrt2), is_positive)."""
    if model[0] == "quat":
        assert x.central()
        return x.a, x.a > 0
    sign = model[1]
    y = x.sigma(sign)
    return y, r2_positive(y)


def part_a(name, space, model, trials=40):
    S = space
    cnt = 0
    for _ in range(trials):
        # (T1)-(T3) for Born weights, P of dim 2 and Q a line in P; also P = V, Q of dim 2
        g1, g2, g3 = S.rvec(), S.rvec(), S.rvec()
        P = S.gram_schmidt([g1, g2])
        if len(P) < 2:
            continue
        V3 = S.gram_schmidt([g1, g2, g3])
        if len(V3) < 3:
            continue
        v = S.rvec()
        vP = S.proj(v, P)
        rest = S.sub(v, vP)
        check(all(S.ip(f, rest).is_zero() for f in P), f"{name}: v - v_P not orthogonal to P")
        check(S.q(v) == S.q(vP) + S.q(rest), f"{name}: (T2) identity q(v) = q(v_P) + q(v_P^perp)")
        val, pos = phi_value(S.born(v, P), model)
        check(pos or S.zero(vP), f"{name}: Born weight not positive")
        # a line Q inside P
        lam, mu = S.rs(), S.rs()
        qv = S.add(S.scal(P[0], lam), S.scal(P[1], mu))
        if not S.zero(qv):
            Q = [qv]
            check(S.proj(vP, Q) == S.proj(v, Q), f"{name}: (v_P)_Q != v_Q")
            if not S.zero(vP):
                lhs = S.born(v, Q)
                rhs = S.born(v, P) * S.born(vP, Q)
                check(lhs == rhs, f"{name}: (T3) fails")
        # P = V, Q = P (dimension 2)
        check(S.proj(S.proj(v, V3), P) == S.proj(v, P), f"{name}: projection chain V > P")
        # (T1): p = 1 iff v in P, p = 0 iff v in P^perp
        w_in = S.add(S.scal(P[0], nonzero(S.rs)), S.scal(P[1], S.rs()))
        check(S.born(w_in, P) == 1, f"{name}: (T1) p = 1 on a vector of P")
        perp = [f for f in V3 if all(S.ip(f, x).is_zero() for x in P)]
        if perp:
            check(S.born(perp[0], P).is_zero(), f"{name}: (T1) p = 0 on P-perp")
        cnt += 1

    # identities of Appendix A, on orthogonal triples a, b, e
    def omega(a, b):  # from the weights, as in Definition A.2
        s = S.add(a, b)
        x = S.born(s, [a])
        y = S.born(s, [b])
        return x * y.inv()

    idn = 0
    for _ in range(trials):
        B = S.gram_schmidt([S.rvec(), S.rvec(), S.rvec()])
        if len(B) < 3:
            continue
        a, b, e = (S.scal(B[i], nonzero(S.rs)) for i in range(3))
        r = omega(a, b)
        kappa = S.q(b).inv() * S.q(a)
        check(r == kappa, f"{name}: omega(a,b) != q(b)^-1 q(a)  (eq. odds)")
        check(phi_value(r, model)[1], f"{name}: odds not positive")
        check(omega(b, a) == r.inv(), f"{name}: omega(b,a) != 1/omega(a,b)")
        check(omega(a, b) * omega(b, e) == omega(a, e), f"{name}: Lemma A.4(a)")
        check(omega(S.add(b, e), a) == omega(b, a) + omega(e, a), f"{name}: Lemma A.4(b)")
        lam = nonzero(S.rs)
        cl = omega(S.scal(b, lam), a) * omega(b, a).inv()
        cl2 = omega(S.scal(e, lam), b) * omega(e, b).inv()
        check(cl == cl2, f"{name}: Lemma A.5 size depends on the vectors")
        check(cl == lam.conj() * lam, f"{name}: Lemma A.5 c(lam) != lam* lam")
        check(omega(S.scal(a, lam), S.scal(b, lam)) == omega(a, b), f"{name}: omega(a lam, b lam)")
        u, w = S.add(a, b), S.sub(a, S.scal(b, kappa))
        check(S.ip(u, w).is_zero(), f"{name}: Lemma A.6 u and w not orthogonal")

        def c(x):
            return x.conj() * x

        def E(y):
            return c(1 + y) - 1 - c(y)

        check(c(kappa) == r * r, f"{name}: Lemma A.6 c(kappa) != r^2")
        for _y in range(5):
            y = S.rs()
            check(E(-(kappa * y)) == -(r * E(y)), f"{name}: Lemma A.6 E(-kappa y) != -r E(y)")
            check(E(-y) == -E(y), f"{name}: Lemma A.7 E not odd")
            x = S.rs()
            check(c(x + y) + c(x - y) == 2 * c(x) + 2 * c(y), f"{name}: parallelogram law")
            check(E(y) == y + y.conj(), f"{name}: E(y) != 2 Re y")
        # Born weight from the odds, Appendix A (iii)
        v = S.rvec()
        P = [a]
        vP = S.proj(v, P)
        rest = S.sub(v, vP)
        if not S.zero(vP) and not S.zero(rest):
            o = omega(vP, rest)
            check(S.born(v, P) == o * (1 + o).inv(), f"{name}: p = omega/(1+omega)")
        # Corollary 3: phi(q(e0)^-1 <u,w>) = sum conj(mu_i) d_i lam_i, with e0 = a
        uu, ww = S.rvec(), S.rvec()
        coords_u = [S.q(f).inv() * S.ip(f, uu) for f in B]
        coords_w = [S.q(f).inv() * S.ip(f, ww) for f in B]
        lhs = S.q(a).inv() * S.ip(uu, ww)
        rhs = S.one * 0
        for f, mu_i, la_i in zip(B, coords_u, coords_w):
            d_i = S.q(a).inv() * S.q(f)
            check(phi_value(d_i, model)[1], f"{name}: d_i not positive")
            rhs = rhs + mu_i.conj() * d_i * la_i
        check(lhs == rhs, f"{name}: Corollary 3 isometry identity")
        idn += 1
    print(f"Part A, {name}: (T1)-(T3) on {cnt} instances, Appendix A identities on {idn} triples")


one_q = Quat(1)
models = [
    ("Q^3, diag(1,2,5)", Space([Quat(1), Quat(2), Quat(5)], one_q, rand_q), ("quat",)),
    ("Q(i)^3, diag(1,2,3)", Space([Quat(1), Quat(2), Quat(3)], one_q, rand_gauss), ("quat",)),
    ("H_Q^3, diag(1,1,1)", Space([Quat(1), Quat(1), Quat(1)], one_q, rand_quat), ("quat",)),
    ("H_Q^3, diag(1,3,7)", Space([Quat(1), Quat(3), Quat(7)], one_q, rand_quat), ("quat",)),
    ("Q(r2)^3, diag(1,1,1), sigma+", Space([R2(1), R2(1), R2(1)], R2(1), rand_r2), ("r2", 1)),
    ("Q(r2)^3, diag(1,1,1), sigma-", Space([R2(1), R2(1), R2(1)], R2(1), rand_r2), ("r2", -1)),
    ("Q(r2)^3, diag(1,r2,1), sigma+", Space([R2(1), R2(0, 1), R2(1)], R2(1), rand_r2), ("r2", 1)),
]
for nm, sp_, md in models:
    part_a(nm, sp_, md)

# ---------------------------------------------------------------- Part B: examples of Section 3
# 3.1  dimension two over F_3 with x1 y1 + x2 y2: (T1)-(T3) hold for the constant 1/2
F3 = range(3)
vecs = [v for v in itertools.product(F3, repeat=2) if v != (0, 0)]
check(all((x * x + y * y) % 3 != 0 for x, y in vecs), "3.1: form not anisotropic over F_3")


def ip3(u, w):
    return (u[0] * w[0] + u[1] * w[1]) % 3


def line_of(v):
    return frozenset(((v[0] * t) % 3, (v[1] * t) % 3) for t in (1, 2))


lines = sorted({line_of(v) for v in vecs}, key=sorted)
ZERO, FULL = "0", "V"
subspaces = [ZERO] + lines + [FULL]


def perp(P):
    if P == ZERO:
        return FULL
    if P == FULL:
        return ZERO
    v = next(iter(P))
    return line_of(next(w for w in vecs if ip3(v, w) == 0))


def leq(x, P):
    return P == FULL or P == x


def orth(x, P):
    return P == ZERO or (P != FULL and ip3(next(iter(x)), next(iter(P))) == 0)


def p_half(x, P):
    if leq(x, P):
        return Fr(1)
    if orth(x, P):
        return Fr(0)
    return Fr(1, 2)


def proj_line(x, P):  # x_P for x not orthogonal to P
    if P == FULL:
        return x
    v, f = next(iter(x)), next(iter(P))
    t = (pow(ip3(f, f), -1, 3) * ip3(f, v)) % 3
    return line_of(((f[0] * t) % 3, (f[1] * t) % 3))


def subs_below(P):
    if P == ZERO:
        return [ZERO]
    if P == FULL:
        return subspaces
    return [ZERO, P]


ok51, n_t3 = True, 0
for x in lines:
    for P in subspaces:
        val = p_half(x, P)
        ok51 &= (val == 1) == leq(x, P) and (val == 0) == orth(x, P)
        ok51 &= p_half(x, P) + p_half(x, perp(P)) == 1
        if not orth(x, P):
            xP = proj_line(x, P)
            for Qs in subs_below(P):
                ok51 &= p_half(x, Qs) == p_half(x, P) * p_half(xP, Qs)
                n_t3 += 1
check(ok51 and n_t3 > 0, "3.1: constant 1/2 is not a transition probability on F_3^2")
print(f"Part B, 3.1: F_3^2 has {len(lines)} lines; the constant 1/2 meets (T1)-(T3)")

# 3.2  independence of (T2) and (T3), Q^3 standard form, x = [(1,1,1)], P = <e1,e2>, Q = <e1>
S3 = Space([Quat(1)] * 3, one_q, rand_q)
e1, e2 = [Quat(1), Quat(0), Quat(0)], [Quat(0), Quat(1), Quat(0)]
x = [Quat(1)] * 3
bP, bQ = [e1, e2], [e1]
xP = S3.proj(x, bP)
tP, tPQ, tQ = S3.born(x, bP).a, S3.born(xP, bQ).a, S3.born(x, bQ).a
check((tP, tPQ, tQ) == (Fr(2, 3), Fr(1, 2), Fr(1, 3)), "3.2: Born values")
check(tQ == tP * tPQ, "3.2: Born meets (T3) at the triple")
check(Fr(1, 2) != Fr(1, 2) * Fr(1, 2), "3.2(a)")


def fr(t):
    return t * t / (t * t + (1 - t) * (1 - t))


check(fr(tQ) == Fr(1, 5) and fr(tP) * fr(tPQ) == Fr(2, 5), "3.2(b): regrading values")
check(all(fr(Fr(k, 12)) + fr(1 - Fr(k, 12)) == 1 for k in range(13)), "3.2(b): f(t)+f(1-t)=1")
check(tP ** 2 + (1 - tP) ** 2 == Fr(5, 9), "3.2(c): Born squared fails (T2)")
print("Part B, 3.2: (a) 1/2 vs 1/4, (b) 1/5 vs 2/5, (c) 5/9 instead of 1")

# 3.3(a)  Q^3 with diag(1,1,-3): anisotropic (descent mod 3) and no positive embedding
check(all((x * x + y * y) % 3 != 0 for x in range(3) for y in range(3) if (x, y) != (0, 0)),
      "3.3(a): -1 is a square mod 3")
check(Fr(-3) / Fr(1) < 0, "3.3(a): q(e3)/q(e1) should be negative")
small = [(x, y, z) for x in range(-12, 13) for y in range(-12, 13) for z in range(-12, 13)
         if (x, y, z) != (0, 0, 0) and x * x + y * y - 3 * z * z == 0]
check(not small, "3.3(a): an isotropic vector was found")
print("Part B, 3.3(a): x^2 + y^2 - 3 z^2 has no nonzero zero with |x|,|y|,|z| <= 12; ratio -3")

# 3.3(b)  -1 is a sum of two squares mod l with one of them prime to l, for odd primes l < 60
primes = [l for l in range(3, 60) if all(l % k for k in range(2, l))]
for l in primes:
    sols = [(s, t) for s in range(l) for t in range(l) if (s * s + t * t + 1) % l == 0
            and (s % l or t % l)]
    check(bool(sols), f"3.3(b): no solution of s^2 + t^2 = -1 mod {l}")
check((-7) % 8 == 1 and -7 + 4 + 1 + 1 == -1, "3.3(b): l = 2")
print(f"Part B, 3.3(b): -1 = s^2 + t^2 mod l solvable with s or t prime to l for l in {primes[:6]}...")

# 3.4  Q(sqrt2)^3: two weights for the standard form, one for diag(1, sqrt2, 1)
S2 = Space([R2(1)] * 3, R2(1), rand_r2)
v = [R2(1), R2(1, 1), R2(0)]
qv = S2.q(v)
check(qv == R2(4, 2), "3.4: q(v) != 4 + 2 sqrt2")
w_plus, w_minus = S2.born(v, [[R2(1), R2(0), R2(0)]]).sigma(1), S2.born(v, [[R2(1), R2(0), R2(0)]]).sigma(-1)
check(w_plus == R2(4, 2).inv() and w_minus == R2(4, -2).inv() and w_plus != w_minus,
      "3.4: the two weights")
check(r2_positive(R2(0, 1).sigma(1)) and not r2_positive(R2(0, 1).sigma(-1)),
      "3.4: diag(1,sqrt2,1) is positive under one embedding only")
check(R2(1, 1).sigma(1) * R2(1, 1).sigma(1) != R2(1, 1).sigma(-1) * R2(1, 1).sigma(-1),
      "3.4: |sigma+| = |sigma-| at 1 + sqrt2")
print("Part B, 3.4: p = 1/(4+2r2) and 1/(4-2r2) for the standard form; one embedding for diag(1,r2,1)")

# ---------------------------------------------------------------- Part C: Lemma A.6, symbolically
r, ck, c1k, cy, Ey, Emky = sp.symbols("r c_kappa c_1pkappa c_y E_y E_mky", real=True)
sol = sp.solve([sp.Eq(c1k, 2 * r + 1 + ck), sp.Eq(r * c1k, (r + 2) * ck + r)], [ck, c1k], dict=True)
check(len(sol) == 1 and sp.simplify(sol[0][ck] - r ** 2) == 0
      and sp.simplify(sol[0][c1k] - (1 + r) ** 2) == 0, "Part C: c(kappa) = r^2")
star = r * (1 + cy + Ey) + (1 + r ** 2 * cy + Emky) - ((r + 1) + (r + r ** 2) * cy)
check(sp.expand(star - (r * Ey + Emky)) == 0, "Part C: (1) with gamma = 1, delta = y")
print("Part C: c(kappa) = r^2, c(1+kappa) = (1+r)^2, and (1) reduces to r E(y) + E(-kappa y) = 0")

print("all checks passed" if not FAILS else f"{len(FAILS)} checks FAILED")
