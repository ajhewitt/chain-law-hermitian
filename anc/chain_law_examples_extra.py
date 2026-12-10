"""chain_law_examples_extra.py -- exact checks of two claims in Examples 3.1 and 3.4 of
A. Hewitt, "Transition probabilities with the chain law fix the scalars of a Hermitian space" (2026).
Standard library only, exact arithmetic.

Example 3.1. In dimension two every map that meets (T1) meets (T3). Take the example's map (1/2 off the
cases that (T1) fixes) and change it at one line x and one orthogonal pair y, y' other than x, x':
p(x, y) = 1/3 and p(x, y') = 2/3. Checked: (T1), (T2) and (T3) for every line and every pair of subspaces,
on the whole of F_3^2 with u1 w1 + u2 w2 and on the lines of Q^2 spanned by vectors with small coordinates;
and p(x, y) = 1/3 while p(y, x) = 1/2.

Example 3.4. On Q(sqrt2)^3 with the standard form, the map c that conjugates every coordinate,
sqrt2 -> -sqrt2, is a semilinear bijection with <c u, c w> = conj <u, w>. The two transition probabilities
are p_s(<v>, P) = s(r(v, P)), r(v, P) = q(v_P)/q(v), for the two embeddings s of Q(sqrt2) in R, and
s+ o conj = s-. Checked, for the lines <v> and the subspaces P of a sample: c(P^perp) = c(P)^perp, and
r(c v, c P) = conj r(v, P), so that p_+(c<v>, cP) = p_-(<v>, P); both embeddings are positive on q; and at
the example's v = (1, 1 + sqrt2, 0), P = <e1>, the two values are 1/(4 + 2 sqrt2) and 1/(4 - 2 sqrt2).

Usage: python3 -I -B chain_law_examples_extra.py [--mutate]
With --mutate the value at (x, y') stays 1/2 and c conjugates coordinate 1 alone; the checks must fail.
"""
import random
import sys
from fractions import Fraction as Fr
from math import gcd

MUTATE = "--mutate" in sys.argv
random.seed(20261204)
fails = 0
checks = 0


def check(ok, what):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        if fails <= 8:
            print("   FAILED:", what)


# ----------------------------------------------------------------------------------- Example 3.1, dimension two
def plane_run(name, lines, perp_of, x0, y0):
    ZERO, ALL = "0", "V"
    subs = [ZERO, ALL] + list(lines)
    y0p = perp_of[y0]
    assert x0 not in (y0, y0p)

    def le(a, b):
        return a == ZERO or b == ALL or a == b

    def perp(a):
        return ALL if a == ZERO else ZERO if a == ALL else perp_of[a]

    def p(x, P):
        if le(x, P):
            return Fr(1)
        if le(x, perp(P)):
            return Fr(0)
        if x == x0 and P == y0:
            return Fr(1, 3)
        if x == x0 and P == y0p:
            return Fr(1, 2) if MUTATE else Fr(2, 3)
        return Fr(1, 2)

    n = 0
    for x in lines:
        for P in subs:
            v = p(x, P)
            check((v == 1) == le(x, P), f"{name}: (T1) at 1, x={x}, P={P}")
            check((v == 0) == le(x, perp(P)), f"{name}: (T1) at 0, x={x}, P={P}")
            check(v + p(x, perp(P)) == 1, f"{name}: (T2), x={x}, P={P}")
            for Q in subs:
                if not le(Q, P) or le(x, perp(P)):
                    continue
                xP = x if P == ALL else P          # x_P = (x v P') ^ P in a plane
                check(p(x, Q) == p(x, P) * p(xP, Q), f"{name}: (T3), x={x}, Q={Q}, P={P}")
                n += 1
    check(p(x0, y0) == Fr(1, 3) and p(y0, x0) == Fr(1, 2), f"{name}: the asymmetry")
    print(f"   {name}: {len(lines)} lines, {n} instances of (T3); p(x, y) = {p(x0, y0)}, p(y, x) = {p(y0, x0)}")


def norm2(v):
    a, b = v
    g = gcd(abs(a), abs(b))
    a, b = a // g, b // g
    return (a, b) if (a > 0 or (a == 0 and b > 0)) else (-a, -b)


print("Example 3.1 with p(x, y) = 1/3 and p(x, y') = 2/3")
f3 = [(1, 0), (0, 1), (1, 1), (1, 2)]
f3perp = {(1, 0): (0, 1), (0, 1): (1, 0), (1, 1): (1, 2), (1, 2): (1, 1)}
plane_run("F_3^2", f3, f3perp, (1, 0), (1, 1))
q2 = sorted({norm2((a, b)) for a in range(-4, 5) for b in range(-4, 5) if (a, b) != (0, 0)})
q2perp = {v: norm2((-v[1], v[0])) for v in q2}
plane_run("Q^2", q2, q2perp, (1, 0), (1, 1))


# ----------------------------------------------------------------------------------- Example 3.4, Q(sqrt2)^3
class K:
    """a + b sqrt2 with rational a, b."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o): return K(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return K(s.a - o.a, s.b - o.b)
    def __mul__(s, o): return K(s.a * o.a + 2 * s.b * o.b, s.a * o.b + s.b * o.a)
    def __eq__(s, o): return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def iszero(s): return s.a == 0 and s.b == 0

    def inv(s):
        d = s.a * s.a - 2 * s.b * s.b                 # not 0 for s != 0, since sqrt2 is irrational
        return K(s.a / d, -s.b / d)

    def conj(s): return K(s.a, -s.b)

    def __repr__(s):
        return f"{s.a} {'+' if s.b >= 0 else '-'} {abs(s.b)} sqrt2"


def sign_plus(x):
    """The sign of x under the embedding with sqrt2 > 0."""
    a, b = x.a, x.b
    if a >= 0 and b >= 0:
        return 0 if (a == 0 and b == 0) else 1
    if a <= 0 and b <= 0:
        return -1
    return 1 if (a > 0) == (a * a > 2 * b * b) else -1


ZEROK = K(0)


def ip(u, w):
    s = ZEROK
    for x, y in zip(u, w):
        s = s + x * y
    return s


def cmap(v):
    """Conjugate every coordinate; under --mutate, coordinate 1 alone."""
    if MUTATE:
        return [v[0].conj()] + list(v[1:])
    return [x.conj() for x in v]


def rank(vectors):
    rows = [list(v) for v in vectors]
    r = 0
    for col in range(3):
        piv = next((i for i in range(r, len(rows)) if not rows[i][col].iszero()), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = rows[r][col].inv()
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and not rows[i][col].iszero():
                f = rows[i][col]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def same_subspace(A, B):
    return rank(A) == rank(B) == rank(list(A) + list(B))


def perp_basis(A):
    """A basis of the orthogonal complement of the span of A, by elimination."""
    rows = [list(v) for v in A]
    pivots, r = [], 0
    for col in range(3):
        piv = next((i for i in range(r, len(rows)) if not rows[i][col].iszero()), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = rows[r][col].inv()
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and not rows[i][col].iszero():
                f = rows[i][col]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        pivots.append(col)
        r += 1
    out = []
    for free in (c for c in range(3) if c not in pivots):
        v = [ZEROK] * 3
        v[free] = K(1)
        for i, pc in enumerate(pivots):
            v[pc] = ZEROK - rows[i][free]
        out.append(v)
    return out


def orth(A):
    """Gram-Schmidt for the standard form, which is anisotropic over Q(sqrt2)."""
    g = []
    for v in A:
        w = list(v)
        for h in g:
            c = ip(h, w) * ip(h, h).inv()
            w = [x - c * y for x, y in zip(w, h)]
        if any(not x.iszero() for x in w):
            g.append(w)
    return g


def ratio(v, A):
    """r(v, P) = q(v_P)/q(v) for P the span of A."""
    s = ZEROK
    for h in orth(A):
        t = ip(h, v)
        s = s + t * t * ip(h, h).inv()
    return s * ip(v, v).inv()


def rnd():
    return K(random.randint(-2, 2), random.randint(-2, 2))


def rvec():
    while True:
        v = [rnd() for _ in range(3)]
        if any(not x.iszero() for x in v):
            return v


print("Example 3.4: conjugating every coordinate exchanges the two transition probabilities")
vs = [rvec() for _ in range(40)]
Ps = [[rvec()] for _ in range(20)]
while len(Ps) < 40:
    a, b = rvec(), rvec()
    if rank([a, b]) == 2:
        Ps.append([a, b])
n_perp = n_ratio = 0
for P in Ps:
    cP = [cmap(v) for v in P]
    check(same_subspace([cmap(v) for v in perp_basis(P)], perp_basis(cP)), "c(P^perp) = c(P)^perp")
    n_perp += 1
    for v in vs:
        check(sign_plus(ip(v, v)) == 1 and sign_plus(ip(v, v).conj()) == 1, "q(v) positive in both embeddings")
        check(ratio(cmap(v), cP) == ratio(v, P).conj(), "r(c v, c P) = conj r(v, P)")
        n_ratio += 1
v = [K(1), K(1, 1), K(0)]
e1 = [[K(1), K(0), K(0)]]
r = ratio(v, e1)
check(ip(v, v) == K(4, 2), "q(v) = 4 + 2 sqrt2")
check(r == K(4, 2).inv() and r.conj() == K(4, -2).inv() and r != r.conj(), "the example's two values")
print(f"   {n_perp} subspaces P (20 lines, 20 planes): c(P^perp) = c(P)^perp")
print(f"   {n_ratio} pairs (v, P): r(c v, c P) = conj r(v, P), so p_+(c<v>, cP) = p_-(<v>, P)")
print(f"   the example's v: r = {r} = 1/(4 + 2 sqrt2), conj r = {r.conj()} = 1/(4 - 2 sqrt2)")

print(f"{checks} checks, {fails} failures")
print("all checks passed" if fails == 0 else "CHECKS FAILED")
sys.exit(0 if fails == 0 else 1)
