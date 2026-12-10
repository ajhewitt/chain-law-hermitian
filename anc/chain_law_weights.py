"""chain_law_weights.py -- exact checks for Theorem 5 and Example 4.9 of
A. Hewitt, "Transition probabilities with the chain law fix the scalars of a Hermitian space" (2026).

Theorem 5 says that a map p'(x, P) >= 0 with (T1') p'(x, P) = 0 exactly when x is orthogonal to P, and the
chain law (T3), is p'(<v>, P) = N(v_P)/N(v) for a weight N with N(v) = 0 exactly at v = 0 and
N(v lam) = c(lam) N(v), and that, when its values lie in [0, 1],
N(u + w) c(q(u + w)^-1 q(u)) <= N(u) <= N(u + w) and c(q(u)) <= c(q(u + w)) for orthogonal u, w.
Lemma C.3 builds N from p' alone: odds om(a, b) = p'(<a+b>, <a>)/p'(<a+b>, <b>), the scale
c(lam) = om(b lam, a)/om(b, a), and, for a fixed vector e, N(v) = om(v, e) if v is orthogonal to e and
N(v) = c(lam_v)/p'(<v>, <e>) otherwise, where v_<e> = e lam_v.

The space is Q^3 with q(v) = v1^2 + v2^2 + 3 v3^2, p is the Born weight q(v_P)/q(v), and h is the map of the
nonnegative rationals with h(0) = 0 and h(3^k m) = 3^(-k) m for m prime to 3, that is h(r) = r |r|_3^2.
Example 4.9 takes p' = h(p) and F(a, b) = h(h(a) + h(b)). The arithmetic is exact (fractions); only the
Python standard library is used.

Part A (Example 4.9(i)). |p(x, P)|_3 <= 1 on random lines x and subspaces P.
Part B (Example 4.9(i)). p' takes values in [0, 1] and satisfies (T1) and (T3) on random samples.
Part C (Example 4.9(ii)). p'(x, P + Q) = F(p'(x, P), p'(x, Q)) on random orthogonal P, Q; and F is
  homogeneous, symmetric and associative, with F(a, 0) = a, on random nonnegative rationals.
Part D (Example 4.9(iii) and (iv)). The values at <(1,1,1)> and <(1,1,0)>; F(1/5, 1/5) = 2/5 and
  F(1/5, 1/15) = 4/5; no power sum and not the maximum; (T2) and (T2') fail.
Part E (Theorem 5(b) and Lemma C.3). For the Born weight, for p' and for Pi_{N_2} of Example 4.4, the map N
  built by Lemma C.3 from the map alone satisfies om(v, z) = N(v)/N(z), p'(<v>, P) = N(v_P)/N(v) and
  N(v lam) = c(lam) N(v) on random samples.
Part F (Example 4.9(v) and Theorem 5(c)). For p', the scale is c(lam) = lam^2 |lam|_3^4, and the inequalities
  of Theorem 5(c) hold on random orthogonal pairs.

Usage: python3 -I -B chain_law_weights.py [--mutate]
With --mutate the form is v1^2 + v2^2 + v3^2, which has a zero over Q_3, so that |q|_3 is not a gauge; the
checks of Parts A, B and D must then fail.
"""
import random
import sys
from fractions import Fraction as Fr

MUTATE = "--mutate" in sys.argv
random.seed(20261205)
DIAG = (1, 1, 1) if MUTATE else (1, 1, 3)
ELL = 3
checks, fails = 0, 0


def check(ok, msg):
    global checks, fails
    checks += 1
    if not ok:
        fails += 1
        print("   FAILED:", msg)


def ip(u, w):
    return sum(Fr(d) * a * b for d, a, b in zip(DIAG, u, w))


def q(v):
    return ip(v, v)


def add(u, w):
    return [a + b for a, b in zip(u, w)]


def scale(v, lam):
    return [a * lam for a in v]


def nu(x):
    x = Fr(x)
    n, d, k = x.numerator, x.denominator, 0
    while n % ELL == 0:
        n //= ELL
        k += 1
    while d % ELL == 0:
        d //= ELL
        k -= 1
    return k


def abs3(x):
    return Fr(0) if x == 0 else Fr(ELL) ** (-nu(x))


def h(r):
    r = Fr(r)
    return Fr(0) if r == 0 else r * abs3(r) ** 2


def F(a, b):
    return h(h(a) + h(b))


def rand_rat(R=6):
    return Fr(random.randint(-R, R), random.choice([1, 1, 1, 2, 3, 5, 9]))


def rand_vec():
    while True:
        v = [rand_rat() for _ in range(3)]
        if any(v):
            return v


def proj(v, B):
    """Orthogonal projection of v on the span of the orthogonal list B."""
    out = [Fr(0)] * 3
    for b in B:
        out = add(out, scale(b, ip(b, v) / q(b)))
    return out


def orth_basis(vectors):
    B = []
    for v in vectors:
        w = add(v, scale(proj(v, B), -1)) if B else list(v)
        if any(w):
            B.append(w)
    return B


def rand_frame():
    while True:
        B = orth_basis([rand_vec(), rand_vec(), rand_vec()])
        if len(B) == 3:
            return B


def born(v, B):
    return q(proj(v, B)) / q(v)


def pprime(v, B):
    return h(born(v, B))


E = [[Fr(1), Fr(0), Fr(0)], [Fr(0), Fr(1), Fr(0)], [Fr(0), Fr(0), Fr(1)]]

# Part A
for _ in range(3000):
    v, Bf = rand_vec(), rand_frame()
    P = Bf[:random.choice([1, 2])]
    check(abs3(born(v, P)) <= 1, f"Part A: |p|_3 > 1 at v = {v}")
print("Part A: |p(x, P)|_3 <= 1 on 3000 random pairs")

# Part B
for _ in range(2000):
    v, Bf = rand_vec(), rand_frame()
    P = Bf[:random.choice([1, 2])]
    val, vP = pprime(v, P), proj(v, P)
    check(0 <= val <= 1, f"Part B: value {val} outside [0, 1]")
    check((val == 0) == (not any(vP)), "Part B: (T1) at 0")
    check((val == 1) == (vP == v), "Part B: (T1) at 1")
    P2 = Bf[:2]
    Q = [add(scale(Bf[0], rand_rat()), scale(Bf[1], rand_rat()))]
    vP2 = proj(v, P2)
    if any(Q[0]) and any(vP2):
        check(pprime(v, Q) == pprime(v, P2) * pprime(vP2, Q), "Part B: (T3)")
for _ in range(200):
    Bf = rand_frame()
    v = add(scale(Bf[0], rand_rat()), scale(Bf[1], rand_rat()))
    if any(v):
        check(pprime(v, Bf[:2]) == 1, "Part B: (T1) for v in P")
print("Part B: values in [0, 1], (T1) and (T3) for p' on 2200 samples")

# Part C
for _ in range(2000):
    v, (a, b, e) = rand_vec(), rand_frame()
    check(pprime(v, [a, b]) == F(pprime(v, [a]), pprime(v, [b])), "Part C: law of the whole, two lines")
    check(pprime(v, [a, b, e]) == F(pprime(v, [a]), pprime(v, [b, e])), "Part C: law of the whole, line and plane")
for _ in range(2000):
    x, y, z, lam = (abs(rand_rat()) for _ in range(4))
    check(F(lam * x, lam * y) == lam * F(x, y), "Part C: homogeneity")
    check(F(x, y) == F(y, x) and F(x, F(y, z)) == F(F(x, y), z) and F(x, 0) == x,
          "Part C: symmetry, associativity, F(a, 0) = a")
print("Part C: the law of the whole on 4000 orthogonal pairs; F homogeneous, symmetric, associative")

# Part D
v = [Fr(1), Fr(1), Fr(1)]
vals = tuple(pprime(v, [E[i]]) for i in range(3)) + (pprime(v, [E[0], E[1]]), pprime(v, [E[0], E[2]]))
check(vals == (Fr(1, 5), Fr(1, 5), Fr(1, 15), Fr(2, 5), Fr(4, 5)), f"Part D: values at (1,1,1) are {vals}")
check(F(Fr(1, 5), Fr(1, 15)) == Fr(4, 5) and F(Fr(1, 5), Fr(1, 5)) == Fr(2, 5),
      "Part D: F(1/5, 1/15) = 4/5 and F(1/5, 1/5) = 2/5")
# a power sum equal to 2/5 at (1/5, 1/5) has s = 1 and gives 1/5 + 1/15 = 4/15 at (1/5, 1/15)
check(Fr(1, 5) + Fr(1, 15) != F(Fr(1, 5), Fr(1, 15)), "Part D: F agrees with the sum at (1/5, 1/15)")
check(max(Fr(1, 5), Fr(1, 5)) != F(Fr(1, 5), Fr(1, 5)), "Part D: F agrees with the maximum at (1/5, 1/5)")
v2 = [Fr(1), Fr(1), Fr(0)]
a1, a2 = pprime(v2, [E[0]]), pprime(v2, [E[1], E[2]])
b1, b2 = pprime(v, [E[2]]), pprime(v, [E[0], E[1]])
check(a1 == a2 == Fr(1, 2), "Part D: p' = 1/2 at <(1,1,0)> for <e1> and its complement")
check(b1 + b2 == Fr(7, 15) and max(b1, b2) < 1, "Part D: (T2) and (T2') fail at <(1,1,1)> and <e3>")
print(f"Part D: at <(1,1,1)> the values are {[str(t) for t in vals]}; F(1/5,1/5) = 2/5, F(1/5,1/15) = 4/5")


# Part E: the construction of Lemma C.3
def make_N(pp):
    def omega(a, b):
        return pp(add(a, b), [a]) / pp(add(a, b), [b])
    a0, b0 = E[0], E[1]

    def c(lam):
        return Fr(0) if lam == 0 else omega(scale(b0, lam), a0) / omega(b0, a0)
    e = E[2]

    def N(v):
        if not any(v):
            return Fr(0)
        if ip(v, e) == 0:
            return omega(v, e)
        return c(ip(e, v) / q(e)) / pp(v, [e])
    return N, omega, c


def gauge_t(t):
    def Nt(v):
        if not any(v):
            return Fr(0)
        qv = q(v)
        return abs3(qv) if nu(qv) % 2 == 0 else t * abs3(qv)
    return Nt


Nt2 = gauge_t(Fr(2))
cases = {
    "the Born weight": born,
    "p' = h(p)": pprime,
    "Pi_{N_2}": lambda v, B: Nt2(proj(v, B)) / Nt2(v),
}
for name, pp in cases.items():
    N, omega, c = make_N(pp)
    for _ in range(600):
        v, (a, b, e) = rand_vec(), rand_frame()
        check(omega(a, b) == N(a) / N(b), f"Part E ({name}): om = N/N")
        P = [a, b][:random.choice([1, 2])]
        check(pp(v, P) == N(proj(v, P)) / N(v), f"Part E ({name}): p' = N(v_P)/N(v)")
        lam = rand_rat()
        check(N(scale(v, lam)) == c(lam) * N(v), f"Part E ({name}): (N3)")
    print(f"Part E: {name}: the weight of Lemma C.3 reproduces the map on 600 samples")

# Part F
N, omega, c = make_N(pprime)


def cform(lam):
    return Fr(0) if lam == 0 else lam ** 2 * abs3(lam) ** 4


for lam in (rand_rat() for _ in range(300)):
    check(c(lam) == cform(lam), "Part F: the scale of p' is lam^2 |lam|_3^4")
for _ in range(2000):
    u, w, _e = rand_frame()
    u, w = scale(u, rand_rat() or Fr(1)), scale(w, rand_rat() or Fr(1))
    y = add(u, w)
    check(N(y) * cform(q(u) / q(y)) <= N(u) <= N(y), "Part F: the inequalities of Theorem 5(c)")
    check(cform(q(u)) <= cform(q(y)), "Part F: c(q(u)) <= c(q(u + w))")
print("Part F: the scale lam^2 |lam|_3^4 on 300 samples; the inequalities of Theorem 5(c) on 2000 pairs")

print(f"{checks} checks, {fails} failures")
print("all checks passed" if fails == 0 else "CHECKS FAILED")
sys.exit(1 if fails else 0)
