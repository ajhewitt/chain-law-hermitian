"""chain_law_maximum.py -- exact checks for Section 4 of
A. Hewitt, "Transition probabilities with the chain law fix the scalars of a Hermitian space" (2026).

Section 4 replaces the sum in (T2) by the maximum. A transition possibility is a map Pi(x, P) in [0, 1],
for a line x and a subspace P, with
  (T1') Pi(x, P) = 0 exactly when x is orthogonal to P;
  (T2') max(Pi(x, P), Pi(x, P^perp)) = 1;
  (T3)  Pi(x, Q) = Pi(x, P) Pi(x_P, Q) whenever Q lies in P and x is not orthogonal to P.
A gauge is a map N on V with N(v) = 0 exactly at v = 0, N(u + w) = max(N(u), N(w)) for orthogonal u and w,
and N(v lam) = N(v) c(lam); then Pi_N(<v>, P) = N(v_P)/N(v) (Theorem 4).

The spaces are Q^3 with q(v) = v1^2 + v2^2 + d v3^2 for d = 1, 3 and -3, all anisotropic over Q. The
arithmetic is exact (fractions); only the Python standard library is used.

Part A (Example 4.4). d = 3 and N_t(v) = |q(v)|_3 if the 3-adic valuation of q(v) is even, t |q(v)|_3 if it
  is odd. For t = 1/3, 3/5, 1, 3/2 and 3: (N1), (N3) with scale |.|_3^2, (N2) on random orthogonal pairs and
  at the pairs (e1, e3) and (e3, 3 e1), and (T1'), (T2'), (T3) for Pi_{N_t} on random lines and subspaces
  Q within P. For t = 3/10 and t = 6, (N2) fails at one of those two pairs. Pi_{N_t}(<(1,0,1)>, <e3>) = t/3.
Part B (Lemmas C.4 and C.5, Theorem 4(c)). For the gauges |q|_3, N_{1/3} and N_3 with d = 3, scale
  c = |.|_3^2: on random orthogonal pairs a, b, with k = q(b)^-1 q(a) and r = N(b)/N(a), c(1 + k) =
  max(1, c(k)), r lies between 1 and 1/c(k), c(2) <= max(c(k), 1/c(k)), and c(q(a) + q(b)) =
  max(c(q(a)), c(q(b))); on random pairs v, w, the projection inequality N(w) c(<w, v>/q(w)) <= N(v), the
  Cauchy-Schwarz inequality c(<v, w>)^2 <= c(q(v)) c(q(w)) and N(v + w) <= max(N(v), N(w)).
Part C (Proposition 4.3 and Example 4.5). For d = 3 and d = -3, q(v) = 0 mod 9 only if 3 divides every
  coordinate, so by descent the form has no nonzero zero over Q_3. For each d and each odd prime l <= 19
  that does not divide d, a vector u = (a, b, 1) with l | q(u); then |<u, e3>|_l^2 = 1 > |q(u)|_l |q(e3)|_l,
  which the inequality of Theorem 4(c) excludes for a gauge with scale |.|_l^sigma. For each d, orthogonal
  u, w with |q(u)|_2 = |q(w)|_2 > |q(u) + q(w)|_2, which Lemma C.5(b) excludes for a gauge with scale
  |.|_2^sigma. For d = -3, (N2) for |q|_3 and (T1'), (T2'), (T3) for Pi_{|q|_3} on random samples. For
  d = 1, (T1'), (T2'), (T3) for the support on random samples.

Usage: python3 -I -B chain_law_maximum.py [--mutate]
With --mutate, Part A uses the prime 5 in place of 3, and t = 3/10 joins the values that must pass; the
checks must then fail.
"""
import random
import sys
from fractions import Fraction as F

MUTATE = "--mutate" in sys.argv
random.seed(20261204)
checks = 0
fails = 0


def check(ok, what):
    global checks, fails
    checks += 1
    if not ok:
        fails += 1
        if fails <= 10:
            print("   FAILED:", what)


# ------------------------------------------------------------------------------------- arithmetic
def val(x, p):
    """The p-adic valuation of a nonzero rational."""
    x = F(x)
    assert x != 0
    n, d, v = abs(x.numerator), x.denominator, 0
    while n % p == 0:
        n //= p
        v += 1
    while d % p == 0:
        d //= p
        v -= 1
    return v


def absp(x, p):
    """The p-adic absolute value, as a fraction."""
    x = F(x)
    return F(0) if x == 0 else F(p) ** (-val(x, p))


class Space:
    """Q^3 with q(v) = v1^2 + v2^2 + d v3^2."""

    def __init__(self, d):
        self.d = d
        self.diag = [F(1), F(1), F(d)]

    def B(self, u, w):
        return sum(di * a * b for di, a, b in zip(self.diag, u, w))

    def q(self, v):
        return self.B(v, v)

    def orth(self, vecs):
        """Gram-Schmidt; the form is anisotropic over Q, so no value of q met here is 0."""
        out = []
        for v in vecs:
            w = [F(a) for a in v]
            for g in out:
                k = self.B(g, w) / self.q(g)
                w = [a - k * b for a, b in zip(w, g)]
            if any(w):
                out.append(w)
        return out

    def proj(self, v, basis):
        """The orthogonal projection of v on the span of an orthogonal basis."""
        out = [F(0)] * 3
        for g in basis:
            k = self.B(g, v) / self.q(g)
            out = [a + k * b for a, b in zip(out, g)]
        return out

    def perp(self, basis):
        """An orthogonal basis of the orthogonal complement."""
        full = self.orth(list(basis) + [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        return full[len(basis):]


def fmt(v):
    return "(" + ", ".join(str(a) for a in v) + ")"


def rvec():
    """A random nonzero rational vector whose coordinates carry various powers of 3."""
    while True:
        v = [F(random.randint(-9, 9) * 3 ** random.randint(0, 2), random.choice([1, 1, 2, 3, 5])) for _ in range(3)]
        if any(v):
            return v


def rorth_pair(sp):
    while True:
        u = rvec()
        w = rvec()
        w = [a - b for a, b in zip(w, sp.proj(w, [u]))]
        if any(w):
            return u, w


def rnested(sp):
    """Random subspaces Q within P, as orthogonal bases; P of dimension 1 or 2, Q a line in P or P."""
    dimP = random.choice([1, 2])
    P = sp.orth([rvec() for _ in range(dimP)])
    if random.random() < 0.25:
        return P, P
    comb = [F(random.randint(-4, 4)) for _ in P]
    if not any(comb):
        comb[0] = F(1)
    qv = [sum(c * g[i] for c, g in zip(comb, P)) for i in range(3)]
    return P, sp.orth([qv])


def gauge_types(sp, t, p):
    def N(v):
        if not any(v):
            return F(0)
        qv = sp.q(v)
        a = absp(qv, p)
        return a if val(qv, p) % 2 == 0 else t * a
    return N


def possibility(sp, N):
    def Pi(v, Pb):
        return N(sp.proj(v, Pb)) / N(v)
    return Pi


def check_possibility(sp, Pi, name, samples):
    """(T1'), (T2') and (T3), and values in [0, 1], on random lines and nested subspaces."""
    for _ in range(samples):
        v = rvec()
        P, Q = rnested(sp)
        vP = sp.proj(v, P)
        val_P = Pi(v, P)
        check(0 <= val_P <= 1, f"{name}: value in [0, 1]")
        check((val_P == 0) == (not any(vP)), f"{name}: (T1')")
        check(max(val_P, Pi(v, sp.perp(P))) == 1, f"{name}: (T2')")
        if any(vP):
            check(Pi(v, Q) == val_P * Pi(vP, Q), f"{name}: (T3)")


def check_N2(sp, N, name, samples):
    for _ in range(samples):
        u, w = rorth_pair(sp)
        check(N([a + b for a, b in zip(u, w)]) == max(N(u), N(w)), f"{name}: (N2) at {fmt(u)}, {fmt(w)}")


e1, e2, e3 = [F(1), F(0), F(0)], [F(0), F(1), F(0)], [F(0), F(0), F(1)]


def add(u, w):
    return [a + b for a, b in zip(u, w)]


def scal(v, k):
    return [a * k for a in v]


NAMED = [(e1, e3), (e3, scal(e1, 3))]

# ------------------------------------------------------------------------------------- Part A
p_A = 5 if MUTATE else 3
S3 = Space(3)
print(f"Part A. Example 4.4: Q^3 with v1^2 + v2^2 + 3 v3^2 and the gauges N_t at the prime {p_A}")
good_t = [F(1, 3), F(3, 5), F(1), F(3, 2), F(3)] + ([F(3, 10)] if MUTATE else [])
for t in good_t:
    N = gauge_types(S3, t, p_A)
    before = checks, fails
    for _ in range(300):
        v = rvec()
        lam = F(random.randint(1, 30) * random.choice([1, -1]), random.randint(1, 30))
        check(N(v) > 0, f"t={t}: (N1)")
        check(N(scal(v, lam)) == N(v) * absp(lam, p_A) ** 2, f"t={t}: (N3)")
    check(N([F(0)] * 3) == 0, f"t={t}: (N1) at 0")
    for u, w in NAMED:
        check(N(add(u, w)) == max(N(u), N(w)), f"t={t}: (N2) at the named pair {fmt(u)}, {fmt(w)}")
    check_N2(S3, N, f"t={t}", 1500)
    check_possibility(S3, possibility(S3, N), f"t={t}", 600)
    x = [F(1), F(0), F(1)]
    check(possibility(S3, N)(x, [e3]) == t / 3, f"t={t}: Pi(<(1,0,1)>, <e3>) = t/3")
    print(f"   t = {t}: {checks - before[0]} checks, {fails - before[1]} failures; "
          f"Pi(<(1,0,1)>, <e3>) = {possibility(S3, N)(x, [e3])}")
for t in ([F(6)] if MUTATE else [F(3, 10), F(6)]):
    N = gauge_types(S3, t, 3)
    broken = [(u, w) for u, w in NAMED if N(add(u, w)) != max(N(u), N(w))]
    check(len(broken) == 1, f"t={t}: (N2) should fail at one named pair")
    u, w = broken[0] if broken else (None, None)
    print(f"   t = {t}, outside [1/3, 3]: (N2) fails at u = {[int(a) for a in u]}, w = {[int(a) for a in w]}"
          if broken else f"   t = {t}: no failure found")

# ------------------------------------------------------------------------------------- Part B
print("Part B. Lemmas C.4 and C.5 and Theorem 4(c) for gauges at 3 on v1^2 + v2^2 + 3 v3^2")


def c3(x):
    return absp(x, 3) ** 2


for name, t in (("|q|_3", F(1)), ("N_{1/3}", F(1, 3)), ("N_3", F(3))):
    N = gauge_types(S3, t, 3)
    before = checks, fails
    for _ in range(800):
        a, b = rorth_pair(S3)
        k = S3.q(a) / S3.q(b)
        r = N(b) / N(a)
        ck = c3(k)
        check(c3(1 + k) == max(1, ck), f"{name}: c(1 + k) = max(1, c(k))")
        check(min(1, 1 / ck) <= r <= max(1, 1 / ck), f"{name}: r between 1 and 1/c(k)")
        check(c3(2) <= max(ck, 1 / ck), f"{name}: c(2) <= max(c(k), 1/c(k))")
        check(c3(S3.q(a) + S3.q(b)) == max(c3(S3.q(a)), c3(S3.q(b))), f"{name}: c(q(a) + q(b))")
        v, w = rvec(), rvec()
        check(N(w) * c3(S3.B(w, v) / S3.q(w)) <= N(v), f"{name}: the projection inequality")
        check(c3(S3.B(v, w)) ** 2 <= c3(S3.q(v)) * c3(S3.q(w)), f"{name}: Cauchy-Schwarz")
        check(N(add(v, w)) <= max(N(v), N(w)), f"{name}: N(v + w) <= max(N(v), N(w))")
    print(f"   {name}: {checks - before[0]} checks, {fails - before[1]} failures")

# ------------------------------------------------------------------------------------- Part C
print("Part C. Proposition 4.3 and Example 4.5: q = v1^2 + v2^2 + d v3^2")
for d in (3, -3):
    bad = [(x, y, z) for x in range(9) for y in range(9) for z in range(9)
           if (x * x + y * y + d * z * z) % 9 == 0 and not (x % 3 == y % 3 == z % 3 == 0)]
    check(not bad, f"d={d}: a zero mod 9 with a coordinate prime to 3: {bad[:1]}")
    print(f"   d = {d}: q(v) = 0 mod 9 only if 3 divides v (729 residues): no nonzero zero over Q_3")
for d in (1, 3, -3):
    sp = Space(d)
    found = []
    for l in (3, 5, 7, 11, 13, 17, 19):
        if d % l == 0:
            continue
        u = next(([F(s), F(t), F(1)] for s in range(l) for t in range(l) if (s * s + t * t + d) % l == 0), None)
        check(u is not None, f"d={d}, l={l}: no solution of s^2 + t^2 + d = 0 mod {l}")
        if u is None:
            continue
        lhs = absp(sp.B(u, e3), l) ** 2
        rhs = absp(sp.q(u), l) * absp(sp.q(e3), l)
        check(lhs == 1 and lhs > rhs, f"d={d}, l={l}: the Cauchy-Schwarz inequality should fail")
        found.append(f"{l}: {[int(a) for a in u]}")
    pairs = {1: (e1, e2), 3: (e1, e3), -3: (e1, e3)}
    u, w = pairs[d]
    qu, qw = sp.q(u), sp.q(w)
    check(absp(qu, 2) == absp(qw, 2) > absp(qu + qw, 2), f"d={d}: the 2-adic pair")
    print(f"   d = {d}: the inequality of Theorem 4(c) fails at l = " + "; ".join(found))
    print(f"          at 2: u = {[int(a) for a in u]}, w = {[int(a) for a in w]}, "
          f"|q(u)|_2 = |q(w)|_2 = {absp(qu, 2)}, |q(u) + q(w)|_2 = {absp(qu + qw, 2)}")
Sm3 = Space(-3)
N = gauge_types(Sm3, F(1), 3)
before = checks, fails
check_N2(Sm3, N, "d=-3, |q|_3", 1500)
check_possibility(Sm3, possibility(Sm3, N), "d=-3, |q|_3", 800)
print(f"   d = -3: |q|_3 satisfies (N2), and Pi_|q|_3 (T1'), (T2'), (T3): "
      f"{checks - before[0]} checks, {fails - before[1]} failures")
S1 = Space(1)


def support(v, Pb):
    return F(1) if any(S1.proj(v, Pb)) else F(0)


before = checks, fails
check_possibility(S1, support, "d=1, the support", 800)
print(f"   d = 1: the support satisfies (T1'), (T2'), (T3): {checks - before[0]} checks, {fails - before[1]} failures")

print(f"{checks} checks, {fails} failures")
print("all checks passed" if fails == 0 else "CHECKS FAILED")
sys.exit(1 if fails else 0)
