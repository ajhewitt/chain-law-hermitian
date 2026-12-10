"""chain_law_symmetry.py -- exact checks for Proposition 4.10 of
A. Hewitt, "Transition probabilities with the chain law fix the scalars of a Hermitian space" (2026).

Proposition 4.10 compares the two laws for the probability of an orthogonal sum on symmetry. A transition
probability is symmetric, p(x, y) = p(y, x) for lines x and y. A transition possibility Pi_N, for a gauge N
with scale c, is symmetric only up to a potential: with N_c(v) = c(q(v))^(1/2) and g = N / N_c, which is
constant on each line,
    Pi_N(x, y) = Pi_{N_c}(x, y) g(y) / g(x),   Pi_{N_c}(x, y) = c(<v, w>) / (c(q(v)) c(q(w)))^(1/2),
for lines x = <v> and y = <w> that are not orthogonal, and Pi_{N_c} is symmetric. Hence
Pi_N(x, y) g(x)^2 = Pi_N(y, x) g(y)^2, and along every cycle of lines the products of Pi_N forward and
backward agree. For the gauges N_{c,t} of Proposition 4.6(c), g is 1 on even and t on odd vectors, so
Pi(x, y) / Pi(y, x) = t^(2 (e(y) - e(x))) with e = 1 on odd lines and 0 on even ones, and replacing t by 1/t
reverses every transition possibility.

The spaces are Q^3 with q = v1^2 + v2^2 + 3 v3^2 (Example 4.4) and q = v1^2 + v2^2 - 3 v3^2 (Example 4.5(c)),
and Q^4 with q = v1^2 + v2^2 + 3 v3^2 + 3 v4^2, at the prime 3, with the scales |.|_3^sigma, sigma = 2 and 4,
so gamma = 3^sigma and t runs over [gamma^(-1/2), gamma^(1/2)]. The arithmetic is exact (fractions); only
the Python standard library is used.

Part A (Proposition 4.10(b)). On random pairs of lines that are not orthogonal, Pi_{N_c} equals the formula
  above and is symmetric, and Pi_{N_{c,t}} = Pi_{N_c} g(y) / g(x), for five values of t.
Part B (Proposition 4.10(c)). Pi(x, y) g(x)^2 = Pi(y, x) g(y)^2 on the same pairs, and the products of Pi
  forward and backward agree on random cycles of three and of four lines.
Part C (Proposition 4.10(d)). Pi(x, y) / Pi(y, x) = t^(2 (e(y) - e(x))); Pi_{N_{c,1/t}}(x, y) =
  Pi_{N_{c,t}}(y, x); asymmetric pairs occur for every t other than 1 and none for t = 1. Lines of different
  types that are not orthogonal exist: an even u and an odd w that are not orthogonal are such a pair, and
  for orthogonal ones u + w has the type of whichever of u, w has the larger value of c(q), so that one of
  (u, u + w) and (w, u + w) is such a pair. For Example 4.4 with sigma = 2: Pi(<(1,0,1)>, <e3>) = t/3 and Pi(<e3>, <(1,0,1)>) = 1/(3t).
Part D (Proposition 4.10(a)). On the positive definite forms, the Born weight is symmetric on random pairs.

Usage: python3 -I -B chain_law_symmetry.py [--mutate]
With --mutate, Part C checks Pi_{N_{c,t}}(x, y) = Pi_{N_{c,t}}(y, x) for every t, in place of the reversal
by 1/t; the checks must then fail.
"""
import random
import sys
from fractions import Fraction as Fr

MUTATE = "--mutate" in sys.argv
random.seed(20261209)
ELL = 3
checks, fails = 0, 0


def check(ok, msg):
    global checks, fails
    checks += 1
    if not ok:
        fails += 1
        print("   FAILED:", msg)


def nu(x):
    """ELL-adic valuation of a nonzero rational."""
    x = Fr(x)
    n, d, k = x.numerator, x.denominator, 0
    while n % ELL == 0:
        n //= ELL
        k += 1
    while d % ELL == 0:
        d //= ELL
        k -= 1
    return k


def absl(x):
    return Fr(0) if x == 0 else Fr(ELL) ** (-nu(x))


def form(diag):
    def ip(u, w):
        return sum(Fr(a) * x * y for a, x, y in zip(diag, u, w))
    return ip


def rand_vec(n, R=9):
    while True:
        v = tuple(Fr(random.randint(-R, R) * ELL ** random.choice([0, 0, 1, 2]), random.choice([1, 1, 2, 3, 5, 9]))
                  for _ in range(n))
        if any(v):
            return v


class Space:
    def __init__(self, diag, sigma):
        self.diag, self.sigma, self.n = diag, sigma, len(diag)
        self.ip = form(diag)

    def q(self, v):
        return self.ip(v, v)

    def c(self, lam):                      # the scale |.|_3^sigma
        return absl(lam) ** self.sigma

    def Nc(self, v):                       # c(q(v))^(1/2) = |q(v)|_3^(sigma/2), rational for even sigma
        return absl(self.q(v)) ** (self.sigma // 2)

    def odd(self, v):
        return nu(self.q(v)) % 2 == 1

    def N(self, v, t):                     # the gauge N_{c,t} of Proposition 4.6(c)
        return self.Nc(v) * (t if self.odd(v) else 1)

    def proj(self, v, w):                  # orthogonal projection of v on the line <w>
        mu = self.ip(w, v) / self.q(w)
        return tuple(mu * x for x in w)

    def Pi(self, v, w, t):                 # Pi_{N_{c,t}}(<v>, <w>) = N(v_y) / N(v)
        return self.N(self.proj(v, w), t) / self.N(v, t)

    def born(self, v, w):
        return self.ip(v, w) ** 2 / (self.q(v) * self.q(w))


SPACES = [([1, 1, 3], 2), ([1, 1, 3], 4), ([1, 1, -3], 2), ([1, 1, 3, 3], 2)]
for diag, sigma in SPACES:
    S = Space(diag, sigma)
    gh = Fr(ELL) ** (sigma // 2)           # gamma^(1/2)
    ts = [1 / gh, Fr(1, 2), Fr(1), Fr(2), gh]
    print(f"form diag {diag}, scale |.|_3^{sigma}, t in [{1 / gh}, {gh}]:")
    pairs = []
    while len(pairs) < 600:
        v, w = rand_vec(S.n), rand_vec(S.n)
        if S.ip(v, w) != 0:
            pairs.append((v, w))
    # Part A
    for v, w in pairs:
        s_xy = S.Pi(v, w, Fr(1))
        formula = S.c(S.ip(v, w)) / (S.Nc(v) * S.Nc(w))
        check(s_xy == formula, f"Pi_(N_c) formula at {v}, {w}")
        check(s_xy == S.Pi(w, v, Fr(1)), f"Pi_(N_c) symmetric at {v}, {w}")
        for t in ts:
            g = lambda u: S.N(u, t) / S.Nc(u)
            check(S.Pi(v, w, t) == s_xy * g(w) / g(v), f"potential form, t = {t}, at {v}, {w}")
    print("   Part A: Pi_(N_c) = c(<v,w>)/(c(q(v)) c(q(w)))^(1/2), symmetric, and Pi_(N_(c,t)) = Pi_(N_c) g(y)/g(x)"
          f" on {len(pairs)} pairs")
    # Part B
    for v, w in pairs:
        for t in ts:
            g = lambda u: S.N(u, t) / S.Nc(u)
            check(S.Pi(v, w, t) * g(v) ** 2 == S.Pi(w, v, t) * g(w) ** 2, f"balance, t = {t}")
    ncyc = 0
    while ncyc < 400:
        k = random.choice([3, 4])
        cyc = [rand_vec(S.n) for _ in range(k)]
        if any(S.ip(cyc[i], cyc[(i + 1) % k]) == 0 for i in range(k)):
            continue
        ncyc += 1
        for t in ts:
            fwd, bwd = Fr(1), Fr(1)
            for i in range(k):
                a, b = cyc[i], cyc[(i + 1) % k]
                fwd *= S.Pi(a, b, t)
                bwd *= S.Pi(b, a, t)
            check(fwd == bwd, f"cycle of {k} lines, t = {t}")
    print(f"   Part B: Pi(x,y) g(x)^2 = Pi(y,x) g(y)^2, and forward = backward products on {ncyc} cycles of 3 and 4 lines")
    # Part C
    asym = {t: 0 for t in ts}
    for v, w in pairs:
        e = lambda u: 1 if S.odd(u) else 0
        for t in ts:
            a, b = S.Pi(v, w, t), S.Pi(w, v, t)
            check(a / b == t ** (2 * (e(w) - e(v))), f"ratio t^(2(e(y)-e(x))), t = {t}")
            if MUTATE:
                check(a == b, f"(mutated) symmetry for t = {t}")
            else:
                check(S.Pi(v, w, 1 / t) == b, f"reversal by 1/t, t = {t}")
            asym[t] += (a != b)
    for t in ts:
        check((asym[t] == 0) == (t == 1), f"asymmetric pairs for t = {t}: {asym[t]}")
    found_n, found_o = 0, 0
    while found_n < 100 or found_o < 100:
        u, w0 = rand_vec(S.n), rand_vec(S.n)
        if S.odd(u):
            continue
        if S.ip(u, w0) != 0 and S.odd(w0) and found_n < 100:
            found_n += 1                    # not orthogonal: the pair (u, w) itself
            check(S.odd(u) != S.odd(w0), "types of a non-orthogonal pair")
            continue
        p = S.proj(w0, u)                   # w = w0 - proj(w0, u) is orthogonal to u
        w = tuple(a - b for a, b in zip(w0, p))
        if not any(w) or not S.odd(w) or found_o >= 100:
            continue
        found_o += 1
        s = tuple(a + b for a, b in zip(u, w))
        big = u if S.c(S.q(u)) > S.c(S.q(w)) else w
        check(S.c(S.q(u)) != S.c(S.q(w)), "different types give different values of c(q)")
        check(S.odd(s) == S.odd(big), f"u + w has the type of the larger of u, w at {u}, {w}")
        ok = any(S.ip(x, y) != 0 and S.odd(x) != S.odd(y) for x, y in [(u, s), (w, s)])
        check(ok, f"no pair of different types among (u, u+w), (w, u+w) for orthogonal {u}, {w}")
    if diag == [1, 1, 3] and sigma == 2:
        for t in ts:
            check(S.Pi((1, 0, 1), (0, 0, 1), t) == t / 3, f"Pi(<(1,0,1)>, <e3>) = t/3 at t = {t}")
            check(S.Pi((0, 0, 1), (1, 0, 1), t) == 1 / (3 * t), f"Pi(<e3>, <(1,0,1)>) = 1/(3t) at t = {t}")
    print("   Part C: Pi(x,y)/Pi(y,x) = t^(2(e(y)-e(x))); " +
          ("(mutated) symmetry asserted" if MUTATE else "Pi_(N_(c,1/t))(x,y) = Pi_(N_(c,t))(y,x)") +
          f"; asymmetric pairs {[(str(t), asym[t]) for t in ts]}; lines of different types that are not orthogonal, from 100 pairs (u, w) and 100 orthogonal pairs via u + w" +
          ("; values t/3 and 1/(3t)" if diag == [1, 1, 3] and sigma == 2 else ""))
    # Part D
    if all(a > 0 for a in diag):
        for v, w in pairs:
            check(S.born(v, w) == S.born(w, v), "Born weight symmetric")
        print(f"   Part D: the Born weight is symmetric on {len(pairs)} pairs")

print(f"{checks} checks, {fails} failures")
print("all checks passed" if fails == 0 else "CHECKS FAILED")
sys.exit(1 if fails else 0)
