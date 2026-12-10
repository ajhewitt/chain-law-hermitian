"""chain_law_gauges.py -- exact checks for Propositions 4.6 and 4.7 of
A. Hewitt, "Transition probabilities with the chain law fix the scalars of a Hermitian space" (2026).

A gauge is a map N on V with N(v) = 0 exactly at v = 0, N(u + w) = max(N(u), N(w)) for orthogonal u and w,
and N(v lam) = N(v) c(lam). For a gauge with scale c and value group Gamma = c(D^x) = {gamma^k}, the vector v
is even if c(q(v)) lies in Gamma^2 and odd otherwise, N_c(v) = c(q(v))^(1/2), and N_{c,t} is N_c on even
vectors and t N_c on odd ones. Proposition 4.6 says that the gauges with scale c are the positive multiples
of N_{c,t} with gamma^(-1/2) <= t <= gamma^(1/2); Proposition 4.7 applies this over Q.

The spaces are Q^3 with q(v) = v1^2 + v2^2 + 3 v3^2 and Q^4 with q(v) = v1^2 + v2^2 + 3 v3^2 + 3 v4^2, at the
prime 3, with the scales |.|_3^sigma for sigma = 2 and 4, so gamma = 3^sigma. The arithmetic is exact
(fractions); only the Python standard library is used.

Part A (Proposition 4.6(c)). N_{c,t} satisfies (N2) on random orthogonal pairs for five values of t in
  [gamma^(-1/2), gamma^(1/2)], the two ends included, and fails it for two values outside.
Part B (Lemma C.8). Maps defined by their values on the standard orthogonal basis, extended by
  N(sum e_i lam_i) = max N(e_i) c(lam_i): (N2) holds when the values are N_c(e_i) on even and t N_c(e_i) on
  odd basis vectors with t = gamma^(1/2) or gamma^(-1/2), and fails when the ratio between the types lies
  outside the interval, or when the values are not constant on one type.
Part C (Proposition 4.6(c)). The map of Part B with t = 2 equals N_{c,2} on random vectors.
Part D (proof of Proposition 4.7). For every odd prime l <= 23 and all units u1, u2, u3 modulo l, the
  congruence u1 a^2 + u2 b^2 = -u3 has a solution modulo l with a or b nonzero.

Usage: python3 -I -B chain_law_gauges.py [--mutate]
With --mutate, t = gamma^(1/2) + 1, which lies outside the interval, joins the values of Part A that must
pass; the checks must then fail.
"""
import random
import sys
from fractions import Fraction as Fr

MUTATE = "--mutate" in sys.argv
random.seed(20261205)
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


def rand_vec(n, R=7):
    while True:
        v = [Fr(random.randint(-R, R), random.choice([1, 1, 1, 2, 3, 9])) for _ in range(n)]
        if any(v):
            return v


def orth_pair(ip, n):
    while True:
        u, w0 = rand_vec(n), rand_vec(n)
        t = ip(u, w0) / ip(u, u)
        w = [b - t * a for a, b in zip(u, w0)]
        if any(w):
            return u, w


def N_types(ip, sigma, t):
    """N_{c,t} for c = |.|_3^sigma (sigma even): |q(v)|^(sigma/2) on even v, t times that on odd v."""
    half = sigma // 2

    def N(v):
        if not any(v):
            return Fr(0)
        qv = ip(v, v)
        base = absl(qv) ** half
        return base if nu(qv) % 2 == 0 else t * base
    return N


def N_basis(weights, sigma):
    """The map determined by its values on the standard orthogonal basis, with scale |.|^sigma."""
    def N(v):
        return max(Fr(wt) * absl(x) ** sigma for wt, x in zip(weights, v))
    return N


def failures_N2(N, ip, n, trials=3000):
    bad = 0
    for _ in range(trials):
        u, w = orth_pair(ip, n)
        s = [a + b for a, b in zip(u, w)]
        if N(s) != max(N(u), N(w)):
            bad += 1
    return bad


for diag in ([1, 1, 3], [1, 1, 3, 3]):
    ip, n = form(diag), len(diag)
    odd_idx = [i for i, a in enumerate(diag) if nu(a) % 2 == 1]
    for sigma in (2, 4):
        g_half = Fr(ELL) ** (sigma // 2)          # gamma^(1/2) = 3^(sigma/2)
        print(f"form diag {diag}, scale |.|_3^{sigma}, gamma^(1/2) = {g_half}:")
        inside = [1 / g_half, Fr(1, 2), Fr(1), Fr(2), g_half] + ([g_half + 1] if MUTATE else [])
        for t in inside:
            bad = failures_N2(N_types(ip, sigma, t), ip, n)
            check(bad == 0, f"Part A: t = {t} should give a gauge ({bad} failures of (N2))")
        for t in (1 / (g_half + 1), g_half + 1):
            bad = failures_N2(N_types(ip, sigma, t), ip, n)
            check(bad > 0, f"Part A: t = {t} should violate (N2)")
        print(f"   Part A: (N2) for N_(c,t), t in {[str(t) for t in inside]}; fails for t = "
              f"{1 / (g_half + 1)} and {g_half + 1}")
        nc = [absl(a) ** (sigma // 2) for a in diag]

        def wts(h_even, h_odd_list):
            out, k = [], 0
            for i in range(n):
                if i in odd_idx:
                    out.append(h_odd_list[k] * nc[i])
                    k += 1
                else:
                    out.append(h_even[i] * nc[i])
            return out
        even_ones = {i: Fr(1) for i in range(n)}
        for hs, expect, why in (
            ([g_half] * len(odd_idx), True, "constant on types, ratio gamma^(1/2)"),
            ([1 / g_half] * len(odd_idx), True, "constant on types, ratio gamma^(-1/2)"),
            ([g_half + 1] * len(odd_idx), False, "constant on types, ratio outside the interval"),
        ):
            bad = failures_N2(N_basis(wts(even_ones, hs), sigma), ip, n)
            check((bad == 0) == expect, f"Part B: {why}: {bad} failures of (N2)")
        uneven = dict(even_ones)
        uneven[1] = Fr(1, 2)                      # e_1 and e_2 are both even
        bad = failures_N2(N_basis(wts(uneven, [Fr(1)] * len(odd_idx)), sigma), ip, n)
        check(bad > 0, "Part B: values not constant on the even type should violate (N2)")
        if len(odd_idx) >= 2:
            bad = failures_N2(N_basis(wts(even_ones, [Fr(1), Fr(2)]), sigma), ip, n)
            check(bad > 0, "Part B: values not constant on the odd type should violate (N2)")
        print("   Part B: basis values constant on types with ratio in the interval give gauges; "
              "other basis values do not")
        t = Fr(2)
        Nb, Nt = N_basis(wts(even_ones, [t] * len(odd_idx)), sigma), N_types(ip, sigma, t)
        same = all(Nb(v) == Nt(v) for v in (rand_vec(n) for _ in range(2000)))
        check(same, "Part C: the basis-defined map with t = 2 should equal N_(c,2)")
        print("   Part C: the basis-defined map with t = 2 equals N_(c,2) on 2000 random vectors")

primes = [p for p in range(3, 24) if all(p % d for d in range(2, p))]
for p in primes:
    for u1 in range(1, p):
        for u2 in range(1, p):
            for u3 in range(1, p):
                found = any((u1 * a * a + u2 * b * b + u3) % p == 0 and (a % p or b % p)
                            for a in range(p) for b in range(p))
                check(found, f"Part D: no solution for l = {p}, units {u1}, {u2}, {u3}")
print(f"Part D: u1 a^2 + u2 b^2 = -u3 is solvable modulo l with (a, b) != 0 for all units, l in {primes}")

print(f"{checks} checks, {fails} failures")
print("all checks passed" if fails == 0 else "CHECKS FAILED")
sys.exit(1 if fails else 0)
