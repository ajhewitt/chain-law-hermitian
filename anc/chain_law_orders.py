#!/usr/bin/env python3
"""Proposition 4.11 and the discussion after it: the t-adic order of magnitude of
the Born expression as a transition possibility, and the limit of the transition
probabilities of the specializations t -> s.

Exact checks over Q(t), with the t-adic order, on two diagonal forms:
    q1 = x^2 + y^2 + z^2      (every vector even)
    q2 = x^2 + y^2 + t z^2    (even and odd vectors)
For a line x = <u> and P in L(Q(t)^3) the Born expression is
    b(x,P) = q(u_P)/q(u),
an element of Q(t). The checks:

  sum         b(x,P) + b(x,P^perp) = 1                        (exact)
  unit        ord b(x,P) >= 0, so |b|_t <= 1
  T2'         min(ord b(x,P), ord b(x,P^perp)) = 0
  T1'         b(x,P) = 0 exactly when x is orthogonal to P
  chain       b(x,y) = b(x,P) b(x_P,y) for y <= P              (exact),
              hence ord b(x,y) = ord b(x,P) + ord b(x_P,y)
  max         b(x,P+Q) = b(x,P) + b(x,Q) for P orthogonal to Q (exact)
              and ord b(x,P+Q) = min(ord b(x,P), ord b(x,Q))
  pythagoras  ord q(u+w) = min(ord q(u), ord q(w)) for u orthogonal to w
  types       parity of ord q(v): q1 even only, q2 both
  gauges      N_th(v) = exp(-ord q(v) + th*eps(v)), eps = parity:
              T2' and values <= 1 hold for |th| <= 1 and fail for |th| = 3/2;
              chain law; log Pi(x,y) - log Pi(y,x) = 2 th (eps(y) - eps(x));
              products over cycles equal those of the reversed cycles
  limit       p_s = b(x,P)(s), s = 2^-k: p_s in [0,1], p_s(x,P) + p_s(x,P^perp) = 1,
              and ln p_s / ln s -> ord b(x,P), with error <= (|ln c0| + 1)/(k ln 2),
              c0 the ratio of the lowest coefficients
  negative    (a) q1 at the place t^2+1, whose residue field Q(i) makes q1 isotropic:
                  the size of b exceeds 1 for some pairs, so it is no possibility;
              (b) q2 specialized at s < 0 (indefinite form): p_s leaves [0,1]

Log possibilities are kept exactly as pairs (a, e) meaning -a + th*e.

Run:  python3 -I -B chain_law_orders.py [--seed N] [--samples N] [--mutate]
With --mutate the script breaks the projection in the chain check, the orthogonal
summand in the max check and the denominator in the T2' check; the run must then
report failures and exit with status 1.
"""
import math
import random
import sys
from fractions import Fraction

# ---------------------------------------------------------------- polynomials over Z
def pn(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)

def padd(p, q):
    n = max(len(p), len(q))
    return pn([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)])

def pneg(p):
    return tuple(-c for c in p)

def psub(p, q):
    return padd(p, pneg(q))

def pmul(p, q):
    if not p or not q:
        return ()
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                r[i + j] += a * b
    return pn(r)

def pconst(c):
    return pn([c])

T = (0, 1)

def pord(p):
    """t-adic order; None for the zero polynomial."""
    for i, c in enumerate(p):
        if c:
            return i
    return None

def plow(p):
    return p[pord(p)]

def peval(p, s):
    r = Fraction(0)
    for c in reversed(p):
        r = r * s + c
    return r

G2 = (1, 0, 1)  # t^2 + 1

def pdivmod_monic(p, g):
    p = list(p)
    dg = len(g) - 1
    if len(p) - 1 < dg:
        return (), pn(p)
    qt = [0] * (len(p) - dg)
    for i in range(len(p) - 1, dg - 1, -1):
        c = p[i]
        if c:
            qt[i - dg] = c
            for j in range(dg + 1):
                p[i - dg + j] -= c * g[j]
    return pn(qt), pn(p[:dg])

def pord_g(p, g=G2):
    """Order of p at the place of the monic irreducible g; None for p = 0."""
    if not p:
        return None
    k = 0
    while True:
        qt, r = pdivmod_monic(p, g)
        if r:
            return k
        p, k = qt, k + 1

INF = float("inf")

def rord(num, den, ordf=pord):
    if not num:
        return INF
    return ordf(num) - ordf(den)

# ---------------------------------------------------------------- the space
def vadd(u, w):
    return tuple(padd(a, b) for a, b in zip(u, w))

def vscale(c, u):
    return tuple(pmul(c, a) for a in u)

def bil(a, u, w):
    r = ()
    for ai, ui, wi in zip(a, u, w):
        r = padd(r, pmul(ai, pmul(ui, wi)))
    return r

def cross(u, w):
    return (psub(pmul(u[1], w[2]), pmul(u[2], w[1])),
            psub(pmul(u[2], w[0]), pmul(u[0], w[2])),
            psub(pmul(u[0], w[1]), pmul(u[1], w[0])))

def perp_of_plane(a, w1, w2):
    m = cross(w1, w2)
    return (pmul(m[0], pmul(a[1], a[2])), pmul(m[1], pmul(a[0], a[2])), pmul(m[2], pmul(a[0], a[1])))

def rand_poly(rng):
    p = pn([rng.randint(-3, 3) for _ in range(3)])
    e = rng.choice([0, 0, 0, 1, 2])
    return pn([0] * e + list(p)) if p else ()

def rand_vec(rng):
    while True:
        u = tuple(rand_poly(rng) for _ in range(3))
        if any(u):
            return u

def plane_data(a, u, w1, w2):
    """Numerator and denominator of b(x,P) for P = <w1,w2>, and an unnormalized u_P."""
    q11, q22, q12 = bil(a, w1, w1), bil(a, w2, w2), bil(a, w1, w2)
    detG = psub(pmul(q11, q22), pmul(q12, q12))
    c1, c2 = bil(a, u, w1), bil(a, u, w2)
    numP = padd(psub(pmul(q22, pmul(c1, c1)), pmul(pconst(2), pmul(q12, pmul(c1, c2)))), pmul(q11, pmul(c2, c2)))
    k1 = psub(pmul(q22, c1), pmul(q12, c2))
    k2 = psub(pmul(q11, c2), pmul(q12, c1))
    uP = vadd(vscale(k1, w1), vscale(k2, w2))
    return dict(q11=q11, q22=q22, q12=q12, detG=detG, c1=c1, c2=c2, numP=numP, uP=uP)

# ---------------------------------------------------------------- bookkeeping
class Tally:
    def __init__(self):
        self.n, self.f, self.ex = {}, {}, {}

    def check(self, name, ok, example=None):
        self.n[name] = self.n.get(name, 0) + 1
        if not ok:
            self.f[name] = self.f.get(name, 0) + 1
            if example is not None and name not in self.ex:
                self.ex[name] = example

    def count(self, name, k=1):
        self.n[name] = self.n.get(name, 0) + k

THETA_OK = [Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(1)]
THETA_BAD = [Fraction(-3, 2), Fraction(3, 2)]

def lp_le0(pair, th):
    a, e = pair
    return -a + th * e <= 0

def lp_val(pair, th):
    a, e = pair
    return -a + th * e

def eps(a, v):
    o = pord(bil(a, v, v))
    return o % 2

def run(seed, samples, mutate):
    rng = random.Random(seed)
    tally = Tally()
    forms = [("q1", (pconst(1), pconst(1), pconst(1))), ("q2", (pconst(1), pconst(1), T))]
    notes = []
    for fname, a in forms:
        parities = {0: 0, 1: 0}
        asym = {th: 0 for th in THETA_OK}
        bad_t2 = {th: 0 for th in THETA_BAD}
        limit_err = {k: 0.0 for k in (64, 128, 256)}
        points = []
        for _ in range(samples):
            u = rand_vec(rng)
            while True:
                w1, w2 = rand_vec(rng), rand_vec(rng)
                if any(cross(w1, w2)):
                    break
            qu = bil(a, u, u)
            for v in (u, w1, w2):
                parities[eps(a, v)] += 1
            d = plane_data(a, u, w1, w2)
            n = perp_of_plane(a, w1, w2)
            qn = bil(a, n, n)
            bun = bil(a, u, n)
            numPp = pmul(bun, bun)
            denP = pmul(d["detG"], qu)
            denPp = pmul(qu, qn)
            # sum
            lhs = padd(pmul(d["numP"], qn), pmul(numPp, d["detG"]))
            rhs = pmul(d["detG"], pmul(qu, qn))
            tally.check(fname + " sum", lhs == rhs, (u, w1, w2))
            # unit and T2'
            oP = rord(d["numP"], denP if not mutate else qu)
            oPp = rord(numPp, denPp)
            tally.check(fname + " unit", oP >= 0 and oPp >= 0, (u, w1, w2, oP, oPp))
            tally.check(fname + " T2'", min(oP, oPp) == 0, (u, w1, w2, oP, oPp))
            # T1'
            orth = not d["c1"] and not d["c2"]
            tally.check(fname + " T1'", (not d["numP"]) == orth and (not numPp) == (not bun), (u, w1, w2))
            # chain: y = <alpha w1 + beta w2> <= P
            while True:
                al, be = rand_poly(rng), rand_poly(rng)
                w = vadd(vscale(al, w1), vscale(be, w2))
                if any(w):
                    break
            if not orth:
                uP = d["uP"] if not mutate else vadd(d["uP"], w1)
                quP = bil(a, uP, uP)
                buw, buPw = bil(a, u, w), bil(a, uP, w)
                ok_proj = (quP == pmul(d["detG"], d["numP"])) and (buPw == pmul(d["detG"], buw))
                tally.check(fname + " projection", ok_proj, (u, w1, w2))
                ident = pmul(pmul(buw, buw), pmul(d["detG"], quP)) == pmul(d["numP"], pmul(buPw, buPw))
                tally.check(fname + " chain", ident, (u, w1, w2, w))
                qw = bil(a, w, w)
                o_xy = rord(pmul(buw, buw), pmul(qu, qw))
                o_xPy = rord(pmul(buPw, buPw), pmul(quP, qw))
                tally.check(fname + " chain ord", o_xy == oP + o_xPy, (u, w1, w2, w))
                # gauges N_th along the chain
                if o_xy != INF:
                    lp_xy = (o_xy, eps(a, w) - eps(a, u))
                    lp_xP = (oP, (pord(d["numP"]) - pord(d["detG"])) % 2 - eps(a, u))
                    lp_xPy = (o_xPy, eps(a, w) - eps(a, uP))
                    ok = (lp_xy[0] == lp_xP[0] + lp_xPy[0]) and (lp_xy[1] == lp_xP[1] + lp_xPy[1])
                    tally.check(fname + " gauge chain", ok, (u, w1, w2, w))
            # max law for an orthogonal sum P1 + Q1 = P
            q11, q12 = d["q11"], d["q12"]
            w2o = tuple(psub(pmul(q11, w2[i]), pmul(q12, w1[i])) for i in range(3))
            if mutate:
                w2o = w2
            c1 = d["c1"]
            b2 = bil(a, u, w2o)
            q2o = bil(a, w2o, w2o)
            lhs = pmul(d["numP"], pmul(q11, q2o))
            rhs = pmul(d["detG"], padd(pmul(pmul(c1, c1), q2o), pmul(pmul(b2, b2), q11)))
            tally.check(fname + " max sum", lhs == rhs, (u, w1, w2))
            o1 = rord(pmul(c1, c1), pmul(qu, q11))
            o2 = rord(pmul(b2, b2), pmul(qu, q2o))
            tally.check(fname + " max", oP == min(o1, o2), (u, w1, w2, oP, o1, o2))
            # pythagoras for |q|_t
            wo = tuple(psub(pmul(qu, w1[i]), pmul(bil(a, u, w1), u[i])) for i in range(3))
            if any(wo):
                tally.check(fname + " pythagoras", pord(bil(a, vadd(u, wo), vadd(u, wo))) == min(pord(qu), pord(bil(a, wo, wo))), (u, w1))
            # twisted gauges: T2' and values <= 1 for x and P, P^perp
            eu = eps(a, u)
            lpP = None if not d["numP"] else (oP, (pord(d["numP"]) - pord(d["detG"])) % 2 - eu)
            lpPp = None if not numPp else (oPp, (2 * pord(bun) - pord(qn)) % 2 - eu)
            for th in THETA_OK + THETA_BAD:
                vals = [lp_val(p, th) for p in (lpP, lpPp) if p is not None]
                ok = all(v <= 0 for v in vals) and max(vals) == 0
                if th in THETA_OK:
                    tally.check(fname + " gauge T2'", ok, (u, w1, w2, th))
                elif not ok:
                    bad_t2[th] += 1
            points.append(u)
            # limit of specializations
            if d["numP"]:
                c0 = Fraction(plow(d["numP"]), plow(denP))
                tally.check(fname + " c0>0", c0 > 0, (u, w1, w2))
                for k in (32, 64, 128, 256):
                    s = Fraction(1, 2 ** k)
                    num_s, den_s = peval(d["numP"], s), peval(denP, s)
                    nps, dps = peval(numPp, s), peval(denPp, s)
                    ok_den = den_s != 0 and dps != 0
                    tally.check(fname + " limit defined", ok_den, (u, w1, w2, k))
                    if not ok_den:
                        continue
                    ps, pps = num_s / den_s, nps / dps
                    tally.check(fname + " limit [0,1]", 0 <= ps <= 1 and 0 <= pps <= 1, (u, w1, w2, k))
                    tally.check(fname + " limit sum", ps + pps == 1, (u, w1, w2, k))
                    if ps > 0 and k in limit_err:
                        lnp = math.log(ps.numerator) - math.log(ps.denominator)
                        est = lnp / (-k * math.log(2))
                        err = abs(est - oP)
                        bound = (abs(math.log(c0.numerator) - math.log(c0.denominator)) + 1) / (k * math.log(2))
                        tally.check(fname + " limit rate", err <= bound, (u, w1, w2, k, est, oP))
                        limit_err[k] = max(limit_err[k], err * k)
            # specialization at s < 0
            if fname == "q2" and d["numP"]:
                s = Fraction(-1, 2 ** 8)
                num_s, den_s = peval(d["numP"], s), peval(denP, s)
                if den_s != 0:
                    ps = num_s / den_s
                    tally.count(fname + " s<0 pairs")
                    if not (0 <= ps <= 1):
                        tally.count(fname + " s<0 outside [0,1]")
        # point pairs: Pi_{N_th}(x,y) from the projection of x onto y, both ways
        def lp_pts(x, y):
            """(a, e) for log Pi(x,y) = -a + th*e, from u_y' = B(x,y) y."""
            bxy = bil(a, x, y)
            if not bxy:
                return None
            uy = vscale(bxy, y)
            quy = bil(a, uy, uy)
            qx, qy = bil(a, x, x), bil(a, y, y)
            # q(x_y) = q(uy) / q(y)^2
            return (pord(quy) - 2 * pord(qy) - pord(qx), pord(quy) % 2 - pord(qx) % 2)
        for i in range(len(points)):
            x, y = points[i], points[(i + 1) % len(points)]
            fxy, fyx = lp_pts(x, y), lp_pts(y, x)
            if fxy is None:
                continue
            ex_, ey_ = eps(a, x), eps(a, y)
            tally.check(fname + " pair symmetric part", fxy[0] == fyx[0], (x, y))
            for th in THETA_OK:
                d_ = lp_val(fxy, th) - lp_val(fyx, th)
                tally.check(fname + " pair asymmetry", d_ == 2 * th * (ey_ - ex_), (x, y, th))
                if d_ != 0:
                    asym[th] += 1
        for start in range(0, len(points) - 5, 5):
            cyc = points[start:start + 5] + [points[start]]
            fw, bw = [Fraction(0)] * len(THETA_OK), [Fraction(0)] * len(THETA_OK)
            okc = True
            for j in range(1, len(cyc)):
                fxy, fyx = lp_pts(cyc[j - 1], cyc[j]), lp_pts(cyc[j], cyc[j - 1])
                if fxy is None:
                    okc = False
                    break
                for ti, th in enumerate(THETA_OK):
                    fw[ti] += lp_val(fxy, th)
                    bw[ti] += lp_val(fyx, th)
            if okc:
                tally.check(fname + " cycles", fw == bw, cyc)
        notes.append((fname, parities, asym, bad_t2, limit_err))
    # explicit pair on q2, analog of Example 4.4
    a = (pconst(1), pconst(1), T)
    x, y = (pconst(1), (), pconst(1)), ((), (), pconst(1))
    o = 2 * pord(bil(a, x, y)) - pord(bil(a, x, x)) - pord(bil(a, y, y))
    example = {str(th): (str(lp_val((o, eps(a, y) - eps(a, x)), th)), str(lp_val((o, eps(a, x) - eps(a, y)), th))) for th in (Fraction(-1), Fraction(0), Fraction(1, 2), Fraction(1))}
    # negative control (a): q1 at the place t^2+1
    a1 = (pconst(1), pconst(1), pconst(1))
    neg_a = 0
    neg_n = 0
    for _ in range(samples):
        f, h = rand_poly(rng) or pconst(1), rand_poly(rng)
        u = (f, pmul(f, T), pmul(h, G2))
        e1 = (pconst(1), (), ())
        num = pmul(bil(a1, u, e1), bil(a1, u, e1))
        den = pmul(bil(a1, u, u), bil(a1, e1, e1))
        neg_n += 1
        if num and rord(num, den, pord_g) < 0:
            neg_a += 1
    xa, ea = (pconst(1), T, ()), (pconst(1), (), ())
    ex_a = rord(pmul(bil(a1, xa, ea), bil(a1, xa, ea)), pmul(bil(a1, xa, xa), bil(a1, ea, ea)), pord_g)
    return tally, notes, example, (neg_a, neg_n, ex_a)

def main():
    seed, samples, mutate = 20261210, 300, False
    args = sys.argv[1:]
    i = 0
    while i < len(args):
        if args[i] == "--seed":
            seed = int(args[i + 1]); i += 2
        elif args[i] == "--samples":
            samples = int(args[i + 1]); i += 2
        elif args[i] == "--mutate":
            mutate = True; i += 1
        else:
            sys.exit("unknown argument " + args[i])
    print("seed %d, %d samples per form%s" % (seed, samples, ", mutated" if mutate else ""))
    tally, notes, example, neg = run(seed, samples, mutate)
    print()
    print("%-26s %8s %8s" % ("check", "count", "failed"))
    for name in sorted(tally.n):
        if name.endswith("s<0 pairs") or name.endswith("outside [0,1]"):
            continue
        print("%-26s %8d %8d" % (name, tally.n[name], tally.f.get(name, 0)))
    print()
    for fname, parities, asym, bad_t2, limit_err in notes:
        print("%s: vectors even/odd = %d/%d" % (fname, parities[0], parities[1]))
        print("%s: asymmetric consecutive pairs by theta: %s" % (fname, ", ".join("%s:%d" % (th, asym[th]) for th in THETA_OK)))
        print("%s: samples violating T2' or values <= 1 at theta = -3/2, 3/2: %s" % (fname, ", ".join("%d" % bad_t2[th] for th in THETA_BAD)))
        print("%s: max over samples of k*|ln p_s/ln s - ord| at k = 64, 128, 256: %s" % (fname, ", ".join("%.3f" % limit_err[k] for k in (64, 128, 256))))
    n_s, n_out = tally.n.get("q2 s<0 pairs", 0), tally.n.get("q2 s<0 outside [0,1]", 0)
    print("q2 at s = -1/256: %d of %d specialized Born expressions lie outside [0,1]" % (n_out, n_s))
    print("q2, x = <(1,0,1)>, y = <e3>: (log Pi(x,y), log Pi(y,x)) by theta: %s" % example)
    neg_a, neg_n, ex_a = neg
    print("q1 at the place t^2+1: %d of %d constructed pairs have order < 0 (size > 1); x = <(1,t,0)>, P = <e1>: order %s" % (neg_a, neg_n, ex_a))
    controls_ok = (n_out > 0) and (neg_a > 0) and (ex_a < 0) and any(v > 0 for v in notes[1][3].values())
    failed = sum(tally.f.values())
    if tally.ex:
        print()
        for name, ex in sorted(tally.ex.items()):
            print("example failure, %s: %s" % (name, str(ex)[:300]))
    print()
    total = sum(v for k, v in tally.n.items() if not (k.endswith("s<0 pairs") or k.endswith("outside [0,1]")))
    print("negative controls: %s" % ("as expected" if controls_ok else "NOT as expected"))
    print("%d checks, %d failures" % (total, failed))
    ok = failed == 0 and controls_ok
    print("all checks passed" if ok else "CHECKS FAILED")
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
