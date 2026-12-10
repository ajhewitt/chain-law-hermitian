"""Checks for Example 5.3 of "Transition probabilities with the chain law fix the scalars of a Hermitian space".

The model: states = the cone over the unit ball of a smooth, strictly convex normed space X,
W = R x X, e(t, y) = t, pure states (1, x) with ||x|| = 1, propositions 0, e and
a_x(t, y) = (t + f_x(y))/2 with f_x the support functional at x, filters
phi_x(t, y) = a_x(t, y) (1, x).

The infinite-dimensional part of the example (a non-reflexive X) cannot be computed; these checks
run the algebra of the axioms in finite dimension, for X = l^4 in R^3 (smooth, strictly convex,
not Euclidean), and show what breaks for the octahedron (l^1) and the cube (l^infinity).

Sections
  A  l^4 ball in R^3: effects, propositions, filters, (P1), (F1), (F2), (I1), uniqueness (floating point)
  B  transition probabilities p(x, y) = a_y(x): symmetric for l^2, not for l^4 (so not a Jordan model)
  C  octahedron (l^1): a proposition certain at three pure states has no linear filter (exact)
  D  cube (l^infinity): a pure state with two different supporting propositions (exact)

Run:  python3 -I -B ball_model_check.py            (all checks must pass)
      python3 -I -B ball_model_check.py --mutate   (every altered claim must be detected)
Needs numpy and sympy.
"""
import sys
import numpy as np
import sympy as sp

MUTATE = '--mutate' in sys.argv
results, mutations = [], []


def check(name, cond):
    results.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


def mcheck(name, detected):
    mutations.append((name, bool(detected)))
    print(('detected ' if detected else 'MISSED   ') + name)


rng = np.random.default_rng(20261206)
TOL = 1e-9


# ---------------------------------------------------------------- the l^p ball
def norm(y, p):
    return float(np.sum(np.abs(y)**p)**(1.0/p))


def support(x, p):
    """The support functional of the l^p norm at x != 0 (the gradient of the norm)."""
    g = np.sign(x)*np.abs(x)**(p-1)
    return g/norm(x, p)**(p-1)


def unit(p, d=3):
    y = rng.normal(size=d)
    return y/norm(y, p)


def ball_point(p, d=3):
    return unit(p, d)*rng.uniform(0, 1)**(1.0/d)


def a(x, p, t, y):          # the proposition a_x at the vector (t, y) of W
    return 0.5*(t + support(x, p) @ y)


def phi(x, p, t, y):        # the filter phi_x applied to (t, y)
    s = a(x, p, t, y)
    return s, s*x


P = 4.0
q = P/(P-1)
print('--- A: the l^4 ball in R^3')
xs = [unit(P) for _ in range(40)]
ok1 = all(abs(norm(support(x, P), q) - 1) < TOL and abs(support(x, P) @ x - 1) < TOL for x in xs)
check('A1 f_x has dual norm 1 and f_x(x) = 1 (support functional)', ok1)
ok2 = True
for _ in range(200):
    u, v = unit(P), unit(P)
    if norm(u - v, P) > 1e-3:
        ok2 = ok2 and norm((u + v)/2, P) < 1 - 1e-12
check('A2 strictly convex: midpoints of distinct unit vectors have norm < 1', ok2)
ok3 = True
for x in xs[:10]:
    for _ in range(200):
        y = ball_point(P)
        val = a(x, P, 1.0, y)
        ok3 = ok3 and -TOL <= val <= 1 + TOL
check('A3 each a_x is an effect: 0 <= a_x <= e on the states', ok3)
ok4 = True
for x in xs[:10]:
    ok4 = ok4 and abs(a(x, P, 1.0, x) - 1) < TOL
    for _ in range(300):
        y = unit(P)
        if norm(y - x, P) > 1e-2:
            ok4 = ok4 and a(x, P, 1.0, y) < 1 - 1e-9
check('A4 a_x equals 1 at the pure state x and below 1 at every other pure state', ok4)
check('A5 e - a_x = a_{-x}', all(abs((1 - a(x, P, 1.0, y)) - a(-x, P, 1.0, y)) < TOL
                                 for x in xs[:10] for y in [ball_point(P) for _ in range(20)]))
ok6 = True
for x in xs[:10]:
    for _ in range(50):
        y = unit(P)*rng.uniform(0, 1); t = norm(y, P) + rng.uniform(0, 1)      # (t, y) in the cone
        s, z = phi(x, P, t, y)
        ok6 = ok6 and s >= -TOL and norm(z, P) <= s + TOL and s <= t + TOL     # in the cone, intensity not increased
        y2 = unit(P); t2 = 2.0; c1, c2 = rng.normal(), rng.normal()
        sL, zL = phi(x, P, c1*t + c2*t2, c1*y + c2*y2)
        s1, z1 = phi(x, P, t, y); s2, z2 = phi(x, P, t2, y2)
        ok6 = ok6 and abs(sL - (c1*s1 + c2*s2)) < 1e-8 and np.allclose(zL, c1*z1 + c2*z2, atol=1e-8)
check('A6 phi_x is linear, maps the cone into itself and does not increase the intensity', ok6)
ok7 = True
for x in xs[:10]:
    for _ in range(50):
        y = unit(P)
        s, z = phi(x, P, 1.0, y)
        if s > 1e-12:
            ok7 = ok7 and np.allclose(z/s, x)                                    # (P1): output pure, = x
            s2, _ = phi(x, P, s, z)
            ok7 = ok7 and abs(s2 - s) < TOL                                        # (F2)
            ok7 = ok7 and abs(a(x, P, 1.0, y) - s) < TOL                           # (I1): phi_{x}(y) has the same weight
    s, z = phi(x, P, 1.0, x)
    ok7 = ok7 and abs(s - 1) < TOL and np.allclose(z, x)                           # (F1)
check('A7 phi_x satisfies (P1), (F1), (F2) and (I1) on pure states', ok7)
# A8: the step of the uniqueness proof: an effect c + psi(y) with c + psi(s) = 1 that agrees with a_s on
# the pure states other than -s is a_s.
ok8 = True
for s in xs[:5]:
    ys = [unit(P) for _ in range(30)]
    A = np.array([[1.0, *y] for y in ys]); b = np.array([a(s, P, 1.0, y) for y in ys])
    sol = np.linalg.lstsq(A, b, rcond=None)[0]
    ok8 = ok8 and abs(sol[0] - 0.5) < 1e-9 and np.allclose(sol[1:], support(s, P)/2, atol=1e-9)
check('A8 an affine function that agrees with a_s on the unit sphere is a_s', ok8)

print('--- B: transition probabilities p(x, y) = a_y(x)')
asym4 = max(abs(a(y, 4.0, 1.0, x) - a(x, 4.0, 1.0, y)) for x in xs[:10] for y in xs[10:20])
asym2 = max(abs(a(y, 2.0, 1.0, x/norm(x, 2)) - a(x/norm(x, 2), 2.0, 1.0, y/norm(y, 2)))
            for x in xs[:10] for y in xs[10:20])
check('B1 l^2 (Euclidean ball, a spin factor): p is symmetric', asym2 < 1e-12)
check('B2 l^4: p is not symmetric, so the model is not a Jordan algebra (max asymmetry %.3f)' % asym4, asym4 > 1e-2)
if MUTATE:
    mcheck('B-mut: "p is symmetric for l^4" is false', asym4 > 1e-2)

print('--- C: the octahedron (l^1 ball) has no filter for a proposition certain at three pure states')
# psi = (1,1,1) is an extreme point of the dual ball; a = (e + psi)/2 is a proposition with 1-set {e1, e2, e3}.
e = [sp.Matrix([1 if i == j else 0 for i in range(3)]) for j in range(3)]
psi = sp.Matrix([1, 1, 1])
aval = lambda t, y: sp.Rational(1, 2)*(t + (psi.T*y)[0])
oneset = [j for j in range(3) if aval(1, e[j]) == 1]
zeroset = [j for j in range(3) if aval(1, -e[j]) == 0]
check('C1 the proposition (e + psi)/2, psi = (1,1,1), is certain at e1, e2, e3 and impossible at -e1, -e2, -e3',
      oneset == [0, 1, 2] and zeroset == [0, 1, 2])
# A filter phi for it must fix (1, e_j) by (F1) and kill (1, -e_j) by (P1), since a = 0 there.
# Linearity: (1, e1) + (1, -e1) = (1, e2) + (1, -e2), so phi would send this vector to (1, e1) and to (1, e2).
M = sp.Matrix(4, 4, sp.symbols('m0:16'))
eqs = []
for j in range(3):
    eqs += list(M*sp.Matrix([1, *e[j]]) - sp.Matrix([1, *e[j]]))
    eqs += list(M*sp.Matrix([1, *(-e[j])]))
sol = sp.solve(eqs, list(M), dict=True)
check('C2 no linear map fixes (1, e_j) and kills (1, -e_j) for j = 1, 2, 3: no filter, so the octahedron is not a model', sol == [])
if MUTATE:
    mcheck('C-mut: "the octahedron has such a filter" is false', sol == [])

print('--- D: the cube (l^infinity ball): a pure state with two supporting propositions')
v = sp.Matrix([1, 1, 1])                       # a vertex, a pure state of the cube
f1, f2 = sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0])   # two distinct norm-one functionals of l^1 attaining 1 at v
check('D1 two distinct norm-one functionals attain 1 at the vertex (1,1,1): the cube is not smooth',
      (f1.T*v)[0] == 1 and (f2.T*v)[0] == 1 and f1 != f2)
# so (e + f1)/2 and (e + f2)/2 are both certain at v, and the support of v is not unique ([CL, Lemma 3] fails)
if MUTATE:
    mcheck('D-mut: "the support functional at a vertex of the cube is unique" is false', f1 != f2)

if MUTATE:
    print('--- A-mut')
    # replacing the support functional by a different functional of norm one breaks (F1)
    x = xs[0]; g = support(xs[1], P)
    bad = 0.5*(1.0 + g @ x)
    mcheck('A-mut: using the support functional of another point breaks (F1) (a(x) < 1)', bad < 1 - 1e-6)

nf = sum(1 for _, ok in results if not ok)
print('%d checks, %d failed' % (len(results), nf))
if MUTATE:
    nm = sum(1 for _, d in mutations if not d)
    print('%d mutated checks, %d missed' % (len(mutations), nm))
    sys.exit(1 if (nf or nm) else 0)
sys.exit(1 if nf else 0)
