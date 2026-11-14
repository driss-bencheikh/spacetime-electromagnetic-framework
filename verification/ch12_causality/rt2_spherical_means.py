#!/usr/bin/env python3
"""rt2: angular modes, Asgeirsson's mean-value equality and what the present determines (Section 12.7, prop:radial-light-cone, prop:radial-modes).

    python3 verification/ch12_causality/rt2_spherical_means.py

rt2-1  u = j_l(omega|t|) H_l(t)/|t|^l cos(k x1), omega^2 = k^2 + M^2, solves (Delta_t - Delta_x + M^2) u = 0 for harmonic H_l, l <= 4
       (exact derivatives, evaluated at random points with 40 digits; numerical).
rt2-2  Asgeirsson: the mean over |t - t0| = R at x0 equals the mean over |x - x0| = R at t0, for a sum of eight random null plane waves
       (quadrature on the sphere, numerical, tol 1e-12).
rt2-3  the same for the growing Cartesian mode exp(0.7 t1) cos(1.1 t2) cos(c x1), c^2 = 1.1^2 - 0.7^2 (numerical, tol 1e-12).
rt2-4  the same for a polynomial solution of degree four, which solves the equation exactly (numerical means, tol 1e-12).
rt2-5  controls: two functions that are not solutions, one of them the polynomial of the first draft (t1^2 x2 - x1^2 x2 + ..., for which
       (Delta_t - Delta_x) f = 4 x2), give different means (numerical, tol 1e-3).
rt2-6  u = cos(k.x) sin(q.t), |q| = |k|, solves the equation exactly and vanishes on the plane t = 0; the regular l-modes grow between
       two spheres while sup |j_l| <= 1 (numerical).
One PASS/FAIL line per check; exit status 0 iff all pass.
"""
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.special import spherical_jn

NPASS, FAILS = [0], []


def report(cid, ok, text):
    (NPASS.__setitem__(0, NPASS[0] + 1) if ok else FAILS.append(cid))
    print(f"{'PASS' if ok else 'FAIL'} rt2-{cid}: {text}")
    sys.stdout.flush()


rng = np.random.default_rng(7)
t1, t2, t3, x1, x2, x3, k, M = sp.symbols("t1 t2 t3 x1 x2 x3 k M", real=True)
T, X = [t1, t2, t3], [x1, x2, x3]; allv = T + X + [k, M]
lap = lambda f, V: sum(sp.diff(f, v, 2) for v in V)
ss = sp.sqrt(t1 ** 2 + t2 ** 2 + t3 ** 2); om = sp.sqrt(k ** 2 + M ** 2)
jl = lambda l, z: sp.expand_func(sp.jn(l, z))

harm = {0: [sp.Integer(1)], 1: [t1, t3], 2: [t1 * t2, 2 * t3 ** 2 - t1 ** 2 - t2 ** 2], 3: [t1 * t2 * t3, t3 * (2 * t3 ** 2 - 3 * t1 ** 2 - 3 * t2 ** 2)],
        4: [t1 * t2 * (t1 ** 2 - t2 ** 2)]}
worst_all, harmonic = 0, True
mp.mp.dps = 40
for l, hs in harm.items():
    for h in hs:
        harmonic &= sp.simplify(lap(h, T)) == 0
        u = jl(l, om * ss) * h / ss ** l * sp.cos(k * x1)
        e = lap(u, T) - lap(u, X) + M ** 2 * u
        fe = sp.lambdify(allv, e, "mpmath"); fu = sp.lambdify(allv, u, "mpmath")
        for _ in range(6):
            p = [mp.mpf(float(v)) for v in rng.uniform(0.3, 2.0, 8)]
            worst_all = max(worst_all, abs(fe(*p)) / abs(fu(*p)))
report("1", harmonic and worst_all < 1e-30, f"prop:radial-modes: j_l(omega|t|) H_l(t)/|t|^l cos(k x1), omega^2 = k^2 + M^2, solves the massive equation for the "
       f"eight harmonic polynomials of degree l <= 4; max |residual/u| = {mp.nstr(worst_all, 3)} at 48 random points, 40 digits (numerical, tol 1e-30)")


def sphere(nq=60):
    xs, ws = np.polynomial.legendre.leggauss(nq); ph = np.arange(2 * nq) * np.pi / nq
    c = np.repeat(xs, 2 * nq); p = np.tile(ph, nq); wq = np.repeat(ws, 2 * nq) / (4 * nq)
    st = np.sqrt(1 - c ** 2)
    return np.stack([st * np.cos(p), st * np.sin(p), c], 1), wq


dirs, wq = sphere()


def means(u):
    t0 = rng.normal(size=3); x0 = rng.normal(size=3); out = []
    for R in (0.4, 1.3, 2.7):
        a = np.sum(wq * u(t0 + R * dirs, np.tile(x0, (len(dirs), 1))))
        b = np.sum(wq * u(np.tile(t0, (len(dirs), 1)), x0 + R * dirs))
        out.append(abs(a - b))
    return max(out)


Q = rng.normal(size=(8, 3)); Kk = rng.normal(size=(8, 3)); Kk *= (np.linalg.norm(Q, axis=1) / np.linalg.norm(Kk, axis=1))[:, None]
ph = rng.uniform(0, 6, 8)
d = means(lambda t, x: np.sum(np.cos(t @ Q.T + x @ Kk.T + ph), 1))
report("2", d < 1e-12, f"prop:radial-light-cone(ii): Asgeirsson's equality of the future-sphere and past-sphere means for eight random null plane "
       f"waves at R = 0.4, 1.3, 2.7: max difference {d:.1e} (numerical quadrature, tol 1e-12)")
a_, b_ = 0.7, 1.1; c_ = np.sqrt(b_ * b_ - a_ * a_)
d = means(lambda t, x: np.exp(a_ * t[:, 0]) * np.cos(b_ * t[:, 1]) * np.cos(c_ * x[:, 0]))
report("3", d < 1e-12, f"prop:radial-light-cone(ii): the same for the growing Cartesian mode exp(0.7 t1) cos(1.1 t2) cos(c x1): max difference "
       f"{d:.1e} (numerical, tol 1e-12)")
poly = t1 ** 2 * x2 + x1 ** 2 * x2 + t1 * t2 * x3 + (t1 ** 2 + t2 ** 2 + t3 ** 2) ** 2 + (x1 ** 2 + x2 ** 2 + x3 ** 2) ** 2 \
    + sp.Rational(10, 3) * (t1 ** 2 + t2 ** 2 + t3 ** 2) * (x1 ** 2 + x2 ** 2 + x3 ** 2)
exact_sol = sp.expand(lap(poly, T) - lap(poly, X)) == 0
f = sp.lambdify([T, X], poly, "numpy")
d = means(lambda t, x: f(t.T, x.T))
report("4", exact_sol and d < 1e-12, f"prop:radial-light-cone(ii): a polynomial of degree four, an exact solution, has equal means: max difference "
       f"{d:.1e} (numerical, tol 1e-12)")
draft = t1 ** 2 * x2 - x1 ** 2 * x2 + t1 * t2 * x3 + (t1 ** 2 + t2 ** 2 + t3 ** 2) ** 2 + (x1 ** 2 + x2 ** 2 + x3 ** 2) ** 2 \
    + sp.Rational(10, 3) * (t1 ** 2 + t2 ** 2 + t3 ** 2) * (x1 ** 2 + x2 ** 2 + x3 ** 2)
defect = sp.expand(lap(draft, T) - lap(draft, X))
fd = sp.lambdify([T, X], draft, "numpy")
d1 = means(lambda t, x: np.cos(t[:, 0]) * np.cos(2 * x[:, 0]))
d2 = means(lambda t, x: fd(t.T, x.T))
report("5", defect == 4 * x2 and d1 > 1e-3 and d2 > 1e-3, f"controls: cos(t1) cos(2 x1) and the draft polynomial (defect (Delta_t - Delta_x) f = "
       f"{defect}) are not solutions and their means differ by up to {d1:.2f} and {d2:.2f} (numerical, tol 1e-3)")
q = sp.Matrix(sp.symbols("q1 q2 q3", real=True)); kv = sp.Matrix([q[1], q[2], q[0]])   # |q| = |k|
pw = sp.cos((kv.T * sp.Matrix(X))[0]) * sp.sin((q.T * sp.Matrix(T))[0])
pw_ok = sp.simplify(lap(pw, T) - lap(pw, X)) == 0 and pw.subs({t1: 0, t2: 0, t3: 0}) == 0
grow = [spherical_jn(l, 3.0) / spherical_jn(l, 1.0) for l in (0, 2, 5, 10, 20, 40)]
sup = [float(np.max(np.abs(spherical_jn(l, np.linspace(0, 200, 200001))))) for l in (0, 2, 5, 10, 20, 40)]
report("6", pw_ok and max(sup) <= 1 + 1e-12 and grow[-1] > 1e18, "prop:radial-modes(i),(ii): cos(k.x) sin(q.t) with |q| = |k| solves the equation "
       "exactly and vanishes on t = 0; between s = 1 and s = 3 the regular l-mode grows by " + ", ".join(f"{g:.3g}" for g in grow) + " for l = 0, 2, 5, "
       "10, 20, 40, while sup |j_l| = " + ", ".join(f"{v:.3f}" for v in sup) + " (numerical)")

print(f"{NPASS[0]}/{NPASS[0] + len(FAILS)} checks passed")
sys.exit(0 if not FAILS else 1)
