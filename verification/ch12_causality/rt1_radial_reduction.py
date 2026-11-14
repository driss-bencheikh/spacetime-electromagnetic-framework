#!/usr/bin/env python3
"""rt1: the radial reduction of the temporal triple (Section 12.7, prop:radial-reduction, prop:radial-light-cone(i)).

    python3 verification/ch12_causality/rt1_radial_reduction.py

rt1-1  for n temporal directions and u = s^{-(n-1)/2} w(s): s^{(n-1)/2} Delta_t u - w'' = -(n-1)(n-3)/(4 s^2) w, zero exactly for n = 1, 3.
rt1-2  Darboux/Kirchhoff: the spherical mean M_|t|[f](x) of f = exp(-|x|^2) solves Delta_t u = Delta_x u, with M_0[f] = f, and
       w = s M_s[f] solves the 3+1 wave equation with w(0) = 0, w_s(0) = f.
Exact symbolic arithmetic (sympy). One PASS/FAIL line per check; exit status 0 iff all pass.
"""
import sys

import sympy as sp

NPASS, FAILS = [0], []


def report(cid, ok, text):
    (NPASS.__setitem__(0, NPASS[0] + 1) if ok else FAILS.append(cid))
    print(f"{'PASS' if ok else 'FAIL'} rt1-{cid}: {text}")
    sys.stdout.flush()


s, r, n = sp.symbols("s r n", positive=True)
t1, t2, t3, x1, x2, x3 = sp.symbols("t1 t2 t3 x1 x2 x3", real=True)
T, X = [t1, t2, t3], [x1, x2, x3]
lap = lambda f, V: sum(sp.diff(f, v, 2) for v in V)

w = sp.Function("w")(s)
u = s ** (-(n - 1) / 2) * w
rad = sp.diff(u, s, 2) + (n - 1) / s * sp.diff(u, s)
pot = sp.simplify((rad * s ** ((n - 1) / 2) - sp.diff(w, s, 2)) / w)
ok = sp.simplify(pot + (n - 1) * (n - 3) / (4 * s ** 2)) == 0 and pot.subs(n, 1) == 0 and pot.subs(n, 3) == 0 and pot.subs(n, 2) != 0
report("1", ok, f"prop:radial-reduction(i): s^((n-1)/2) Delta_n(s^(-(n-1)/2) w) - w'' = ({sp.factor(pot)}) w, which vanishes exactly for n = 1 and "
       "n = 3 (exact symbolic)")

ss = sp.sqrt(t1 ** 2 + t2 ** 2 + t3 ** 2); rr = sp.sqrt(x1 ** 2 + x2 ** 2 + x3 ** 2)
Mean = lambda S_, R_: sp.exp(-(R_ ** 2 + S_ ** 2)) * sp.sinh(2 * R_ * S_) / (2 * R_ * S_)   # mean of exp(-|y|^2) over |y - x| = S_
U = Mean(ss, rr)
res = sp.simplify(lap(U, T) - lap(U, X))
m0 = sp.simplify(sp.limit(Mean(s, r), s, 0) - sp.exp(-r ** 2))
W = s * Mean(s, r)
kg = sp.simplify(sp.diff(W, s, 2) - sp.diff(W, r, 2) - 2 / r * sp.diff(W, r))
w0 = sp.limit(W, s, 0); ws0 = sp.simplify(sp.limit(sp.diff(W, s), s, 0) - sp.exp(-r ** 2))
report("2", res == 0 and m0 == 0 and kg == 0 and w0 == 0 and ws0 == 0,
       "prop:radial-light-cone(i): the spherical mean of exp(-|x|^2) over |y - x| = |t| solves (Delta_t - Delta_x) u = 0, tends to f at t = 0, and "
       "w = s M_s solves w_ss = w_rr + 2 w_r / r with w(0) = 0 and w_s(0) = f (Darboux, Kirchhoff; exact symbolic)")

print(f"{NPASS[0]}/{NPASS[0] + len(FAILS)} checks passed")
sys.exit(0 if not FAILS else 1)
