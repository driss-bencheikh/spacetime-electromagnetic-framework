#!/usr/bin/env python3
"""rt7: exact checks behind the Chapter 4 remarks implied by the radial reading of Section 12.7.

    python3 verification/ch12_causality/rt7_chapter4_remarks.py

rt7-1..rt7-3  T = e1e2e3 commutes with the temporal rotations; for unit clocks n in V^+, J(n) := nT is the unit bivector of V^+ about n,
              commutes with n, squares to -1, and T = n J(n); J(e1) = e2e3 = J (Section 4.5.5, the rest flow).
rt7-4..rt7-6  the binding root G (e_i -> e_{i+3}, e_{i+3} -> -e_i) commutes with diag(A, B) in so(3) + so(3) iff A = B
              (Remark rem:G-not-isotropic).
Exact Fractions. One PASS/FAIL line per check; exit status 0 iff all pass.
"""
import sys
from fractions import Fraction as Fr
from radial_tower import e, Op, SP, comm, I  # noqa: F401

NPASS, FAILS = [0], []


def show(tag, ok):
    cid = f"rt7-{NPASS[0] + len(FAILS) + 1}"
    (NPASS.__setitem__(0, NPASS[0] + 1) if ok else FAILS.append(cid))
    print(("PASS " if ok else "FAIL ") + cid + ": " + tag.split("  ", 1)[-1])
    sys.stdout.flush()
def eq(a, b):
    return (Op.of(a) - Op.of(b)).is_zero()

E = [None] + [Op.of(e[a]) for a in range(1, 7)]
T = E[1] * E[2] * E[3]
rot = [E[2] * E[3], E[3] * E[1], E[1] * E[2]]
show("C4-R1a  T = e1e2e3 commutes with the three temporal rotations", all(comm(T, r).is_zero() for r in rot))
ok = True
for n in ((Fr(1), Fr(0), Fr(0)), (Fr(3, 5), Fr(4, 5), Fr(0)), (Fr(2, 7), Fr(3, 7), Fr(6, 7)), (Fr(-6, 7), Fr(2, 7), Fr(3, 7))):
    nh = E[1].scale(n[0]) + E[2].scale(n[1]) + E[3].scale(n[2])
    Jn = nh * T
    dual = rot[0].scale(n[0]) + rot[1].scale(n[1]) + rot[2].scale(n[2])
    ok &= eq(Jn, dual)                          # J(n) is the bivector dual to n in V+
    ok &= eq(Jn * Jn, I(8).scale(-1))          # J(n)^2 = -1
    ok &= comm(Jn, nh).is_zero()               # [J(n), n] = 0
    ok &= eq(nh * Jn, T)                       # T = n J(n)
    ok &= eq(nh * nh, I(8))
show("C4-R1b  for unit clocks n (four rational examples): J(n) = nT is the dual bivector, J(n)^2 = -1, [J(n), n] = 0, T = n J(n)", ok)
show("C4-R1c  at the clock e1: J(e1) = e2e3 = J of the manuscript", eq(E[1] * T, E[2] * E[3]))

# C4-R2: vector representation on R^6, basis e1..e6; G as a 6x6 matrix
def mat6(f):
    M = [[Fr(0)] * 6 for _ in range(6)]
    for j in range(6):
        col = f(j)
        for i, v in col.items(): M[i][j] = v
    return M
G = mat6(lambda j: {j + 3: Fr(1)} if j < 3 else {j - 3: Fr(-1)})
def gen(i, j):   # rotation generator in the (i, j) plane of a Euclidean triple (indices 0..5)
    return mat6(lambda c: {j: Fr(1)} if c == i else ({i: Fr(-1)} if c == j else {}))
def mm(A, B): return [[sum(A[i][k] * B[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
def sub(A, B): return [[A[i][j] - B[i][j] for j in range(6)] for i in range(6)]
def add(A, B): return [[A[i][j] + B[i][j] for j in range(6)] for i in range(6)]
Z = [[Fr(0)] * 6 for _ in range(6)]
tmp = [gen(0, 1), gen(1, 2), gen(2, 0)]          # temporal rotations
spa = [gen(3, 4), gen(4, 5), gen(5, 3)]          # spatial rotations
show("C4-R2a  no temporal rotation commutes with G", all(sub(mm(G, R), mm(R, G)) != Z for R in tmp))
show("C4-R2b  each diagonal rotation (temporal + matching spatial) commutes with G",
     all(sub(mm(G, add(R, S)), mm(add(R, S), G)) == Z for R, S in zip(tmp, spa)))
# general element a.tmp + b.spa: [G, .] = 0 iff a = b (linear algebra on 6 coefficients)
import itertools
okc = True
for a in itertools.product((-1, 0, 1), repeat=3):
    for b in itertools.product((-1, 0, 1), repeat=3):
        X = Z
        for k in range(3):
            X = add(X, [[a[k] * x for x in r] for r in tmp[k]])
            X = add(X, [[b[k] * x for x in r] for r in spa[k]])
        commutes = sub(mm(G, X), mm(X, G)) == Z
        okc &= (commutes == (a == b))
show("C4-R2c  diag(A, B) commutes with G exactly when A = B (all 729 sign patterns)", okc)
print(f"{NPASS[0]}/{NPASS[0] + len(FAILS)} checks passed")
sys.exit(0 if not FAILS else 1)
