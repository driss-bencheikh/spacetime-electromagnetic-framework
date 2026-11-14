#!/usr/bin/env python3
"""rt4: the principal null directions of a field strength and the reflection X -> -X (radial-time investigation, Section 12.7).

    python3 verification/ch12_causality/rt4_null_directions.py

rt4-1  for three random non-null fields (E, B), F^mu_nu (F_0i = E_i, F_jk = eps_ijk B_i) has exactly two real eigenvalues, +-eps_can with
       eps_can^2 = (|q| - Re q)/2, q = (B + iE).(B + iE), and their eigenvectors are null (numerical, tol 1e-10).
rt4-2  under X -> -X, that is F -> -F, the eigenvectors are unchanged and the eigenvalue of each null direction changes sign: computed from
       the eigen-decomposition of -F (numerical, tol 1e-10).
One PASS/FAIL line per check; exit status 0 iff all pass.
"""
import sys

import numpy as np

NPASS, FAILS = [0], []


def report(cid, ok, text):
    (NPASS.__setitem__(0, NPASS[0] + 1) if ok else FAILS.append(cid))
    print(f"{'PASS' if ok else 'FAIL'} rt4-{cid}: {text}")
    sys.stdout.flush()


rng = np.random.default_rng(11)
g = np.diag([1., -1, -1, -1])


def Fmixed(E, B):
    F = np.zeros((4, 4))
    for i in range(3):
        F[0, i + 1] = E[i]; F[i + 1, 0] = -E[i]
    F[1, 2] = B[2]; F[2, 1] = -B[2]; F[2, 3] = B[0]; F[3, 2] = -B[0]; F[3, 1] = B[1]; F[1, 3] = -B[1]
    return g @ F


ok1 = ok2 = True
for trial in range(3):
    E = rng.normal(size=3); B = rng.normal(size=3)
    q = (B + 1j * E) @ (B + 1j * E); eps = np.sqrt((abs(q) - q.real) / 2)
    Fm = Fmixed(E, B)
    w, v = np.linalg.eig(Fm)
    real = [i for i in range(4) if abs(w[i].imag) < 1e-10]
    ok1 &= len(real) == 2 and np.allclose(sorted(w[real].real), [-eps, eps], atol=1e-10)
    ks = [v[:, i].real / np.linalg.norm(v[:, i].real) for i in real]
    ok1 &= all(abs(k @ g @ k) < 1e-10 for k in ks)
    w2, v2 = np.linalg.eig(-Fm)
    for i, kvec in zip(real, ks):
        lam = w[i].real
        j = int(np.argmin([np.linalg.norm(np.cross(v2[1:, m].real, kvec[1:])) + abs(abs(v2[:, m].real @ kvec) - np.linalg.norm(v2[:, m].real))
                           if abs(w2[m].imag) < 1e-10 else 1e9 for m in range(4)]))
        ok2 &= abs(w2[j].real + lam) < 1e-10 and np.allclose((-Fm) @ kvec, -lam * kvec, atol=1e-10)
report("1", ok1, "for three random fields, F^mu_nu has exactly the real eigenvalues +-eps_can, eps_can^2 = (|q| - Re q)/2, with null eigenvectors "
       "(numerical, tol 1e-10)")
report("2", ok2, "under X -> -X (F -> -F) each null eigenvector is kept and its eigenvalue changes sign, read from the eigen-decomposition of -F "
       "(numerical, tol 1e-10)")
print(f"{NPASS[0]}/{NPASS[0] + len(FAILS)} checks passed")
sys.exit(0 if not FAILS else 1)
