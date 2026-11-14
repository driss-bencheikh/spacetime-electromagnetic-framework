#!/usr/bin/env python3
"""Exact certificate for Table 7.5 (tab:271) and Theorem 7.27 (thm:fullsecond): the one-loop second variation on all of the kernel space.

    python3 verification/ch07_mass_vacuum/a14_second_variation_certificates.py

v2_kernel_hessian.py reproduces Table 7.5 by floating-point diagonalisation. This script certifies it in exact arithmetic (review of
the prepared version 1.0.1, Chapter 7, presentation request on Table 7.5). Nothing below uses floating point except matrix products of
integer matrices whose exactness is asserted by an a-priori bound (|entries| times the inner dimension below 2^53).

a14-1  thm:kernelspace(i)   the 272 distinct compressions P_* B P_* of the blades gamma^0 e_I and gamma^1 gamma^2 gamma^3 e_I that are
                            antisymmetric and commute with the three involutions are signed-permutation matrices on V_*, mutually
                            orthogonal, and are kernels; the defining conditions have rank >= 1744 on the 2016 antisymmetric matrices
                            (rank modulo a prime of a row compression), so they span the kernel space, of dimension exactly 272.
a14-2  thm:kernelspace, sec:fullK  Phi_0 rebuilt exactly; the 21 Pati-Salam generators preserve the kernel space; at u_0 = Phi_0/|Phi_0|,
                            Q = 1/4 and T = 528 (E_x(u_0) = 2x - 99), u_0 is critical, and the sphere Hessians are symmetric rational matrices.
a14-3  thm:fullsecond(i)    H(x) = H_G + x H_F; H_F^2 = -8 H_F and ker H_F is exactly the space of kernels pairing nu_R with a fermion of the
                            block (dimension 32 on the kernel space, 31 on the tangent space): H_F = -8(1 - Pi_nu).
a14-4  thm:fullsecond(ii)   exact representation blocks of Table 7.5: H_G is diagonalisable with integer eigenvalues; the joint
                            eigenspaces of (H_G, H_F) give every row with a linear entry, with its multiplicity; on the complement, of
                            dimension 20, H(x) satisfies the quadratic identities of M_3 (dimension 12) and M_2 (dimension 8) for all x,
                            and the traces fix the multiplicities 6 + 6 and 4 + 4. So the spectrum of H(x)/2 is Table 7.5, exactly.
a14-5  tab:271 (components) each block lies in the Pati-Salam components stated in the table (exact Casimir eigenspaces).
a14-6  thm:fullsecond(iii)  hence H(x) >= 0 with kernel the nine Goldstone directions iff x < 27 (exact reading of the certified blocks).
Each check prints PASS/FAIL a14-<n>; exit status 0 iff all pass.
"""
import itertools
import sys
import time
from fractions import Fraction
from functools import reduce
from math import gcd, lcm

import numpy as np
import sympy as sp
from scipy import sparse
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ

NPASS, FAILS = [0], []
T0 = time.time()


def report(cid, ok, text):
    if ok:
        NPASS[0] += 1
        print(f"PASS a14-{cid}: {text}")
    else:
        FAILS.append(cid)
        print(f"FAIL a14-{cid}: {text}")
    sys.stdout.flush()


# ------------------------------------------------------------------ exact integer matrix products
def imul(a, b):
    """Exact product of integer matrices (int64 in, int64 out), via float64 BLAS under an a-priori exactness bound, else object."""
    a = np.asarray(a); b = np.asarray(b)
    if a.dtype != object and b.dtype != object:
        bound = int(np.abs(a).max(initial=0)) * int(np.abs(b).max(initial=0)) * a.shape[-1]
        if bound < 2 ** 53:
            return np.rint(a.astype(np.float64) @ b.astype(np.float64)).astype(np.int64)
    return (a.astype(object) @ b.astype(object))


class R:
    """A rational matrix as (integer numpy array, positive int denominator)."""

    def __init__(self, num, den=1):
        num = np.asarray(num)
        if num.dtype == object and num.size and max(abs(int(x)) for x in num.ravel()) < 2 ** 62:
            num = num.astype(np.int64)
        elif num.dtype != object:
            num = num.astype(np.int64)
        if num.dtype == object:
            g = reduce(gcd, (abs(int(x)) for x in num.ravel()), den)
        else:
            g = gcd(int(np.gcd.reduce(np.abs(num).ravel())) if num.size else 0, den)
        g = g or 1
        self.n = num // g
        self.d = den // g

    def __matmul__(self, o):
        return R(imul(self.n, o.n), self.d * o.d)

    def __add__(self, o):
        L = lcm(self.d, o.d)
        return R(self.n * (L // self.d) + o.n * (L // o.d), L)

    def __sub__(self, o):
        return self + R(-o.n, o.d)

    def scale(self, q):
        q = Fraction(q)
        return R(self.n * q.numerator, self.d * q.denominator)

    @property
    def T(self):
        return R(self.n.T, self.d)

    def iszero(self):
        return not np.any(self.n)

    def __eq__(self, o):
        return (self - o).iszero()


def dm(r):
    """DomainMatrix over ZZ of the numerator (row space and kernels do not depend on the denominator)."""
    return DomainMatrix([[ZZ(int(x)) for x in row] for row in r.n], r.n.shape, ZZ)


def nullspace(r):
    """Exact basis (columns, integer) of the right kernel of a rational matrix."""
    N = dm(r).to_field().nullspace().to_Matrix()                     # rows are kernel vectors
    if N.shape[0] == 0:
        return np.zeros((r.n.shape[1], 0), dtype=np.int64)
    rows = []
    for i in range(N.shape[0]):
        v = [Fraction(int(x.p), int(x.q)) for x in N.row(i)]
        L = reduce(lcm, (x.denominator for x in v), 1)
        rows.append([int(x * L) for x in v])
    return np.array(rows, dtype=object).T


def rank(r):
    return dm(r).to_field().rank()


# ------------------------------------------------------------------ the realisation of Appendix A as signed permutations
sx = np.array([[0, 1], [1, 0]]); sz = np.array([[1, 0], [0, -1]]); ep = np.array([[0, -1], [1, 0]]); I2 = np.eye(2, dtype=int)
kr = lambda *a: reduce(np.kron, a)
e = [None, kr(sx, I2, I2), kr(sz, sx, I2), kr(sz, sz, sx), kr(ep, I2, I2), kr(sz, ep, I2), kr(sz, sz, ep)]
I8 = np.eye(8, dtype=int)
om = reduce(np.matmul, e[1:])
Emat = [None] + [kr(*([om] * k + [e[a]] + [I8] * (2 - k))) for k in range(3) for a in range(1, 7)]


def sp_of(M):
    """Signed permutation (p, s) with (M v)[r] = s[r] v[p[r]]."""
    p = np.argmax(np.abs(M), axis=1)
    s = M[np.arange(M.shape[0]), p]
    assert np.all(np.abs(s) == 1) and np.count_nonzero(M) == M.shape[0]
    return p, s.astype(np.int64)


def sp_mul(A, B):                                                     # (A B) v = A (B v)
    pA, sA = A; pB, sB = B
    return pB[pA], sA * sB[pA]


def sp_mat(A):
    p, s = A
    M = np.zeros((len(p), len(p)), dtype=np.int64)
    M[np.arange(len(p)), p] = s
    return M


Esp = [None] + [sp_of(Emat[i]) for i in range(1, 19)]
ID = (np.arange(512), np.ones(512, dtype=np.int64))
blade = lambda S: reduce(sp_mul, [Esp[i] for i in S], ID)
interior = [1, 4, 5, 6]
internal = [i for i in range(1, 19) if i not in interior]
Widx, Cidx = [7, 13, 14, 15], [10, 11, 12, 16, 17, 18]
Jsp = blade(internal)
Gsp = sp_mul(Jsp, blade(interior))
neg = lambda A: (A[0], -A[1])
Xsp = sp_mul(Gsp, blade(Widx)); Zsp = neg(sp_mul(Jsp, blade(Cidx))); Usp = neg(sp_mul(Jsp, blade([2, 3])))
group = [ID, Xsp, Zsp, Usp, sp_mul(Xsp, Zsp), sp_mul(Xsp, Usp), sp_mul(Zsp, Usp), sp_mul(sp_mul(Xsp, Zsp), Usp)]
P8 = sum(sp_mat(g) for g in group)                                    # 8 P_*

# basis f_j = 8 P_* e_i of V_*, one per orbit of the group on coordinate lines
reps, seen = [], set()
for i in range(512):
    if i in seen:
        continue
    col = P8[:, i]
    if np.any(col):
        reps.append(i)
        seen.update(np.nonzero(col)[0].tolist())
F = P8[:, reps]                                                        # 512 x 64: every line has a stabiliser of order 2, so each column has
assert F.shape[1] == 64 and np.array_equal(imul(F.T, F), 16 * np.eye(64, dtype=np.int64))   # four entries +-2: F/4 is orthonormal, rational


def cp(M, den=1):
    """Compression to V_* in the orthonormal basis F/4: F^T M F / (16 den)."""
    return R(imul(imul(F.T, M), F), 16 * den)


def cp_sp(A):
    p, s = A
    return R(imul(F.T, s[:, None] * F[p, :]), 16)                      # F^T (A F) / 16


def commutes(A, B):
    AB, BA = sp_mul(A, B), sp_mul(B, A)
    return np.array_equal(AB[0], BA[0]) and np.array_equal(AB[1], BA[1])


# ------------------------------------------------------------------ a14-1: the kernel space from blades
t1 = time.time()
cands = []
for form in ([1], [4, 5, 6]):
    base = blade(form)
    for r in range(len(internal) + 1):
        for I in itertools.combinations(internal, r):
            Bsp = sp_mul(base, blade(I))
            sq = sp_mul(Bsp, Bsp)
            if not (np.array_equal(sq[0], ID[0]) and np.all(sq[1] == -1)):          # antisymmetric signed permutation <=> B^2 = -1
                continue
            if all(commutes(Bsp, g) for g in (Xsp, Zsp, Usp)):
                cands.append(Bsp)
comp = {}
for Bsp in cands:
    C = cp_sp(Bsp)
    if C.iszero():
        continue
    key = C.n.tobytes()
    keyn = (-C.n).tobytes()
    if key in comp or keyn in comp:
        continue
    comp[key] = C
Bk = list(comp.values())
nB = len(Bk)
Bn = np.array([b.n for b in Bk])                                       # nB x 64 x 64 integer
dens = {b.d for b in Bk}
rot = [cp_sp(sp_mul(Esp[a], Esp[b])) for a, b in ((4, 5), (5, 6), (6, 4))]
boo = [cp_sp(sp_mul(Esp[1], Esp[a])) for a in (4, 5, 6)]
signed_perm = dens == {1} and all(np.count_nonzero(m) == 64 and np.all(np.abs(m[m != 0]) == 1) for m in Bn)
Gram_B = imul(Bn.reshape(nB, -1), Bn.reshape(nB, -1).T)
orth = np.array_equal(Gram_B, 64 * np.eye(nB, dtype=np.int64))
is_kernel = all((b.T + b).iszero() and all((b @ m - m @ b).iszero() for m in rot) and all((b @ m + m @ b).iszero() for m in boo) for b in Bk)

# upper bound on the kernel dimension: rank of the defining conditions modulo p, after a row compression (rank can only drop)
p = 524287
pairs = list(itertools.combinations(range(64), 2))
# condition matrix A (24576 x 2016, entries in {0, +-1, +-2}): column k = vec of [E_k, m] (rotations) or {E_k, m} (boosts), E_k = E_ab - E_ba.
# Over Q, rank(A) = rank(A^T A); A^T A is an integer matrix, and its rank modulo p is a lower bound for its rank over Q.
rowsI, colsI, vals = [], [], []
for idx, m in enumerate(rot + boo):
    mm = m.n
    assert m.d == 1
    s_ = 1 if idx < 3 else -1
    for k, (a, b) in enumerate(pairs):
        Eab = np.zeros((64, 64), dtype=np.int64); Eab[a, b] = 1; Eab[b, a] = -1
        C = (Eab @ mm - s_ * (mm @ Eab)).ravel()
        nz = np.nonzero(C)[0]
        rowsI.extend((idx * 4096 + nz).tolist()); colsI.extend([k] * len(nz)); vals.extend(C[nz].tolist())
Asp = sparse.csc_matrix((np.array(vals, dtype=np.int64), (rowsI, colsI)), shape=(6 * 4096, len(pairs)))
RA = np.asarray((Asp.T @ Asp).todense(), dtype=np.int64) % p


def rank_mod_p(M, p):
    M = M.copy() % p
    r = 0
    nr, nc = M.shape
    for c in range(nc):
        piv = np.nonzero(M[r:, c])[0]
        if piv.size == 0:
            continue
        i = r + piv[0]
        M[[r, i]] = M[[i, r]]
        M[r] = M[r] * pow(int(M[r, c]), -1, p) % p
        nz = np.nonzero(M[:, c])[0]
        nz = nz[nz != r]
        if nz.size:
            M[nz] = (M[nz] - np.outer(M[nz, c], M[r])) % p
        r += 1
        if r == nr:
            break
    return r


rk = rank_mod_p(RA, p)
ok = signed_perm and orth and is_kernel and nB == 272 and rk == 2016 - 272 and len(cands) == 2176
report("1", ok, f"thm:kernelspace(i): {len(cands)} antisymmetric blades gamma^0 e_I, gamma^1 gamma^2 gamma^3 e_I commute with X, Z, U; their compressions "
       f"give {nB} distinct kernels (up to sign), each a signed-permutation matrix on V_*, Gram matrix 64 I; the defining conditions have rank "
       f">= {rk} on the 2016 antisymmetric 64x64 matrices (modulo p = {p}), so the kernel space has dimension exactly {nB} (exact; {time.time() - t1:.0f} s)")

# ------------------------------------------------------------------ generators, metric, Phi_0, all exact on V_*
t2 = time.time()
I512 = np.eye(512, dtype=np.int64)
M512 = lambda A: sp_mat(A)
chiW = M512(blade(Widx))
w4 = [M512(Esp[i]) for i in Widx]
tau4 = [-imul(w4[1], w4[2]), -imul(w4[2], w4[0]), -imul(w4[0], w4[1])]           # 2 tau_i
tL4 = [imul(I512 - chiW, t) for t in tau4]                                         # 4 t^L_i
tR4 = [imul(I512 + chiW, t) for t in tau4]                                         # 4 t^R_i
colour = [M512(sp_mul(Esp[i], Esp[j])) for i, j in itertools.combinations(Cidx, 2)]
gens512 = [(t, 4) for t in tL4 + tR4] + [(c, 1) for c in colour]                   # (numerator, denominator), 21 generators
Gmod = [[Fraction(int(np.trace(imul(a.T, b))), 512 * da * db) for (b, db) in gens512] for (a, da) in gens512]
tPS = [cp(t, d) for (t, d) in gens512]                                             # 21 rational 64 x 64
Jv, Gv = cp_sp(Jsp), cp_sp(Gsp)
HC = -(M512(sp_mul(Esp[10], Esp[16])) + M512(sp_mul(Esp[11], Esp[17])) + M512(sp_mul(Esp[12], Esp[18])))
Id64 = R(np.eye(64, dtype=np.int64))
TR3h = (Jv @ tPS[5]).scale(-1)                                                     # -J t^R_3 on the block
Pnu = (Id64 + Gv).scale(Fraction(1, 2)) @ ((TR3h @ TR3h).scale(2) + TR3h) @ (Id64 + Jv @ cp(HC)).scale(Fraction(1, 4))
Y = cp(imul(M512(Esp[1]), M512(blade([3, 9, 13, 14, 16, 17, 18]))))
Phi0 = Pnu @ Y @ Pnu
pnu_ok = (Pnu @ Pnu) == Pnu and Fraction(int(np.trace(Pnu.n)), Pnu.d) == 4 and (Phi0.T @ Phi0) == Pnu and (Phi0.T + Phi0).iszero()

# coordinates in the orthonormal basis b_i = B_i / 8 (Gram 64 I for B_i): c_i = <b_i, X> = tr(B_i^T X) / 8
Bflat = Bn.reshape(nB, -1)


def coords(X):
    return R(imul(Bflat, X.n.reshape(-1, 1)).reshape(-1), 8 * X.d)


def from_coords(c):
    return R(imul(c.n.reshape(1, -1), Bflat).reshape(64, 64), 8 * c.d)


c = coords(Phi0)
recon_ok = from_coords(c) == Phi0
r = Fraction(int(imul(c.n.reshape(1, -1), c.n.reshape(-1, 1))[0, 0]), c.d ** 2)    # |Phi_0|^2

# adjoint action on the kernel space: A[a][j, i] = <b_j, [t_a, b_i]> = <B_j, [t_a, B_i]> / 64
Bstack_r = Bn.transpose(1, 0, 2).reshape(64, nB * 64)                               # [B_1 | B_2 | ...] (64 x 64 nB)
Bstack_c = Bn.reshape(nB * 64, 64)                                                  # [B_1; B_2; ...]
A = []
pres_ok = True
for t in tPS:
    tB = imul(t.n, Bstack_r).reshape(64, nB, 64).transpose(1, 0, 2)                 # t B_i (times t.d)
    Bt = imul(Bstack_c, t.n).reshape(nB, 64, 64)                                    # B_i t (times t.d)
    Xc = (tB - Bt).reshape(nB, -1)
    Aa = R(imul(Bflat, Xc.T), 64 * t.d)                                             # column i: coordinates of [t, B_i] on the B_j
    A.append(Aa)
    pres_ok &= np.array_equal(imul(Aa.n.T, Bflat) * t.d, Xc * Aa.d)          # sum_j A_ji B_j = [t, B_i]: the space is preserved


# ------------------------------------------------------------------ Q, T, gradients and Hessians at c (unnormalised Phi_0)
def Rsum(lst):
    return reduce(lambda a, b: a + b, lst)


u = Phi0
U = u.T @ u
uT = u.T
XB = (R(imul(uT.n, Bstack_r).reshape(64, nB, 64).transpose(1, 0, 2).reshape(nB, -1), uT.d))
BTu = R(imul(Bn.transpose(0, 2, 1).reshape(nB * 64, 64), u.n).reshape(nB, -1), u.d)
Xv = (XB + BTu)                                                                     # rows: vec(u^T B_i + B_i^T u)  (= 8 vec X_i)
HQ1 = (Xv @ Xv.T).scale(Fraction(2, 64))                                            # 2 Xv Xv^T in the b basis
BU = R(imul(Bstack_c, U.n).reshape(nB, -1), U.d)                                    # rows vec(B_j U)
Mq = R(imul(Bflat, BU.n.T), BU.d).scale(Fraction(1, 64))                           # Mq[i, j] = tr(B_i^T B_j U)/64
HQ = HQ1 + (Mq + Mq.T).scale(2)
uU = u @ U
gQ = coords(uU).scale(4)
Qc = Fraction(int(np.sum(U.n.astype(object) * U.n.astype(object))), U.d ** 2)

Gm = sp.Matrix(21, 21, lambda i, j: sp.Rational(Gmod[i][j].numerator, Gmod[i][j].denominator))
Gi = Gm.inv()
Ginv = R(np.array([[int(Gi[i, j] * 2 ** 20) for j in range(21)] for i in range(21)], dtype=np.int64), 2 ** 20)
assert all(Gi[i, j] * 2 ** 20 == int(Gi[i, j] * 2 ** 20) for i in range(21) for j in range(21))
Zr = Rsum([R(np.eye(21, dtype=np.int64)[:, [a]], 1) @ (A[a] @ R(c.n.reshape(-1, 1), c.d)).T for a in range(21)])   # 21 x nB, rows A_a c
Kc = Zr @ Zr.T
N = Ginv @ Kc @ Ginv
NK = Ginv @ Kc @ Ginv @ Kc
Tc = Fraction(int(sum(NK.n[i, i] for i in range(21))), NK.d)
NZ = N @ Zr
gT = Rsum([(A[a].T @ R(NZ.n[a].reshape(-1, 1), NZ.d)) for a in range(21)]).scale(4)
gT = R(gT.n.reshape(-1), gT.d)
# dK[i][a, b] = sum_k Z[a, k] A[b][k, i] + (a <-> b);  H1[i, j] = 2 <G^-1 dK_i G^-1, dK_j>;  H2 = 4 sum_ab N_ab A_a^T A_b
ZA = [Zr @ A[b] for b in range(21)]                                                  # ZA[b][a, i] = sum_k Z[a,k] A[b][k,i]
L = reduce(lcm, (z.d for z in ZA))
dK = np.zeros((nB, 21, 21), dtype=object)
for b in range(21):
    dK[:, :, b] = (ZA[b].n * (L // ZA[b].d)).T
dK = dK + dK.transpose(0, 2, 1)                                                      # times 1/L
dKr = R(dK.reshape(nB, -1), L)
gdKg = np.einsum("ab,ibc,cd->iad", Ginv.n.astype(object), dK, Ginv.n.astype(object))
gdKg = R(gdKg.reshape(nB, -1), L * Ginv.d ** 2)
H1 = (gdKg @ dKr.T).scale(2)
H2 = Rsum([A[a].T @ Rsum([A[b].scale(Fraction(int(N.n[a, b]), N.d)) for b in range(21) if N.n[a, b]]) for a in range(21) if np.any(N.n[a])]).scale(4)
HT = H1 + H2

# sphere Hessian at c0 = c / sqrt r, extended by zero along c:  Ht(x) = P_T [Hfull(c) - (c.g(c)/r) I] P_T / r
cc = R(c.n.reshape(-1, 1), c.d)
IdK = R(np.eye(nB, dtype=np.int64))
PT = IdK - (cc @ cc.T).scale(Fraction(1, 1) / r)


def dot(a, b):
    return Fraction(int(np.dot(a.n.astype(object), b.n.astype(object))), a.d * b.d)


def Ht(xF, xG):
    """Hessian parts: E_x = 8x Q - (3/16) T; (xF, xG) = weights of the Q and T parts."""
    Hfull = HQ.scale(8 * xF) + HT.scale(-Fraction(3, 16) * xG)
    cg = 8 * xF * dot(c, gQ) - Fraction(3, 16) * xG * dot(c, gT)
    return (PT @ (Hfull - IdK.scale(cg / r)) @ PT).scale(Fraction(1, 1) / r)


HG = Ht(0, 1)
HF = Ht(1, 0)
# tangential gradients vanish: g - (c.g/r) c = 0 for both parts
tang = all(((R(gg.n.reshape(-1, 1), gg.d) - cc.scale(dot(c, gg) / r)).iszero()) for gg in (gQ, gT))
Q0, T0_ = Qc / r ** 2, Tc / r ** 2
ok = pnu_ok and recon_ok and pres_ok and Q0 == Fraction(1, 4) and T0_ == 528 and tang and HG == HG.T and HF == HF.T
report("2", ok, f"Phi_0 rebuilt exactly: P_nu idempotent of rank 4, Phi_0^T Phi_0 = P_nu, Phi_0 antisymmetric and in the span of the 272 kernels; the 21 "
       f"Pati-Salam generators preserve the kernel space; |Phi_0|^2 = {r}; at u_0 = Phi_0/|Phi_0|, Q = {Q0} and T = {T0_}, so E_x(u_0) = 2x - 99; u_0 is "
       "critical on the unit sphere for both parts of E_x; the sphere Hessians H_G (T part) and H_F (Q part, per unit x) are symmetric rational (exact)")


def mul(Mx, basis):
    """Rational matrix times an integer column basis."""
    return R(imul(Mx.n, basis), Mx.d)


def S(Mx, lam):
    return Mx - IdK.scale(lam)


t3 = time.time()
# a14-2: H_F = -8 (1 - Pi_nu)
Qn = Id64 - Pnu
Cnu = np.array([((Qn @ R(Bn[i]) @ Qn).n).ravel() for i in range(nB)], dtype=np.int64)   # rows, common denominator
Nnu = nullspace(R(imul(Cnu, Cnu.T)))                                                       # kernels pairing nu_R with a fermion
hf2 = (HF @ HF) == HF.scale(-8)
hfN = (mul(HF, Nnu)).iszero()
rkF = rank(HF)
cin = rank(R(np.hstack([Nnu, c.n.reshape(-1, 1).astype(object)]))) == Nnu.shape[1]
ok = hf2 and hfN and Nnu.shape[1] == 32 and rkF == 240 and cin
report("3", ok, f"thm:fullsecond(i): H(x) = H_G + x H_F with H_F^2 = -8 H_F, rank H_F = {rkF}, and ker H_F = the {Nnu.shape[1]}-dimensional space of kernels M "
       "with (1 - P_nu) M (1 - P_nu) = 0, which contains u_0; so H_F = -8(1 - Pi_nu), with Pi_nu of rank 32 on the kernel space and 31 on the "
       f"tangent space (exact; {time.time() - t3:.0f} s)")

# a14-3: exact blocks. Eigenvalues of H (= 2 m^2) at x = 0 and the expected joint dimensions (dim W, dim W cap ker H_F, dim W cap ker(H_F + 8))
t4 = time.time()
expect = {0: (10, 10, 0), 240: (14, 0, 14), 288: (18, 0, 18), 312: (30, 0, 30), 168: (6, 0, 0), 360: (60, 0, 54), 216: (6, 0, 6),
          348: (64, 0, 64), 324: (24, 0, 24), 228: (24, 12, 12), 276: (8, 0, 4), 372: (8, 0, 4)}
W, joint, got = {}, {}, {}
for lam in expect:
    W[lam] = nullspace(S(HG, lam))
    k0 = nullspace(mul(HF, W[lam])); k8 = nullspace(mul(S(HF, -8), W[lam]))
    joint[(lam, 0)] = imul(W[lam], k0) if k0.shape[1] else np.zeros((nB, 0), dtype=object)
    joint[(lam, -8)] = imul(W[lam], k8) if k8.shape[1] else np.zeros((nB, 0), dtype=object)
    got[lam] = (W[lam].shape[1], k0.shape[1], k8.shape[1])
diag_ok = sum(v[0] for v in got.values()) == nB and got == expect
Jb = np.hstack([v for v in joint.values() if v.shape[1]])
Cmp = nullspace(R(Jb.T))                                                              # orthogonal complement of the joint eigenspaces (dim 20)


def block(lo, hi):
    """Complement part inside W_lo + W_hi."""
    k = nullspace(mul(S(HG, lo) @ S(HG, hi), Cmp))
    return imul(Cmp, k)


U3, U2 = block(168, 360), block(276, 372)


def restrict(Mx, Ub):
    """Matrix of Mx on the invariant subspace spanned by the columns of Ub, and whether it is invariant."""
    G = sp.Matrix(imul(Ub.T, Ub).tolist())
    MU = mul(Mx, Ub)
    Cm = sp.Matrix(imul(Ub.T, MU.n).tolist()) / MU.d
    Rm = G.inv() * Cm
    inv = (sp.Matrix(np.asarray(Ub, dtype=object).tolist()) * Rm * MU.d - sp.Matrix(np.asarray(MU.n, dtype=object).tolist())).is_zero_matrix
    return Rm, inv


def quad_cert(Ub, s1, p0, p1, mult, trG, trF):
    """On span(Ub): H(x)^2 - 2 s(x) H(x) + 4 p(x) = 0 for all x, with s(x) = s1 - 4x and p(x) = p0 - p1 x, and trace 2 mult s(x)."""
    g, ig = restrict(HG, Ub); f, if_ = restrict(HF, Ub)
    n = Ub.shape[1]
    I = sp.eye(n)
    c0_ = g * g - 2 * s1 * g + 4 * p0 * I
    c1_ = g * f + f * g - 2 * s1 * f + 8 * g - 4 * p1 * I
    c2_ = f * f + 8 * f
    return ig and if_ and c0_.is_zero_matrix and c1_.is_zero_matrix and c2_.is_zero_matrix and g.trace() == trG and f.trace() == trF


# M_3 = [[84 - 2x, 2x], [2x, 180 - 2x]]: trace 264 - 4x, det 15120 - 528x; M_2 = [[138 - x, sqrt3 x], [sqrt3 x, 186 - 3x]]: trace 324 - 4x, det 25668 - 600x
m3 = U3.shape[1] == 12 and quad_cert(U3, 264, 15120, 528, 6, 6 * 2 * 264, 6 * 2 * -4)
m2 = U2.shape[1] == 8 and quad_cert(U2, 324, 25668, 600, 4, 4 * 2 * 324, 4 * 2 * -4)
ok = diag_ok and Cmp.shape[1] == 20 and m3 and m2
report("4", ok, f"thm:fullsecond(ii), tab:271 (exact blocks): H_G is diagonalisable with eigenvalues 2 x {{0, 120, 144, 156, 84, 180, 108, 174, 162, 114, 138, 186}} "
       f"and dimensions {[got[k][0] for k in expect]} (sum {sum(v[0] for v in got.values())}, u_0 included at 0); the joint eigenspaces with H_F give the "
       "linear rows 120-4x (14), 144-4x (18), 156-4x (30), 180-4x (54), 108-4x (6), 174-4x (64), 162-4x (24), 114-4x (12), 114 (12), 138-4x (4), "
       "186-4x (4) and the nine Goldstones; the 20-dimensional complement splits into invariant blocks of dimension 12 and 8 on which "
       "H(x)^2 - 2 tr(M) H(x) + 4 det(M) = 0 for all x, with traces 6 tr M_3 and 4 tr M_2: eigenvalues 2 x (eigenvalues of M_3), 6 each, and of M_2, "
       f"4 each (exact; {time.time() - t4:.0f} s)")

# a14-4: components (exact Casimir eigenspaces); labels (su4, su2_L, su2_R) as in v2-2
t5 = time.time()
C4 = Rsum([A[a] @ A[a] for a in range(6, 21)]); CL = Rsum([A[a] @ A[a] for a in range(3)]); CR = Rsum([A[a] @ A[a] for a in range(3, 6)])
labels = {"(10b,3,1)": (-36, -2, 0), "(10,1,3)": (-36, 0, -2), "(15,2,2)": (-32, Fraction(-3, 4), Fraction(-3, 4)), "2(6,1,1)": (-20, 0, 0),
          "(1,2,2)": (0, Fraction(-3, 4), Fraction(-3, 4))}


def comp_dims(Ub):
    out = {}
    for name, (a, b, cL) in labels.items():
        st = [mul(S(C4, a), Ub), mul(S(CL, b), Ub), mul(S(CR, cL), Ub)]
        Lc = reduce(lcm, (x.d for x in st))
        big = np.vstack([np.asarray(x.n, dtype=object) * (Lc // x.d) for x in st])
        k = nullspace(R(big))
        if k.shape[1]:
            out[name] = k.shape[1]
    return out


want4 = [((0, 0), {"(10,1,3)": 10}), ((240, -8), {"(10,1,3)": 14}), ((288, -8), {"(10,1,3)": 18}),
         ((312, -8), {"(10,1,3)": 12, "(10b,3,1)": 18}), ((360, -8), {"2(6,1,1)": 18, "(10b,3,1)": 36}), ((216, -8), {"(10b,3,1)": 6}),
         ((348, -8), {"(15,2,2)": 64}), ((324, -8), {"(15,2,2)": 24}), ((228, -8), {"(15,2,2)": 12}), ((228, 0), {"(15,2,2)": 12}),
         ((276, -8), {"(15,2,2)": 4}), ((372, -8), {"(1,2,2)": 4})]
cd = {key: comp_dims(joint[key]) for key, _ in want4}
cd3, cd2 = comp_dims(U3), comp_dims(U2)
ok = all(cd[key] == w for key, w in want4) and cd3 == {"(10,1,3)": 6, "2(6,1,1)": 6} and cd2 == {"(15,2,2)": 4, "(1,2,2)": 4}
report("5", ok, "tab:271, component column: the blocks lie in the stated Pati-Salam components (exact Casimir eigenspaces): 120-4x, 144-4x and the "
       "Goldstones in (10,1,3); 156-4x in (10,1,3) (12) and (10b,3,1) (18); 180-4x in 2(6,1,1) (18) and (10b,3,1) (36); 108-4x in (10b,3,1); "
       "174-4x, 162-4x, 114-4x, 114 and 138-4x in (15,2,2); 186-4x in (1,2,2); the M_3 block in (10,1,3) + (6,1,1) (6 + 6) and the M_2 block in "
       f"(15,2,2) + (1,2,2) (4 + 4) (exact; {time.time() - t5:.0f} s)")

# a14-5: positivity, read from the certified blocks (exact rational arithmetic on the table entries)
lin = [(120, 4), (144, 4), (156, 4), (180, 4), (108, 4), (174, 4), (162, 4), (114, 4), (114, 0), (138, 4), (186, 4)]
first = min(Fraction(a, s_) for a, s_ in lin if s_)                               # first zero of a linear row
m3_zero = Fraction(15120, 528); m2_zero = Fraction(25668, 600)                    # det M = 0 (trace > 0 there)
ok = first == 27 and m3_zero == Fraction(315, 11) and m3_zero > 27 and m2_zero > 27 and all(264 - 4 * z > 0 for z in (m3_zero,)) \
    and all(324 - 4 * z > 0 for z in (m2_zero,)) and got[0][1] == 10
report("6", ok, f"thm:fullsecond(iii): from the certified blocks, H(x) >= 0 with kernel the nine Goldstone directions (u_0 excluded) iff x < 27: the "
       f"first linear row to vanish is 108 - 4x at x = {first}; det M_3 = 15120 - 528x vanishes at x = {m3_zero} and det M_2 = 25668 - 600x at "
       f"x = {m2_zero}, both above 27 with positive trace there (exact)")

print(f"{NPASS[0]}/{NPASS[0] + len(FAILS)} checks passed ({time.time() - T0:.0f} s)")
sys.exit(0 if not FAILS else 1)
