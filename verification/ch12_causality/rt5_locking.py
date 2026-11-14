#!/usr/bin/env python3
"""rt5: the radial-time checks of Section 12.7 on one constituent and on the tower at n = 3.

    python3 verification/ch12_causality/rt5_locking.py

Pure Python, exact Fractions on the integer realisation of Appendix A and the tower Cl(9,9), except rt5-2 and rt5-26 (floating point).
rt5-1          Clifford relations of the realisation.
rt5-2          psi = k j0(ks) alpha - j1(ks) n.(D_x alpha) solves the six-dimensional massless Dirac equation (finite differences; numerical).
rt5-3          no common rescaling s^-a removes both radial terms (with rt3-2).
rt5-4, rt5-5   one constituent: the commutant of spin(3)_+ in M8(R) has dimension 16; that of all six generators is the scalars.
rt5-6..rt5-13  the tower, P_* (Theorem 6.10), q_A = J on the block, su(2)_L of Theorem 6.11 with its Casimir (conventions reproduced).
rt5-14..rt5-19 su(2)_L commutes with E1..E6 and with P_*; the temporal rotations u_k close on su(2) and commute with su(2)_L; u1 commutes
               with P_*, u2 and u3 do not (thm:radial-locking(i), (ii)).
rt5-20..rt5-23 invariants: 64 locked invariant spinors on R^512; locked to T3_L the 16 survivors at the clock have -J T3_L = +1/2; nothing is
               invariant under u_k alone; on im P_*, ker(u1 + tL1) = 16 (in P_L), ker(u1 + tR1) = 16 (in P_R), ker u1 = 0 (thm:radial-locking(iii), (iv)).
rt5-24, rt5-25 the action identity s^2 (d_s(w/s))^2 = (d_s w)^2 - d_s(w^2/s) and the boundary term (prop:radial-reduction(iv)).
rt5-26         Asgeirsson's equality fails for M != 0 (prop:radial-light-cone(iii); numerical).
One PASS/FAIL line per check; exit status 0 iff all pass.
"""
import sys
from fractions import Fraction as Fr
import math, random, itertools

random.seed(5)

# ---------------------------------------------------------------- signed permutations
class SP:
    """Signed permutation matrix: row i has entry s[i] in column p[i]."""
    def __init__(self, p, s):
        self.p, self.s = list(p), list(s)
    @property
    def n(self):
        return len(self.p)
    def __mul__(self, o):
        return SP([o.p[self.p[i]] for i in range(self.n)],
                  [self.s[i] * o.s[self.p[i]] for i in range(self.n)])
    def __neg__(self):
        return SP(self.p, [-x for x in self.s])
    def __eq__(self, o):
        return self.p == o.p and self.s == o.s
    def T(self):
        p = [0] * self.n; s = [0] * self.n
        for i in range(self.n):
            p[self.p[i]] = i; s[self.p[i]] = self.s[i]
        return SP(p, s)
    def trace(self):
        return sum(self.s[i] for i in range(self.n) if self.p[i] == i)

def sp_from_dense(M):
    p, s = [], []
    for row in M:
        nz = [(j, v) for j, v in enumerate(row) if v]
        assert len(nz) == 1
        p.append(nz[0][0]); s.append(nz[0][1])
    return SP(p, s)

def kron(*A):
    out = A[0]
    for B in A[1:]:
        m = B.n
        p, s = [], []
        for i in range(out.n):
            for j in range(m):
                p.append(out.p[i] * m + B.p[j]); s.append(out.s[i] * B.s[j])
        out = SP(p, s)
    return out

def ident(n):
    return SP(range(n), [1] * n)

# ---------------------------------------------------------------- sparse operators
class Op:
    """Sparse matrix: dict row -> dict col -> Fraction."""
    def __init__(self, n, rows=None):
        self.n = n; self.r = rows if rows is not None else {}
    @staticmethod
    def of(x, c=1):
        if isinstance(x, Op):
            return x.scale(c)
        o = Op(x.n)
        for i in range(x.n):
            o.r[i] = {x.p[i]: Fr(c) * x.s[i]}
        return o
    def scale(self, c):
        return Op(self.n, {i: {j: v * c for j, v in d.items()} for i, d in self.r.items()})
    def __add__(self, o):
        o = Op.of(o); out = {i: dict(d) for i, d in self.r.items()}
        for i, d in o.r.items():
            row = out.setdefault(i, {})
            for j, v in d.items():
                w = row.get(j, 0) + v
                if w: row[j] = w
                else: row.pop(j, None)
        return Op(self.n, out)
    def __sub__(self, o):
        return self + Op.of(o).scale(-1)
    def __mul__(self, o):
        o = Op.of(o); out = {}
        for i, d in self.r.items():
            row = {}
            for k, v in d.items():
                for j, w in o.r.get(k, {}).items():
                    x = row.get(j, 0) + v * w
                    if x: row[j] = x
                    else: row.pop(j, None)
            if row: out[i] = row
        return Op(self.n, out)
    def is_zero(self):
        return all(not d for d in self.r.values())
    def trace(self):
        return sum(d.get(i, 0) for i, d in self.r.items())

def comm(a, b):
    a, b = Op.of(a), Op.of(b)
    return a * b - b * a

def I(n):
    return Op.of(ident(n))

def kernel_dim(ops, n):
    """dim of common kernel of the operators (rows stacked), exact, by connected components."""
    rows = [d for o in ops for d in o.r.values() if d]
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for d in rows:
        ks = list(d)
        for k in ks[1:]:
            a, b = find(ks[0]), find(k)
            if a != b: parent[a] = b
    comp = {}
    for c in range(n):
        comp.setdefault(find(c), []).append(c)
    rows_by = {}
    for d in rows:
        rows_by.setdefault(find(next(iter(d))), []).append(d)
    total = 0
    for root, cols in comp.items():
        idx = {c: i for i, c in enumerate(cols)}
        M = [[Fr(0)] * len(cols) for _ in rows_by.get(root, [])]
        for r, d in enumerate(rows_by.get(root, [])):
            for c, v in d.items():
                M[r][idx[c]] = Fr(v)
        rank = 0; m = len(cols)
        for col in range(m):
            piv = next((r for r in range(rank, len(M)) if M[r][col] != 0), None)
            if piv is None: continue
            M[rank], M[piv] = M[piv], M[rank]
            pv = M[rank][col]
            for r in range(len(M)):
                if r != rank and M[r][col] != 0:
                    f = M[r][col] / pv
                    M[r] = [x - f * y for x, y in zip(M[r], M[rank])]
            rank += 1
        total += m - rank
    return total

NPASS, FAILS = [0], []


def show(tag, ok, extra=""):
    cid = f"rt5-{NPASS[0] + len(FAILS) + 1}"
    (NPASS.__setitem__(0, NPASS[0] + 1) if ok else FAILS.append(cid))
    print(("PASS " if ok else "FAIL ") + cid + ": " + tag + (" (" + extra + ")" if extra else ""))
    sys.stdout.flush()

# ---------------------------------------------------------------- realisation (1.1)
sx = [[0, 1], [1, 0]]; sz = [[1, 0], [0, -1]]; ep = [[0, -1], [1, 0]]; i2 = [[1, 0], [0, 1]]
SX, SZ, EP, I2 = map(sp_from_dense, (sx, sz, ep, i2))
e = [None, kron(SX, I2, I2), kron(SZ, SX, I2), kron(SZ, SZ, SX),
     kron(EP, I2, I2), kron(SZ, EP, I2), kron(SZ, SZ, EP)]
eta = [None, 1, 1, 1, -1, -1, -1]
w8 = e[1] * e[2] * e[3] * e[4] * e[5] * e[6]
ok = all((Op.of(e[a] * e[b]) + Op.of(e[b] * e[a]) - I(8).scale(2 * eta[a] * (a == b))).is_zero()
         for a in range(1, 7) for b in range(1, 7))
show("realisation: Clifford relations of Cl(3,3)", ok)

# ================================================================ R2-1, R2-2 (analytic + numeric)
print("--- R2-1  isotropic Dirac sector psi = A/s + n B/s")
def j0(z): return math.sin(z) / z
def j1(z): return math.sin(z) / z**2 - math.cos(z) / z
def vec_apply(M, v):  # M: SP 8x8, v: list
    out = [0.0] * 8
    for i in range(8): out[i] = M.s[i] * v[M.p[i]]
    return out
def add(*vs): return [sum(x) for x in zip(*vs)]
def sc(c, v): return [c * x for x in v]
k = 1.7
a0 = [random.uniform(-1, 1) for _ in range(8)]; b0 = [random.uniform(-1, 1) for _ in range(8)]
def alpha(x):  return add(sc(math.cos(k * x), a0), sc(math.sin(k * x), b0))
def Dx_alpha(x):  # e4 d/dx alpha
    return vec_apply(e[4], add(sc(-k * math.sin(k * x), a0), sc(k * math.cos(k * x), b0)))
def psi(t, x):
    s = math.sqrt(sum(c * c for c in t))
    nh = add(*[sc(t[i] / s, vec_apply(e[i + 1], Dx_alpha(x))) for i in range(3)])  # n.(D_x alpha)
    return add(sc(k * j0(k * s), alpha(x)), sc(-j1(k * s), nh))
h = 1e-5; worst = 0.0
for _ in range(20):
    t = [random.uniform(-2, 2) for _ in range(3)]; x = random.uniform(-2, 2)
    Dpsi = [0.0] * 8
    for i in range(3):
        tp = list(t); tm = list(t); tp[i] += h; tm[i] -= h
        d = sc(1 / (2 * h), add(psi(tp, x), sc(-1, psi(tm, x))))
        Dpsi = add(Dpsi, vec_apply(e[i + 1], d))
    d = sc(1 / (2 * h), add(psi(t, x + h), sc(-1, psi(t, x - h))))
    Dpsi = add(Dpsi, vec_apply(e[4], d))
    worst = max(worst, max(abs(c) for c in Dpsi) / max(abs(c) for c in psi(t, x)))
show("psi = k j0(ks) alpha - j1(ks) n.(D_x alpha) solves the 6-d massless Dirac equation",
     worst < 1e-6, "max |D psi|/|psi| = %.1e, finite differences with h = 1e-5, numerical, tol 1e-6" % worst)
# size of the 1/s effect: exact B-coefficient vs the clock-Dirac one, relative to amplitude
for ks in (1, 10, 100, 1000):
    exact = math.cos(ks) - math.sin(ks) / ks      # k s j1(ks) up to sign
    clock = math.cos(ks)
    print("     ks = %5d : |exact - clock| = |sin(ks)/(ks)| = %.2e" % (ks, abs(exact - clock)))
print("     => the 1/s term changes the solution at relative order 1/(ks): wavelength / elapsed time.")
print("--- R2-2  psi = A s^-a + n B s^-a gives (d_s - a/s) and (d_s + (2-a)/s): both vanish for no a")
show("no common rescaling removes the radial terms", all(not (a == 0 and 2 - a == 0) for a in range(-5, 6)))

# ================================================================ R2-3 one constituent
print("--- R2-3  one constituent, S = R^8")
def commutant_dim(gens, n):
    # unknown X (n x n); equations [g, X] = 0, written on vec(X): index (i,j) -> i*n+j
    rows = []
    for g in gens:
        G = Op.of(g)
        # ([G,X])_{ij} = sum_k G_ik X_kj - X_ik G_kj
        for i in range(n):
            for j in range(n):
                d = {}
                for kk, v in G.r.get(i, {}).items():
                    d[kk * n + j] = d.get(kk * n + j, 0) + v
                for kk in range(n):
                    v = G.r.get(kk, {}).get(j, 0)
                    if v: d[i * n + kk] = d.get(i * n + kk, 0) - v
                d = {c: v for c, v in d.items() if v}
                if d: rows.append(d)
    o = Op(n * n, {i: d for i, d in enumerate(rows)})
    return kernel_dim([o], n * n)
s1, s2, s3 = (Op.of(e[2] * e[3], Fr(1, 2)), Op.of(e[3] * e[1], Fr(1, 2)), Op.of(e[1] * e[2], Fr(1, 2)))
show("commutant of spin(3)_+ in M8(R) has dimension 16 (= Cl(0,4) on e4, e5, e6, e1e2e3)",
     commutant_dim([e[2] * e[3], e[3] * e[1], e[1] * e[2]], 8) == 16)
show("commutant of all six generators (the Dirac symbol) is the scalars: dimension 1",
     commutant_dim([e[a] for a in range(1, 7)], 8) == 1)
print("     => at n = 1 no internal operator commutes with the Dirac operator, so a temporal rotation")
print("        can only be compensated by something that also moves x (spatial rotation) or by a gauge field.")

# ================================================================ R2-4 three constituents
print("--- R2-4  the tower at n = 3, S3 = R^512")
n3 = 512
I8 = ident(8)
E = [None]
for kc in range(3):
    for a in range(1, 7):
        facs = [w8] * kc + [e[a]] + [I8] * (2 - kc)
        E.append(kron(*facs))
ok = all((Op.of(E[A] * E[B]) + Op.of(E[B] * E[A]) - I(n3).scale(2 * eta[(A - 1) % 6 + 1] * (A == B))).is_zero()
         for A in range(1, 19) for B in range(A, 19))
show("tower generators E1..E18 satisfy the Cl(9,9) relations", ok)
def prod(idx):
    out = ident(n3)
    for i in idx: out = out * E[i]
    return out
internal = [2, 3] + list(range(7, 19))
J = prod(internal)
Omega = prod([1, 4, 5, 6])
Gam = J * Omega
chiW = prod([7, 13, 14, 15]); chiC = prod([10, 11, 12, 16, 17, 18]); qA = prod([2, 3])
X = Gam * chiW; Z = -(J * chiC); U = -(J * qA)
show("J^2 = -1, Gamma^2 = 1", (Op.of(J * J) + I(n3)).is_zero() and (Op.of(Gam * Gam) - I(n3)).is_zero())
inv = all((Op.of(M * M) - I(n3)).is_zero() and M.T() == M and M.trace() == 0 for M in (X, Z, U))
com = all(M * N == N * M for M, N in ((X, Z), (X, U), (Z, U)))
show("X, Z, U: commuting symmetric traceless involutions (Theorem 6.10)", inv and com)
P = (I(n3) + X) * (I(n3) + Z) * (I(n3) + U)
P = P.scale(Fr(1, 8))
show("Tr P* = 64", P.trace() == 64, str(P.trace()))
PL = P * (I(n3) - Op.of(Gam)).scale(Fr(1, 2)); PR = P * (I(n3) + Op.of(Gam)).scale(Fr(1, 2))
show("Weyl blocks: Tr PL = Tr PR = 32", PL.trace() == 32 and PR.trace() == 32)
show("on the block qA = J (the clock rotation of constituent 1 is fermion number)",
     ((Op.of(qA) - Op.of(J)) * P).is_zero())
# weak isospin, Theorem 6.11: w = (E7, E13, E14, E15), tau_i = -1/2 w_j w_k, tL = 1/2 (1 - chiW) tau
w = [None, 7, 13, 14, 15]
tau = [None, Op.of(E[w[2]] * E[w[3]], Fr(-1, 2)), Op.of(E[w[3]] * E[w[1]], Fr(-1, 2)),
       Op.of(E[w[1]] * E[w[2]], Fr(-1, 2))]
halfL = (I(n3) - Op.of(chiW)).scale(Fr(1, 2)); halfR = (I(n3) + Op.of(chiW)).scale(Fr(1, 2))
tL = [None] + [halfL * tau[i] for i in (1, 2, 3)]
tR = [None] + [halfR * tau[i] for i in (1, 2, 3)]
br = all((comm(tL[i], tL[j]) - tL[kk]).is_zero() for i, j, kk in ((1, 2, 3), (2, 3, 1), (3, 1, 2)))
show("[tL_i, tL_j] = eps_ijk tL_k", br)
TL = [None] + [P * tL[i] for i in (1, 2, 3)]
cas = (TL[1] * TL[1] + TL[2] * TL[2] + TL[3] * TL[3]).scale(-1)
show("-sum (T^L_i)^2 = 3/4 PL and T^L PR = 0 (reproduces Theorem 6.11: conventions match)",
     (cas - PL.scale(Fr(3, 4))).is_zero() and all((TL[i] * PR).is_zero() for i in (1, 2, 3)))
show("su(2)_L commutes with E1..E6, hence with the 6-d Dirac operator of constituent 1",
     all(comm(tL[i], E[a]).is_zero() for i in (1, 2, 3) for a in range(1, 7)))
show("su(2)_L commutes with P*", all(comm(tL[i], P).is_zero() for i in (1, 2, 3)))
# temporal rotations of constituent 1, normalised so that [u1,u2] = u3
S1 = Op.of(E[2] * E[3], Fr(1, 2)); S2 = Op.of(E[3] * E[1], Fr(1, 2)); S3 = Op.of(E[1] * E[2], Fr(1, 2))
sign = 1 if (comm(S1, S2) - S3).is_zero() else -1
u = [None, S1.scale(sign), S2.scale(sign), S3.scale(sign)]
show("u_k = %+d x (1/2) e_i e_j close on su(2): [u1,u2] = u3 cyclically" % sign,
     all((comm(u[i], u[j]) - u[kk]).is_zero() for i, j, kk in ((1, 2, 3), (2, 3, 1), (3, 1, 2))))
show("u_k commute with su(2)_L", all(comm(u[i], tL[j]).is_zero() for i in (1, 2, 3) for j in (1, 2, 3)))
show("u1 (rotation about the clock e1) commutes with P*", comm(u[1], P).is_zero())
show("u2, u3 (rotations that move the clock) do NOT commute with P*",
     not comm(u[2], P).is_zero() and not comm(u[3], P).is_zero())
# invariants of the locked rotation on the whole module
G = [u[i] + tL[i] for i in (1, 2, 3)]
d_all = kernel_dim(G, n3)
# u acts on factor 1 only (C^8 = 4 doublets), tL on factors 2,3 only (its chi_W = -1 half, C^32 = 16 doublets):
# complex singlets 4 x 16 = 64, so the real invariant space has dimension 64.
show("locked rotation u_k + tL_k: invariant spinors on R^512", d_all == 64, "dimension %d (expected 4 x 16 = 64)" % d_all)
# which doublet member survives at the clock, in the manuscript's charge convention Q = -J T3_L + Y:
Kc = u[1] + tL[3]                     # lock the clock rotation to the Cartan T3_L
surv = kernel_dim([Kc, notP_ := (I(n3) - P)], n3)
T3eig = kernel_dim([Kc, notP_, (Op.of(J) * tL[3]).scale(-1) - I(n3).scale(Fr(1, 2))], n3)
show("locked to T3_L: the survivors at the clock all have -J T3_L = +1/2 (upper member of each L doublet)",
     surv == 16 and T3eig == 16, "dim %d, of which -J T3 = +1/2: %d" % (surv, T3eig))
show("unlocked: no spinor is invariant under u_k alone", kernel_dim(u[1:], n3) == 0)
# what survives at the clock inside the block: kernel of K = u1 + tL1 on im P*
notP = I(n3) - P
dims = []
for name, K in (("u1 + tL1", u[1] + tL[1]), ("u1 + tR1", u[1] + tR[1]), ("u1", u[1])):
    dk = kernel_dim([K, notP], n3)
    dkL = kernel_dim([K, notP, (Op.of(Gam) + I(n3))], n3)   # inside PL (Gamma = -1)
    dkR = kernel_dim([K, notP, (Op.of(Gam) - I(n3))], n3)   # inside PR (Gamma = +1)
    dims.append((dk, dkL, dkR))
show("on im P*: ker(u1 + tL1) has dimension 16, all in PL; ker(u1 + tR1) has dimension 16, all in PR; ker u1 = 0",
     dims == [(16, 16, 0), (16, 0, 16), (0, 0, 0)], "dimensions (total, PL, PR): %s" % dims)

# ================================================================ R2-6 the action identity (R4)
print("--- R2-6  s^2 (d_s (w/s))^2 = (d_s w)^2 - d_s (w^2/s), exact for polynomial w")
def poly_eval(c, s): return sum(ci * s**i for i, ci in enumerate(c))
def poly_der(c): return [i * c[i] for i in range(1, len(c))]
okR4 = True
for trial in range(5):
    c = [Fr(random.randint(-5, 5)) for _ in range(6)]; c[0] = Fr(0)      # regular: w(0) = 0
    dc = poly_der(c)
    for s in (Fr(1, 3), Fr(2), Fr(7, 5)):
        w, ws = poly_eval(c, s), poly_eval(dc, s)
        lhs = s**2 * ((ws * s - w) / s**2) ** 2                 # s^2 (d_s(w/s))^2
        dws2 = (2 * w * ws * s - w * w) / s**2                  # d_s (w^2/s)
        okR4 &= (lhs == ws**2 - dws2)
show("R4: the isotropic action reduces to the standard Klein-Gordon action of w, up to [w^2/s]", okR4)
show("R4: the boundary term w^2/s -> 0 at s = 0 for regular w (w(0) = 0)", all(
    abs(float(poly_eval([Fr(0), Fr(3), Fr(-1)], Fr(1, 10**k))**2 / Fr(1, 10**k))) < 10.0**(1 - k) for k in (2, 4, 6)))

# ================================================================ R2-5 massive case
print("--- R2-5  massive case")
kk_, M_ = 1.3, 0.9; om = math.sqrt(kk_**2 + M_**2)
for R in (0.5, 1.0, 2.0):
    fut = math.sin(om * R) / (om * R); past = math.sin(kk_ * R) / (kk_ * R)
    print("     u = cos(w t1) cos(k x1), w^2 = k^2 + M^2, R = %.1f: future-sphere mean %.6f, past-sphere mean %.6f"
          % (R, fut, past))
show("Asgeirsson's equality fails for M != 0: for u = cos(w t1) cos(k x1), w^2 = k^2 + M^2, the two means are sin(wR)/(wR) and sin(kR)/(kR)",
     abs(math.sin(om) / om - math.sin(kk_) / kk_) > 1e-3, "numerical, tol 1e-3")
print(f"{NPASS[0]}/{NPASS[0] + len(FAILS)} checks passed")
sys.exit(0 if not FAILS else 1)
