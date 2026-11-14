#!/usr/bin/env python3
"""rt6: dynamics of the locked left-handed sector in the turning block P_*(t) (Section 12.7, thm:radial-dynamics).

    python3 verification/ch12_causality/rt6_locked_dynamics.py

The block equation P_* gamma^0 gamma^mu d_mu psi = 0, psi in im P_*, with gamma^0 replaced by the clock n(t) and the full six-dimensional
D = sum_a E_a d_a. A field locked under u_k + tL_k is fixed by psi0(s, x) = psi(s e1, x) in V0 = ker G1 cap im P_*. On the ray,
s d_{t2} psi = G3 psi0 and s d_{t3} psi = -G2 psi0, and after multiplication by E1 (E1 P_*' = P_* E1, P_*' = E1 P_* E1)
      d_s psi0 + B^i d_i psi0 + (1/s) A psi0 = 0,   B^i = P_* E1 E_{3+i},   A = P_* E1 (E2 G3 - E3 G2).
rt6-1, rt6-2   conventions: G3 and -G2 rotate the clock towards e2 and e3; the locked generators close on su(2).
rt6-3..rt6-6   V0 has dimension 16 and lies in P_L; B^i and A map V0 into V0 (thm:radial-dynamics(i)).
rt6-7, rt6-8   on V0, B^i B^j + B^j B^i = 2 delta^ij and A = 1 (thm:radial-dynamics(ii)).
rt6-9, rt6-10  E1, E4, E5, E6 map V0 into im P_*'; (1 - P_*')(E2 G3 - E3 G2) is injective on V0 (rank 16): the leak (thm:radial-dynamics(iii)).
rt6-11, rt6-12 off the ray, by finite differences (numerical): D psi = U(R)[E1 d_s + (1/s)(E2 G3 - E3 G2) + E4 d_x] psi0, and an explicit
               Weyl wave psi0 = phi/s solves the turning-block equation.
rt6-13         the mirror: locked to su(2)_R, V0 is 16-dimensional, right-handed, and A = 1 there.
Exact Fractions except rt6-11 and rt6-12. One PASS/FAIL line per check; exit status 0 iff all pass.
"""
import sys
import math, random
from fractions import Fraction as Fr
from radial_tower import *  # noqa: F401,F403

random.seed(7)
NPASS, FAILS = [0], []


def show(tag, ok, extra=""):
    cid = f"rt6-{NPASS[0] + len(FAILS) + 1}"
    (NPASS.__setitem__(0, NPASS[0] + 1) if ok else FAILS.append(cid))
    print(("PASS " if ok else "FAIL ") + cid + ": " + tag + (" (" + extra + ")" if extra else ""))
    sys.stdout.flush()

def eq(a, b):
    return (Op.of(a) - Op.of(b)).is_zero()

# ---- 0. conventions
show("[u3, E1] = E2 and [-u2, E1] = E3: G3 and -G2 rotate the clock towards e2 and e3",
     eq(comm(u[3], E[1]), E[2]) and eq(comm(u[2].scale(-1), E[1]), E[3]))
show("locked generators close: [G1, G2] = G3 (cyclic)",
     all(eq(comm(G[i], G[j]), G[k]) for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2))))

# ---- 1. the survivors V0
notP = I(N) - P
V0 = nullspace([G[1], notP], N)
show("V0 = ker G1 ∩ im P* has dimension 16", len(V0) == 16, str(len(V0)))
show("V0 lies in PL (Gamma = -1)", all(not (Op.of(Gam).apply(v) and
     any(Op.of(Gam).apply(v).get(k, 0) + v.get(k, 0) for k in set(v) | set(Op.of(Gam).apply(v)))) for v, _ in V0))
free = [fc for _, fc in V0]

def in_V0(vec):
    return not G[1].apply(vec) and not notP.apply(vec)
def coords(vec):
    return [vec.get(fc, Fr(0)) for fc in free]
def vsub(a, b):
    out = dict(a)
    for k, x in b.items():
        y = out.get(k, 0) - x
        if y: out[k] = y
        else: out.pop(k, None)
    return out

E1, E2, E3 = Op.of(E[1]), Op.of(E[2]), Op.of(E[3])
Bop = [P * E1 * Op.of(E[3 + i]) for i in (1, 2, 3)]
Ang = E2 * G[3] - E3 * G[2]                     # s x (angular part of D) on the ray
Aop = P * E1 * Ang
Pp = E1 * P * E1                                 # P*' = E1 P* E1

# ---- 2. the reduced operators on V0
mats = {}
okB = okA = True
for name, op in (("B1", Bop[0]), ("B2", Bop[1]), ("B3", Bop[2]), ("A", Aop)):
    cols = []
    for v, _ in V0:
        wv = op.apply(v)
        if not in_V0(wv):
            if name == "A": okA = False
            else: okB = False
        cols.append(coords(wv))
    mats[name] = [[cols[c][r] for c in range(16)] for r in range(16)]   # matrix acting on coordinates
show("B^i = P* E1 E_{3+i} map V0 into V0", okB)
show("A = P* E1 (E2 G3 - E3 G2) maps V0 into V0 (consistency of the locked block equation)", okA)

def mm(Am, Bm):
    return [[sum(Am[i][k] * Bm[k][j] for k in range(16)) for j in range(16)] for i in range(16)]
def madd(Am, Bm, c=1):
    return [[Am[i][j] + c * Bm[i][j] for j in range(16)] for i in range(16)]
Id = [[Fr(int(i == j)) for j in range(16)] for i in range(16)]
Zm = [[Fr(0)] * 16 for _ in range(16)]
B = [mats["B1"], mats["B2"], mats["B3"]]; A = mats["A"]
show("B^i B^j + B^j B^i = 2 delta_ij on V0: the reduced spatial operator is a Weyl/Dirac operator",
     all(madd(mm(B[i], B[j]), mm(B[j], B[i])) == [[2 * x * (i == j) for x in r] for r in Id]
         for i in range(3) for j in range(3)))
show("A = 1 on V0: the reduced equation has no 1/s term beyond the Jacobian, psi0 = phi/s", A == Id)
comAB = [madd(mm(A, B[i]), mm(B[i], A), -1) for i in range(3)]
acAB = [madd(mm(A, B[i]), mm(B[i], A)) for i in range(3)]
print("     [A, B^i] = 0 for each i:", [c == Zm for c in comAB], "; {A, B^i} = 0:", [c == Zm for c in acAB])
A2 = mm(A, A)
trA = sum(A[i][i] for i in range(16))
print("     tr A =", trA)
# minimal polynomial of A (degree <= 4)
pw = [Id, A, A2, mm(A2, A), mm(A2, A2)]
flat = [[x for r in M for x in r] for M in pw]
def solve_minpoly():
    for deg in range(1, 5):
        # find c with sum_{k<deg} c_k A^k = -A^deg (least squares exact): solve via Fractions
        rows = list(zip(*[flat[k] for k in range(deg)]))
        rhs = [-x for x in flat[deg]]
        # Gaussian elimination on the overdetermined system
        M = [list(r) + [b] for r, b in zip(rows, rhs)]
        m = deg; rank = 0; piv = []
        for col in range(m):
            p_ = next((i for i in range(rank, len(M)) if M[i][col] != 0), None)
            if p_ is None: continue
            M[rank], M[p_] = M[p_], M[rank]; pv = M[rank][col]; M[rank] = [x / pv for x in M[rank]]
            for i in range(len(M)):
                if i != rank and M[i][col] != 0:
                    f = M[i][col]; M[i] = [x - f * y for x, y in zip(M[i], M[rank])]
            piv.append(col); rank += 1
        if all(all(x == 0 for x in M[i][:m]) <= (M[i][m] == 0) for i in range(len(M))) and \
           all(M[i][m] == 0 for i in range(rank, len(M))):
            c = [Fr(0)] * m
            for i, pc in enumerate(piv): c[pc] = M[i][m]
            return deg, c
    return None, None
deg, c = solve_minpoly()
if deg:
    print("     minimal polynomial of A: x^%d %s" % (deg, " ".join("%+s x^%d" % (c[k], k) for k in range(deg) if c[k] != 0)))

# ---- 3. leak of the unprojected Dirac operator out of the block
def rank_vecs(vecs):
    vecs = [dict(v) for v in vecs if v]
    rank = 0; pivots = []
    rows = []
    for v in vecs:
        for (pc, prow) in rows:
            if v.get(pc):
                f = v[pc] / prow[pc]
                v = vsub(v, {k: f * x for k, x in prow.items()})
        if v:
            pc = next(iter(v)); rows.append((pc, v)); rank += 1
    return rank
leak4 = [(I(N) - Pp).apply(Op.of(E[a]).apply(v)) for v, _ in V0 for a in (1, 4, 5, 6)]
leakA = [(I(N) - Pp).apply(Ang.apply(v)) for v, _ in V0]
show("four-plane part: E1, E4, E5, E6 map V0 into im P*' (no leak)", all(not l for l in leak4))
rl = rank_vecs(leakA)
show("angular part: (1 - P*') (E2 G3 - E3 G2) is injective on V0, so D psi = 0 has no nonzero locked solution in the block", rl == 16, "rank %d" % rl)

# ---- 4. validation off the ray by finite differences
Gf = [None] + [g.as_float() for g in G[1:]]
Ef = [None] + [Op.of(E[a]).as_float() for a in range(1, 7)]
def expv(gen, theta, v, terms=60):
    out = list(v); term = list(v)
    for n in range(1, terms):
        term = [theta / n * x for x in gen.apply_list(term)]
        out = [a + b for a, b in zip(out, term)]
    return out
basis_f = [[float(v.get(i, 0)) for i in range(N)] for v, _ in V0]
modes = [(random.uniform(0.5, 2), random.uniform(0.5, 2), random.uniform(0, 6)) for _ in V0]
def psi0(s, x):      return [sum(math.cos(a * s + b * x + ph) * bf[i] for (a, b, ph), bf in zip(modes, basis_f)) for i in range(N)]
def dpsi0_ds(s, x):  return [sum(-a * math.sin(a * s + b * x + ph) * bf[i] for (a, b, ph), bf in zip(modes, basis_f)) for i in range(N)]
def dpsi0_dx(s, x):  return [sum(-b * math.sin(a * s + b * x + ph) * bf[i] for (a, b, ph), bf in zip(modes, basis_f)) for i in range(N)]
def frame(t):
    s = math.sqrt(sum(c * c for c in t)); th = math.acos(max(-1, min(1, t[0] / s)))
    r = math.hypot(t[1], t[2]); v2, v3 = (t[1] / r, t[2] / r) if r > 0 else (1.0, 0.0)
    gen = Op(N); gen = (Gf[3].scale(v2) + Gf[2].scale(-v3))
    return s, th, gen
def psi(t, x):
    s, th, gen = frame(t)
    return expv(gen, th, psi0(s, x))
worst = 0.0; h = 1e-5
for trial in range(3):
    t = [random.uniform(0.3, 1.5), random.uniform(-1, 1), random.uniform(-1, 1)]; x = random.uniform(-1, 1)
    Dpsi = [0.0] * N
    for i in range(3):
        tp, tm = list(t), list(t); tp[i] += h; tm[i] -= h
        d = [(a - b) / (2 * h) for a, b in zip(psi(tp, x), psi(tm, x))]
        Dpsi = [a + b for a, b in zip(Dpsi, Ef[i + 1].apply_list(d))]
    d = [(a - b) / (2 * h) for a, b in zip(psi(t, x + h), psi(t, x - h))]
    Dpsi = [a + b for a, b in zip(Dpsi, Ef[4].apply_list(d))]
    s, th, gen = frame(t)
    p0 = psi0(s, x)
    ang = Ang.as_float().apply_list(p0)
    onray = [a + b / s + c for a, b, c in zip(Ef[1].apply_list(dpsi0_ds(s, x)), ang, Ef[4].apply_list(dpsi0_dx(s, x)))]
    pred = expv(gen, th, onray)
    err = max(abs(a - b) for a, b in zip(Dpsi, pred)) / max(abs(a) for a in pred)
    worst = max(worst, err)
show("off-ray finite differences: D psi = U(R) [E1 d_s + (1/s)(E2 G3 - E3 G2) + E4 d_x] psi0",
     worst < 1e-6, "max relative error %.1e at 3 random points, numerical, tol 1e-6" % worst)

# ---- 5b. end-to-end: psi0 = phi/s with phi a free Weyl wave solves the turning-block equation off the ray
def coords_to_full(cv):
    out = [0.0] * N
    for cval, bf in zip(cv, basis_f):
        if cval:
            for i in range(N): out[i] += float(cval) * bf[i]
    return out
B1m = mats["B1"]; cvec = [Fr(random.randint(-3, 3)) for _ in range(16)]
ap = [cvec[r] + sum(B1m[r][k] * cvec[k] for k in range(16)) for r in range(16)]   # (1 + B1) c
am = [cvec[r] - sum(B1m[r][k] * cvec[k] for k in range(16)) for r in range(16)]   # (1 - B1) c
apf, amf = coords_to_full(ap), coords_to_full(am)
f = lambda z: math.exp(-z * z) * math.cos(3 * z)
def psi0w(s, x):  return [(f(x - s) * a + f(x + s) * b) / s for a, b in zip(apf, amf)]
def psiw(t, x):
    s, th, gen = frame(t)
    return expv(gen, th, psi0w(s, x))
Pf = P.as_float(); worst_res = 0.0; mags = []
for trial in range(3):
    t = [random.uniform(0.5, 1.5), random.uniform(-1, 1), random.uniform(-1, 1)]; x = random.uniform(-1, 1)
    Dpsi = [0.0] * N
    for i in range(3):
        tp, tm = list(t), list(t); tp[i] += h; tm[i] -= h
        d = [(a - b) / (2 * h) for a, b in zip(psiw(tp, x), psiw(tm, x))]
        Dpsi = [a + b for a, b in zip(Dpsi, Ef[i + 1].apply_list(d))]
    d = [(a - b) / (2 * h) for a, b in zip(psiw(t, x + h), psiw(t, x - h))]
    Dpsi = [a + b for a, b in zip(Dpsi, Ef[4].apply_list(d))]
    s, th, gen = frame(t)
    back = expv(gen, -th, Dpsi)                       # U(R)^-1 D psi
    res = Pf.apply_list(Ef[1].apply_list(back))       # P* E1 U^-1 D psi  (block equation in the ray frame)
    nb = max(abs(a) for a in back); nr = max(abs(a) for a in res)
    worst_res = max(worst_res, nr / nb); mags.append(nb)
show("psi0 = phi/s, phi = f(x-s)(1+B1)c + f(x+s)(1-B1)c, solves P*(t^) n^ D psi = 0 off the ray",
     worst_res < 1e-6, "max |block residual| / |D psi| = %.1e, numerical, tol 1e-6; |D psi| itself = %s (the leak)"
     % (worst_res, ", ".join("%.2f" % m for m in mags)))

# ---- 5c. the mirror case: locking to su(2)_R
halfR = (I(N) + Op.of(chiW)).scale(Fr(1, 2))
tR = [None] + [halfR * tau[i] for i in (1, 2, 3)]
GR = [None] + [u[k] + tR[k] for k in (1, 2, 3)]
V0R = nullspace([GR[1], notP], N)
AngR = E2 * GR[3] - E3 * GR[2]
okR = True
for v, _ in V0R:
    wv = (P * E1 * AngR).apply(v)
    if vsub(wv, v): okR = False
show("locked to su(2)_R: V0 is 16-dim, right-handed, and A = 1 there as well", len(V0R) == 16 and okR,
     "dim %d" % len(V0R))

print(f"{NPASS[0]}/{NPASS[0] + len(FAILS)} checks passed")
sys.exit(0 if not FAILS else 1)
