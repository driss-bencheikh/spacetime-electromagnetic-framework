"""Shared exact machinery for the radial-time checks rt5-rt7 (Section 12.7): the integer realisation of Appendix A, the tower Cl(9,9)
at n = 3, P_* of Theorem 6.10, su(2)_L of Theorem 6.11 and the temporal rotations of constituent 1. Pure Python, exact Fractions.
Imported by rt6_locked_dynamics.py and rt7_chapter4_remarks.py; not a check script."""
from fractions import Fraction as Fr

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
        m = B.n; p, s = [], []
        for i in range(out.n):
            for j in range(m):
                p.append(out.p[i] * m + B.p[j]); s.append(out.s[i] * B.s[j])
        out = SP(p, s)
    return out

def ident(n):
    return SP(range(n), [1] * n)

class Op:
    """Sparse matrix: dict row -> dict col -> number."""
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
    def apply(self, v):
        """v: dict index -> value (sparse vector)."""
        out = {}
        for i, d in self.r.items():
            x = 0
            for j, a in d.items():
                b = v.get(j)
                if b: x += a * b
            if x: out[i] = x
        return out
    def apply_list(self, v):
        """v: list (dense float vector)."""
        out = [0.0] * self.n
        for i, d in self.r.items():
            out[i] = sum(a * v[j] for j, a in d.items())
        return out
    def as_float(self):
        return Op(self.n, {i: {j: float(v) for j, v in d.items()} for i, d in self.r.items()})

def comm(a, b):
    a, b = Op.of(a), Op.of(b)
    return a * b - b * a

def I(n):
    return Op.of(ident(n))

def _components(rows, n):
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
    return comp, rows_by

def nullspace(ops, n):
    """Exact basis of the common kernel, as sparse dict vectors, plus the free column of each."""
    rows = [d for o in ops for d in o.r.values() if d]
    comp, rows_by = _components(rows, n)
    basis = []
    for root, cols in comp.items():
        idx = {c: i for i, c in enumerate(cols)}
        M = [[Fr(0)] * len(cols) for _ in rows_by.get(root, [])]
        for r, d in enumerate(rows_by.get(root, [])):
            for c, v in d.items():
                M[r][idx[c]] = Fr(v)
        m = len(cols); pivcols = []; rank = 0
        for col in range(m):
            piv = next((r for r in range(rank, len(M)) if M[r][col] != 0), None)
            if piv is None: continue
            M[rank], M[piv] = M[piv], M[rank]
            pv = M[rank][col]; M[rank] = [x / pv for x in M[rank]]
            for r in range(len(M)):
                if r != rank and M[r][col] != 0:
                    f = M[r][col]; M[r] = [x - f * y for x, y in zip(M[r], M[rank])]
            pivcols.append(col); rank += 1
        free = [c for c in range(m) if c not in pivcols]
        for fcol in free:
            v = {cols[fcol]: Fr(1)}
            for r, pc in enumerate(pivcols):
                if M[r][fcol] != 0:
                    v[cols[pc]] = -M[r][fcol]
            basis.append((v, cols[fcol]))
    return basis

def kernel_dim(ops, n):
    return len(nullspace(ops, n))

# ---------------------------------------------------------------- realisation and tower
sx = [[0, 1], [1, 0]]; sz = [[1, 0], [0, -1]]; ep = [[0, -1], [1, 0]]; i2 = [[1, 0], [0, 1]]
SX, SZ, EP, I2 = map(sp_from_dense, (sx, sz, ep, i2))
e = [None, kron(SX, I2, I2), kron(SZ, SX, I2), kron(SZ, SZ, SX),
     kron(EP, I2, I2), kron(SZ, EP, I2), kron(SZ, SZ, EP)]
eta = [None, 1, 1, 1, -1, -1, -1]
w8 = e[1] * e[2] * e[3] * e[4] * e[5] * e[6]
N = 512
E = [None]
for kc in range(3):
    for a in range(1, 7):
        E.append(kron(*([w8] * kc + [e[a]] + [ident(8)] * (2 - kc))))

def prod(idx):
    out = ident(N)
    for i in idx: out = out * E[i]
    return out

internal = [2, 3] + list(range(7, 19))
J = prod(internal)
Omega = prod([1, 4, 5, 6])
Gam = J * Omega
chiW = prod([7, 13, 14, 15]); chiC = prod([10, 11, 12, 16, 17, 18]); qA = prod([2, 3])
X = Gam * chiW; Z = -(J * chiC); U = -(J * qA)
P = ((I(N) + X) * (I(N) + Z) * (I(N) + U)).scale(Fr(1, 8))
w = [None, 7, 13, 14, 15]
tau = [None, Op.of(E[w[2]] * E[w[3]], Fr(-1, 2)), Op.of(E[w[3]] * E[w[1]], Fr(-1, 2)),
       Op.of(E[w[1]] * E[w[2]], Fr(-1, 2))]
halfL = (I(N) - Op.of(chiW)).scale(Fr(1, 2))
tL = [None] + [halfL * tau[i] for i in (1, 2, 3)]
# temporal rotations of constituent 1, u_k = -1/2 e_i e_j, [u1, u2] = u3
u = [None, Op.of(E[2] * E[3], Fr(-1, 2)), Op.of(E[3] * E[1], Fr(-1, 2)), Op.of(E[1] * E[2], Fr(-1, 2))]
# locked generators
G = [None] + [u[k] + tL[k] for k in (1, 2, 3)]
