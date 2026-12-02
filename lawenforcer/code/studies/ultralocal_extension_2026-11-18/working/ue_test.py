# ue_test.py  (18 Nov 2026)   Test UE: uniqueness of the ultralocal extension.
# Run once:   py -3.11 ue_test.py > ue_test_output.txt
# (py -3.11 ue_test.py --selftest   runs only the infrastructure checks and the two self-tests whose
#  answers are known in advance; it computes no span of a test case.)
#
# Protocol: ../PROTOCOL_UE.txt (frozen before this script was run; its sha256 is the first output line).
#
# Constructions (generators in the light-cone basis k, l, e1, e2; Sym^2 V in the monomial basis; Lambda^2 V;
# realified Sym^n C^2; invariant pairings) are those of
#   standalone_papers/S8_why_metrics/appendix_2026-11-18/app_check.py
# re-typed here because that script runs its checks at import.
#
# Arithmetic.  s, s_sym, the kernels, the invariant forms, the intersection and the sum are computed in exact
# rational arithmetic (Python Fractions / integers).  Floating point is used only for (a) the singular-value
# cross-check, (b) signatures and positivity in the search for admissible forms.
#
# Conventions.  T = Q^n, vectors are coordinate lists.  A source tau in T* is a coordinate list, tau(t) = sum
# tau_i t_i.  A bilinear form on T* is Q in T (x) T, Q(tau, tau') = sum Q_ij tau_i tau'_j.  A product
# tau (x) tau' is the n x n array M_ij = tau_i tau'_j, and Q vanishes on it iff sum Q_ij M_ij = 0.

import sys, os, math, random, itertools, hashlib, time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from sympy import Matrix, Rational

T00 = time.time()
SELFTEST = '--selftest' in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
PROT = os.path.join(HERE, '..', 'PROTOCOL_UE.txt')
with open(PROT, 'rb') as f:
    print("sha256(PROTOCOL_UE.txt) = " + hashlib.sha256(f.read()).hexdigest())
print("ue_test.py, python %s, sympy %s, numpy %s%s" % (sys.version.split()[0], sp.__version__, np.__version__,
                                                        "   [SELFTEST MODE]" if SELFTEST else ""))

NPASS = 0
FAILS = []


def chk(name, cond, extra=""):
    global NPASS
    ok = bool(cond)
    if ok:
        NPASS += 1
    else:
        FAILS.append(name)
    print("  [%s] %s %s" % ("PASS" if ok else "FAIL", name, extra))
    return ok


# ----------------------------------------------------------------------------------------------------------
# exact linear algebra on lists of Fractions
# ----------------------------------------------------------------------------------------------------------
def fr(x):
    x = sp.Rational(x)
    return Fr(int(x.p), int(x.q))


def rref(M):
    A = [list(r) for r in M]
    piv = []
    r = 0
    ncol = len(A[0]) if A else 0
    for c in range(ncol):
        p = None
        for i in range(r, len(A)):
            if A[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / Fr(A[r][c])
        A[r] = [x * inv for x in A[r]]
        Ar = A[r]
        nz = [j for j in range(ncol) if Ar[j] != 0]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                Ai = A[i]
                for j in nz:
                    Ai[j] = Ai[j] - f * Ar[j]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def rank(M):
    if not M:
        return 0
    return len(rref(M)[1])


def nullspace(M, ncol):
    """basis of {v : M v = 0}; M is a list of rows of length ncol"""
    if not M:
        return [[Fr(int(i == j)) for j in range(ncol)] for i in range(ncol)]
    R, piv = rref(M)
    pset = set(piv)
    out = []
    for f in range(ncol):
        if f in pset:
            continue
        v = [Fr(0)] * ncol
        v[f] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -R[i][f]
        out.append(v)
    return out


def dot(a, b):
    return sum((x * y for x, y in zip(a, b) if x != 0 and y != 0), Fr(0))


def apply(g, v):
    return [dot(row, v) for row in g]


def lincomb(c, vs):
    n = len(vs[0])
    out = [Fr(0)] * n
    for ci, v in zip(c, vs):
        if ci != 0:
            out = [o + ci * x for o, x in zip(out, v)]
    return out


def to_int(v):
    den = 1
    for x in v:
        d = Fr(x).denominator
        den = den * d // math.gcd(den, d)
    w = [int(Fr(x) * den) for x in v]
    g = 0
    for x in w:
        g = math.gcd(g, x)
    if g > 1:
        w = [x // g for x in w]
    return w


class Span:
    """incremental exact span of integer vectors (fraction-free echelon form)"""

    def __init__(self, n):
        self.n = n
        self.rows = {}
        self.order = []

    @property
    def dim(self):
        return len(self.rows)

    def reduce(self, v):
        v = list(v)
        cnt = 0
        for p in self.order:
            b = v[p]
            if b:
                r = self.rows[p]
                a = r[p]
                g = math.gcd(a, b)
                fa, fb = a // g, b // g
                v = [fa * x - fb * y if y else fa * x for x, y in zip(v, r)]
                cnt += 1
                if cnt % 4 == 0:
                    g = 0
                    for x in v:
                        g = math.gcd(g, x)
                        if g == 1:
                            break
                    if g > 1:
                        v = [x // g for x in v]
        g = 0
        for x in v:
            g = math.gcd(g, x)
        if g > 1:
            v = [x // g for x in v]
        return v

    def add(self, v):
        """returns the reduced new row, or None if v lies in the span"""
        v = self.reduce(v)
        p = next((i for i, x in enumerate(v) if x), None)
        if p is None:
            return None
        self.rows[p] = v
        self.order.append(p)
        self.order.sort()
        return v

    def basis(self):
        return [self.rows[p] for p in self.order]


# ----------------------------------------------------------------------------------------------------------
# generators (as in app_check.py)
# ----------------------------------------------------------------------------------------------------------
def std_gens():
    Js, Ks = [], []
    for i in (1, 2, 3):
        m = sp.zeros(4, 4)
        for j in (1, 2, 3):
            for k in (1, 2, 3):
                m[j, k] = -sp.LeviCivita(i, j, k)
        Js.append(m)
    for i in (1, 2, 3):
        m = sp.zeros(4, 4)
        m[0, i] = 1
        m[i, 0] = 1
        Ks.append(m)
    return Js + Ks  # J1 J2 J3 K1 K2 K3


eta_std = sp.diag(1, -1, -1, -1)
Pm = Matrix([[1, Rational(1, 2), 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, Rational(-1, 2), 0, 0]])
ETA = Pm.T * eta_std * Pm
GV = [Pm.inv() * X * Pm for X in std_gens()]
K0 = Matrix([1, 0, 0, 0])
L0 = Matrix([0, 1, 0, 0])
E1 = Matrix([0, 0, 1, 0])
E2 = Matrix([0, 0, 0, 1])
GT = ETA.inv()


def monos(n):
    return sorted([a for a in itertools.product(range(n + 1), repeat=4) if sum(a) == n], reverse=True)


def sym_gens(n, G4):
    ms = monos(n)
    pos = {m: i for i, m in enumerate(ms)}
    out = []
    for X in G4:
        M = sp.zeros(len(ms), len(ms))
        for m in ms:
            c = pos[m]
            for mu in range(4):
                if m[mu] == 0:
                    continue
                for nu in range(4):
                    if X[nu, mu] == 0:
                        continue
                    t = list(m)
                    t[mu] -= 1
                    t[nu] += 1
                    M[pos[tuple(t)], c] += m[mu] * X[nu, mu]
        out.append(M)
    return out


M2 = monos(2)


def s2_basis_matrix(m):
    idx = [mu for mu in range(4) for _ in range(m[mu])]
    a, b = idx
    E = sp.zeros(4, 4)
    if a == b:
        E[a, a] = 1
    else:
        E[a, b] = Rational(1, 2)
        E[b, a] = Rational(1, 2)
    return E


S2B = [s2_basis_matrix(m) for m in M2]


def s2_vec(h):
    out = []
    for m in M2:
        idx = [mu for mu in range(4) for _ in range(m[mu])]
        a, b = idx
        out.append(h[a, a] if a == b else 2 * h[a, b])
    return Matrix(out)


def s2_map(f):
    return Matrix.hstack(*[s2_vec(f(E)) for E in S2B])


GS2 = sym_gens(2, GV)
PAIRS = [(a, b) for a in range(4) for b in range(a + 1, 4)]


def l2_basis_matrix(p):
    E = sp.zeros(4, 4)
    E[p[0], p[1]] = 1
    E[p[1], p[0]] = -1
    return E


L2B = [l2_basis_matrix(p) for p in PAIRS]


def l2_vec(a):
    return Matrix([a[p[0], p[1]] for p in PAIRS])


def l2_map(f):
    return Matrix.hstack(*[l2_vec(f(E)) for E in L2B])


GL2 = [l2_map(lambda E, X=X: X * E + E * X.T) for X in GV]
I_ = sp.I
SIG = [Matrix([[0, 1], [1, 0]]), Matrix([[0, -I_], [I_, 0]]), Matrix([[1, 0], [0, -1]])]
GC2 = [-I_ * s / 2 for s in SIG] + [s / 2 for s in SIG]


def realify(Z):
    A = Z.applyfunc(sp.re)
    B = Z.applyfunc(sp.im)
    return Matrix.vstack(Matrix.hstack(A, -B), Matrix.hstack(B, A))


GM = [realify(A) for A in GC2]      # Sym^1 C^2 = C^2, coordinates (Re z0, Re z1, Im z0, Im z1)
IRR = {'1': [sp.zeros(1, 1) for _ in range(6)], 'V': GV, 'M': GM, 'L2': GL2, 'S2': GS2}
LAB4 = ['k', 'l', 'e1', 'e2']
LABS = {
    '1': ['s'],
    'V': LAB4,
    'M': ['Re z+', 'Re z-', 'Im z+', 'Im z-'],
    'L2': ['%s^%s' % (LAB4[a], LAB4[b]) for a, b in PAIRS],
    'S2': ['.'.join(LAB4[mu] for mu in range(4) for _ in range(m[mu])) for m in M2],
}

# invariant pairings on the irreducible blocks (forms on T), as in app_check.py
Ga = Matrix(10, 10, lambda i, j: (ETA * S2B[i] * ETA * S2B[j]).trace())
Gb = Matrix(10, 10, lambda i, j: (ETA * S2B[i]).trace() * (ETA * S2B[j]).trace())
L2met = Matrix(6, 6, lambda i, j: -Rational(1, 2) * (ETA * L2B[i] * ETA * L2B[j]).trace())
L2hod = Matrix(6, 6, lambda i, j: sp.LeviCivita(PAIRS[i][0], PAIRS[i][1], PAIRS[j][0], PAIRS[j][1]))
epsC = Matrix([[0, 1], [-1, 0]])
Z2 = sp.zeros(2, 2)
M_re = Matrix.vstack(Matrix.hstack(epsC, Z2), Matrix.hstack(Z2, -epsC))
M_im = Matrix.vstack(Matrix.hstack(Z2, epsC), Matrix.hstack(epsC, Z2))
GVEC = s2_vec(GT)
PAIR = {       # forms on the block: (name, matrix)
    '1': [('1', Matrix([[1]]))],
    'V': [('eta', ETA)],
    'L2': [('met', L2met), ('hod', L2hod)],
    'S2': [('Ga', Ga), ('Gb', Gb)],
    'M': [('Re eps', M_re), ('Im eps', M_im)],
}
PAIRDUAL = {   # invariant elements of block (x) block = bilinear forms on the dual block: (name, matrix)
    '1': [('1', Matrix([[1]]))],
    'V': [('eta', ETA.inv())],
    'L2': [('metric', L2met.inv()), ('Hodge', L2hod.inv())],
    'S2': [("tr(g tau g tau')", Ga.inv()), ("tr(g tau)tr(g tau')", GVEC * GVEC.T)],
    'M': [('Re eps', M_re.inv()), ('Im eps', M_im.inv())],
}
# natural parity and a rotation R with R k = P k (both in the light-cone basis)
PV = Pm.inv() * sp.diag(1, -1, -1, -1) * Pm
RV = Pm.inv() * sp.diag(1, 1, -1, -1) * Pm


def rep_of(t, A):
    if t == '1':
        return Matrix([[1]])
    if t == 'V':
        return A
    if t == 'L2':
        return l2_map(lambda E: A * E * A.T)
    if t == 'S2':
        return s2_map(lambda E: A * E * A.T)
    raise ValueError(t)


def tofr(M):
    return [[fr(x) for x in row] for row in M.tolist()]


def matmul(A, B):
    Bt = list(zip(*B))
    return [[dot(r, c) for c in Bt] for r in A]


def transpose(A):
    return [list(r) for r in zip(*A)]


def expm_nil(A):
    n = len(A)
    res = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    term = [row[:] for row in res]
    for j in range(1, n + 2):
        term = matmul(term, A)
        term = [[x / j for x in row] for row in term]
        if all(x == 0 for row in term for x in row):
            return res
        res = [[a + b for a, b in zip(r1, r2)] for r1, r2 in zip(res, term)]
    raise ValueError("not nilpotent")


PARAMS = [Fr(-3), Fr(-2), Fr(-1), Fr(-1, 2), Fr(1, 2), Fr(1), Fr(2), Fr(3), Fr(1, 3), Fr(-2, 3), Fr(3, 2)]


class Module:
    def __init__(self, name, summ):
        self.name = name
        self.summ = summ
        self.offs = [0]
        for t in summ:
            self.offs.append(self.offs[-1] + IRR[t][0].rows)
        self.n = n = self.offs[-1]
        self.Gs = [sp.diag(*[IRR[t][g] for t in summ]) for g in range(6)]
        self.G = [tofr(X) for X in self.Gs]
        G = self.Gs
        self.ops_s = (G[5], G[2], G[3] - G[1], G[4] + G[0])          # H, J, N1, N2
        self.ops = [tofr(X) for X in self.ops_s]
        self.Nb = [tofr(G[3] + G[1]), tofr(G[4] - G[0])]              # opposite null rotations
        H = self.ops[0]
        assert all(H[i][j] == 0 for i in range(n) for j in range(n) if i != j), "H not diagonal"
        self.w = [H[i][i] for i in range(n)]
        self.lab = []
        cnt = {}
        for i, t in enumerate(summ):
            cnt[t] = cnt.get(t, 0) + 1
            tag = t if summ.count(t) == 1 else "%s#%d" % (t, cnt[t])
            for lb in LABS[t]:
                self.lab.append(lb if (t in ('S2', 'L2') and summ.count(t) == 1) else
                                ("s%d" % cnt[t] if t == '1' else "%s:%s" % (tag, lb)))
        self.btag = []
        cnt = {}
        for t in summ:
            cnt[t] = cnt.get(t, 0) + 1
            self.btag.append("s%d" % cnt[t] if t == '1' else (t if summ.count(t) == 1 else "%s#%d" % (t, cnt[t])))
        # integer multiples of the generators, for the closure method
        self.Gint = []
        for X in self.G:
            den = 1
            for row in X:
                for x in row:
                    den = den * x.denominator // math.gcd(den, x.denominator)
            self.Gint.append(np.array([[int(x * den) for x in row] for row in X], dtype=object))
        self.tensor_only = all(t in ('1', 'V', 'L2', 'S2') for t in summ)
        # symmetric invariant forms on T (for B) and invariant elements of T (x) T (forms on T*)
        self.forms = []       # (name, n x n float array, exact sympy Matrix)
        self.inv_sym = []     # (name, list-of-lists Fr)   symmetric invariant forms on T*
        self.inv_anti = []    # antisymmetric ones
        for i, ti in enumerate(summ):
            for j in range(i, len(summ)):
                if summ[j] != ti:
                    continue
                for (nm, P_) in PAIR[ti]:
                    if i == j and P_.T != P_:
                        continue
                    Mx = sp.zeros(n, n)
                    Mx[self.offs[i]:self.offs[i + 1], self.offs[j]:self.offs[j + 1]] = P_
                    if i != j:
                        Mx[self.offs[j]:self.offs[j + 1], self.offs[i]:self.offs[i + 1]] = P_.T
                    self.forms.append(("%s[%s,%s]" % (nm, self.btag[i], self.btag[j]), Mx))
                for (nm, D_) in PAIRDUAL[ti]:
                    Mx = sp.zeros(n, n)
                    Mx[self.offs[i]:self.offs[i + 1], self.offs[j]:self.offs[j + 1]] = D_
                    tag = "%s[%s,%s]" % (nm, self.btag[i], self.btag[j])
                    if i == j:
                        (self.inv_sym if D_.T == D_ else self.inv_anti).append((tag, tofr(Mx)))
                    else:
                        self.inv_sym.append((tag + "+transpose", tofr(Mx + Mx.T)))
                        self.inv_anti.append((tag + "-transpose", tofr(Mx - Mx.T)))

    def emb(self, i, v):
        out = [Fr(0)] * self.n
        for a in range(len(v)):
            out[self.offs[i] + a] = fr(v[a])
        return out

    def unit(self, i):
        out = [Fr(0)] * self.n
        out[i] = Fr(1)
        return out

    def tpos(self):
        return [self.unit(i) for i in range(self.n) if self.w[i] > 0]

    def random_g(self, rng):
        a, b, c, d = [rng.choice(PARAMS) for _ in range(4)]
        n = self.n
        A1 = [[a * self.Nb[0][i][j] + b * self.Nb[1][i][j] for j in range(n)] for i in range(n)]
        A2 = [[c * self.ops[2][i][j] + d * self.ops[3][i][j] for j in range(n)] for i in range(n)]
        return matmul(expm_nil(A2), expm_nil(A1))

    def parity_mats(self):
        """natural parity Pi_T and rho(R), R k = P k; tensor modules only"""
        if not self.tensor_only:
            return None, None
        return (tofr(sp.diag(*[rep_of(t, PV) for t in self.summ])),
                tofr(sp.diag(*[rep_of(t, RV) for t in self.summ])))

    def count_invariants(self):
        """exact dimension of the space of invariant elements of T (x) T"""
        n = self.n
        unk = {}
        for i in range(n):
            for j in range(n):
                if self.w[i] + self.w[j] == 0:
                    unk[(i, j)] = len(unk)
        rows = set()
        for g in range(6):
            if g == 5:
                continue
            X = self.G[g]
            for i in range(n):
                for j in range(n):
                    row = {}
                    for m in range(n):
                        if X[i][m] != 0 and (m, j) in unk:
                            row[unk[(m, j)]] = row.get(unk[(m, j)], Fr(0)) + X[i][m]
                        if X[j][m] != 0 and (i, m) in unk:
                            row[unk[(i, m)]] = row.get(unk[(i, m)], Fr(0)) + X[j][m]
                    row = tuple(sorted((k_, v) for k_, v in row.items() if v != 0))
                    if row:
                        rows.add(row)
        mat = []
        for row in rows:
            r = [Fr(0)] * len(unk)
            for k_, v in row:
                r[k_] = v
            mat.append(r)
        return len(unk) - rank(mat)


def flat(Mx):
    return [x for row in Mx for x in row]


def fmt_fr(x):
    return str(x.numerator) if x.denominator == 1 else "%d/%d" % (x.numerator, x.denominator)


def fmt_vec(mod, v):
    return " + ".join("%s*%s" % (fmt_fr(x), mod.lab[i]) for i, x in enumerate(v) if x != 0).replace("+ -", "- ")


def fmt_Q(mod, q):
    n = mod.n
    it = ["%s*(%s|%s)" % (fmt_fr(q[i * n + j]), mod.lab[i], mod.lab[j]) for i in range(n) for j in range(n) if q[i * n + j] != 0]
    return " + ".join(it).replace("+ -", "- ")


def wstr(d):
    return "{" + ", ".join("%s: %d" % (fmt_fr(a), d[a]) for a in sorted(d)) + "}"


# ----------------------------------------------------------------------------------------------------------
# the analysis of one pair (T, P)
# ----------------------------------------------------------------------------------------------------------
def max_inv_sub(mod, U):
    """largest L-invariant subspace contained in span(U) = intersection of all P_k"""
    n = mod.n
    U = [list(u) for u in U]
    while U:
        ann = nullspace(U, n)
        rows = []
        for X in mod.G:
            XU = [apply(X, u) for u in U]
            for a in ann:
                rows.append([dot(a, xu) for xu in XU])
        cs = nullspace(rows, len(U))
        if len(cs) == len(U):
            return U
        U = [lincomb(c, U) for c in cs]
    return U


def p_generated(mod, vs):
    n = mod.n
    S = Span(n)
    queue = []
    for v in vs:
        r = S.add(to_int(v))
        if r:
            queue.append(r)
    while queue:
        v = queue.pop()
        for X in mod.ops:
            r = S.add(to_int(apply(X, [Fr(x) for x in v])))
            if r:
                queue.append(r)
    return [[Fr(x) for x in r] for r in S.basis()]


def analyse(mod, P, label, seed=1, verbose=True):
    t0 = time.time()
    n = mod.n
    nn = n * n
    out = {'label': label, 'module': mod.name, 'n': n}
    dimP = rank(P)
    out['dimP'] = dimP
    pinv = all(rank(P + [apply(X, p) for p in P]) == dimP for X in mod.ops)
    out['pinv'] = pinv
    C0 = nullspace(P, n)
    # --- (i) orbit method
    rng = random.Random(seed)
    S = Span(nn)
    SC = Span(n)
    glist = []

    def add_k(g):
        Pg = P if g is None else [apply(g, p) for p in P]
        C = nullspace(Pg, n)
        added = 0
        for c in C:
            SC.add(to_int(c))
        for a in C:
            for b in C:
                if S.add(to_int([x * y for x in a for y in b])) is not None:
                    added += 1
        return added

    add_k(None)
    nk = 1
    idle = 0
    last_growth = 1
    while idle < 20:
        g = mod.random_g(rng)
        glist.append(g)
        nk += 1
        if add_k(g):
            idle = 0
            last_growth = nk
        else:
            idle += 1
    s_orbit = S.dim
    out['s_orbit'] = s_orbit
    out['nk'] = nk
    out['last_growth'] = last_growth
    out['sumC'] = SC.dim
    # --- (ii) closure method
    S2 = Span(nn)
    queue = []
    for a in C0:
        for b in C0:
            r = S2.add(to_int([x * y for x in a for y in b]))
            if r is not None:
                queue.append(r)
    while queue:
        v = queue.pop()
        Mo = np.array(v, dtype=object).reshape(n, n)
        for XI in mod.Gint:
            w = XI.T.dot(Mo) + Mo.dot(XI)
            r = S2.add(to_int([int(x) for x in w.reshape(-1)]))
            if r is not None:
                queue.append(r)
    s_clos = S2.dim
    out['s_clos'] = s_clos
    out['s'] = s_clos
    rowsS = [[Fr(x) for x in r] for r in S2.basis()]
    # --- kernel
    K = nullspace(rowsS, nn)
    dK = len(K)
    assert dK == nn - s_clos
    # the kernel annihilates every product found by the orbit method (exact)
    orbit_ok = all(dot(q, [Fr(x) for x in r]) == 0 for q in K for r in S.basis())
    out['agree'] = (s_orbit == s_clos) and orbit_ok

    def tr_(q):
        return [q[j * n + i] for i in range(n) for j in range(n)]

    Ksym = rref([[a + b for a, b in zip(q, tr_(q))] for q in K])[0] if K else []
    Kanti = rref([[a - b for a, b in zip(q, tr_(q))] for q in K])[0] if K else []
    out['dK'] = dK
    out['dKsym'] = len(Ksym)
    out['dKanti'] = len(Kanti)
    nsym = n * (n + 1) // 2
    out['s_sym'] = nsym - len(Ksym)
    out['s_anti'] = nn - nsym - len(Kanti)
    # --- invariant forms in the kernel
    inv_res = {}
    for kind, lst in (('sym', mod.inv_sym), ('anti', mod.inv_anti)):
        if not lst:
            inv_res[kind] = (0, [])
            continue
        fl = [flat(Q) for _, Q in lst]
        rows = [[dot(f, r) for f in fl] for r in rowsS]
        cs = nullspace(rows, len(lst))
        inv_res[kind] = (len(lst), [(c, lincomb(c, fl)) for c in cs])
    out['inv_sym'] = (inv_res['sym'][0], len(inv_res['sym'][1]))
    out['inv_anti'] = (inv_res['anti'][0], len(inv_res['anti'][1]))
    out['inv_all'] = (out['inv_sym'][0] + out['inv_anti'][0], out['inv_sym'][1] + out['inv_anti'][1])
    # --- intersection of all P_k
    inter = max_inv_sub(mod, P)
    out['inter'] = len(inter)
    # --- H-weights of the kernel
    def weights_of(basis):
        d = {}
        tot = 0
        vals = sorted(set(mod.w[i] + mod.w[j] for i in range(n) for j in range(n)))
        for a in vals:
            cols = [i * n + j for i in range(n) for j in range(n) if mod.w[i] + mod.w[j] == a]
            r = rank([[q[c] for c in cols] for q in basis])
            if r:
                d[a] = r
                tot += r
        return d, tot

    wK, totK = weights_of(K)
    wKs, totKs = weights_of(Ksym)
    wKa, totKa = weights_of(Kanti)
    out['graded'] = (totK == dK and totKs == len(Ksym) and totKa == len(Kanti))
    # --- block support
    blocks = []
    nb = len(mod.summ)
    tot_int = 0
    for I in range(nb):
        for Jb in range(nb):
            cols = set(i * n + j for i in range(mod.offs[I], mod.offs[I + 1]) for j in range(mod.offs[Jb], mod.offs[Jb + 1]))
            proj = rank([[q[c] for c in sorted(cols)] for q in K]) if K else 0
            comp = [c for c in range(nn) if c not in cols]
            inter_b = dK - (rank([[q[c] for c in comp] for q in K]) if K else 0)
            tot_int += inter_b
            if proj:
                blocks.append((mod.btag[I], mod.btag[Jb], inter_b, proj))
    # --- parity
    par = None
    PiT, RT = mod.parity_mats()
    if PiT is not None:
        nbk = len(mod.summ)
        good = []
        for signs in itertools.product([1, -1], repeat=nbk - 1):
            sg = (1,) + signs
            D = [[Fr(0)] * n for _ in range(n)]
            for b in range(nbk):
                for i in range(mod.offs[b], mod.offs[b + 1]):
                    for j in range(mod.offs[b], mod.offs[b + 1]):
                        D[i][j] = sg[b] * PiT[i][j]
            A_ = [apply(D, p) for p in P]
            B_ = [apply(RT, p) for p in P]
            if rank(A_ + B_) == dimP:
                good.append((sg, D))
        if good:
            sg, D = good[0]
            Dt = transpose(D)

            def par_act(q):
                Qm = [q[i * n:(i + 1) * n] for i in range(n)]
                return flat(matmul(matmul(D, Qm), Dt))

            ev = rank([[a + b for a, b in zip(q, par_act(q))] for q in K]) if K else 0
            od = rank([[a - b for a, b in zip(q, par_act(q))] for q in K]) if K else 0
            evs = rank([[a + b for a, b in zip(q, par_act(q))] for q in Ksym]) if Ksym else 0
            ods = rank([[a - b for a, b in zip(q, par_act(q))] for q in Ksym]) if Ksym else 0
            par = dict(nsigns=len(good), signs=sg, even=ev, odd=od, even_sym=evs, odd_sym=ods)
        else:
            par = dict(nsigns=0)
        Dn = PiT
        Dnt = transpose(Dn)

        def nat_par(q):
            Qm = [q[i * n:(i + 1) * n] for i in range(n)]
            return flat(matmul(matmul(Dn, Qm), Dnt))
    # --- (iii) floating-point cross-check
    rngf = random.Random(seed + 1000)
    while len(glist) < 40:
        glist.append(mod.random_g(rngf))
    Pf = np.array([[float(x) for x in p] for p in P]).T
    rows = []
    for g in [None] + glist[:39]:
        Pg = Pf if g is None else np.array([[float(x) for x in row] for row in g]) @ Pf
        u, sv, vt = np.linalg.svd(Pg.T)
        C = vt[dimP:]
        for a in C:
            for b in C:
                rows.append(np.outer(a, b).reshape(-1))
    sv = np.linalg.svd(np.array(rows), compute_uv=False)
    sv = np.concatenate([sv, np.zeros(max(0, nn - len(sv)))])
    s_float = int(np.sum(sv > 1e-9 * sv[0]))
    out['s_float'] = s_float
    out['sv_last'] = sv[s_clos - 1] / sv[0] if s_clos > 0 else float('nan')
    out['sv_next'] = sv[s_clos] / sv[0] if s_clos < nn else 0.0
    out['time'] = time.time() - t0
    if verbose:
        print("\n--- %s   [%s, dim T = %d]" % (label, mod.name, n))
        print("    P = span{ " + " ;  ".join(fmt_vec(mod, p) for p in P) + " }")
        print("    dim P = %d; invariant under H, J, N1, N2: %s; dim C = %d" % (dimP, pinv, len(C0)))
        print("    s (orbit method)   = %d of %d   [%d covectors used; last growth at covector %d; 20 further add nothing]"
              % (s_orbit, nn, nk, last_growth))
        print("    s (closure method) = %d of %d   agreement of the two methods (dimension and kernel): %s" % (s_clos, nn, out['agree']))
        print("    s (floating point, 40 covectors) = %d; sigma_s/sigma_1 = %.2e, sigma_{s+1}/sigma_1 = %.2e"
              % (s_float, out['sv_last'], out['sv_next']))
        print("    s_sym = %d of %d;  antisymmetric part: %d of %d" % (out['s_sym'], nsym, out['s_anti'], nn - nsym))
        print("    kernel K (forms vanishing on every C_k x C_k): dim %d = %d symmetric + %d antisymmetric" % (dK, len(Ksym), len(Kanti)))
        print("    intersection of all P_k: dim %d;  sum of all C_k: dim %d (n - intersection = %d)" % (len(inter), SC.dim, n - len(inter)))
        if inter:
            print("      intersection = span{ " + " ;  ".join(fmt_vec(mod, u) for u in rref(inter)[0]) + " }")
        print("    invariant bilinear forms on T*: %d (%d symmetric, %d antisymmetric); vanishing on all C_k x C_k: %d (%d symmetric, %d antisymmetric)"
              % (out['inv_all'][0], out['inv_sym'][0], out['inv_anti'][0], out['inv_all'][1], out['inv_sym'][1], out['inv_anti'][1]))
        for kind, lst in (('sym', mod.inv_sym), ('anti', mod.inv_anti)):
            for c, q in inv_res[kind][1]:
                nm = " + ".join("%s*%s" % (fmt_fr(ci), lst[a][0]) for a, ci in enumerate(c) if ci != 0).replace("+ -", "- ")
                ptxt = ""
                if PiT is not None:
                    pq = nat_par(q)
                    ptxt = "  [natural parity: %s]" % ("even" if pq == q else ("odd" if pq == [-x for x in q] else "mixed"))
                print("      invariant %s kernel form: %s%s" % ("symmetric" if kind == 'sym' else "antisymmetric", nm, ptxt))
        if dK:
            print("    H-weights of K: %s;  symmetric part %s;  antisymmetric part %s   (graded: %s)"
                  % (wstr(wK), wstr(wKs), wstr(wKa), out['graded']))
            print("    block support of K (block of T (x) T: dim of K inside the block / dim of the projection of K to it):")
            print("      " + ";  ".join("(%s,%s): %d/%d" % b for b in blocks))
            print("      sum of the parts inside single blocks: %d of %d" % (tot_int, dK))
            if par is not None:
                if par['nsigns']:
                    print("    parity: family covariant for %d sign pattern(s) on the summands; using signs %s: K = %d even + %d odd; symmetric part = %d even + %d odd"
                          % (par['nsigns'], par['signs'], par['even'], par['odd'], par['even_sym'], par['odd_sym']))
                else:
                    print("    parity: the family is NOT covariant under the natural parity with any signs on the summands (no grading of K)")
            else:
                print("    parity: not assigned on this module (spinor summands)")
            lim = 70
            print("    basis of the symmetric part of K (%d):" % len(Ksym))
            for q in Ksym[:lim]:
                print("      " + fmt_Q(mod, q))
            print("    basis of the antisymmetric part of K (%d):" % len(Kanti))
            for q in Kanti[:lim]:
                print("      " + fmt_Q(mod, q))
        else:
            if par is not None:
                print("    parity: family covariant for %d sign pattern(s) on the summands" % par['nsigns'])
        print("    (%.1f s)" % out['time'])
        sys.stdout.flush()
    return out


# ----------------------------------------------------------------------------------------------------------
# forms: admissibility (Class A) and positive-semidefinite exchange (Class C)
# ----------------------------------------------------------------------------------------------------------
def fl(Mx):
    return np.array(Mx.tolist(), dtype=float)


def sig(Mx, tol=1e-9):
    ev = np.linalg.eigvalsh((Mx + Mx.T) / 2)
    sc = max(1.0, np.max(np.abs(ev)))
    return (int(np.sum(ev > tol * sc)), int(np.sum(ev < -tol * sc)))


def perp_data(Bn, Pf):
    """signature of B on P^perp, dim of P cap P^perp, is P null"""
    _, sv, Vt = np.linalg.svd(Pf.T @ Bn)
    r = int(np.sum(sv > 1e-9))
    perp = Vt[r:].T
    Gq = perp.T @ Bn @ perp
    GP = Pf.T @ Bn @ Pf
    rP = np.linalg.matrix_rank(GP, tol=1e-8)
    return sig(Gq, 1e-8), int(Pf.shape[1] - rP), bool(np.max(np.abs(GP)) < 1e-9)


def null_form_space(mod, P):
    """coefficient vectors c with sum c_a F_a vanishing on P x P (exact)"""
    Ps = Matrix([[sp.Rational(x.numerator, x.denominator) for x in p] for p in P]).T
    rows = []
    grams = [Ps.T * F * Ps for _, F in mod.forms]
    for i in range(Ps.cols):
        for j in range(i, Ps.cols):
            rows.append([fr(G_[i, j]) for G_ in grams])
    return nullspace(rows, len(mod.forms))


def nullable(mod, P, tries=12, seed=7):
    """is there a nondegenerate invariant symmetric form for which P is null (exact rank of random members)"""
    cs = null_form_space(mod, P)
    if not cs:
        return False, 0
    rng = random.Random(seed)
    for _ in range(tries):
        c = lincomb([Fr(rng.randint(-5, 5)) for _ in cs], cs)
        B = sum((sp.Rational(ci.numerator, ci.denominator) * F for ci, (_, F) in zip(c, mod.forms)), sp.zeros(mod.n, mod.n))
        if rank(tofr(B)) == mod.n:
            return True, len(cs)
    return False, len(cs)


def find_admissible(mod, P, tries=6000, seed=3):
    """Class A: an invariant form with P null (exact), B nondegenerate, B positive definite on P^perp/P."""
    cs = null_form_space(mod, P)
    if not cs:
        return None
    Fn = [fl(F) for _, F in mod.forms]
    Pf = np.array([[float(x) for x in p] for p in P]).T
    rng = random.Random(seed)
    npos_needed = mod.n - 2 * Pf.shape[1]
    for t in range(tries):
        z = [rng.randint(-3, 3) for _ in cs]
        c = lincomb([Fr(x) for x in z], cs)
        Bn = sum(float(ci) * F for ci, F in zip(c, Fn))
        if abs(np.linalg.det(Bn)) < 1e-9:
            continue
        sq, rad, isnull = perp_data(Bn, Pf)
        if isnull and sq == (npos_needed, 0):
            return c, sig(Bn), sq
    return None


def fmt_form(mod, c):
    return " + ".join("%s*%s" % (fmt_fr(Fr(ci)), mod.forms[a][0]) for a, ci in enumerate(c) if ci != 0).replace("+ -", "- ")


def psd_search(mod, P, tries=4000, seed=5):
    """Class C: invariant nondegenerate forms that are positive semidefinite on P^perp (floating point search)."""
    Fn = [fl(F) for _, F in mod.forms]
    names = [nm for nm, _ in mod.forms]
    diag = [('[' in nm and nm.split('[')[1].split(',')[0] == nm.split(',')[1].rstrip(']')) for nm in names]
    Pf = np.array([[float(x) for x in p] for p in P]).T
    rng = random.Random(seed)
    found = {}
    for t in range(tries):
        if t % 2 == 0:
            c = [rng.choice([-2, -1, 1, 2]) if diag[a] else (rng.choice([-2, -1, 1, 2]) if rng.random() < 0.15 else 0)
                 for a in range(len(Fn))]
        else:
            c = [rng.randint(-2, 2) for _ in Fn]
        Bn = sum(ci * F for ci, F in zip(c, Fn))
        if abs(np.linalg.det(Bn)) < 1e-9:
            continue
        sq, rad, isnull = perp_data(Bn, Pf)
        if sq[1] == 0:
            key = (sig(Bn), sq[0], rad, isnull)
            if key not in found:
                found[key] = [0, c]
            found[key][0] += 1
    return found


# ----------------------------------------------------------------------------------------------------------
# modules and vectors
# ----------------------------------------------------------------------------------------------------------
def odot(a, b):
    return a * b.T + b * a.T


def wedge(a, b):
    return a * b.T - b * a.T


print("\n=== 0. Infrastructure")
MS2 = Module('Sym^2 V_1', ['S2'])
ML2 = Module('Lambda^2 (alone)', ['L2'])
chk("eta in the light-cone basis; H k = k; null rotations kill k",
    ETA == Matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]) and GV[5] * K0 == K0
    and (GV[3] - GV[1]) * K0 == sp.zeros(4, 1) and (GV[4] + GV[0]) * K0 == sp.zeros(4, 1))
chk("Sym^2 V: monomial model agrees with h -> X h + h X^T",
    all(GS2[i] == s2_map(lambda h, X=GV[i]: X * h + h * X.T) for i in range(6)))
chk("pairings invariant: Ga, Gb, met, hod, eta, Re eps, Im eps",
    all((X.T * P_ + P_ * X) == sp.zeros(*P_.shape) for t in PAIR for _, P_ in PAIR[t] for X in IRR[t]))
chk("dual pairings invariant (X Q + Q X^T = 0)",
    all((X * Q_ + Q_ * X.T) == sp.zeros(*Q_.shape) for t in PAIRDUAL for _, Q_ in PAIRDUAL[t] for X in IRR[t]))
chk("parity P and rotation R: P k = R k, both preserve eta, det P = -1, det R = +1",
    PV * K0 == RV * K0 and PV.T * ETA * PV == ETA and RV.T * ETA * RV == ETA and PV.det() == -1 and RV.det() == 1)
rng0 = random.Random(99)
g4 = Module('V', ['V']).random_g(rng0)
g4s = Matrix([[sp.Rational(x.numerator, x.denominator) for x in row] for row in g4])
chk("a random group element exp(cN1+dN2)exp(aNb1+bNb2) on V preserves eta and maps k to a null covector off its ray",
    g4s.T * ETA * g4s == ETA and ((g4s * K0).T * ETA * (g4s * K0))[0] == 0 and (g4s * K0)[1] != 0)

kk = s2_vec(K0 * K0.T)
ke1 = s2_vec(odot(K0, E1))
ke2 = s2_vec(odot(K0, E2))
kl = s2_vec(odot(K0, L0))
gv = GVEC


def S2P(p0):
    return [MS2.emb(0, v) for v in (kk, ke1, ke2, p0)]


def L2v(a, b):
    return l2_vec(wedge(a, b))


results = {}
ORDER = []


def run(key, mod, P, label, seed):
    r = analyse(mod, P, label, seed=seed)
    results[key] = r
    ORDER.append(key)
    return r


print("\n=== 1. Self-tests (answers known in advance)")
r = analyse(MS2, S2P(kl), "SELF-TEST 1: Sym^2 V_1 with P_k = k (.) V_1 (fib:thm:exchange(b): s = 100)", seed=11)
chk("self-test 1: s = 100 by both exact methods and in floating point; s_sym = 55",
    r['s'] == 100 and r['s_orbit'] == 100 and r['s_float'] == 100 and r['s_sym'] == 55 and r['agree'])
chk("self-test 1: P_k = k (.) V_1 (the span of T_{>0} and k(.)l equals the span of k(.)k, k(.)l, k(.)e1, k(.)e2); p-invariant",
    r['pinv'] and rank(S2P(kl) + [MS2.emb(0, s2_vec(odot(K0, x))) for x in (K0, L0, E1, E2)]) == 4)
results['SELF1'] = r
r = analyse(ML2, [ML2.emb(0, L2v(K0, x)) for x in (L0, E1, E2)],
            "SELF-TEST 2: two-form alone, P_k = k ^ V_1 (DISPOSITIONS_SF: 35 of 36, the Hodge pairing vanishes)", seed=12)
chk("self-test 2: s = 35 of 36 by both exact methods and in floating point; the kernel is one invariant symmetric form",
    r['s'] == 35 and r['s_orbit'] == 35 and r['s_float'] == 35 and r['inv_sym'][1] == 1 and r['dK'] == 1 and r['agree'])
results['SELF2'] = r
EXPECT_NFORMS = {'Sym^2 V_1': 2}
chk("Sym^2: 2 invariant symmetric forms listed; invariant elements of T (x) T: listed %d, exact count %d"
    % (len(MS2.inv_sym) + len(MS2.inv_anti), MS2.count_invariants()),
    len(MS2.forms) == 2 and len(MS2.inv_sym) + len(MS2.inv_anti) == MS2.count_invariants())
adm = find_admissible(MS2, S2P(kl))
chk("form finder on Sym^2, k (.) V_1: finds a multiple of G_{-1/2} of signature (6,4)",
    adm is not None and adm[1] == (6, 4) and adm[0][1] == -adm[0][0] / 2 and adm[0][0] > 0,
    "(%s)" % (fmt_form(MS2, adm[0]) if adm else "none"))
fd = psd_search(MS2, S2P(kl), tries=400)
print("    positive-semidefinite search on Sym^2, k (.) V_1 (signature of B, rank on P^perp, dim P cap P^perp, null): "
      + "; ".join("%s x%d" % (str(k_), v[0]) for k_, v in sorted(fd.items())))
chk("PSD search on Sym^2, k (.) V_1 finds the null case ((6,4), rank 2, radical 4) and the non-null case ((6,4), rank 3, radical 3)",
    ((6, 4), 2, 4, True) in fd and ((6, 4), 3, 3, False) in fd)

if SELFTEST:
    print("\nSELFTEST MODE: stopping before the test cases.  %d checks passed, failed: %s  (%.0f s)" % (NPASS, FAILS, time.time() - T00))
    sys.exit(0)

MLV = Module('Lambda^2 + V_1', ['L2', 'V'])
ML4 = Module('Lambda^2 + 4.1', ['L2', '1', '1', '1', '1'])
MVV = Module('V_1 + V_1 + 2.1', ['V', 'V', '1', '1'])
MV6 = Module('V_1 + 6.1', ['V'] + ['1'] * 6)
MMM = Module('M + M + 2.1', ['M', 'M', '1', '1'])
EXPECT_SYMFORMS = {MS2.name: 2, MLV.name: 3, ML4.name: 12, MVV.name: 6, MV6.name: 22, MMM.name: 5}
for m_ in (MS2, MLV, ML4, MVV, MV6, MMM):
    ni = m_.count_invariants()
    chk("%s: %d invariant symmetric forms on T (appendix table); invariant bilinear forms on T*: %d listed = %d exact; nilpotent null rotations"
        % (m_.name, len(m_.forms), len(m_.inv_sym) + len(m_.inv_anti), ni),
        len(m_.forms) == EXPECT_SYMFORMS[m_.name] and len(m_.inv_sym) + len(m_.inv_anti) == ni)
    print("      weights: " + wstr({a: m_.w.count(a) for a in set(m_.w)}))

w1 = L2v(K0, L0)
w2 = L2v(E1, E2)


def scal(mod, i):          # the i-th scalar summand (1-based)
    idx = [b for b, t in enumerate(mod.summ) if t == '1'][i - 1]
    return mod.unit(mod.offs[idx])


def add(*vs):
    return [sum(x) for x in zip(*vs)]


def mul(c, v):
    return [Fr(c) * x for x in v]


# ----------------------------------------------------------------------------------------------------------
print("\n=== 2. Completeness spot checks for Class A (the p-module generated by a nonzero P_{<0})")
ll = s2_vec(L0 * L0.T)
le1 = s2_vec(odot(L0, E1))
for nm, mod, vs in [
    ("Sym^2: l(x)l (weight -2)", MS2, [MS2.emb(0, ll)]),
    ("Sym^2: l(.)e1 (weight -1)", MS2, [MS2.emb(0, le1)]),
    ("Lambda^2 + V_1: l^e1", MLV, [MLV.emb(0, L2v(L0, E1))]),
    ("Lambda^2 + V_1: l", MLV, [MLV.emb(1, L0)]),
    ("Lambda^2 + 4.1: l^e1", ML4, [ML4.emb(0, L2v(L0, E1))]),
    ("V_1 + 6.1: l", MV6, [MV6.emb(0, L0)]),
    ("V_1 + V_1 + 2.1: (l, 0)", MVV, [MVV.emb(0, L0)]),
    ("V_1 + V_1 + 2.1: (l, 2l)", MVV, [add(MVV.emb(0, L0), mul(2, MVV.emb(1, L0)))]),
    ("V_1 + V_1 + 2.1: (l, 0) and (0, l)", MVV, [MVV.emb(0, L0), MVV.emb(1, L0)]),
    ("M + M + 2.1: (z-, 0) (weight -1/2)", MMM, [MMM.unit(1)]),
    ("M + M + 2.1: (z-, z-)", MMM, [add(MMM.unit(1), MMM.unit(5))]),
    ("M + M + 2.1: (z-, i z-)", MMM, [add(MMM.unit(1), MMM.unit(7))]),
    ("M + M + 2.1: (z-, 0) and (0, z-)", MMM, [MMM.unit(1), MMM.unit(5)]),
]:
    U = p_generated(mod, vs)
    isL = len(max_inv_sub(mod, U)) == len(U)
    nl, ncs = nullable(mod, U)
    print("    %-40s generates a p-module of dim %d (weights %s); L-invariant: %s; null for some nondegenerate invariant form: %s"
          % (nm, len(U), wstr({a: rank([[u[i] for i in range(mod.n) if mod.w[i] == a] for u in U]) for a in set(mod.w)
                               if rank([[u[i] for i in range(mod.n) if mod.w[i] == a] for u in U])}), isL, nl))

# ----------------------------------------------------------------------------------------------------------
print("\n=== 3. CLASS A: the families that satisfy (N3a) and (N3b+) for a passing form")
CASES = []
for beta in [Fr(1), Fr(-1), Fr(2), Fr(-2), Fr(1, 3), Fr(-1, 3)]:
    b = sp.Rational(beta.numerator, beta.denominator)
    lam = -(1 + b**2) / (4 * b**2)
    CASES.append(("A1 beta=%s" % fmt_fr(beta), MS2, S2P(kl + (b - 1) / 2 * gv),
                  "A1  Sym^2 V_1, P = E_beta(k (.) V_1), beta = %s (null for G_lambda, lambda = %s)" % (fmt_fr(beta), lam)))
for (a_, b_) in [(1, 1), (1, -1), (1, 0), (0, 1), (2, 1)]:
    CASES.append(("A2 (%d,%d)" % (a_, b_), MLV, MLV.tpos() + [MLV.emb(0, a_ * w1 + b_ * w2)],
                  "A2  Lambda^2 + V_1, P = T_{>0} + R(%d k^l + %d e1^e2)" % (a_, b_)))
T4 = ML4.tpos()
CASES += [
    ("A3a", ML4, T4 + [ML4.emb(0, w1 + w2), add(scal(ML4, 3), scal(ML4, 4))],
     "A3a Lambda^2 + 4.1, P_0 = R(k^l + e1^e2) + R(s3 + s4)  (the paper's family)"),
    ("A3b", ML4, T4 + [add(ML4.emb(0, w1), scal(ML4, 1)), add(ML4.emb(0, w2), scal(ML4, 2))],
     "A3b Lambda^2 + 4.1, P_0 = graph: R(k^l + s1) + R(e1^e2 + s2)  (generic member, no scalar in P)"),
    ("A3b'", ML4, T4 + [add(ML4.emb(0, w1), scal(ML4, 1), scal(ML4, 3)), add(ML4.emb(0, w2), mul(2, scal(ML4, 2)), mul(-1, scal(ML4, 4)))],
     "A3b' Lambda^2 + 4.1, P_0 = R(k^l + s1 + s3) + R(e1^e2 + 2 s2 - s4)  (second generic member)"),
    ("A3c", ML4, T4 + [add(ML4.emb(0, w1), scal(ML4, 1)), scal(ML4, 2)],
     "A3c Lambda^2 + 4.1, P_0 = R(k^l + s1) + R s2"),
    ("A3c'", ML4, T4 + [add(ML4.emb(0, w1 + 2 * w2), scal(ML4, 1)), add(scal(ML4, 2), scal(ML4, 3))],
     "A3c' Lambda^2 + 4.1, P_0 = R(k^l + 2 e1^e2 + s1) + R(s2 + s3)"),
]
TV = MVV.tpos()
CASES += [
    ("A4a", MVV, TV + [MVV.emb(0, E1), MVV.emb(0, E2)], "A4a V_1+V_1+2.1, P_0 = (span(e1,e2), 0)  (the paper's family)"),
    ("A4a'", MVV, TV + [add(MVV.emb(0, E1), MVV.emb(1, E1)), add(MVV.emb(0, E2), MVV.emb(1, E2))],
     "A4a' V_1+V_1+2.1, P_0 = {(z, z)}  (another real line n = (1,1))"),
    ("A4b", MVV, TV + [add(MVV.emb(0, E1), MVV.emb(1, E2)), add(MVV.emb(0, E2), mul(-1, MVV.emb(1, E1)))],
     "A4b V_1+V_1+2.1, P_0 = {(z, i z)}: span((e1,e2), (e2,-e1))  (non-real complex line)"),
    ("A4b'", MVV, TV + [add(MVV.emb(0, E1), mul(-1, MVV.emb(1, E2))), add(MVV.emb(0, E2), MVV.emb(1, E1))],
     "A4b' V_1+V_1+2.1, P_0 = {(z, -i z)}"),
    ("A4c", MVV, [MVV.emb(0, x) for x in (K0, L0, E1, E2)], "A4c V_1+V_1+2.1, P = n (x) V_1 = first copy of V_1  (L-invariant; ambiguity b)"),
    ("A5", MV6, MV6.tpos() + [add(scal(MV6, 1), scal(MV6, 4)), add(scal(MV6, 2), scal(MV6, 5)), add(scal(MV6, 3), scal(MV6, 6))],
     "A5  V_1 + 6.1, P = R k + span(s1+s4, s2+s5, s3+s6)"),
    ("A6a", MMM, MMM.tpos(), "A6a M+M+2.1, P = T_{1/2}  (the paper's family)"),
    ("A6b", MMM, [MMM.unit(i) for i in range(4)], "A6b M+M+2.1, P = M_d, d = (1,0): the first copy of M  (L-invariant; ambiguity b)"),
    ("A6b'", MMM, [add(MMM.unit(0), MMM.unit(6)), add(MMM.unit(1), MMM.unit(7)), add(MMM.unit(2), mul(-1, MMM.unit(4))),
                   add(MMM.unit(3), mul(-1, MMM.unit(5)))], "A6b' M+M+2.1, P = M_d, d = (1,i): {(psi, i psi)}"),
]
seed = 100
for key, mod, P, label in CASES:
    seed += 1
    adm = find_admissible(mod, P)
    r = run(key, mod, P, label, seed)
    r['class'] = 'A'
    r['adm'] = adm is not None
    if adm:
        print("    ADMISSIBLE (N3a, N3b+): B = %s; signature %s; B on P^perp: %s (floating point for signs)"
              % (fmt_form(mod, adm[0]), adm[1], adm[2]))
    else:
        print("    NO ADMISSIBLE FORM FOUND for this plane (search of 6000 forms)")

# ----------------------------------------------------------------------------------------------------------
print("\n=== 4. CLASS B: healthy theories named in the paper")
PB1 = [MLV.emb(0, L2v(K0, x)) for x in (L0, E1, E2)] + [MLV.emb(1, K0)]
r = run("B1", MLV, PB1, "B1  Maxwell + two-form on Lambda^2 + V_1, P = (k ^ V_1) + R k", 201)
r['class'] = 'B'
Bh = sp.diag(L2met, -ETA)
sq, rad, isnull = perp_data(fl(Bh), np.array([[float(x) for x in p] for p in PB1]).T)
print("    with the healthy theory's form met[L2] - eta[V]: signature %s; B on P^perp %s; dim P cap P^perp = %d; P null: %s"
      % (sig(fl(Bh)), sq, rad, isnull))
print("    same plane as A2 (1,0): %s" % (rank(PB1 + MLV.tpos() + [MLV.emb(0, w1)]) == 4))
PB2 = [MV6.emb(0, K0)]
r = run("B2", MV6, PB2, "B2  Maxwell + six physical scalars on V_1 + 6.1, P = R k  (fails (N2): signature (9,1))", 202)
r['class'] = 'B'
Bh = sp.diag(-ETA, 1, 1, 1, 1, 1, 1)
sq, rad, isnull = perp_data(fl(Bh), np.array([[float(x) for x in p] for p in PB2]).T)
print("    with the form -eta + 1_6: signature %s; B on P^perp %s; dim P cap P^perp = %d; P null: %s" % (sig(fl(Bh)), sq, rad, isnull))
PB3 = S2P(gv)
r = run("B3", MS2, PB3, "B3  TDiff + Weyl on Sym^2 V_1, P = {k (.) xi : <k,xi> = 0} + R g", 203)
r['class'] = 'B'
chk("B3: {k(.)xi : <k,xi>=0} = span(k(.)k, k(.)e1, k(.)e2)", rank([MS2.emb(0, v) for v in (kk, ke1, ke2)] + [MS2.emb(0, s2_vec(odot(K0, K0)))]) == 3)

# ----------------------------------------------------------------------------------------------------------
print("\n=== 5. CLASS C (EXPLORATORY): four-planes with a positive-semidefinite exchange, nullness not assumed")
print("    Planes listed: P = T_{>0} + P_0 (P_0 a J-invariant subspace of T_0) and L-invariant four-planes, up to")
print("    automorphisms of T.  For each: is P null for some nondegenerate invariant form ('nullable'); the classes")
print("    (signature of B, rank of B on P^perp = rank of B^-1 on C, dim P cap P^perp, P null) found by a floating-point")
print("    search over 4000 invariant forms that are nondegenerate and positive semidefinite on P^perp; and s.")
V6T = MV6.tpos()
CC = [
    ("C-S2-gen", MS2, S2P(kl), "Sym^2: P_0 = R(k(.)l + c g), generic (= E_beta(k(.)V_1), beta != 0)", "SELF1"),
    ("C-S2-0", MS2, S2P(kl - gv / 2), "Sym^2: P_0 = R(k(.)l - g/2): P = traceless part of k (.) V_1, inside Y ('beta = 0')", None),
    ("C-S2-g", MS2, PB3, "Sym^2: P_0 = R g (= B3)", "B3"),
    ("C-LV-gen", MLV, PB1, "Lambda^2+V_1: P_0 a line of Lambda^2_0 (= A2 = B1 orbit)", "B1"),
    ("C-LV-V", MLV, [MLV.emb(1, x) for x in (K0, L0, E1, E2)], "Lambda^2+V_1: P = V_1 (L-invariant)", None),
    ("C-L4-LL", ML4, T4 + [ML4.emb(0, w1), ML4.emb(0, w2)], "Lambda^2+4.1: P_0 = Lambda^2_0 (P = Borel part of Lambda^2)", None),
    ("C-L4-ss", ML4, T4 + [scal(ML4, 1), scal(ML4, 2)], "Lambda^2+4.1: P_0 = two scalars", None),
    ("C-L4-wu", ML4, T4 + [ML4.emb(0, w1), scal(ML4, 1)], "Lambda^2+4.1: P_0 = R w + R u (= A3a orbit)", "A3a"),
    ("C-L4-w,w+u", ML4, T4 + [ML4.emb(0, w1), add(ML4.emb(0, w2), scal(ML4, 1))], "Lambda^2+4.1: P_0 = R w1 + R(w2 + u)", None),
    ("C-L4-w+u,u", ML4, T4 + [add(ML4.emb(0, w1), scal(ML4, 1)), scal(ML4, 2)], "Lambda^2+4.1: P_0 = R(w + u1) + R u2 (= A3c orbit)", "A3c"),
    ("C-L4-graph", ML4, T4 + [add(ML4.emb(0, w1), scal(ML4, 1)), add(ML4.emb(0, w2), scal(ML4, 2))], "Lambda^2+4.1: P_0 = graph (= A3b orbit)", "A3b"),
    ("C-VV-real", MVV, TV + [MVV.emb(0, E1), MVV.emb(0, E2)], "V+V+2.1: P_0 = n (x) span(e1,e2), n real (= A4a orbit)", "A4a"),
    ("C-VV-cplx", MVV, TV + [add(MVV.emb(0, E1), MVV.emb(1, E2)), add(MVV.emb(0, E2), mul(-1, MVV.emb(1, E1)))], "V+V+2.1: P_0 = {(z, iz)} (= A4b orbit)", "A4b"),
    ("C-VV-ss", MVV, TV + [scal(MVV, 1), scal(MVV, 2)], "V+V+2.1: P_0 = the two scalars", None),
    ("C-VV-nV", MVV, [MVV.emb(0, x) for x in (K0, L0, E1, E2)], "V+V+2.1: P = n (x) V_1 (= A4c orbit)", "A4c"),
    ("C-V6-eeu", MV6, V6T + [MV6.emb(0, E1), MV6.emb(0, E2), scal(MV6, 1)], "V+6.1: P = R k + span(e1,e2) + R s1", None),
    ("C-V6-uuu", MV6, V6T + [scal(MV6, 1), scal(MV6, 2), scal(MV6, 3)], "V+6.1: P = R k + three scalars (= A5 orbit)", "A5"),
    ("C-V6-V", MV6, [MV6.emb(0, x) for x in (K0, L0, E1, E2)], "V+6.1: P = V_1 (L-invariant)", None),
    ("C-MM-T", MMM, MMM.tpos(), "M+M+2.1: P = T_{1/2} (= A6a)", "A6a"),
    ("C-MM-Md", MMM, [MMM.unit(i) for i in range(4)], "M+M+2.1: P = M_d (= A6b)", "A6b"),
]
CSUM = []
seed = 300
for key, mod, P, label, reuse in CC:
    seed += 1
    print("\n*** %s: %s" % (key, label))
    dimP = rank(P)
    pinv = all(rank(P + [apply(X, p) for p in P]) == dimP for X in mod.ops)
    nl, ncs = nullable(mod, P)
    fd = psd_search(mod, P, seed=seed)
    print("    dim P = %d; p-invariant: %s; nullable (null for some nondegenerate invariant form): %s" % (dimP, pinv, nl))
    if fd:
        for k_, v in sorted(fd.items()):
            print("    PSD exchange found: signature of B %s, rank on P^perp %d, dim P cap P^perp %d, P null %s   (%d forms; e.g. B = %s)"
                  % (k_[0], k_[1], k_[2], k_[3], v[0], fmt_form(mod, v[1])))
    else:
        print("    no nondegenerate invariant form positive semidefinite on P^perp was found (4000 forms; not a proof)")
    nonnull64 = any(k_[0] == (6, 4) and not k_[3] for k_ in fd)
    nonnull_any = any(not k_[3] for k_ in fd)
    if reuse:
        r = results[reuse]
        print("    s = %d of %d (from case %s: same plane or same orbit under automorphisms)" % (r['s'], mod.n**2, reuse))
    else:
        r = run(key, mod, P, "%s  %s" % (key, label), seed)
        r['class'] = 'C'
    CSUM.append((key, label, nl, bool(fd), nonnull_any, nonnull64, r['s'], r['s_sym'], r['inv_all'], r['inter'], reuse))

# ----------------------------------------------------------------------------------------------------------
print("\n=== 6. SUMMARY")
PRED = {}
for b_ in ['1', '-1', '2', '-2', '1/3', '-1/3']:
    PRED["A1 beta=%s" % b_] = (100, 55, 0)
for ab in ['(1,1)', '(1,-1)', '(1,0)', '(0,1)', '(2,1)']:
    PRED["A2 %s" % ab] = (99, 54, 0)
PRED.update({"A3a": (80, 44, 1), "A3b": (92, 53, 0), "A3b'": (92, 53, 0), "A3c": (81, 45, 1), "A3c'": (81, 45, 1),
             "A4a": (91, 53, 0), "A4a'": (91, 53, 0), "A4b": (92, 53, 0), "A4b'": (92, 53, 0), "A4c": (36, 21, 4),
             "A5": (49, 28, 3), "A6a": (92, 53, 0), "A6b": (36, 21, 4), "A6b'": (36, 21, 4),
             "B1": (99, 54, 0), "B2": (100, 55, 0), "B3": (81, 45, 1),
             "C-S2-0": (100, None, None), "C-L4-LL": (92, None, None)})
print("case           module             dimP    s  s_sym s_anti  inv(all: total,vanishing)  inv(sym)   cap P  sum C  float(s; gap)        methods agree  admissible")
for key in ORDER:
    r = results[key]
    print("%-14s %-18s %3d  %4d  %4d  %4d      %-22s %-10s %3d   %3d    %3d; %.1e/%.1e   %-5s          %s"
          % (key, r['module'], r['dimP'], r['s'], r['s_sym'], r['s_anti'], str(r['inv_all']), str(r['inv_sym']), r['inter'], r['sumC'],
             r['s_float'], r['sv_last'], r['sv_next'], r['agree'], r.get('adm', '-')))
print("\nComparison with the frozen predictions (s, s_sym, dim of the intersection):")
misses = []
for key in ORDER:
    if key not in PRED:
        continue
    r = results[key]
    p = PRED[key]
    got = (r['s'], r['s_sym'], r['inter'])
    ok = all(pp is None or pp == gg for pp, gg in zip(p, got))
    if not ok:
        misses.append(key)
    print("  %-14s predicted %s   computed %s   %s" % (key, p, got, "ok" if ok else "MISS"))
print("  misses: %s" % (misses if misses else "none"))
print("\nClass C summary (key; nullable; PSD form found; non-null PSD form found; non-null with signature (6,4); s; s_sym; inv; cap P):")
for row in CSUM:
    print("  %-12s nullable=%-5s psd=%-5s nonnull=%-5s nonnull(6,4)=%-5s s=%3d s_sym=%2d inv=%s cap=%d   %s%s"
          % (row[0], row[2], row[3], row[4], row[5], row[6], row[7], row[8], row[9], row[1], ("  [s from %s]" % row[10]) if row[10] else ""))
passAB = [k_ for k_ in ORDER if results[k_].get('class') in ('A', 'B') and results[k_]['s'] == 100]
print("\nCases of Class A and B with s = 100 (UE holds): %s" % passAB)
print("Cases of Class A and B with s < 100 (UE fails): %s" % [k_ for k_ in ORDER if results[k_].get('class') in ('A', 'B') and results[k_]['s'] < 100])
print("Cases of Class A and B in which no invariant symmetric form vanishes (UE-inv, symmetric): %s"
      % [k_ for k_ in ORDER if results[k_].get('class') in ('A', 'B') and results[k_]['inv_sym'][1] == 0])
print("Cases of Class A and B with s_sym = 55 (UE-sym): %s" % [k_ for k_ in ORDER if results[k_].get('class') in ('A', 'B') and results[k_]['s_sym'] == 55])
print("Class C planes with s = 100: %s" % [row[0] for row in CSUM if row[6] == 100])
print("all exact methods agree in every case: %s" % all(results[k_]['agree'] for k_ in results))
print("floating-point rank equals the exact s in every case: %s" % all(results[k_]['s_float'] == results[k_]['s'] for k_ in results))
print("sum of C_k = n - intersection in every case: %s" % all(results[k_]['sumC'] == results[k_]['n'] - results[k_]['inter'] for k_ in results))
print("\n%d checks passed; failed: %s;  total time %.0f s" % (NPASS, FAILS if FAILS else "none", time.time() - T00))
