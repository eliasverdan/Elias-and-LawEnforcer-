"""Scoping BOR: Adams E_2 = Ext_{A(1)}(H^*(X), F_2) for ko ^ X = MSpin ^ X (t-s < 8).

X = Thom spectrum (desuspended) of a virtual bundle V over a product of BO(n)/BSO(n).
H^*(X) = H^*(BG) . U, Sq^i U = w_i(V) U.  Own code: Wu formula, Cartan formula, minimal resolution over A(1).
Output: dims of Ext^{s,t}, h0 / h1 products, h0-tower decomposition per stem n = t - s.
Usage: py -3.11 bor_ext.py [controls|targets|all]
"""
import sys, json, itertools
from functools import lru_cache

# ---------------------------------------------------------------- polynomial ring of SW classes over F_2
class Ring:
    def __init__(self, bundles, maxdeg):
        # bundles: list of (rank, oriented)
        self.bundles = bundles
        self.vars = []  # (bundle, k)
        for b, (r, o) in enumerate(bundles):
            for k in range(2 if o else 1, r + 1):
                self.vars.append((b, k))
        self.vdeg = [k for (b, k) in self.vars]
        self.vidx = {v: i for i, v in enumerate(self.vars)}
        self.nv = len(self.vars)
        self.maxdeg = maxdeg
        self.basis = {d: [] for d in range(maxdeg + 1)}
        self._enum((), 0, 0)
        for d in self.basis:
            self.basis[d].sort()
        self.index = {d: {m: i for i, m in enumerate(self.basis[d])} for d in self.basis}
        self._sq = {}

    def _enum(self, prefix, i, deg):
        if i == self.nv:
            self.basis[deg].append(prefix)
            return
        e = 0
        while deg + e * self.vdeg[i] <= self.maxdeg:
            self._enum(prefix + (e,), i + 1, deg + e * self.vdeg[i])
            e += 1

    def deg(self, m):
        return sum(e * d for e, d in zip(m, self.vdeg))

    def one(self):
        return {tuple([0] * self.nv)}

    def w(self, b, j):
        r, o = self.bundles[b]
        if j == 0:
            return self.one()
        if j < 0 or j > r or (o and j == 1):
            return set()
        m = [0] * self.nv
        m[self.vidx[(b, j)]] = 1
        return {tuple(m)}

    @staticmethod
    def add(p, q):
        return p ^ q

    def mul(self, p, q):
        out = set()
        for a in p:
            for b in q:
                m = tuple(x + y for x, y in zip(a, b))
                if self.deg(m) <= self.maxdeg:
                    out ^= {m}
        return out

    def sq_w(self, i, b, j):
        """Sq^i w_j(bundle b) by the Wu formula."""
        if i == 0:
            return self.w(b, j)
        if i > j:
            return set()
        out = set()
        for t in range(i + 1):
            n, k = j - i + t - 1, t
            if k == 0:
                c = 1
            elif n < k or n < 0:
                c = 0
            else:
                c = 1 if (k & ~n) == 0 else 0  # Lucas: C(n,k) odd iff k subset of n
            if c:
                out ^= self.mul(self.w(b, i - t), self.w(b, j + t))
        return out

    def sq(self, m):
        """(Sq^0, Sq^1, Sq^2) of a monomial, via Cartan."""
        if m in self._sq:
            return self._sq[m]
        if sum(m) == 0:
            res = (self.one(), set(), set())
        else:
            i = next(k for k, e in enumerate(m) if e > 0)
            b, j = self.vars[i]
            rest = list(m); rest[i] -= 1; rest = tuple(rest)
            x0, x1, x2 = self.w(b, j), self.sq_w(1, b, j), self.sq_w(2, b, j)
            y0, y1, y2 = self.sq(rest)
            s1 = self.mul(x1, y0) ^ self.mul(x0, y1)
            s2 = self.mul(x2, y0) ^ self.mul(x1, y1) ^ self.mul(x0, y2)
            res = ({m}, s1, s2)
        self._sq[m] = res
        return res

# ---------------------------------------------------------------- A(1)-modules as bit matrices
class Module:
    """dims[d]; sq1[d][i] = bitmask in degree d+1; sq2[d][i] = bitmask in degree d+2."""
    def __init__(self, T):
        self.T = T
        self.dims = [0] * (T + 1)
        self.sq1 = [[] for _ in range(T + 1)]
        self.sq2 = [[] for _ in range(T + 1)]

    def apply(self, op, d, v):
        """apply Sq^op (1 or 2) to bitmask v in degree d."""
        mat = self.sq1 if op == 1 else self.sq2
        if d + op > self.T:
            return 0
        out = 0
        i = 0
        while v:
            if v & 1:
                out ^= mat[d][i]
            v >>= 1; i += 1
        return out

    def word(self, w, d, v):
        """w = list of ops applied right-to-left as written, i.e. w=[1,2] means Sq1 Sq2 v."""
        for op in reversed(w):
            if v == 0:
                return 0
            v = self.apply(op, d, v); d += op
            if d > self.T:
                return 0
        return v

def thom_module(bundles, vmult, T, shift=0):
    """H^*(BG) . U truncated at degree T (degree of U = 0).  V = sum_b vmult[b] * bundle_b (virtual allowed via
    the total SW class)."""
    R = Ring(bundles, T)
    # total SW class of V up to degree 2
    wV = R.one()
    for b, mlt in enumerate(vmult):
        wb = set()
        for j in range(0, 3):
            wb ^= R.w(b, j)
        if mlt >= 0:
            for _ in range(mlt):
                wV = R.mul(wV, wb)
        else:  # inverse up to degree 2: (1+x1+x2)^{-1} = 1 + x1 + (x1^2 + x2)
            w1, w2 = R.w(b, 1), R.w(b, 2)
            inv = R.one() ^ w1 ^ R.mul(w1, w1) ^ w2
            for _ in range(-mlt):
                wV = R.mul(wV, inv)
    w1V = {m for m in wV if R.deg(m) == 1}
    w2V = {m for m in wV if R.deg(m) == 2}
    M = Module(T)
    for d in range(T + 1):
        M.dims[d] = len(R.basis[d])
    def tomask(p, d):
        out = 0
        for m in p:
            assert R.deg(m) == d
            out ^= 1 << R.index[d][m]
        return out
    for d in range(T + 1):
        for m in R.basis[d]:
            s0, s1, s2 = R.sq(m)
            # Sq1(mU) = (Sq1 m + m w1V) U ; Sq2(mU) = (Sq2 m + Sq1 m w1V + m w2V) U
            if d + 1 <= T:
                p1 = s1 ^ R.mul({m}, w1V)
                M.sq1[d].append(tomask(p1, d + 1))
            else:
                M.sq1[d].append(0)
            if d + 2 <= T:
                p2 = s2 ^ R.mul(s1, w1V) ^ R.mul({m}, w2V)
                M.sq2[d].append(tomask(p2, d + 2))
            else:
                M.sq2[d].append(0)
    M.ring = R
    return M

def check_relations(M):
    """C0: Sq1Sq1 = 0, Sq2Sq2 = Sq1Sq2Sq1 on every basis element (where defined)."""
    bad = 0
    for d in range(M.T + 1):
        for i in range(M.dims[d]):
            v = 1 << i
            if d + 2 <= M.T and M.word([1, 1], d, v) != 0:
                bad += 1
            if d + 4 <= M.T and M.word([2, 2], d, v) != M.word([1, 2, 1], d, v):
                bad += 1
    return bad

# ---------------------------------------------------------------- A(1) basis: words (applied right-to-left)
A1 = [((), 0), ((1,), 1), ((2,), 2), ((1, 2), 3), ((2, 1), 3), ((1, 2, 1), 4), ((2, 1, 2), 5), ((1, 2, 1, 2), 6)]
# left multiplication tables: Sq1 * e_k, Sq2 * e_k  (index or None)
L1 = {0: 1, 1: None, 2: 3, 3: None, 4: 5, 5: None, 6: 7, 7: None}
L2 = {0: 2, 1: 4, 2: 5, 3: 6, 4: None, 5: 7, 6: None, 7: None}

# ---------------------------------------------------------------- linear algebra over F_2 with int bitmasks
class Echelon:
    """Incremental echelon basis with coordinates relative to an ordered list of inserted vectors."""
    def __init__(self):
        self.rows = {}  # pivot -> (vec, coordmask)
        self.n = 0
    def reduce(self, v):
        c = 0
        while v:
            p = v.bit_length() - 1
            if p in self.rows:
                rv, rc = self.rows[p]
                v ^= rv; c ^= rc
            else:
                return v, c
        return 0, c
    def insert(self, v):
        """returns True if independent (and records it as coordinate index self.n)."""
        r, c = self.reduce(v)
        if r == 0:
            return False
        c ^= 1 << self.n
        self.rows[r.bit_length() - 1] = (r, c)
        self.n += 1
        return True
    def coords(self, v):
        r, c = self.reduce(v)
        assert r == 0, "vector not in span"
        return c  # coordinates w.r.t. inserted vectors (as reduce gives c with v = sum ... ) see note

# note on coords: insert stores r = v_n + (combination of earlier inserted vectors) with coordmask; reduce(v) returns c
# such that v = sum_{i in c} v_i when the residue is zero.  (rows store (r, c) with r = sum_{i in c} v_i.)

def kernel_of(columns, nsrc):
    """columns[i] = image bitmask of source basis i.  Returns kernel basis as source bitmasks."""
    E = {}
    ker = []
    for i in range(nsrc):
        v = columns[i]; c = 1 << i
        while v:
            p = v.bit_length() - 1
            if p in E:
                rv, rc = E[p]; v ^= rv; c ^= rc
            else:
                E[p] = (v, c); break
        if v == 0:
            ker.append(c)
    return ker

# ---------------------------------------------------------------- free modules and the resolution
class Free:
    def __init__(self, gens, T):
        self.gens = gens  # list of degrees
        self.T = T
        self.basis = [[] for _ in range(T + 1)]  # list of (g, k)
        for g, dg in enumerate(gens):
            for k, (w, dw) in enumerate(A1):
                if dg + dw <= T:
                    self.basis[dg + dw].append((g, k))
        self.idx = [{b: i for i, b in enumerate(self.basis[t])} for t in range(T + 1)]
        self.dims = [len(b) for b in self.basis]
    def act(self, op, t, v):
        L = L1 if op == 1 else L2
        if t + op > self.T:
            return 0
        out = 0; i = 0
        while v:
            if v & 1:
                g, k = self.basis[t][i]
                k2 = L[k]
                if k2 is not None:
                    out ^= 1 << self.idx[t + op][(g, k2)]
            v >>= 1; i += 1
        return out

def as_module_free(F):
    M = Module(F.T)
    for t in range(F.T + 1):
        M.dims[t] = F.dims[t]
        M.sq1[t] = [F.act(1, t, 1 << i) for i in range(F.dims[t])]
        M.sq2[t] = [F.act(2, t, 1 << i) for i in range(F.dims[t])]
    return M

def resolve(M, S, label=""):
    """Minimal resolution of module M (degrees 0..T) up to homological degree S.
    Returns gens[s] = list of degrees, dmaps[s][g] = image of generator g of F_s in F_{s-1} (bitmask) for s >= 1."""
    T = M.T
    gens_all, d_all, frees = [], [], []
    N = M          # current module to cover
    Nvec = None    # for s >= 1: list per degree of kernel basis vectors (bitmasks in F_{s-1})
    for s in range(S + 1):
        # 1. minimal generators of N degree by degree
        gens, images = [], []
        for t in range(T + 1):
            dec = Echelon()
            for i in range(N.dims[t - 1] if t >= 1 else 0):
                dec.insert(N.sq1[t - 1][i])
            for i in range(N.dims[t - 2] if t >= 2 else 0):
                dec.insert(N.sq2[t - 2][i])
            for i in range(N.dims[t]):
                if dec.insert(1 << i):
                    gens.append(t); images.append((t, 1 << i))
        F = Free(gens, T)
        # 2. the map eps: F -> N, degree by degree; kernel
        cols = [[] for _ in range(T + 1)]
        for t in range(T + 1):
            for (g, k) in F.basis[t]:
                tg, vg = images[g]
                w, dw = A1[k]
                cols[t].append(N.word(list(w), tg, vg))
        gens_all.append(gens)
        # record d: generator g of F_s -> vector in F_{s-1} (via Nvec)
        if s >= 1:
            dm = []
            for g in range(len(gens)):
                tg, vg = images[g]
                # vg is a bitmask in N's basis of degree tg; convert to F_{s-1} vector
                vec = 0; i = 0; v = vg
                while v:
                    if v & 1:
                        vec ^= Nvec[tg][i]
                    v >>= 1; i += 1
                dm.append((tg, vec))
            d_all.append(dm)
        else:
            d_all.append(None)
        frees.append(F)
        if s == S:
            break
        # 3. kernel as a module
        K = Module(T)
        Kvec = []
        ech = []
        for t in range(T + 1):
            kb = kernel_of(cols[t], F.dims[t])
            Kvec.append(kb)
            K.dims[t] = len(kb)
            e = Echelon()
            for v in kb:
                e.insert(v)
            ech.append(e)
        for t in range(T + 1):
            for op, mat in ((1, K.sq1), (2, K.sq2)):
                row = []
                for v in Kvec[t]:
                    if t + op > T:
                        row.append(0); continue
                    w = F.act(op, t, v)
                    row.append(ech[t + op].coords(w))
                mat[t] = row
        N, Nvec = K, Kvec
    return gens_all, d_all, frees

def ext_chart(gens_all, d_all, frees, nmax):
    S = len(gens_all) - 1
    chart = {}
    for s in range(S + 1):
        for g, t in enumerate(gens_all[s]):
            chart.setdefault((s, t), []).append(g)
    # h0, h1 products: h_i * g^* (in s) = sum over g' in s+1 with coefficient of (g, Sq^i) in d g'
    def prod(op):
        k_op = 1 if op == 1 else 2
        P = {}
        for s in range(S):
            F = frees[s]
            for gp, (tg, vec) in enumerate(d_all[s + 1]):
                for g, tgg in enumerate(gens_all[s]):
                    if tgg + k_op != tg:
                        continue
                    key = (g, k_op)
                    if key in F.idx[tg] and (vec >> F.idx[tg][key]) & 1:
                        P.setdefault((s, g), []).append(gp)
        return P
    return chart, prod(1), prod(2)

def stem_groups(gens_all, h0, nmax, S):
    """per stem n: list of (s, #classes); h0-tower decomposition assuming no differentials."""
    out = {}
    for n in range(nmax + 1):
        cls = [(s, g) for s in range(S + 1) for g, t in enumerate(gens_all[s]) if t - s == n]
        # build h0 as a map on the stem's classes
        index = {c: i for i, c in enumerate(cls)}
        mat = []
        for c in cls:
            tgt = 0
            for gp in h0.get(c, []):
                cp = (c[0] + 1, gp)
                if cp in index:
                    tgt |= 1 << index[cp]
            mat.append(tgt)
        def apply(v):
            o = 0; i = 0
            while v:
                if v & 1:
                    o ^= mat[i]
                v >>= 1; i += 1
            return o
        # ranks of h0^j
        def rank(vs):
            e = Echelon(); r = 0
            for v in vs:
                if e.insert(v):
                    r += 1
            return r
        vecs = [1 << i for i in range(len(cls))]
        ranks = []
        for j in range(S + 3):
            ranks.append(rank(vecs))
            vecs = [apply(v) for v in vecs]
        towers = {}
        for k in range(1, S + 2):
            cnt = ranks[k - 1] - 2 * ranks[k] + (ranks[k + 1] if k + 1 < len(ranks) else 0)
            if cnt:
                towers[k] = cnt
        bys = {}
        for (s, g) in cls:
            bys[s] = bys.get(s, 0) + 1
        out[n] = {"classes_by_s": bys, "h0_towers_len:count": towers,
                  "reaches_top_s": any(s == S for (s, g) in cls)}
    return out

STRUCTURES = {
    # name: (bundles, vmult, note)
    "Spin":            ([], [], "X = S^0"),
    "Pin+":            ([(1, False)], [3], "V = 3L over BO(1)"),
    "Pin-":            ([(1, False)], [1], "V = L over BO(1)"),
    "Spin_x_Z2_SU2":   ([(3, True)], [1], "V = E_3 over BSO(3)"),
    "G10":             ([(10, False)], [1], "V = V_10 over BO(10)"),
    "PS_orientable":   ([(6, True), (4, True)], [1, 1], "V = V_6 + V_4 over BSO(6) x BSO(4)"),
    "H_min":           ([(6, True), (4, False)], [1, 1], "V = V_6 + V_4 over BSO(6) x BO(4)"),
    "H_D":             ([(6, False), (4, False)], [1, 1], "V = V_6 + V_4 over BO(6) x BO(4)"),
}
CONTROLS = ["Spin", "Pin+", "Pin-", "Spin_x_Z2_SU2", "G10", "PS_orientable"]
TARGETS = ["H_min", "H_D"]

def run(name, S=7, nmax=6):
    bundles, vmult, note = STRUCTURES[name]
    T = S + nmax + 1
    M = thom_module(bundles, vmult, T)
    bad = check_relations(M)
    gens_all, d_all, frees = resolve(M, S)
    chart, h0, h1 = ext_chart(gens_all, d_all, frees, nmax)
    sg = stem_groups(gens_all, h0, nmax, S)
    res = {"name": name, "note": note, "T": T, "S": S, "C0_relation_failures": bad,
           "module_dims": M.dims, "stems": {}}
    for n in range(nmax + 1):
        res["stems"][n] = sg[n]
    return res, (gens_all, d_all, frees, h0, h1, M)

def fmt(res):
    lines = [f"== {res['name']}  ({res['note']}), truncation T={res['T']}, s<={res['S']}; C0 failures: "
             f"{res['C0_relation_failures']}"]
    for n, st in res["stems"].items():
        lines.append(f"  t-s={n}: classes by s {st['classes_by_s']}  h0-towers {st['h0_towers_len:count']}"
                     f"{'  (a tower reaches s_max: Z candidate)' if st['reaches_top_s'] else ''}")
    return "\n".join(lines)

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    names = CONTROLS if which == "controls" else TARGETS if which == "targets" else CONTROLS + TARGETS
    allres = {}
    for nm in names:
        r, _ = run(nm)
        allres[nm] = r
        print(fmt(r), flush=True)
    with open(f"bor_ext_output_{which}.json", "w") as f:
        json.dump(allres, f, indent=1, default=str)
