# ext_a1.py  (Test NSA, N2): Ext_{A(1)}(H^*(Y; Z_2), Z_2) by a minimal resolution, for the Thom spectra / classifying
# spaces Y whose ko-homology gives the bordism groups in degrees < 8 (MSpin -> ko is an equivalence below degree 8).
# Adams grading: stem n = t - s, filtration s. A class at every s (joined by h0) is a Z; isolated classes are Z_2's.
#
# EXPECTED TO SHOW (written before the run; hand predictions):
#  (a) control, Spin x_{Z2} Spin(10)  [BSO(10), twisted by V_10]:  stem 5: exactly one class (Z_2, w2w3).
#      (Wang-Wen-Witten: Z_2.)  stem 4: two towers (Z^2).
#  (b) control, Spin x_{Z2} SU(2)     [BSO(3), twisted by V_3]:    stem 5: two classes (Z_2^2: old Witten + w2w3);
#      stem 4: two towers.  (My recollection of Freed-Hopkins / Wang-Wen-Witten.)
#  (c) control, Spin x SU(2)          [BSU(2), untwisted]:         stem 5: one class (Witten), stem 4: two towers.
#  (d) Spin x_{Z2} G_PS               [BSO(6)xBSO(4), twisted by V_6+V_4]: stem 5: exactly two classes, both in
#      filtration 0 (Z_2^2: w2w3(V_6), w2w3(V_4)); stem 4: four towers; stem 6: no tower (no perturbative
#      anomaly polynomial without ... actually stem 6 towers = degree-6 anomaly polynomials: expect 1 (SU(4)^3)).
#      This is the hand result (Wall splitting of MSO); (d) is the independent check.
#  (e) Spin x G_PS                    [BG_PS, untwisted; H^* = Z_2[w2,w3,w4,w6,w4'] below degree 8]:
#      stem 5: not firmly predicted; guess 0.
#  (f) Spin x SU(4)xSU(2)xSU(2)       [untwisted]: stem 5: two classes (two Witten anomalies); stem 6: one tower.
# Truncation: the module is cut at degree D (quotient module); Ext is then exact for stems <= D - 2.
import sys
from math import comb

# ---------------- polynomial rings over F_2 with Sq^1, Sq^2 ----------------
class Ring:
    def __init__(self, gens, sq1, sq2, D):
        """gens: list of (name, degree); sq1/sq2: dict name -> list of monomials (dict name->exp)"""
        self.names = [g[0] for g in gens]
        self.deg = [g[1] for g in gens]
        self.idx = {n: i for i, n in enumerate(self.names)}
        self.D = D
        self.n = len(gens)
        self.sq1g = [self._poly(sq1.get(n, [])) for n in self.names]
        self.sq2g = [self._poly(sq2.get(n, [])) for n in self.names]
        self.memo1, self.memo2 = {}, {}
        self.basis = {d: [] for d in range(D + 3)}
        self._enum((0,) * self.n, 0, 0)
        self.pos = {d: {m: i for i, m in enumerate(self.basis[d])} for d in self.basis}

    def _poly(self, monos):
        s = set()
        for m in monos:
            e = [0] * self.n
            for k, v in m.items():
                e[self.idx[k]] += v
            s ^= {tuple(e)}
        return frozenset(s)

    def _enum(self, e, start, d):
        self.basis[d].append(e)
        for i in range(start, self.n):
            if d + self.deg[i] <= self.D + 2:
                e2 = list(e); e2[i] += 1
                self._enum(tuple(e2), i, d + self.deg[i])

    def mul(self, p, q):
        out = set()
        for a in p:
            for b in q:
                out ^= {tuple(x + y for x, y in zip(a, b))}
        return frozenset(out)

    def mdeg(self, m):
        return sum(e * d for e, d in zip(m, self.deg))

    def sq1(self, m):
        if m in self.memo1:
            return self.memo1[m]
        if not any(m):
            r = frozenset()
        else:
            i = next(k for k in range(self.n) if m[k])
            rest = list(m); rest[i] -= 1; rest = tuple(rest)
            x = tuple(1 if k == i else 0 for k in range(self.n))
            r = self.mul(self.sq1g[i], {rest}) ^ self.mul({x}, self.sq1(rest))
        self.memo1[m] = r
        return r

    def sq1p(self, p):
        out = set()
        for m in p:
            out ^= self.sq1(m)
        return frozenset(out)

    def sq2(self, m):
        if m in self.memo2:
            return self.memo2[m]
        if not any(m):
            r = frozenset()
        else:
            i = next(k for k in range(self.n) if m[k])
            rest = list(m); rest[i] -= 1; rest = tuple(rest)
            x = tuple(1 if k == i else 0 for k in range(self.n))
            r = (self.mul(self.sq2g[i], {rest}) ^ self.mul(self.sq1g[i], self.sq1(rest))
                 ^ self.mul({x}, self.sq2(rest)))
        self.memo2[m] = r
        return r

    def module(self, twist=None):
        """A(1)-module on the ring cut at degree D; twist = polynomial w_2(V) for the Thom class"""
        D = self.D
        dims = {t: (len(self.basis[t]) if t <= D else 0) for t in range(0, D + 40)}
        s1, s2 = {}, {}
        tw = self._poly(twist) if twist else None
        def mask(p, t):
            if t > D:
                return 0
            v = 0
            for m in p:
                v |= 1 << self.pos[t][m]
            return v
        for t in range(0, D + 1):
            s1[t] = [mask(self.sq1(m), t + 1) for m in self.basis[t]]
            s2[t] = []
            for m in self.basis[t]:
                p = self.sq2(m)
                if tw is not None:
                    p = p ^ self.mul(tw, {m})
                s2[t].append(mask(p, t + 2))
        return Module(dims, s1, s2)

# ---------------- A(1) ----------------
A1DEG = [0, 1, 2, 3, 3, 4, 5, 6]
# words applied right to left: e3 = Sq1 Sq2, e4 = Sq2 Sq1, e5 = Sq1 Sq2 Sq1, e6 = Sq2 Sq1 Sq2, e7 = Sq1 Sq2 Sq1 Sq2
A1WORD = [[], [1], [2], [1, 2], [2, 1], [1, 2, 1], [2, 1, 2], [1, 2, 1, 2]]
L1 = [1, None, 3, None, 5, None, 7, None]   # Sq1 * e_i
L2 = [2, 4, 5, 6, None, 7, None, None]      # Sq2 * e_i

class Module:
    def __init__(self, dims, s1, s2):
        self.dims, self.s1, self.s2 = dims, s1, s2
    def dim(self, t):
        return self.dims.get(t, 0)
    def ap(self, which, t, v):
        tab = self.s1 if which == 1 else self.s2
        if v == 0 or t not in tab:
            return 0
        out, i, col = 0, 0, tab[t]
        while v:
            if v & 1:
                out ^= col[i]
            v >>= 1; i += 1
        return out
    def word(self, a, t, v):
        for w in reversed(A1WORD[a]):
            v = self.ap(w, t, v)
            t += w
        return v
    def check(self, T):
        for t in range(0, T + 1):
            for i in range(self.dim(t)):
                v = 1 << i
                assert self.ap(1, t + 1, self.ap(1, t, v)) == 0, "Sq1Sq1"
                a = self.ap(2, t + 2, self.ap(2, t, v))
                b = self.ap(1, t + 3, self.ap(2, t + 1, self.ap(1, t, v)))
                assert a == b, "Sq2Sq2 = Sq1Sq2Sq1"

def resolve_step(K, T):
    """minimal free cover F -> K up to degree T; returns gens [(deg, image)], kernel module, and for each gen
    its image (used by the caller for h0/h1 links)"""
    gens = []
    fbasis = {}     # t -> list of (g, a)
    kerb = {}       # t -> list of bitmasks over fbasis[t], fully reduced
    kerpiv = {}
    for t in range(0, T + 1):
        fb = [(g, a) for g, (d, x) in enumerate(gens) for a in range(8) if A1DEG[a] == t - d]
        piv = {}
        kernel = []
        for i, (g, a) in enumerate(fb):
            d, x = gens[g]
            v, c = K.word(a, d, x), 1 << i
            while v:
                p = v.bit_length() - 1
                if p in piv:
                    v ^= piv[p][0]; c ^= piv[p][1]
                else:
                    piv[p] = (v, c); break
            if v == 0:
                kernel.append(c)
        for j in range(K.dim(t)):
            v = 1 << j
            c = 0
            while v:
                p = v.bit_length() - 1
                if p in piv:
                    v ^= piv[p][0]; c ^= piv[p][1]
                else:
                    break
            if v:
                gens.append((t, 1 << j))
                fb.append((len(gens) - 1, 0))
                piv[v.bit_length() - 1] = (v, c ^ (1 << (len(fb) - 1)))
        # fully reduce the kernel basis
        red, pv = [], []
        for c in kernel:
            for r, p in zip(red, pv):
                if (c >> p) & 1:
                    c ^= r
            if c:
                p = c.bit_length() - 1
                for k in range(len(red)):
                    if (red[k] >> p) & 1:
                        red[k] ^= c
                red.append(c); pv.append(p)
        fbasis[t], kerb[t], kerpiv[t] = fb, red, pv
    # kernel module
    dims = {t: len(kerb[t]) for t in kerb}
    def fsq(which, t, c):
        tab = L1 if which == 1 else L2
        tgt = t + which
        if tgt > T:
            return None
        index = {ga: i for i, ga in enumerate(fbasis[tgt])}
        out, i = 0, 0
        while c:
            if c & 1:
                g, a = fbasis[t][i]
                b = tab[a]
                if b is not None:
                    out ^= 1 << index[(g, b)]
            c >>= 1; i += 1
        return out
    def coords(t, c):
        v = 0
        for k, p in enumerate(kerpiv[t]):
            if (c >> p) & 1:
                v |= 1 << k
        chk = 0
        for k in range(len(kerb[t])):
            if (v >> k) & 1:
                chk ^= kerb[t][k]
        assert chk == c, "kernel not closed"
        return v
    s1, s2 = {}, {}
    for t in range(0, T + 1):
        if t + 1 <= T:
            s1[t] = [coords(t + 1, fsq(1, t, c)) for c in kerb[t]]
        if t + 2 <= T:
            s2[t] = [coords(t + 2, fsq(2, t, c)) for c in kerb[t]]
    return gens, Module(dims, s1, s2), fbasis, kerb

def ext_table(M, T, smax, label):
    print("=" * 100)
    print(label)
    K = M
    table = {}
    links = []
    prev = None
    for s in range(0, smax + 1):
        gens, Knext, fbasis, kerb = resolve_step(K, T)
        for gi, (d, x) in enumerate(gens):
            table.setdefault((d - s, s), []).append(gi)
            if prev is not None:
                pf, pk = prev
                # image of the generator in F_{s-1} coordinates
                c, k, img = x, 0, 0
                while c:
                    if c & 1:
                        img ^= pk[d][k]
                    c >>= 1; k += 1
                i = 0
                while img:
                    if img & 1:
                        g0, a = pf[d][i]
                        if a == 1:
                            links.append(("h0", s - 1, g0, s, gi))
                        if a == 2:
                            links.append(("h1", s - 1, g0, s, gi))
                    img >>= 1; i += 1
        prev = (fbasis, kerb)
        gensdeg = [g[0] for g in gens]
        if s == 0:
            g0deg = gensdeg
        K = Knext
        table[("deg", s)] = gensdeg
    for n in range(0, 8):
        row = []
        for s in range(0, smax + 1):
            k = len(table.get((n, s), []))
            row.append(str(k) if k else ".")
        print("  stem %d:  s=0..%d:  %s" % (n, smax, " ".join(row)))
    # h0 / h1 links among stems 4..6
    degs = table
    for kind, s0, g0, s1_, g1 in links:
        n0 = table[("deg", s0)][g0] - s0
        n1 = table[("deg", s1_)][g1] - s1_
        if 3 <= n0 <= 6 and s0 <= 2:
            print("    %s: (stem %d, s=%d, gen %d) -> (stem %d, s=%d, gen %d)" % (kind, n0, s0, g0, n1, s1_, g1))
    sys.stdout.flush()

def bso(names_suffix, n):
    """generators and Sq1, Sq2 (Wu formula) for H^*(BSO(n)); names w{j}{suffix}"""
    sfx = names_suffix
    gens = [("w%d%s" % (j, sfx), j) for j in range(2, n + 1)]
    sq1, sq2 = {}, {}
    for j in range(2, n + 1):
        nm = "w%d%s" % (j, sfx)
        sq1[nm] = [{"w%d%s" % (j + 1, sfx): 1}] if ((j - 1) % 2 and j + 1 <= n) else []
        l = [{"w2%s" % sfx: 1, nm: 1}] if j != 2 else [{nm: 2}]
        if comb(j - 1, 2) % 2 and j + 2 <= n:
            l.append({"w%d%s" % (j + 2, sfx): 1})
        sq2[nm] = l
    return gens, sq1, sq2

if __name__ == "__main__":
    D, T, SMAX = 9, 16, 8
    # (a) Spin x_{Z2} Spin(10)
    g, s1, s2 = bso("", 10)
    R = Ring(g, s1, s2, D); M = R.module(twist=[{"w2": 1}]); M.check(D - 3)
    ext_table(M, T, SMAX, "(a) Spin x_{Z2} Spin(10): BSO(10) twisted by V_10")
    # (b) Spin x_{Z2} SU(2)
    g, s1, s2 = bso("", 3)
    R = Ring(g, s1, s2, D); M = R.module(twist=[{"w2": 1}]); M.check(D - 3)
    ext_table(M, T, SMAX, "(b) Spin x_{Z2} SU(2): BSO(3) twisted by V_3")
    # (c) Spin x SU(2)
    R = Ring([("c2", 4)], {}, {}, D); M = R.module(); M.check(D - 3)
    ext_table(M, T, SMAX, "(c) Spin x SU(2): BSU(2) untwisted")
    # (d) Spin x_{Z2} G_PS
    g6, a1, a2 = bso("", 6); g4, b1, b2 = bso("p", 4)
    a1.update(b1); a2.update(b2)
    R = Ring(g6 + g4, a1, a2, D); M = R.module(twist=[{"w2": 1}, {"w2p": 1}]); M.check(D - 3)
    print("   (d) dims of H^k, k=0..7:", [len(R.basis[k]) for k in range(8)])
    ext_table(M, T, SMAX, "(d) Spin x_{Z2} G_PS: BSO(6)xBSO(4) twisted by V_6+V_4")
    # (e) Spin x G_PS: H^*(BG_PS) = Z2[w2,w3,w4,w6,w4p] in degrees <= 7 (w2p=w2, w3p=w3, w5=0)
    De = 7
    gens = [("w2", 2), ("w3", 3), ("w4", 4), ("w6", 6), ("w4p", 4)]
    e1 = {"w2": [{"w3": 1}]}
    e2 = {"w2": [{"w2": 2}], "w3": [{"w2": 1, "w3": 1}], "w4": [{"w2": 1, "w4": 1}, {"w6": 1}],
          "w6": [{"w2": 1, "w6": 1}], "w4p": [{"w2": 1, "w4p": 1}]}
    R = Ring(gens, e1, e2, De); M = R.module(); M.check(De - 3)
    ext_table(M, T, SMAX, "(e) Spin x G_PS: BG_PS untwisted (module exact in degrees <= 7; stems <= 5 exact)")
    # (f) Spin x SU(4)xSU(2)xSU(2)
    gens = [("c2", 4), ("c3", 6), ("c4", 8), ("a2", 4), ("b2", 4)]
    f2 = {"c2": [{"c3": 1}]}
    R = Ring(gens, {}, f2, D); M = R.module(); M.check(D - 3)
    ext_table(M, T, SMAX, "(f) Spin x SU(4)xSU(2)xSU(2): untwisted")
