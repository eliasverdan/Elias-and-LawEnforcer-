# ext_parity.py  (Test NSA, N4): the same Ext_{A(1)} computation for the structures with a gauged reflection.
# Structure (record, parity scoping s.2.1): spin structure on TM + V_6 + V_4 with V_6 oriented and V_4 an O(4)
# bundle with w_1(V_4) = w_1(TM) (the reflection carries the left-right exchange). Spectrum:
# MSpin ^ S^{-10} MSO(6) ^ MO(4). Thom class: Sq1 U = w_1(V) U, Sq2 U = w_2(V) U.
#
# EXPECTED TO SHOW (written before the run):
#  (h) control: MSpin ^ S^{-10} MO(10) (Spin(10) with an O(10) reflection): stem 5 = one class (Z_2), as the
#      record's parity scoping argued and Wang-You (D.7) quote. No towers in stems 1..6 except none at all
#      (MO is a wedge of HZ_2's: everything in filtration 0).
#  (g) MSpin ^ S^{-10} MSO(6) ^ MO(4): NOT predicted firmly. Hand guess: at least Z_2^2 (the two orientable
#      classes should survive), possibly one or more new classes living on unorientable manifolds.
from math import comb
from ext_a1 import Ring, ext_table

def bo(sfx, n, oriented):
    lo = 2 if oriented else 1
    nm = lambda j: "w%d%s" % (j, sfx)
    gens = [(nm(j), j) for j in range(lo, n + 1)]
    has = lambda j: lo <= j <= n
    sq1, sq2 = {}, {}
    for j in range(lo, n + 1):
        l = []
        if has(1):
            l.append({nm(1): 2} if j == 1 else {nm(1): 1, nm(j): 1})
        if (j - 1) % 2 and has(j + 1):
            l.append({nm(j + 1): 1})
        sq1[nm(j)] = l
        l = []
        if j >= 2:
            l.append({nm(2): 2} if j == 2 else {nm(2): 1, nm(j): 1})
            if (j - 2) % 2 and has(1) and has(j + 1):
                l.append({nm(1): 1, nm(j + 1): 1})
            if comb(j - 1, 2) % 2 and has(j + 2):
                l.append({nm(j + 2): 1})
        sq2[nm(j)] = l
    return gens, sq1, sq2

def thom_module(R, w1, w2):
    """twist the ring module by a Thom class with Sq1 U = w1 U, Sq2 U = w2 U"""
    D = R.D
    W1, W2 = R._poly(w1), R._poly(w2)
    from ext_a1 import Module
    dims = {t: (len(R.basis[t]) if t <= D else 0) for t in range(0, D + 40)}
    def mask(p, t):
        if t > D:
            return 0
        v = 0
        for m in p:
            v |= 1 << R.pos[t][m]
        return v
    s1, s2 = {}, {}
    for t in range(0, D + 1):
        s1[t], s2[t] = [], []
        for m in R.basis[t]:
            a = R.sq1(m)
            s1[t].append(mask(a ^ R.mul(W1, {m}), t + 1))
            s2[t].append(mask(R.sq2(m) ^ R.mul(W1, a) ^ R.mul(W2, {m}), t + 2))
    return Module(dims, s1, s2)

if __name__ == "__main__":
    D, T, SMAX = 9, 16, 8
    g, s1, s2 = bo("", 10, False)
    R = Ring(g, s1, s2, D); M = thom_module(R, [{"w1": 1}], [{"w2": 1}]); M.check(D - 3)
    ext_table(M, T, SMAX, "(h) control: Spin(10) with an O(10) reflection: BO(10) twisted by V_10")
    g6, a1, a2 = bo("", 6, True); g4, b1, b2 = bo("p", 4, False)
    a1.update(b1); a2.update(b2)
    R = Ring(g6 + g4, a1, a2, D)
    M = thom_module(R, [{"w1p": 1}], [{"w2": 1}, {"w2p": 1}]); M.check(D - 3)
    print("   (g) dims of H^k, k=0..7:", [len(R.basis[k]) for k in range(8)])
    ext_table(M, T, SMAX, "(g) G_PS with the left-right reflection: BSO(6)xBO(4) twisted by V_6+V_4")
    # orientable control through the same code path: must reproduce ext_a1 case (d)
    g6, a1, a2 = bo("", 6, True); g4, b1, b2 = bo("p", 4, True)
    a1.update(b1); a2.update(b2)
    R = Ring(g6 + g4, a1, a2, D)
    M = thom_module(R, [], [{"w2": 1}, {"w2p": 1}]); M.check(D - 3)
    ext_table(M, T, SMAX, "(d') same code path, orientable: must equal ext_a1 case (d)")
