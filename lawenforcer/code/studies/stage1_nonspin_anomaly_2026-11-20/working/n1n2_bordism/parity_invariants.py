# parity_invariants.py (Test NSA, N4): name the filtration-0 classes in stem 5 found by ext_parity.py case (g).
# Ext^{0,5} is dual to H^5 / (twisted Sq1 H^4 + twisted Sq2 H^3): the Stiefel-Whitney numbers of (V_6, V_4) on a
# closed 5-manifold modulo the Wu relations Sq1 x = w_1(TM) x, Sq2 y = (w_2 + w_1^2)(TM) y that MSpin-type
# bordism sees in this range. EXPECTED: four independent numbers; w2w3(V_6) and w2w3(V_4) among them; the other
# two contain w_1(V_4) = w_1(TM). Which monomials: not predicted.
# Also prints the same for the orientable case (expected: exactly w2w3, w2pw3p).
from ext_a1 import Ring
from ext_parity import bo, thom_module

def quotient_basis(R, M, deg, prefer):
    span = {}
    def red(v):
        while v:
            p = v.bit_length() - 1
            if p in span:
                v ^= span[p]
            else:
                return v
        return 0
    def add(v):
        v = red(v)
        if v:
            span[v.bit_length() - 1] = v
            return True
        return False
    for i in range(M.dim(deg - 1)):
        add(M.ap(1, deg - 1, 1 << i))
    for i in range(M.dim(deg - 2)):
        add(M.ap(2, deg - 2, 1 << i))
    rank_img = len(span)
    names = []
    def mono_name(m):
        return "".join("%s%s " % (n, "^%d" % e if e > 1 else "") for n, e in zip(R.names, m) if e).strip()
    order = sorted(range(len(R.basis[deg])), key=lambda i: (prefer(mono_name(R.basis[deg][i])), i))
    for i in order:
        if add(1 << i):
            names.append(mono_name(R.basis[deg][i]))
    return len(R.basis[deg]), rank_img, names

D = 7
for label, o4 in (("orientable (V_4 oriented)", True), ("with the reflection (V_4 an O(4) bundle)", False)):
    g6, a1, a2 = bo("", 6, True); g4, b1, b2 = bo("p", 4, o4)
    a1.update(b1); a2.update(b2)
    R = Ring(g6 + g4, a1, a2, D)
    M = thom_module(R, [] if o4 else [{"w1p": 1}], [{"w2": 1}, {"w2p": 1}])
    pref = lambda s: 0 if s in ("w2 w3", "w2p w3p") else (1 if "w1p" not in s else 2)
    for deg in (2, 3, 4, 5):
        n, r, names = quotient_basis(R, M, deg, pref)
        print("%s  degree %d: dim H = %d, rank of Sq-image = %d, independent numbers: %s" % (label, deg, n, r, names))
    print()
