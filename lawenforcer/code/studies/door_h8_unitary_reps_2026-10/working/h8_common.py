"""Shared helpers for the door-H8 scoping note (../NOTE.md; 16 Oct 2026).

Exact rational arithmetic (fractions.Fraction) for the root data, weights and multiplicities; SymPy is used in
the scripts for the symbolic identities. Conventions:
- Compact Cartan of so(6,4) = maximal torus of k = so(6) + so(4); orthonormal coordinates e1..e5, with e1, e2, e3
  in so(6) (the V+ block) and e4, e5 in so(4) (the V- block).
- Roots +-e_i +- e_j (i < j). A root is compact iff both indices lie in the same block.
- Compact positive system: e_i +- e_j (i < j <= 3) and e4 +- e5. rho_c = (2, 1, 0; 1, 0).
- K of Spin_0(6,4) is (Spin(6) x Spin(4))/Z2 = (SU(4) x SU(2)_L x SU(2)_R)/<(-1,-1,-1)> = G_PS. Its weight lattice is
  the D5 weight lattice P = Z^5 u (Z + 1/2)^5. SO_0(6,4) has the integral weights Z^5.
- Pati-Salam labels. so(6) highest weight (x1, x2, x3) -> SU(4) Dynkin labels [x2 + x3, x1 - x2, x2 - x3], so the 4
  of the family's (4,2,1) is (1/2, 1/2, 1/2). so(4) highest weight (x4, x5) -> (j_L, j_R) = ((x4 + x5)/2,
  (x4 - x5)/2). The family 16 = (4,2,1) + (4b,1,2) is the Spin(10) half-spin module with an even number of minus
  signs; the menu boson (10,1,3) has highest weight (1,1,1; 1,-1).
- The centre of Spin_0(6,4) is Z4 = <omega>, omega = exp(2 pi i varpi_5) with varpi_5 = (1/2,...,1/2); omega acts on
  a weight x by exp(pi i (x1 + ... + x5)), and omega^2 = c = exp(3 pi i (B - L)). See h8_group_facts.py, F1.
"""
from fractions import Fraction as Fr
from itertools import combinations, permutations, product

N = 5
SO6, SO4 = (0, 1, 2), (3, 4)


def V(*xs):
    return tuple(Fr(x) for x in xs)


ZERO = V(0, 0, 0, 0, 0)


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def sub(u, v):
    return tuple(a - b for a, b in zip(u, v))


def scal(s, u):
    return tuple(Fr(s) * a for a in u)


def dot(u, v):
    return sum((a * b for a, b in zip(u, v)), Fr(0))


def unit(i, s=1):
    return tuple(Fr(s) if k == i else Fr(0) for k in range(N))


ROOTS = []
for i, j in combinations(range(N), 2):
    for si, sj in product((1, -1), repeat=2):
        ROOTS.append(add(unit(i, si), unit(j, sj)))


def block(i):
    return 0 if i in SO6 else 1


def support(a):
    return [k for k in range(N) if a[k] != 0]


def is_compact(a):
    s = support(a)
    return block(s[0]) == block(s[1])


COMPACT = [a for a in ROOTS if is_compact(a)]
NONCOMPACT = [a for a in ROOTS if not is_compact(a)]
POS_C = []
for blk in (SO6, SO4):
    for i, j in combinations(blk, 2):
        POS_C += [sub(unit(i), unit(j)), add(unit(i), unit(j))]
RHO_C = scal(Fr(1, 2), tuple(sum(c) for c in zip(*POS_C)))
POS_6 = [a for a in POS_C if block(support(a)[0]) == 0]
POS_4 = [a for a in POS_C if block(support(a)[0]) == 1]
RHO_STD = V(4, 3, 2, 1, 0)
VARPI_16 = V(*[Fr(1, 2)] * 5)              # highest weight of the 16 (even number of minus signs)
VARPI_16B = V(*([Fr(1, 2)] * 4 + [Fr(-1, 2)]))


# ---------------------------------------------------------------- Weyl groups
def signed_perms(idx, even=True):
    """Signed permutations of the coordinates idx (other coordinates fixed), as functions on vectors."""
    out = []
    for perm in permutations(idx):
        for signs in product((1, -1), repeat=len(idx)):
            if even and signs.count(-1) % 2:
                continue
            out.append((perm, signs))
    return out


def act(elem, x, idx):
    perm, signs = elem
    y = list(x)
    for k, (p, s) in enumerate(zip(perm, signs)):
        y[idx[k]] = s * x[p]
    return tuple(y)


W_D5 = signed_perms(tuple(range(N)))
W_K = [(e6, e4) for e6 in signed_perms(SO6) for e4 in signed_perms(SO4)]


def act_wk(w, x):
    return act(w[1], act(w[0], x, SO6), SO4)


def sign_of(elem):
    perm, signs = elem
    inv = sum(1 for a in range(len(perm)) for b in range(a + 1, len(perm)) if perm[a] > perm[b])
    # a sign change e_i -> -e_i is a product of reflections; the pair of sign changes in D_n is a product of two
    # reflections s_{e_i - e_j} s_{e_i + e_j}, so even sign changes have determinant +1 and the sign is the
    # permutation's.
    return -1 if inv % 2 else 1


def wk_sign(w):
    return sign_of(w[0]) * sign_of(w[1])


# ---------------------------------------------------------------- chambers (positive systems containing POS_C)
def is_k_dominant(x, strict=False):
    a = [dot(x, r) for r in POS_C]
    return all(v > 0 for v in a) if strict else all(v >= 0 for v in a)


def chambers():
    """The positive systems of D5 containing POS_C, as dicts with rho, rho_n, positive noncompact roots."""
    v0 = V(5, 4, 3, 2, 1)
    seen, out = set(), []
    for w in W_D5:
        x = act(w, v0, tuple(range(N)))
        if not is_k_dominant(x, strict=True):
            continue
        pos = frozenset(a for a in ROOTS if dot(x, a) > 0)
        if pos in seen:
            continue
        seen.add(pos)
        posn = [a for a in pos if not is_compact(a)]
        rho = scal(Fr(1, 2), tuple(sum(c) for c in zip(*pos)))
        rho_n = scal(Fr(1, 2), tuple(sum(c) for c in zip(*posn)))
        out.append({"w": w, "gen": x, "pos": pos, "posn": posn, "rho": rho, "rho_n": rho_n})
    out.sort(key=lambda c: tuple(-t for t in c["rho"]))
    return out


# ---------------------------------------------------------------- K-types: labels, Casimirs, dimensions
SU4_NAMES = {(0, 0, 0): "1", (1, 0, 0): "4", (0, 0, 1): "4b", (0, 1, 0): "6", (2, 0, 0): "10", (0, 0, 2): "10b",
             (1, 0, 1): "15", (0, 2, 0): "20'", (1, 1, 0): "20", (0, 1, 1): "20b", (3, 0, 0): "20''",
             (0, 0, 3): "20''b", (2, 0, 1): "36", (1, 0, 2): "36b", (0, 3, 0): "50", (2, 0, 2): "84",
             (1, 1, 1): "64", (2, 1, 0): "45", (0, 1, 2): "45b", (4, 0, 0): "35", (0, 0, 4): "35b",
             (1, 2, 0): "60", (0, 2, 1): "60b", (0, 4, 0): "105"}


def su4_dynkin(x):
    return (x[1] + x[2], x[0] - x[1], x[1] - x[2])


def jlr(x):
    return ((x[3] + x[4]) / 2, (x[3] - x[4]) / 2)


def ps_label(x):
    d = tuple(int(t) for t in su4_dynkin(x))
    jl, jr = jlr(x)
    name = SU4_NAMES.get(d, "[%d,%d,%d]" % d)
    return "(%s,%s,%s)" % (name, 2 * jl + 1, 2 * jr + 1)


def casimir6(x):
    rho6 = (Fr(2), Fr(1), Fr(0))
    return sum(x[k] * (x[k] + 2 * rho6[k]) for k in range(3))


def casimir4(x):
    return x[3] * (x[3] + 2) + x[4] * x[4]


def casimir_k(x):
    return casimir6(x) + casimir4(x)


def casimir_lr(x):
    jl, jr = jlr(x)
    return jl * (jl + 1), jr * (jr + 1)


def vogan_norm2(x):
    y = add(x, scal(2, RHO_C))
    return dot(y, y)


def kdim(x):
    num, den = Fr(1), Fr(1)
    for a in POS_C:
        num *= dot(add(x, RHO_C), a)
        den *= dot(RHO_C, a)
    return num / den


def chi_omega(x):
    """Central character of omega on a weight x: returns k with omega -> i^k (k in 0..3)."""
    s = 2 * sum(x)
    assert s.denominator == 1
    return int(s) % 4


CHI_NAME = {0: "+1", 1: "+i", 2: "-1", 3: "-i"}


def is_weight(x):
    """In the weight lattice P of Spin_0(6,4)'s torus (all integers or all half-integers)."""
    dens = {t.denominator for t in x}
    if dens <= {1}:
        return True
    return all((2 * t).denominator == 1 and t.denominator == 2 for t in x)


# ---------------------------------------------------------------- weight multisets (Freudenthal)
def _freudenthal(hw, pos, rho, coords):
    """Weight multiplicities of the irreducible module with highest weight hw for the algebra with positive roots
    pos (vectors in R^5 supported on coords), rho = half-sum. Returns {weight: multiplicity}."""
    hw_rho = add(hw, rho)
    nrm = dot(hw_rho, hw_rho)
    mult = {hw: 1}
    layer = [hw]
    seen = {hw}
    # weights hw - sum of positive roots; process by depth (height w.r.t. a generic functional)
    simple = [a for a in pos if not any(sub(a, b) in pos for b in pos)]
    frontier = [hw]
    allw = [hw]
    while frontier:
        new = []
        for mu in frontier:
            for s in simple:
                nu = sub(mu, s)
                if nu not in seen:
                    seen.add(nu)
                    new.append(nu)
        # compute multiplicities for this layer in order of decreasing height
        new.sort(key=lambda m: -dot(m, rho))
        nxt = []
        for mu in new:
            d = nrm - dot(add(mu, rho), add(mu, rho))
            if d == 0:
                continue
            tot = Fr(0)
            for a in pos:
                k = 1
                while True:
                    m = add(mu, scal(k, a))
                    if m not in mult:
                        if dot(m, rho) > dot(hw, rho):
                            break
                        k += 1
                        if k > 60:
                            break
                        continue
                    tot += mult[m] * dot(m, a)
                    k += 1
            val = 2 * tot / d
            if val:
                assert val.denominator == 1
                mult[mu] = int(val)
                nxt.append(mu)
        frontier = nxt
        allw += nxt
    return mult


_kw_cache = {}


def k_weights(x):
    """Weight multiset {weight: mult} of the K-type with highest weight x (so(6) part times so(4) part)."""
    if x in _kw_cache:
        return _kw_cache[x]
    x6 = (x[0], x[1], x[2], Fr(0), Fr(0))
    x4 = (Fr(0), Fr(0), Fr(0), x[3], x[4])
    rho6 = (Fr(2), Fr(1), Fr(0), Fr(0), Fr(0))
    rho4 = (Fr(0), Fr(0), Fr(0), Fr(1), Fr(0))
    m6 = _freudenthal(x6, POS_6, rho6, SO6)
    m4 = _freudenthal(x4, POS_4, rho4, SO4)
    out = {}
    for a, ma in m6.items():
        for b, mb in m4.items():
            w = (a[0], a[1], a[2], b[3], b[4])
            out[w] = out.get(w, 0) + ma * mb
    _kw_cache[x] = out
    return out


def decompose_k(weights):
    """Decompose a weight multiset {weight: mult} (mult may be negative: a virtual character) into K-types.
    Returns {highest weight: multiplicity}."""
    w = {k: v for k, v in weights.items() if v}
    out = {}
    while w:
        dom = [x for x in w if is_k_dominant(x)]
        top = max(dom, key=lambda x: (dot(x, V(100, 10, 1, 50, 5)), x))
        m = w[top]
        out[top] = out.get(top, 0) + m
        for y, my in k_weights(top).items():
            w[y] = w.get(y, 0) - m * my
            if w[y] == 0:
                del w[y]
    return {k: v for k, v in out.items() if v}


def dn_dominant(x):
    """W(D_n)-dominant form of x (n = len(x)) and the sign of the Weyl element used; (None, 0) if x is singular
    (x_i = +-x_j for some i != j). The sign is the parity of the permutation sorting |x_i| decreasingly (an even
    number of sign changes has determinant +1)."""
    n = len(x)
    a = [abs(t) for t in x]
    if len(set(a)) < n:
        return None, 0
    order = sorted(range(n), key=lambda i: -a[i])
    inv = sum(1 for i in range(n) for j in range(i + 1, n) if order[i] > order[j])
    dom = [a[i] for i in order]
    if sum(1 for t in x if t < 0) % 2 and dom[-1] != 0:
        dom[-1] = -dom[-1]
    return tuple(dom), (-1 if inv % 2 else 1)


def tensor_racah_speiser(mu, weights):
    """E_mu (x) F for K = Spin(6) x Spin(4), F given by its weight multiset {weight: mult} (mult may be negative):
    the Brauer-Klimyk / Racah-Speiser formula sum_nu m(nu) eps(w) E_{w(mu + nu + rho_c) - rho_c}.
    Returns {highest weight: net multiplicity}."""
    out = {}
    for nu, m in weights.items():
        y = add(add(mu, nu), RHO_C)
        d6, s6 = dn_dominant(y[:3])
        if d6 is None:
            continue
        d4, s4 = dn_dominant(y[3:])
        if d4 is None:
            continue
        hw = sub(d6 + d4, RHO_C)
        out[hw] = out.get(hw, 0) + s6 * s4 * m
    return {k: v for k, v in out.items() if v}


def fmt(x):
    return "(" + ",".join(str(t) for t in x[:3]) + "; " + ",".join(str(t) for t in x[3:]) + ")"


SM_KTYPES = {
    "(1,2,2) EW bidoublet": V(0, 0, 0, 1, 0),
    "(4,2,1) family, left": V(Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2)),
    "(4b,1,2) family, right": V(Fr(1, 2), Fr(1, 2), Fr(-1, 2), Fr(1, 2), Fr(-1, 2)),
    "(10,1,3) PS-breaking Higgs": V(1, 1, 1, 1, -1),
    "(10b,3,1) its LR partner": V(1, 1, -1, 1, 1),
    "(6,1,1) colour sextet": V(1, 0, 0, 0, 0),
    "(15,2,2) menu bidoublet": V(1, 1, 0, 1, 0),
}
