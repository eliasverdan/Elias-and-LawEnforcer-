"""rc3_embeddings.py -- referee check R3 (Test HG-L). Independent C-A enumeration, by irreducible constituents
(an embedding via a reducible R costs at least as much as the diagonal of its constituents' blocks: c(SU(n)_1) = n-1
and c(Sp(2n)_1) are subadditive under splitting, c(SO(n)_1) = n/2 is additive), then
 (1) the factorwise C-A of the protocol (single-factor blocks, min-plus);
 (2) JOINT embeddings of SU(4) x SU(2)_L x SU(2)_R into one simple level-one parent (not covered by the protocol's
     factorwise enumeration), kept when strictly cheaper than the factorwise realisation of the same index vector;
 (3) the conformal subsets.
Exact arithmetic throughout. Writes nothing but stdout."""
from fractions import Fraction as F
from itertools import product

def young(l):
    a, b, c = l
    return (a + b + c, b + c, c)
def c2_4(l):
    rows = young(l); n = sum(rows)
    return F(1, 2) * (4 * n - F(n * n, 4) + sum(r * (r - 2 * i + 1) for i, r in enumerate(rows, 1)))
def dim_4(l):
    rows = [r for r in young(l) if r > 0]
    if not rows:
        return 1
    cols = [sum(1 for r in rows if r > j) for j in range(rows[0])]
    num = den = 1
    for i, r in enumerate(rows):
        for j in range(r):
            num *= 4 + j - i; den *= (r - j - 1) + (cols[j] - i - 1) + 1
    return num // den
# SU(4) irreps (dim <= 44); type: 'R' real (a == c; SU(4) self-conjugate irreps are SO(6) irreps, never
# quaternionic), 'C' complex. One representative per conjugate pair.
IR4 = []
for a, b, c in product(range(9), repeat=3):
    if a < c:
        continue
    d = dim_4((a, b, c))
    if d <= 44:
        IR4.append(((a, b, c), d, d * c2_4((a, b, c)) / 15, 'R' if a == c else 'C'))
IR4.sort(key=lambda x: x[1])
print('SU(4) irreps dim <= 44 (labels, dim, T, type):', [(l, d, str(t), ty) for l, d, t, ty in IR4])
def ir2(dim):
    j = F(dim - 1, 2)
    return dim, dim * j * (j + 1) / 3, 'R' if dim % 2 == 1 else 'Q'
def c_sp(n):           # Sp(2n)_1
    return F(n * (2 * n + 1), n + 2)

# irreps of G = SU(4) x SU(2) x SU(2): (lab4, dL, dR) -> dim, (T4, TL, TR), type
def g_irreps(maxdim):
    out = []
    for l, d4, t4, ty4 in IR4:
        for dL in range(1, maxdim + 1):
            for dR in range(1, maxdim + 1):
                d = d4 * dL * dR
                if d > maxdim:
                    continue
                _, tL, fL = ir2(dL); _, tR, fR = ir2(dR)
                T = (t4 * dL * dR, tL * d4 * dR, tR * d4 * dL)
                if ty4 == 'C':
                    ty = 'C'
                else:
                    ty = 'R' if (fL == 'Q') == (fR == 'Q') else 'Q'
                out.append(((l, dL, dR), d, T, ty))
    return out
GI = g_irreps(44)

def blocks_from_irreps():
    """All blocks (index vector (i4, iL, iR), c, label) from one irreducible constituent (with its pairing)."""
    bl = []
    for lab, d, T, ty in GI:
        if d == 1:
            continue
        # SU(n)_1 via V (any type), n = d <= 23; index 2T
        if d <= 23:
            bl.append((tuple(2 * t for t in T), F(d - 1), 'SU(%d)_1 via %s' % (d, lab)))
        # SO(n)_1: real V (n = d), complex V+Vbar or pseudo-real 2V (n = 2d); index T(R)
        n = d if ty == 'R' else 2 * d
        if n <= 44 and n >= 3:
            bl.append((tuple(t * (1 if ty == 'R' else 2) for t in T), F(n, 2), 'SO(%d)_1 via %s%s' % (
                n, lab, '' if ty == 'R' else (' + conj' if ty == 'C' else ' x 2'))))
        # Sp(2n)_1: pseudo-real V (2n = d), complex V+Vbar or real 2V (2n = 2d); index 2T(R)
        m = d if ty == 'Q' else 2 * d
        if m <= 24:
            bl.append((tuple(2 * t * (1 if ty == 'Q' else 2) for t in T), c_sp(m // 2), 'Sp(%d)_1 via %s%s' % (
                m, lab, '' if ty == 'Q' else (' + conj' if ty == 'C' else ' x 2'))))
    # exceptional single-factor blocks as in the protocol (L-memory) plus A1 in F4, E6, E7, E8 at cost >= 26/5
    for l, c in ((1, 6), (2, 6), (1, 7), (2, 7), (1, 8), (2, 8), (4, 8), (1, F(26, 5))):
        bl.append(((F(l), F(0), F(0)), F(c), 'exc SU(4)'))
    for l in (1, 3, 4, 28):
        bl.append(((F(0), F(l), F(0)), F(14, 5), 'G2_1 SU(2)_L'))
        bl.append(((F(0), F(0), F(l)), F(14, 5), 'G2_1 SU(2)_R'))
    # sanity: all index entries integral
    for v, c, lab in bl:
        assert all(x.denominator == 1 for x in v), (v, lab)
    return [(tuple(int(x) for x in v), c, lab) for v, c, lab in bl]
BL = blocks_from_irreps()
single4 = {}
single2 = {}
for v, c, lab in BL:
    if v[1] == 0 and v[2] == 0 and v[0] > 0:
        if v[0] not in single4 or c < single4[v[0]][0]:
            single4[v[0]] = (c, lab)
    if v[0] == 0 and v[2] == 0 and v[1] > 0:
        if v[1] not in single2 or c < single2[v[1]][0]:
            single2[v[1]] = (c, lab)
KM = 120
def minplus(single, K=KM):
    cost = [F(0)] + [None] * K
    for n in range(1, K + 1):
        best = None
        for l, (c, _) in single.items():
            if l <= n and cost[n - l] is not None and (best is None or cost[n - l] + c < best):
                best = cost[n - l] + c
        cost[n] = best
    return cost
C4 = minplus(single4); C2 = minplus(single2)
c4s = lambda k: F(15 * k, k + 4)
c2s = lambda k: F(3 * k, k + 2)
print('single SU(4) blocks, levels <= 22:', {l: (str(single4[l][0]), single4[l][1]) for l in sorted(single4) if l <= 22})
print('factorwise C-A SU(4) diagonal costs at odd k4 9..23:', {k: str(C4[k]) for k in range(9, 24, 2)})
print('  least over odd k4 >= 11 (<= 99): %s; at even 12: %s' % (min(C4[k] for k in range(11, 100, 2)), C4[12]))
print('factorwise C-A odd SU(2) levels with cost <= 9/2:', [(k, str(C2[k])) for k in range(1, 100, 2) if C2[k] <= F(9, 2)])
conf4 = sorted(l for l, (c, lab) in single4.items() if c == c4s(l))
conf2 = sorted(l for l, (c, lab) in single2.items() if c == c2s(l))
print('conformal single blocks: SU(4) at', [(l, single4[l][1]) for l in conf4], '; SU(2) at', [(l, single2[l][1]) for l in conf2])

def S(k4, k):
    return (F(6, k4 + 4) + F(6, k + 2) <= 1 and F(12, k4 + 4) <= 1 and F(8, k4 + 4) + F(2, k + 2) <= 1
            and k4 >= 4 and k >= 4)
SS = [(k4, k) for k4 in range(1, 100, 2) for k in range(1, 100, 2) if S(k4, k)]
fw = {s: C4[s[0]] + 2 * C2[s[1]] for s in SS}
print('factorwise C-A passes (c_par <= 22):', [(s, str(fw[s])) for s in SS if fw[s] <= 22])
# conformal subset (C-E), factorwise
s4e = {l: v for l, v in single4.items() if v[0] == c4s(l)}
s2e = {l: v for l, v in single2.items() if v[0] == c2s(l)}
C4e = minplus(s4e); C2e = minplus(s2e)
fe = {s: (C4e[s[0]] + 2 * C2e[s[1]]) if (C4e[s[0]] is not None and C2e[s[1]] is not None) else None for s in SS}
print('factorwise C-E passes:', [(s, str(fe[s])) for s in SS if fe[s] is not None and fe[s] <= 22])

# joint blocks: index vector with >= 2 nonzero entries, strictly cheaper than the factorwise realisation
def fwcost(v):
    a, b, c = v
    if max(a, b, c) > KM:
        return None
    return C4[a] + C2[b] + C2[c]
joint = {}
for v, c, lab in BL:
    if sum(1 for x in v if x > 0) < 2 or v[0] > 30 or v[1] > 110 or v[2] > 110:
        continue
    f = fwcost(v)
    if f is not None and c < f and (v not in joint or c < joint[v][0]):
        joint[v] = (c, lab, f)
print('improving joint blocks (index vector, c, factorwise c, label): %d' % len(joint))
for v in sorted(joint, key=lambda v: joint[v][2] - joint[v][0], reverse=True)[:25]:
    c, lab, f = joint[v]
    print('   %-14s c %-6s factorwise %-6s saves %-5s %s%s' % (v, c, f, f - c, lab,
                                                         '  [conformal]' if c == c4s(v[0]) * (v[0] > 0) + c2s(v[1]) * (v[1] > 0) + c2s(v[2]) * (v[2] > 0) else ''))
# best total with joint blocks: search multisets of joint blocks with total cost <= 22
JL = sorted(joint.items(), key=lambda kv: kv[1][0])
best = dict(fw)
how = {s: 'factorwise' for s in SS}
def search(start, vec, cost, used):
    for i in range(start, len(JL)):
        v, (c, lab, f) = JL[i]
        nc = cost + c
        if nc > 22:
            continue
        nv = (vec[0] + v[0], vec[1] + v[1], vec[2] + v[2])
        if nv[0] > 99 or nv[1] > 99 or nv[2] > 99:
            continue
        nu = used + [lab + ' ' + str(v)]
        for s in SS:
            k4, k = s
            if k4 >= nv[0] and k >= nv[1] and k >= nv[2]:
                tot = nc + C4[k4 - nv[0]] + C2[k - nv[1]] + C2[k - nv[2]]
                if tot < best[s]:
                    best[s] = tot; how[s] = ' + '.join(nu)
        search(i, nv, nc, nu)
search(0, (0, 0, 0), F(0), [])
improved = [(s, str(fw[s]), str(best[s]), how[s]) for s in SS if best[s] < fw[s] and best[s] <= 26]
print('(S) sets whose least c_par drops with joint blocks (shown if <= 26):')
for row in sorted(improved, key=lambda r: F(r[2])):
    print('   ', row)
print('(S) sets passing c_par <= 22 with joint blocks:', [(s, str(best[s])) for s in SS if best[s] <= 22])
# conformal subset with joint conformal blocks
jc = {v: x for v, x in joint.items() if x[0] == (c4s(v[0]) if v[0] else 0) + (c2s(v[1]) if v[1] else 0) + (c2s(v[2]) if v[2] else 0)}
print('joint conformal improving blocks:', [(v, str(x[0]), x[1]) for v, x in jc.items()])
