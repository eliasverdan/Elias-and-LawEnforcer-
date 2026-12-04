"""C_frvg_model2_k2prime.py -- survey agent C, 14 Oct 2026.

K2' test on a PUBLISHED Scherk-Schwarz (super no-scale) heterotic Pati-Salam model: Florakis-Rizos-Violaris-Gountonis
arXiv:2110.06752, "Model 2", massless spectrum at the fermionic point, Tables 7 (fermions) and 8 (scalars),
transcribed by hand from the PDF text (pdftotext -layout, pp. 35-36). Gauge group there:
SU(4) x SU(2)_L x SU(2)_R x U(1)^3 x SU(2)^4 x SO(8).

Question: is there an element h of the REST of the gauge group (U(1)^3 phases, SU(2)^4 centres, Spin(8) centre),
optionally times SU(2)_L/SU(2)_R centres (variant), such that on every massless state
      h = (-1)^F . c ,   c = -1 on SU(4) 4/4bar, +1 on 1, 6, 15 ?
That is K2' restricted to the massless level (necessary, not sufficient).
Caveats: '±' entries in Table 8's untwisted sector were rendered as an unknown glyph; they are read as ±.
Gauge bosons (adjoint, neutral) need h = +1 and satisfy it automatically. Massive states (gravitino at m ~ 1/R,
gauginos) are NOT included; see the note printed at the end.
"""
from fractions import Fraction as Fr
from itertools import product

h_ = Fr(1, 2)
# entry: (mult, su4, L, R, (Q1,Q2,Q3), (d1,d2,d3,d4) SU(2)^4 dims, so8 in {'1','8v','8s','8c'}, isFermion)
F_ = True
B_ = False
S = []
def add(m, su4, L, R, Q, d, s8, f):
    S.append((m, su4, L, R, tuple(Fr(q) for q in Q), d, s8, f))

# ---- Table 7, fermions
add(4, '1', 2, 1, (0, 0, 0), (1, 2, 1, 1), '1', F_)
add(1, '1', 2, 1, (0, 0, 0), (1, 2, 1, 1), '8s', F_)
for Q in [(h_, -h_, h_), (h_, h_, -h_), (-h_, h_, h_), (-h_, -h_, -h_)]:
    add(1, '4', 1, 1, Q, (1, 1, 1, 2), '1', F_)
for Q in [(-h_, h_, -h_), (-h_, -h_, h_), (h_, -h_, -h_), (h_, h_, h_)]:
    add(1, '4b', 1, 1, Q, (1, 1, 1, 2), '1', F_)
add(4, '4', 2, 1, (-h_, 0, 0), (1, 1, 1, 1), '1', F_)
add(4, '1', 1, 1, (0, h_, -h_), (1, 1, 1, 1), '8v', F_)
add(8, '1', 1, 1, (0, h_, h_), (1, 1, 1, 1), '1', F_)
add(8, '1', 1, 1, (0, -h_, -h_), (1, 1, 1, 1), '1', F_)
add(4, '1', 1, 1, (0, h_, -h_), (1, 2, 2, 1), '1', F_)
add(4, '1', 1, 1, (0, -h_, h_), (1, 1, 1, 1), '8c', F_)
add(4, '1', 1, 1, (0, -h_, -h_), (1, 2, 1, 2), '1', F_)
add(4, '1', 2, 1, (0, h_, -h_), (2, 1, 1, 1), '1', F_)
add(4, '1', 1, 2, (0, -h_, h_), (1, 2, 1, 1), '1', F_)
add(4, '1', 1, 1, (-h_, 0, -h_), (1, 1, 1, 1), '8v', F_)
add(4, '4b', 1, 2, (0, 0, -h_), (1, 1, 1, 1), '1', F_)
add(4, '1', 1, 1, (-h_, -h_, 0), (2, 1, 2, 1), '1', F_)
add(4, '1', 1, 1, (-h_, h_, 0), (1, 2, 2, 1), '1', F_)
add(4, '1', 2, 1, (h_, -h_, 0), (1, 1, 2, 1), '1', F_)
add(4, '1', 1, 2, (-h_, h_, 0), (1, 1, 1, 2), '1', F_)
# ---- Table 8, scalars
for s1 in (1, -1):
    for i in range(3):
        Q = [0, 0, 0]; Q[i] = s1
        add(1, '6', 1, 1, Q, (1, 1, 1, 1), '1', B_)
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        for s2 in (1, -1):
            Q = [0, 0, 0]; Q[i] = s1; Q[j] = s2
            add(1, '1', 1, 1, Q, (1, 1, 1, 1), '1', B_)
add(12, '1', 1, 1, (0, 0, 0), (1, 1, 1, 1), '1', B_)
add(4, '1', 1, 1, (0, 0, 0), (1, 2, 1, 2), '1', B_)
add(4, '1', 1, 1, (0, 0, 0), (1, 1, 1, 1), '8s', B_)
for s1 in (1, -1):
    add(1, '1', 2, 1, (0, 0, s1), (1, 2, 1, 1), '1', B_)
    add(1, '1', 2, 1, (0, s1, 0), (1, 2, 1, 1), '1', B_)
add(4, '1', 1, 2, (0, 0, 0), (1, 1, 2, 1), '1', B_)
add(4, '1', 1, 1, (0, -h_, h_), (2, 2, 1, 1), '1', B_)
add(4, '1', 2, 2, (0, h_, -h_), (1, 1, 1, 1), '1', B_)
add(4, '4', 1, 1, (-h_, 0, 0), (1, 2, 1, 1), '1', B_)
add(4, '1', 2, 1, (0, h_, h_), (1, 1, 1, 2), '1', B_)
add(4, '1', 2, 1, (0, -h_, h_), (1, 1, 2, 1), '1', B_)
add(4, '1', 1, 1, (h_, 0, h_), (1, 1, 1, 1), '8v', B_)
add(4, '4', 1, 2, (0, 0, h_), (1, 1, 1, 1), '1', B_)     # the heavy PS Higgs H, sector b3+T1
add(4, '1', 1, 1, (h_, -h_, 0), (1, 2, 2, 1), '1', B_)
add(4, '1', 1, 1, (h_, h_, 0), (2, 1, 2, 1), '1', B_)
add(4, '1', 1, 2, (h_, -h_, 0), (1, 1, 1, 2), '1', B_)
add(4, '1', 2, 1, (-h_, h_, 0), (1, 1, 2, 1), '1', B_)

SO8 = {  # characters of the Spin(8) centre elements on reps
    '1': (1, 1, 1, 1), '8v': (1, 1, -1, -1), '8s': (1, -1, 1, -1), '8c': (1, -1, -1, 1)}
# Spin(8) centre {1, z1, z2, z3} : z1 = -1 on 8s,8c ; z2 = -1 on 8v,8c ; z3 = -1 on 8v,8s


def target(st):
    m, su4, L, R, Q, d, s8, f = st
    c = -1 if su4 in ('4', '4b') else 1
    return (-1 if f else 1) * c


def solve(use_LR):
    grid = [Fr(k, 8) for k in range(16)]   # period of a_i is 2 (half-integer charges)
    sols = []
    for a in product(grid, repeat=3):
        for eps in product((0, 1), repeat=4):
            for z in range(4):
                for lr in (product((0, 1), repeat=2) if use_LR else [(0, 0)]):
                    ok = True
                    for st in S:
                        m, su4, L, R, Q, d, s8, f = st
                        ph = sum(ai * qi for ai, qi in zip(a, Q))       # exp(2 pi i a.Q)
                        sign = 1
                        for e, dk in zip(eps, d):
                            if e and dk == 2:
                                sign = -sign
                        sign *= SO8[s8][z]
                        if lr[0] and L == 2: sign = -sign
                        if lr[1] and R == 2: sign = -sign
                        # total = exp(2 pi i ph) * sign must equal target
                        tot = ph % 1
                        val = (1 if tot == 0 else (-1 if tot == Fr(1, 2) else None))
                        if val is None or val * sign != target(st):
                            ok = False
                            break
                    if ok:
                        sols.append((a, eps, z, lr))
    return sols


out = []
P = out.append
P(f"states transcribed: {len(S)} lines, multiplicity-weighted {sum(s[0] for s in S)}")
for use_LR in (False, True):
    sols = solve(use_LR)
    P(f"h in U(1)^3 x Z(SU(2)^4) x Z(Spin8){' x Z(SU2_L x SU2_R)' if use_LR else ''} (a_i on a 1/8 grid over [0,2), the full period): "
      f"{len(sols)} solutions")
    for s in sols[:5]:
        P(f"   a={tuple(str(x) for x in s[0])} eps={s[1]} spin8 z={s[2]} LR={s[3]}")
# diagnose: find minimal conflicting pairs (boson & fermion with identical full gauge quantum numbers up to centre)
P("")
P("Pairs violating the universal criterion directly (same SU(4) class, same U(1)^3 charges mod Z, same doublet")
P("pattern, same Spin(8) class, but target signs differ) -- these kill K2' for ANY central h:")
def key(st):
    m, su4, L, R, Q, d, s8, f = st
    cl = {'1': 0, '6': 2, '4': 1, '4b': 3}[su4]
    return (cl % 2, Q, tuple(x % 2 for x in d), L % 2, R % 2, s8)
seen = {}
for st in S:
    seen.setdefault(key(st), set()).add(target(st))
nconf = 0
for k, v in seen.items():
    if len(v) > 1:
        nconf += 1
        P(f"   conflict at key {k}")
P(f"   number of direct conflicts (exact U(1) charges; identical central character => no h can separate them): {nconf}")
P("")
P("Not included: the massive gravitino (m ~ 1/R). It is gauge-neutral unless the Scherk-Schwarz circle's KK U(1)")
P("survives in 4D; in Z2xZ2 free-fermionic/orbifold models the internal-circle U(1)s are projected, so a neutral")
P("massive gravitino would violate K2' at the massive level regardless of the massless result [I].")
open(__file__.replace('.py', '_output.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(out) + '\n')
print('\n'.join(out))


# ---- Z2-linear certificate. a_i must be integers (the charge lattice contains (1/2,0,0),(0,1/2,0),(0,0,1/2)), so
# exp(2 pi i a.Q) = (-1)^{sum a_i (2Q_i)}: the problem is linear over GF(2) in the variables
# (a1,a2,a3, eps1..4, s8a, s8b, eL, eR). Find a smallest-found subset of states whose rows sum to 0 but targets to 1.
def row(st, use_LR):
    m, su4, L, R, Q, d, s8, f = st
    r = [int(2 * q) % 2 for q in Q] + [1 if dk == 2 else 0 for dk in d]
    r += {'1': [0, 0], '8v': [1, 0], '8s': [0, 1], '8c': [1, 1]}[s8]
    r += ([1 if L == 2 else 0, 1 if R == 2 else 0] if use_LR else [])
    t = 0 if target(st) == 1 else 1
    return r, t
from itertools import combinations
def certificate(use_LR, maxk=4):
    rows = [(row(st, use_LR), st) for st in S]
    for k in range(2, maxk + 1):
        for comb in combinations(range(len(rows)), k):
            n = len(rows[0][0][0])
            v = [0] * n; t = 0
            for i in comb:
                r, ti = rows[i][0]
                v = [(x + y) % 2 for x, y in zip(v, r)]; t ^= ti
            if not any(v) and t == 1:
                return [rows[i][1] for i in comb]
    return None
out2 = []
for use_LR in (False, True):
    cert = certificate(use_LR)
    out2.append(f"GF(2) obstruction certificate ({'with' if use_LR else 'without'} SU(2)_L x SU(2)_R centres):")
    if cert is None:
        out2.append("   none found up to 4 states")
    else:
        for st in cert:
            m, su4, L, R, Q, d, s8, f = st
            out2.append(f"   {'fermion' if f else 'boson  '} ({su4},{L},{R}) Q={tuple(str(q) for q in Q)} SU(2)^4={d} SO(8)={s8}"
                        f"  needs h={target(st):+d}")
        out2.append("   (rows sum to zero mod 2 while the required signs multiply to -1: no central h exists)")
open(__file__.replace('.py', '_output.txt'), 'a', encoding='utf-8', newline='\n').write('\n' + '\n'.join(out2) + '\n')
print('\n'.join(out2))
