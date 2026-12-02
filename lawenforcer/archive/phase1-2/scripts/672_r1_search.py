#!/usr/bin/env python3
# Gate 672 certificate -- registered in R1_SEARCH_GATE_v94.md (frozen 2026-08-20;
# author approved the registration as frozen, in-session, 2026-08-20).
# Exact finite arithmetic only: quaternionic T*, trinification weight lattice,
# Hom(L,Z3) exhaustive class-B enumeration, Z[w] character arithmetic for A2,
# multiplicity-function feasibility for class C.  No floats anywhere.
import hashlib, itertools, json, os
from fractions import Fraction
from pathlib import Path
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
ROOT = Path(__file__).resolve().parents[1]
G6 = ROOT / 'gates' / '600-699'
CHECKS = []
def check(t, n, c, d=''):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    print(('[PASS] ' if ok else '[FAIL] ') + t + ': ' + n + ((' -- ' + d) if d else ''))
    return ok
def flat(p): return ' '.join(p.read_text(encoding='utf-8', errors='replace').split())

# ---------------------------------------------------------------- quaternions
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    r = (a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
         a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2)
    assert all(x % 2 == 0 for x in r)
    return tuple(x // 2 for x in r)
def qconj(p): return (p[0], -p[1], -p[2], -p[3])
E4 = (2, 0, 0, 0)
UNITS = []
for i in range(4):
    for s in (2, -2):
        v = [0, 0, 0, 0]; v[i] = s; UNITS.append(tuple(v))
HALVES = [t for t in itertools.product((1, -1), repeat=4)]
TSTAR = UNITS + HALVES

def closure(gens):
    S = set(gens) | {E4}
    frontier = list(S)
    while frontier:
        nf = []
        for g in frontier:
            for h in list(S):
                for x in (qmul(g, h), qmul(h, g)):
                    if x not in S: S.add(x); nf.append(x)
        frontier = nf
    return S

# ---------------------------------------------------------------- Z[w] exact
def wpow(k):
    return [(1, 0), (0, 1), (-1, -1)][k % 3]      # w^2 = -1-w
def wmul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)
def wadd(x, y): return (x[0] + y[0], x[1] + y[1])
def wconj(x): return (x[0] - x[1], -x[1])
def wint(x): return (x, 0)

# ---------------------------------------------------------------- lattice
w3 = [(1, 0), (-1, 1), (0, -1)]
def neg(t): return tuple(-x for x in t)
Z2 = (0, 0)
STATES = []   # (label, weight)
for i in range(3):
    for j in range(3):
        lbl = ('qL', i, j) if j < 2 else ('D', i)
        STATES.append((lbl, w3[i] + neg(w3[j]) + Z2))
for i in range(3):
    for k in range(3):
        lbl = ('Qc', i, k) if k < 2 else ('Dbar', i)
        STATES.append((lbl, neg(w3[i]) + Z2 + w3[k]))
for j in range(3):
    for k in range(3):
        if j < 2 and k < 2: lbl = ('H', j, k)
        elif j < 2:         lbl = ('lL', j)
        elif k < 2:         lbl = ('lR', k)
        else:               lbl = ('theta',)
        STATES.append((lbl, Z2 + w3[j] + neg(w3[k])))
W27 = [w for _, w in STATES]
LBL = [l for l, _ in STATES]
def sixteen(lbls): return [n for n, l in enumerate(lbls) if l[0] in ('qL', 'lL', 'Qc', 'lR')]
def exotic(lbls):  return [n for n, l in enumerate(lbls) if l[0] in ('D', 'Dbar', 'H', 'theta')]
IX16, IXX = sixteen(LBL), exotic(LBL)

ROOTS = []    # (tag, vector)
for a in range(3):
    for b in range(3):
        if a != b:
            r = tuple(w3[a][t] - w3[b][t] for t in range(2))
            ROOTS.append(('C', r + Z2 + Z2))
            ROOTS.append(('L' + ('01' if {a, b} == {0, 1} else 'x'), Z2 + r + Z2))
            ROOTS.append(('R' + ('01' if {a, b} == {0, 1} else 'x'), Z2 + Z2 + r))
for i in range(3):
    for j in range(3):
        for k in range(3):
            ROOTS.append(('T+', w3[i] + w3[j] + w3[k]))
            ROOTS.append(('T-', neg(w3[i]) + neg(w3[j]) + neg(w3[k])))
# PS root subset: SU(4) = colour + the (i,2,2) trinified pairs; SU(2)_L/R = the 01 roots
PSROOTS, SMROOTS = [], []
for tag, r in ROOTS:
    if tag == 'C': PSROOTS.append(r); SMROOTS.append(r)
    if tag == 'L01': PSROOTS.append(r); SMROOTS.append(r)
    if tag == 'R01': PSROOTS.append(r)
for i in range(3):
    v = neg(w3[i]) + neg(w3[2]) + neg(w3[2])
    PSROOTS.append(v); PSROOTS.append(neg(v))

def egcd(a, b):
    if b == 0: return (abs(a), (1 if a >= 0 else -1), 0)
    g, x, y = egcd(b, a % b)
    return (g, y, x - (a // b) * y)
def build_basis(vecs):
    basis = {}
    for v0 in vecs:
        v = list(v0)
        for c in range(6):
            if v[c] == 0: continue
            if c in basis:
                b = basis[c]
                g, x, y = egcd(b[c], v[c])
                nb = [x*b[t] + y*v[t] for t in range(6)]
                nv = [(b[c]//g)*v[t] - (v[c]//g)*b[t] for t in range(6)]
                basis[c] = nb; v = nv
            else:
                basis[c] = v; break
    return basis
BASIS = build_basis(W27)
def coords(w):
    r = [Fraction(x) for x in w]; out = [Fraction(0)] * 6
    for c in range(6):
        if r[c] != 0:
            f = r[c] / BASIS[c][c]; out[c] = f
            for t in range(6): r[t] -= f * BASIS[c][t]
    assert all(x == 0 for x in r)
    assert all(x.denominator == 1 for x in out)
    return tuple(int(x) for x in out)
CW27 = [coords(w) for w in W27]
CROOT = [(tag, coords(r)) for tag, r in ROOTS]
CPS = [coords(r) for r in PSROOTS]
CSM = [coords(r) for r in SMROOTS]
def phi(cw, v): return sum(cw[t] * v[t] for t in range(6)) % 3

# committed character, constructed:  phi_W = (a1 - a2 + c1) mod 3   (conv A)
#                                    phi_W' = (a1 - a2 - c1) mod 3  (conv B)
def table_from(fun): return [fun(w) % 3 for w in W27]
TBL_A = table_from(lambda w: w[0] - w[1] + w[4])
TBL_B = table_from(lambda w: w[0] - w[1] - w[4])
TBL_SU4 = table_from(lambda w: w[0] - w[1])
def vec_of_table(tbl):
    hits = [v for v in itertools.product(range(3), repeat=6)
            if all(phi(CW27[n], v) == tbl[n] for n in range(27))]
    return hits
def census(tbl, idxs):
    c = [0, 0, 0]
    for n in idxs: c[tbl[n]] += 1
    return tuple(c)

def main():
    NOTE = G6 / 'R1_SEARCH_GATE_v94.md'
    chain = flat(ROOT / 'canon' / 'LOGICAL_CHAIN_v94.md')
    note = flat(NOTE)

    # ---- P-block ------------------------------------------------------------
    check('P', 'registration frozen; author-review clause present; five upstream exits retained',
          'Everything above this line was frozen' in note
          and 'HELD FOR AUTHOR REVIEW' in note
          and 'EXIT M -- STRUCTURAL MATCH CATALOGUED' in flat(G6 / 'EMBEDDING_CATALOGUE_GATE_v94.md')
          and 'EXIT PM -- PARTIAL MATCH' in flat(G6 / 'HETEROTIC_CROSSCHECK_GATE_v94.md')
          and 'EXIT N -- RESIDUE STANDS, SHARPENED' in flat(G6 / 'R1_MATTER_FRAME_GATE_v94.md')
          and 'EXIT PD -- PARTIALLY DISCHARGED IN-RECORD' in flat(G6 / 'R2_GENERATION_PRINCIPLE_GATE_v94.md')
          and 'EXIT S-STANDING' in flat(G6 / 'R3_INSTANTON_CONDITION_GATE_v94.md'))
    check('P', 'chain quotes: the committed TRIPLE W; GEN3-COV/FAC; CTRL-1=T; no colour-placement input',
          'W = (diag(ω,ω,ω,1), I, diag(ω,ω²))' in chain
          and 'removes amplification' in chain
          and 'K_reg = χ₀ ⊕ χ₁ ⊕ χ₂' in chain
          and 'factor through `T*/Q₈ ≅ Z₃`' in chain
          and 'CTRL-1 = **T**' in chain
          and 'there is no colour-placement input' in chain)
    g650 = flat(G6 / 'IR_HOLONOMY_FIRST_PRINCIPLES_GATE_v94.md')
    sc669 = (ROOT / 'scripts' / '669_r1_matter_frame.py').read_text(encoding='utf-8')
    check('P', 'g.650 deck-blindness quote; 668 inventory 3x16+2x45; sc669 SU(4)-restricted line',
          'redistributes multiplicities and never moves an eigenvalue' in g650
          and '3×16 + 2×45' in flat(G6 / 'HETEROTIC_CROSSCHECK_GATE_v94.md')
          and 'w = [1, 1, 1, 0]' in sc669)

    # ---- G-block: T* --------------------------------------------------------
    S = set(TSTAR)
    closed = all(qmul(g, h) in S for g in TSTAR for h in TSTAR)
    norms = all(sum(x*x for x in g) == 4 for g in TSTAR)
    check('O', 'T* = 24 unit quaternions, closed under multiplication', len(S) == 24 and closed and norms)
    comms = {qmul(qmul(g, h), qmul(qconj(g), qconj(h))) for g in TSTAR for h in TSTAR}
    D = closure(comms)
    check('O', "[T*,T*] = Q8 (the 8 units) => T*ab = Z3: CLASS A1 SUBSUMED by the committed deck",
          D == set(UNITS) and len(D) == 8,
          'abelian-valued T*-holonomy factors through T*/Q8 = Z3')
    g3 = (-1, 1, 1, 1)
    assert qmul(qmul(g3, g3), g3) == E4
    cosets = [set(D), {qmul(g3, d) for d in D}, {qmul(qmul(g3, g3), d) for d in D}]
    QMAP = {}
    for k, cs in enumerate(cosets):
        for g in cs: QMAP[g] = k
    def rot(g):
        gi = qconj(g); cols = []
        for u in range(3):
            e = [0, 0, 0, 0]; e[u + 1] = 2
            r = qmul(qmul(g, tuple(e)), gi)
            assert r[0] == 0 and all(x % 2 == 0 for x in r[1:])
            cols.append(tuple(x // 2 for x in r[1:]))
        return tuple(tuple(cols[u][v] for u in range(3)) for v in range(3))
    ROT = {g: rot(g) for g in TSTAR}
    ker = {g for g in TSTAR if ROT[g] == ((1, 0, 0), (0, 1, 0), (0, 0, 1))}
    R3g = ROT[g3]
    tr3 = sum(R3g[i][i] for i in range(3))
    det3 = (R3g[0][0]*(R3g[1][1]*R3g[2][2]-R3g[1][2]*R3g[2][1])
            - R3g[0][1]*(R3g[1][0]*R3g[2][2]-R3g[1][2]*R3g[2][0])
            + R3g[0][2]*(R3g[1][0]*R3g[2][1]-R3g[1][1]*R3g[2][0]))
    classes = set()
    for g in TSTAR:
        classes.add(frozenset(qmul(qmul(h, g), qconj(h)) for h in TSTAR))
    def det3x3(M):
        return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
                - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
                + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
    alldet1 = all(det3x3(ROT[g]) == 1 for g in TSTAR)
    check('O', 'the 3 of T*: kernel = {+-1} (factors through A4, NOT Z3); det 1 on ALL 24 elements; '
               'Z3-lift eigenvalues {1,w,w2}; 7 classes',
          ker == {E4, (-2, 0, 0, 0)} and tr3 == 0 and det3 == 1 and alldet1 and len(classes) == 7,
          'trace 0, det 1, order 3 => eigenvalues {1,w,w2} = K_reg as a Z3-set')

    IRR = {}
    for a in range(3):
        IRR['x%d' % a] = (lambda g, a=a: wpow(a * QMAP[g]))
        IRR['2_%d' % a] = (lambda g, a=a: wmul(wint(g[0]), wpow(a * QMAP[g])))
    IRR['3'] = (lambda g: wint(sum(ROT[g][i][i] for i in range(3))))
    NAMES = ['x0', 'x1', 'x2', '2_0', '2_1', '2_2', '3']
    def inner(f1, f2):
        s = (0, 0)
        for g in TSTAR: s = wadd(s, wmul(f1(g), wconj(f2(g))))
        assert s[1] % 24 == 0 and s[0] % 24 == 0
        return (s[0] // 24, s[1] // 24)
    ortho = all(inner(IRR[a], IRR[b]) == ((1, 0) if a == b else (0, 0))
                for a in NAMES for b in NAMES)
    check('O', 'T* character table orthonormal (7 irreps verified pairwise, exact Z[w] arithmetic)', ortho)

    # ---- W-block: lattice + committed character ------------------------------
    pivots = sorted(BASIS.keys())
    det = 1
    for c in pivots: det *= BASIS[c][c]
    intok = True
    try:
        _ = CW27; _ = CROOT
    except AssertionError:
        intok = False
    check('O', '27+78 weights built; L = span(27 weights) has [Z6:L] = 3; all weights integral in the HNF basis',
          pivots == list(range(6)) and abs(det) == 3 and intok,
          '|det HNF| = %d' % abs(det))

    six_su4 = sorted(TBL_SU4[n] for n, l in enumerate(LBL) if l[0] in ('D', 'Dbar'))
    n_su4_neutral = sum(1 for n in IXX if TBL_SU4[n] == 0)
    check('O', 'S1-A reconciliation: SU(4)-restricted reading reproduces sc669 exactly',
          six_su4 == [1, 1, 1, 2, 2, 2] and n_su4_neutral == 5,
          'six charges %s; 10+1 SU(4)-neutral = 5 (the (1,2,2)+singlet)' % six_su4)

    vwA = vec_of_table(TBL_A); vwB = vec_of_table(TBL_B)
    h122_A = sorted(TBL_A[n] for n, l in enumerate(LBL) if l[0] == 'H')
    n_full_neutral = sum(1 for n in IXX if TBL_A[n] == 0)
    cen16_A = census(TBL_A, IX16); cenX_A = census(TBL_A, IXX)
    mixed = all(cen16_A[c] > 0 and cenX_A[c] > 0 for c in range(3))
    qL0 = next(n for n, l in enumerate(LBL) if l[0] == 'qL')
    D0 = next(n for n, l in enumerate(LBL) if l[0] == 'D')
    check('O', 'S1-B: committed FULL-TRIPLE character is L-linear (in the 729, both conventions); '
               '(1,2,2) deck-CHARGED {1,1,2,2}; exactly ONE immune 10+1 state (theta); every sector mixed',
          len(vwA) == 1 and len(vwB) == 1 and h122_A == [1, 1, 2, 2]
          and n_full_neutral == 1 and cen16_A == (5, 10, 1) and mixed
          and TBL_A[qL0] == TBL_A[D0],
          '16 census (5,10,1); exotic census %s; q_L and D collide at exp 1' % str(cenX_A))

    psi = {'16': 1, '10': -2, '1': 4}
    psi_ok = all((psi[a] - psi[b]) % 3 == 0 for a in psi for b in psi) and psi['16'] % 3 == 1
    zhits = [v for v in itertools.product(range(3), repeat=6)
             if all(phi(CW27[n], v) == 1 for n in range(27))]
    zvec = zhits[0] if zhits else None
    zroots = zvec is not None and all(phi(c, zvec) == 0 for _, c in CROOT)
    check('O', 'S2: psi-charges (1,-2,4) = (1,1,1) mod 3; the E6 centre exists in the 729 and shifts the 27 uniformly '
               '(trivial on every root) [psi-normalization JUDGMENT-tagged]',
          psi_ok and len(zhits) == 1 and zroots)

    # ---- B-block: exhaustive class B -----------------------------------------
    ALLV = list(itertools.product(range(3), repeat=6))
    check('O', 'class-B enumeration = Hom(L,Z3) = 3^6 = 729, exhaustive by basis construction (no sampling)',
          len(ALLV) == 729 and len(set(ALLV)) == 729)

    def c1_committed(v):
        zeros = [c for c in CPS if phi(c, v) == 0]
        return len(zeros) == 8 and all(any(c == s for s in CSM) for c in zeros)
    vwa = vwA[0]; vwb = vwB[0]
    check('O', 'C1-committed(phi_W) passes: PS-root zeros are exactly the 8 SM roots (both conventions)',
          c1_committed(vwa) and c1_committed(vwb))

    results = {}
    for cname, vw, tbl in (('A', vwa, TBL_A), ('B', vwb, TBL_B)):
        nu = next(n for n, l in enumerate(LBL) if l[0] == 'lR' and tbl[n] == (1 if cname == 'A' else 2))
        th = next(n for n, l in enumerate(LBL) if l[0] == 'theta')
        nC1 = nC1C2 = nPassStrict = nPassRelax = nSepOnly = 0
        surv = []
        for v in ALLV:
            vals = [phi(CW27[n], v) for n in range(27)]
            A = set(vals[n] for n in IXX)
            K = set(vals[n] for n in IX16)
            sep = not (A & K)
            if sep: nSepOnly += 1
            ok1 = c1_committed(v)
            if ok1: nC1 += 1
            d0 = (vals[IX16[0]] - tbl[IX16[0]]) % 3
            strict = all((vals[n] - tbl[n]) % 3 == d0 for n in IX16)
            if ok1 and strict:
                nC1C2 += 1; surv.append(v)
                if sep: nPassStrict += 1
            # relaxed / T1: drop the committed nu^c, allow the kept SM-singlet
            # to be either singlet state, at the committed slot charge
            n15 = [n for n in IX16 if n != nu]
            d1 = (vals[n15[0]] - tbl[n15[0]]) % 3
            rel = all((vals[n] - tbl[n]) % 3 == d1 for n in n15)
            if ok1 and rel:
                for keep, drop in ((nu, th), (th, nu)):
                    if vals[keep] != (tbl[nu] + d1) % 3: continue
                    Ar = set(vals[n] for n in IXX if n != th) | {vals[drop]}
                    Kr = set(vals[n] for n in n15) | {vals[keep]}
                    if not (Ar & Kr): nPassRelax += 1
        results[cname] = dict(nC1=nC1, nC1C2=nC1C2, strict=nPassStrict,
                              relax=nPassRelax, seponly=nSepOnly, surv=surv)
    rA, rB = results['A'], results['B']
    check('O', 'B-scan: ZERO separating candidates in 729, strict AND relaxed/T1 modes, both conventions',
          rA['strict'] == 0 and rA['relax'] == 0 and rB['strict'] == 0 and rB['relax'] == 0,
          'convA: C1=%d, C1&C2=%d; convB: C1=%d, C1&C2=%d' % (rA['nC1'], rA['nC1C2'], rB['nC1'], rB['nC1C2']))
    pig = all(set(phi(CW27[n], v) for n in IX16) == {0, 1, 2} for v in rA['surv'] + rB['surv'])
    check('O', 'the pigeonhole exhibited: every C1&C2 survivor has 16-charges covering ALL THREE Z3 sectors '
               '=> separation impossible; the committed flavour table is the obstruction',
          pig and rA['nC1C2'] >= 1 and rB['nC1C2'] >= 1)
    check('O', 'B3: the separation failure is UNCONDITIONAL in Hom(L,Z3): ZERO SEP-only characters -- '
               'the 27 weight geometry alone forces 16/exotic sector overlap for EVERY Z3 character, '
               'before C1/C2 even enter (STRONGER than the scouted expectation; flip disclosed in run history)',
          rA['seponly'] == 0 and rB['seponly'] == 0,
          'convA seponly=%d, convB seponly=%d over all 729' % (rA['seponly'], rB['seponly']))

    # ---- A-block: class A2 ----------------------------------------------------
    thI = next(n for n, l in enumerate(LBL) if l[0] == 'theta')
    nuA = next(n for n, l in enumerate(LBL) if l[0] == 'lR' and TBL_A[n] == 1)
    check('O', 'A2a: nonabelian rho_N excluded -- the committed W is NON-SCALAR on the (nu^c, theta) doublet '
               '(phases 1 vs 0), so no homomorphism with nonabelian SU(2)_N image retains the committed table',
          TBL_A[nuA] == 1 and TBL_A[thI] == 0)

    def det2(a):
        # det-char of 2_a via Lambda^2: (chi(g)^2 - chi(g^2))/2
        f = IRR['2_%d' % a]
        vals = {}
        for g in TSTAR:
            g2 = qmul(g, g)
            x = wadd(wmul(f(g), f(g)), tuple(-t for t in IRR['2_%d' % a](g2)))
            assert x[0] % 2 == 0 and x[1] % 2 == 0
            vals[g] = (x[0] // 2, x[1] // 2)
        return vals
    d2ok = all(all(det2(a)[g] == IRR['x%d' % ((2 * a) % 3)](g) for g in TSTAR) for a in range(3))
    combos = [('3',)] + [('2_%d' % a, 'x%d' % b) for a in range(3) for b in range(3)] \
             + [tuple('x%d' % c for c in m) for m in itertools.combinations_with_replacement(range(3), 3)]
    def detname(combo):
        tot = 0
        for c in combo:
            if c == '3': pass                       # det(3) = 1 (SO(3))
            elif c.startswith('2_'): tot += 2 * int(c[2])
            else: tot += int(c[1])
        return tot % 3
    MENU = [c for c in combos if detname(c) == 0]
    check('O', 'A2b: det(2_a) = x_{2a} verified exactly; the 3-dim det-1 T*-rep menu is complete: 8 items',
          d2ok and len(MENU) == 8 and ('3',) in MENU and ('x0', 'x1', 'x2') in MENU)

    def content(c, combo):
        # multiplicities of the 7 irreps in  x_c (x) rep(combo)
        def f(g):
            s = wpow(c * QMAP[g])
            tot = (0, 0)
            for name in combo: tot = wadd(tot, IRR[name](g))
            return wmul(s, tot)
        return tuple(inner(f, IRR[nm])[0] for nm in NAMES)
    CTAB = {(c, m): content(c, MENU[m]) for c in range(3) for m in range(len(MENU))}
    nKeep = nKeepRem = nSepSupp = 0
    keep_items = []
    c1pass = [v for v in ALLV if c1_committed(v)]
    for v in c1pass:
        vals = [phi(CW27[n], v) for n in range(27)]
        for m in range(len(MENU)):
            s16 = set(); sxx = set()
            for n in IX16: s16 |= {i for i in range(7) if CTAB[(vals[n], m)][i] > 0}
            for n in IXX: sxx |= {i for i in range(7) if CTAB[(vals[n], m)][i] > 0}
            if not (s16 & sxx): nSepSupp += 1
            k16 = all(CTAB[(vals[n], m)][0:3] == (1, 1, 1) for n in IX16)
            if not k16: continue
            nKeep += 1; keep_items.append(MENU[m])
            remove = all(CTAB[(vals[n], m)][0:3] == (0, 0, 0) for n in IXX)
            if remove: nKeepRem += 1
    keep_forced = all(it == ('x0', 'x1', 'x2') for it in keep_items)
    check('O', 'A2c: KEEP (K_reg per 16-weight) FORCES rho_A2 = x0+x1+x2 (abelian, Q8-trivial) -- '
               'and then REMOVE fails on every 10+1 weight: zero candidates pass KEEP&REMOVE',
          nKeep > 0 and keep_forced and nKeepRem == 0,
          'KEEP-passers=%d (all K_reg), KEEP&REMOVE=0' % nKeep)
    # general-m feasibility over the FULL menu (not only KEEP-passers): removal
    # zeroes m on the exotic support; the kept 16 then needs chi-sectors outside it
    nFeas = 0
    for v in c1pass:
        vals = [phi(CW27[n], v) for n in range(27)]
        for m in range(len(MENU)):
            kill = set()
            for n in IXX: kill |= {i for i in range(7) if CTAB[(vals[n], m)][i] > 0}
            feas = all(any(CTAB[(vals[n], m)][i] > 0 for i in range(3) if i not in kill)
                       for n in IX16)
            if feas: nFeas += 1
    check('O', 'A2d: general multiplicity-function feasibility (class C in T-hat*): INFEASIBLE for every '
               '(C1-passing phi) x (menu rep) -- the kept 16 always needs a chi-sector the removal has zeroed',
          nSepSupp == 0 and nFeas == 0,
          'support-separation passes=0; m-feasible candidates=0 over %d x 8' % len(c1pass))

    # ---- C-block: class C alone ------------------------------------------------
    killC = {TBL_A[n] for n in IXX}
    check('O', 'class C alone (committed W, no copies): the 10+1 occupies ALL THREE Z3 sectors, so REMOVE '
               'forces m=0 on every sector the kept 16 needs: INFEASIBLE',
          killC == {0, 1, 2})

    # ---- verdict ----------------------------------------------------------------
    n_total = (rA['strict'] + rA['relax'] + rB['strict'] + rB['relax'] + nKeepRem + nSepSupp + nFeas)
    judg = ['J1 psi-normalization 27 = 16(1)+10(-2)+1(4) under SO(10)xU(1)_psi: standard branching',
            'J2 E8 > E6 x A2 with 248 > (27,3): standard maximal-subgroup branching',
            'J3 centralizer-of-torus connectedness (Borel) closing the non-toral gap up to SM-preserving conjugacy',
            'J4 heterotic per-sector/orbifold counting semantics: the SUFFICIENCY layer, priced into D-HET (667/668 split)',
            'J5 trinification SM-labels of the 27 blocks: standard']
    for j in judg: print('  [JUDGMENT] ' + j)
    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'VERDICT: zero passing candidates across classes A1/A2/B/C under the frozen '
                         'constraints and criterion => EXIT E (EMPTY); kill K1 fires; 673 does not run',
                    n_total == 0,
                    'total passing candidates = %d' % n_total)
    ok = ok and verdict
    ex = ('EXIT E -- EMPTY: the kill fires; no single projection datum in the enumerated classes '
          'discharges R1; the embedding dies honestly; v95 closes at one gate') if ok else 'EXIT H/P -- FAILURE'
    payload = {'gate': 672,
               'su4_six': six_su4, 'su4_neutral_10_1': n_su4_neutral,
               'full_triple_16_census': list(cen16_A), 'full_triple_exotic_census': list(cenX_A),
               'h122_charges': h122_A, 'full_triple_neutral_10_1': n_full_neutral,
               'qL_D_collision_exp': TBL_A[qL0],
               'psi_mod3_uniform': True, 'lattice_index': abs(det),
               'classB': {'enumerated': 729,
                          'convA': {k: rA[k] for k in ('nC1', 'nC1C2', 'strict', 'relax', 'seponly')},
                          'convB': {k: rB[k] for k in ('nC1', 'nC1C2', 'strict', 'relax', 'seponly')}},
               'classA1': 'subsumed: T*ab = Z3',
               'classA2': {'menu': 8, 'keep_passers': nKeep, 'keep_forced_Kreg': keep_forced,
                           'keep_and_remove': nKeepRem, 'support_sep': nSepSupp, 'm_feasible': nFeas},
               'classC': {'exotic_sectors': sorted(killC)},
               'judgment_rows': judg, 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc672-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
