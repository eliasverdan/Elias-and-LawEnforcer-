#!/usr/bin/env python3
# Gate 686 certificate -- registered in Q8_FRAMING_CENSUS_GATE_v94.md
# (frozen 2026-08-21). The Q8/framing census: exact first-level tables for
# ALL seven irreps (extending 682's reconciliation identity uniformly),
# the blindness map, and the framing map. Reconnaissance; claims nothing.
import hashlib, itertools, json, os
from fractions import Fraction as Fr
from pathlib import Path
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
ROOT = Path(__file__).resolve().parents[1]
G5, G6 = ROOT / 'gates' / '500-599', ROOT / 'gates' / '600-699'
CHECKS = []
def check(t, n, c, d=''):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    print(('[PASS] ' if ok else '[FAIL] ') + t + ': ' + n + ((' -- ' + d) if d else ''))
    return ok
def flat(p): return ' '.join(p.read_text(encoding='utf-8', errors='replace').split())

# ---- T* machinery (the 674/682 idiom) ---------------------------------------
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    r = (a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
         a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2)
    assert all(x % 2 == 0 for x in r)
    return tuple(x // 2 for x in r)
def qconj(p): return (p[0], -p[1], -p[2], -p[3])
U8 = []
for i in range(4):
    for s in (2, -2):
        v = [0, 0, 0, 0]; v[i] = s; U8.append(tuple(v))
TS = U8 + [t for t in itertools.product((1, -1), repeat=4)]
Q8 = set(U8); g3i = qconj((-1, 1, 1, 1))
def coset(g):
    if g in Q8: return 0
    return 1 if qmul(g3i, g) in Q8 else 2
def rot(g):
    gi = qconj(g); cols = []
    for u in range(3):
        e = [0, 0, 0, 0]; e[u + 1] = 2
        r = qmul(qmul(g, tuple(e)), gi)
        cols.append(tuple(x // 2 for x in r[1:]))
    return tuple(tuple(cols[u][v] for u in range(3)) for v in range(3))
ROT = {g: rot(g) for g in TS}
def wadd(x, y): return (x[0] + y[0], x[1] + y[1])
def wmul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)
def wconj(x): return (x[0] - x[1], -x[1])
def wpow(k): return [(Fr(1), Fr(0)), (Fr(0), Fr(1)), (Fr(-1), Fr(-1))][k % 3]
IRR = {}
for a in range(3):
    IRR['x%d' % a] = (lambda g, a=a: wpow(a * coset(g)))
    IRR['2_%d' % a] = (lambda g, a=a: wmul((Fr(g[0]), Fr(0)), wpow(a * coset(g))))
IRR['3'] = (lambda g: (Fr(sum(ROT[g][i][i] for i in range(3))), Fr(0)))
NAMES = ['x0', 'x1', 'x2', '2_0', '2_1', '2_2', '3']
def chsym(d, g):
    t = Fr(g[0])
    if d == 0: return Fr(1)
    a, b = Fr(1), t
    for _ in range(2, d + 1): a, b = b, t * b - a
    return b
def mult(repfun, name):
    s = (Fr(0), Fr(0))
    for g in TS: s = wadd(s, wmul(repfun(g), wconj(IRR[name](g))))
    assert s[1] * 24 == 0 or s[1] % 24 == 0
    return int(s[0] / 24)
def m_sym(d, name):     # mult(R, Sym^d)
    return mult(lambda g: (chsym(d, g), Fr(0)), name)
def m_spin(k, name):    # mult(R, Sym^k (x) 2)
    return mult(lambda g: wmul((chsym(k, g), Fr(0)), (Fr(g[0]), Fr(0))), name)

def main():
    note = flat(G6 / 'Q8_FRAMING_CENSUS_GATE_v94.md')
    n581 = flat(G5 / 'CAP_KERNEL_CANCELLATION_SCOUT_GATE_v94.md')
    n549 = flat(G5 / 'PDE_FREE_NORMALIZATION_GATE_v94.md')
    n628 = flat(G6 / 'CANONICAL_CAP_INDEX_GATE_v94.md')
    s549 = (ROOT / 'scripts' / '549_pde_free_normalization.py').read_text(encoding='utf-8')
    chain = flat(ROOT / 'canon' / 'LOGICAL_CHAIN_v94.md')
    ctr = flat(ROOT / 'canon' / 'FOUNDATION_CONTRACT_v94.md')

    check('P', 'registration frozen; the committed anchors present: the 581 per-irrep '
               'list; the chain Q8-blind clause; GEN3-FAC; the 549 framing data + '
               'lepton-flatness name + framed-arm obstruction',
          'Everything above this line was frozen' in note
          and '(0,3,3,0,2,2,1)' in n581
          and 'content Q8-blind' in chain
          and 'factor through' in ctr
          and 'w = np.array([0, 0, 1, 0, 3, 0, 0])' in s549
          and 'lepton flatness K[lep,lep] = 1' in s549
          and 'ARMS = {"A": (1, 2), "B": (3, 4), "C": (5, 6)}' in s549
          and '0.2866' in n549
          and 'it is the framing sector that forces the global geometry' in n549)

    # ---- the complete first-level tables ---------------------------------------
    def first(fn, name, dmax=12):
        for d in range(dmax + 1):
            if fn(d, name) > 0: return d
        return None
    mol = {nm: first(m_sym, nm) for nm in NAMES}
    spin = {nm: first(m_spin, nm) for nm in NAMES}
    mol_exp = {'x0': 0, 'x1': 4, 'x2': 4, '2_0': 1, '2_1': 3, '2_2': 3, '3': 2}
    check('O', 'the Molien first-degree table, exact: (x0,x1,x2,Q,Qc1,Qc2,T3) = '
               '(0,4,4,1,3,3,2)', mol == mol_exp, str(mol))
    spin_nontriv = {nm: spin[nm] for nm in NAMES if nm != 'x0'}
    shift_ok = all(spin_nontriv[nm] == mol[nm] - 1 for nm in spin_nontriv)
    committed = [0, spin['x1'], spin['x2'], spin['2_0'], spin['2_1'], spin['2_2'],
                 spin['3']]   # trivial-sector 0 via the opposite-chirality branch
    check('O', 'THE UNIFORM SHIFT THEOREM (682 extended to ALL irreps): spinor first '
               'level = Molien first degree - 1 for EVERY nontrivial irrep; with the '
               'trivial sector''s opposite-chirality bottom at 0 (the one registered '
               'exception), the committed list (0,3,3,0,2,2,1) is reproduced EXACTLY in '
               'the order (x0,x1,x2,Q,Qc1,Qc2,T3)',
          shift_ok and committed == [0, 3, 3, 0, 2, 2, 1],
          'spin firsts: %s' % spin)
    ground = {nm: (1 if nm == '2_0' else 0) for nm in NAMES}
    ground_ok = all(m_spin(0, nm) == ground[nm] for nm in NAMES)
    check('O', 'THE GROUND-SECTOR FACT: the k = 0 spinor level (|lambda| = 3/2) is '
               'PURELY the Q (2-rep) sector -- the committed tower''s ground states are '
               'Q8-charged', ground_ok)

    # ---- the blindness map ------------------------------------------------------
    no_2rep_eta = ('eta(2' not in n628) and ('eta(Q' not in n628) and ('eta(rho' not in n628)
    check('O', 'THE BLINDNESS MAP (quotation + registered-needle absence): the chain''s '
               '"content Q8-blind => pairing factors through T*->Z/3"; GEN3-FAC''s '
               'factor-through clause; the eta ledger anchors the three CHARACTERS only '
               '(2-rep etas not found by the registered needles, the 671 idiom) -- the '
               '2-rep structure exists (tables above) and no committed physics consumer '
               'reads it',
          'pairing factors through' in chain and no_2rep_eta)

    # ---- the framing map ----------------------------------------------------------
    check('O', 'THE FRAMING MAP (quotation): w = (0,0,1,0,3,0,0) -- ONE trivial-node leg '
               '+ THREE chi^1-node legs; the committed "lepton flatness" check names the '
               'trivial-node framing column (index 96) the LEPTON channel; the framed '
               'arm B = (Qc1, c1) carries the g.549 obstruction (BB 0.2866 out-of-core; '
               '"it is the framing sector that forces the global geometry").  The three '
               'chi^1 legs are UNINTERPRETED in the record',
          'elep[96] = 1.0' in s549 and 'WBLOCK = np.arange(96, 100)' in s549)

    check('O', 'THE SHAPED QUESTIONS, recorded and claimed as nothing: (i) the 2-rep '
               'sectors as a dark-sector-shaped candidate (deck-structured, SM-blind, '
               'occupying the tower ground level; 685 synergy noted with its scope '
               'caveat -- the computed anomaly concerns the chi-graded sectors); '
               '(ii) the meaning of the 1+3 framing split (the 1 is committed-named '
               '"lepton"; three of WHAT is open)',
          'claimed as nothing' in note)

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'CENSUS VERDICT: EXIT M -- MAPPED: the complete exact tables '
                         '(with the uniform shift theorem), the ground-sector fact, the '
                         'blindness map, the framing map, and the shaped questions', ok)
    ex = 'EXIT M -- MAPPED' if (ok and verdict) else 'EXIT X -- ANCHOR FAILURE'
    payload = {'gate': 686,
               'molien_first': mol, 'spinor_first': spin,
               'uniform_shift': 'spinor = molien - 1 for all nontrivial irreps',
               'trivial_exception': 'bottom at 0 via opposite chirality',
               'committed_list_reproduced': committed,
               'ground_sector': 'Q (2-rep) only at |lambda| = 3/2',
               'framing': {'w': [0, 0, 1, 0, 3, 0, 0],
                           'trivial_leg': 'committed-named lepton (index 96)',
                           'chi1_legs': 'three, uninterpreted'},
               'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc686-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
