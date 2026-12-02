#!/usr/bin/env python3
# Gate 681 certificate -- registered in PDTN_CALIBRATION_GATE_v94.md
# (frozen 2026-08-21). Track-C calibration MUST-PASS: rebuild the shared
# boundary group-data object independently and reproduce g.626's committed
# linking-defect table and g.628's canonical-cap-index package exactly.
# Exact arithmetic only (doubled-integer quaternions, Z[w], Fractions).
import hashlib, itertools, json, os, re, subprocess, sys
from fractions import Fraction as Fr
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

# ---- T* (doubled integers), cosets, Z[w] -----------------------------------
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
Q8 = set(U8)
g3 = (-1, 1, 1, 1); g3i = qconj(g3)
def coset(g):
    if g in Q8: return 0
    return 1 if qmul(g3i, g) in Q8 else 2
def wadd(x, y): return (x[0] + y[0], x[1] + y[1])
def wpow(k): return [(Fr(1), Fr(0)), (Fr(0), Fr(1)), (Fr(-1), Fr(-1))][k % 3]
def wscale(x, s): return (x[0] * s, x[1] * s)

# ---- E6 Cartan (the 675 adjacency), lattice objects ------------------------
EDG = [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5)]
C = [[2 if i == j else 0 for j in range(6)] for i in range(6)]
for (a, b) in EDG: C[a][b] = C[b][a] = -1
def mat_inv(M):
    n = len(M)
    A = [[Fr(M[i][j]) for j in range(n)] + [Fr(1 if k == i else 0) for k in range(n)]
         for i, _ in enumerate(M) for k in [0]] if False else None
    # straightforward Gauss-Jordan with Fractions
    A = [[Fr(M[i][j]) for j in range(n)] + [Fr(int(i == j)) for j in range(n)]
         for i in range(n)]
    for c0 in range(n):
        p = next(r for r in range(c0, n) if A[r][c0] != 0)
        A[c0], A[p] = A[p], A[c0]
        pv = A[c0][c0]
        A[c0] = [x / pv for x in A[c0]]
        for r in range(n):
            if r != c0 and A[r][c0] != 0:
                f = A[r][c0]
                A[r] = [x - f * y for x, y in zip(A[r], A[c0])]
    return [[A[i][n + j] for j in range(n)] for i in range(n)]
def minors(M):
    out = []
    for k in range(1, len(M) + 1):
        A = [[Fr(M[i][j]) for j in range(k)] for i in range(k)]
        det = Fr(1)
        for c0 in range(k):
            p = next((r for r in range(c0, k) if A[r][c0] != 0), None)
            if p is None: det = Fr(0); break
            if p != c0: A[c0], A[p] = A[p], A[c0]; det = -det
            det *= A[c0][c0]
            for r in range(c0 + 1, k):
                f = A[r][c0] / A[c0][c0]
                A[r] = [x - f * y for x, y in zip(A[r], A[c0])]
        out.append(det)
    return out

def rerun_in_mimic():
    """RUN-2 CORRECTION, disclosed: in-place re-runs fail on the PRE-REORG
    root paths the 626/628 provenance layers hard-code (the pre-declared
    environmental class).  Repair: rebuild the pre-reorg layout in a temp
    sandbox from BYTE-IDENTICAL copies of the current repo's files, re-run
    both certificates there, and require their payload hashes to match the
    committed records EXACTLY.  The repo itself is never touched."""
    import shutil, tempfile
    mim = Path(tempfile.mkdtemp(prefix='g681_mimic_'))
    try:
        (mim / 'scripts').mkdir(); (mim / 'ledger').mkdir()
        for sub in ('000-099', '100-199', '200-299', '300-399', '400-499',
                    '500-599', '600-699', 'unnumbered'):
            d = ROOT / 'gates' / sub
            if d.exists():
                for p in d.glob('*.md'): shutil.copy2(p, mim / p.name)
        for p in (ROOT / 'canon').glob('*.md'): shutil.copy2(p, mim / p.name)
        for p in (ROOT / 'scripts').glob('*.py'):
            shutil.copy2(p, mim / 'scripts' / p.name)
        for p in (ROOT / 'ledger').glob('*.md'):
            shutil.copy2(p, mim / 'ledger' / p.name)
        shutil.copytree(ROOT / 'k3_realization_data', mim / 'k3_realization_data')
        iw = mim / 'interface_work' / 'proof_round6'
        iw.mkdir(parents=True)
        shutil.copy2(ROOT / 'interface_work' / 'proof_round6' /
                     'descent_kernel_integration.md', iw)
        outs = {}
        for name in ('626_charged_linking_defect.py', '628_canonical_cap_index.py'):
            r = subprocess.run([sys.executable, '-B', str(mim / 'scripts' / name)],
                               capture_output=True, text=True, errors='replace',
                               timeout=900, cwd=str(mim / 'scripts'))
            outs[name[:3]] = (r.returncode, r.stdout + '\n' + r.stderr)
        return outs
    finally:
        shutil.rmtree(mim, ignore_errors=True)

def main():
    note = flat(G6 / 'PDTN_CALIBRATION_GATE_v94.md')
    n678 = flat(G6 / 'AC_PACKAGE_SCOPING_GATE_v94.md')
    n626 = flat(G6 / 'CHARGED_LINKING_DEFECT_GATE_v94.md')
    n628 = flat(G6 / 'CANONICAL_CAP_INDEX_GATE_v94.md')
    led3 = flat(ROOT / 'ledger' / '300-399.md')

    check('P', 'registration frozen; 678 freeze consumed; the C2 descriptor correction '
               'DISCLOSED in the registration (the committed table, not the refuted '
               '1/3-2/3 pattern, is the target)',
          'Everything above this line was frozen' in note
          and '39f7abe9' in n678
          and 'mischaracterizes the committed record' in note
          and 'cannot pose as blind' in note)
    check('P', 'g.626 committed targets quotable: the per-class table, the 1/3 relative '
               'defect, and the refutation structure',
          "FRACTIONAL_PART_BY_CLASS={'0': '0', '1': '1/3', '2': '1/3'}" in n626
          and 'congruent to `1/3` modulo one' in n626
          and 'cannot separate a class from its inverse' in n626)
    check('P', 'g.628 committed targets quotable: the eta anchors, the plus-branch '
               'selection, the coincidence, the zero indices; the g.383 h=0 needle live',
          'eta(chi_0) = 167/144' in n628 and 'INDEX_TRIVIAL=0' in n628
          and '167/288' in n628 and 'Only the `plus` branch yields integers' in n628
          and 'h=0 for all flat twists' in led3)

    # R1 ------------------------------------------------------------------
    classes = set()
    for g in TS:
        classes.add(frozenset(qmul(qmul(h, g), qconj(h)) for h in TS))
    sizes = sorted(len(c) for c in classes)
    trmul = sorted(next(iter(c))[0] for c in classes)
    check('O', 'R1: T* rebuilt -- class sizes {1,1,4,4,4,4,6} and trace multiset '
               '{-2,-1,-1,0,1,1,2} reproduce the committed anchor data',
          len(TS) == 24 and sizes == [1, 1, 4, 4, 4, 4, 6]
          and trmul == [-2, -1, -1, 0, 1, 1, 2])

    # R2 ------------------------------------------------------------------
    ok2 = True
    for c0 in (-2, 0, 1, -1):
        s2 = Fr(2 - c0, 4)          # sin^2(theta/2) = (1 - c/2)/2 = (2-c)/4
        c2 = Fr(2 + c0, 4)          # cos^2(theta/2) = (1 + c/2)/2 = (2+c)/4
        if Fr(1) / (4 * s2) != Fr(1, 2 - c0): ok2 = False
        if c2 / s2 != Fr(2 + c0, 2 - c0): ok2 = False
    check('O', 'R2: the two defect functions derived per class via the half-angle steps: '
               'Dirac 1/(2-tr), signature (2+tr)/(2-tr) -- exact rational identities', ok2)

    # R3 ------------------------------------------------------------------
    eta = {}
    for q in (0, 1, 2):
        s = (Fr(0), Fr(0))
        for g in TS:
            if g == (2, 0, 0, 0): continue
            s = wadd(s, wscale(wpow(q * coset(g)), Fr(1, 2 - g[0])))
        eta[q] = (s[0] / 12 + s[1] * 0, s[1] / 12)   # w-part must vanish
    check('O', 'R3: eta anchors recomputed in Z[w]: eta(chi0) = 167/144, '
               'eta(chi1) = eta(chi2) = -25/144, imaginary parts zero',
          eta[0] == (Fr(167, 144), Fr(0)) and eta[1] == (Fr(-25, 144), Fr(0))
          and eta[2] == (Fr(-25, 144), Fr(0)))
    ETA0, ETA1 = Fr(167, 144), Fr(-25, 144)

    # R4 ------------------------------------------------------------------
    mins = minors(C)
    Cpos = all(x > 0 for x in mins)
    sig = Fr(-6)
    esign = Fr(0)
    for g in TS:
        if g == (2, 0, 0, 0): continue
        esign += Fr(2 + g[0], 2 - g[0])
    esign = esign / 24
    branches = {}
    for sgn, es in (('plus', esign), ('minus', -esign)):
        p1 = 3 * (sig + es)
        ahat = -p1 / 24
        branches[sgn] = (es, ahat)
    coinc = branches['plus'][1] == Fr(167, 288) == ETA0 / 2
    check('O', 'R4: sigma = -6 (Cartan pos-def by exact minors, det 3); eta_sign = 49/36; '
               'both branches carried (int A-hat = 167/288 plus / 265/288 minus); THE '
               'COINCIDENCE int A-hat = 167/288 = eta(chi0)/2 on the plus branch',
          Cpos and mins[-1] == 3 and esign == Fr(49, 36)
          and branches['minus'][1] == Fr(265, 288) and coinc)

    # R5 ------------------------------------------------------------------
    Cinv = mat_inv(C)
    diagQ = [-Cinv[i][i] for i in range(6)]          # d^T Q^{-1} d for basis
    mset = sorted(diagQ)
    phis = []
    for phi in itertools.product(range(3), repeat=6):
        if all(sum(C[i][j] * phi[j] for j in range(6)) % 3 == 0 for i in range(6)):
            phis.append(phi)
    phi = next(p for p in phis if any(x for x in p))
    cls = [phi[i] % 3 for i in range(6)]
    byclass = {}
    for i in range(6):
        fr = (-Cinv[i][i] / 2) % 1
        byclass.setdefault(cls[i], set()).add(fr)
    table_ok = (byclass.get(0) == {Fr(0)} and byclass.get(1) == {Fr(1, 3)}
                and byclass.get(2) == {Fr(1, 3)})
    box = list(itertools.product((-1, 0, 1), repeat=6))
    def qform(d):
        Qi = [[-Cinv[i][j] for j in range(6)] for i in range(6)]
        return sum(d[i] * Qi[i][j] * d[j] for i in range(6) for j in range(6))
    even_ok = all(sum(m[i] * (-C[i][j]) * m[j] for i in range(6) for j in range(6)) % 2 == 0
                  for m in box)
    reps = []
    for cval in (0, 1, 2):
        reps.append(next(tuple(int(k == i) for k in range(6))
                         for i in range(6) if cls[i] == cval))
    inv_ok, sym_ok = True, True
    for d in reps:
        base = (qform(d) / 2) % 1
        if (qform(tuple(-x for x in d)) / 2) % 1 != base: sym_ok = False
        for m in box[:729]:
            dm = tuple(d[i] - sum(C[i][j] * m[j] for j in range(6)) for i in range(6))
            if (qform(dm) / 2) % 1 != base: inv_ok = False; break
        if not inv_ok: break
    check('O', 'R5: the linking table from MY Cartan: basis multiset '
               '{-6, -10/3 x2, -2, -4/3 x2}; discriminant group Z3 (3 characters); '
               'per-class fractional parts {0: 0, 1: 1/3, 2: 1/3}; q(-d) = q(d); '
               'even-diagonal step on the 729-box; class-invariance on the twist box',
          mset == sorted([Fr(-6), Fr(-10, 3), Fr(-10, 3), Fr(-2), Fr(-4, 3), Fr(-4, 3)])
          and len(phis) == 3 and table_ok and even_ok and inv_ok and sym_ok,
          'classes %s, diag %s' % (cls, [str(x) for x in diagQ]))

    # R6 ------------------------------------------------------------------
    indO_p = branches['plus'][1] - ETA0 / 2
    indL_p = Fr(-4, 3) / 2 + branches['plus'][1] - ETA1 / 2
    indO_m = branches['minus'][1] - ETA0 / 2
    indL_m = Fr(-4, 3) / 2 + branches['minus'][1] - ETA1 / 2
    all_int_p = all((v / 2 + branches['plus'][1] - (ETA1 if cls[i] else ETA0) / 2
                     ).denominator == 1 for i, v in enumerate(diagQ))
    any_nonint_m = any((v / 2 + branches['minus'][1] - (ETA1 if cls[i] else ETA0) / 2
                        ).denominator != 1 for i, v in enumerate(diagQ))
    check('O', 'R6: the indices reproduce: ind(O) = 0, ind(L1) = ind(L2) = 0 (h = 0 '
               'consumed); the minus branch gives 49/144 non-integers and is discarded '
               'by integrality; ALL basis sectors integral on the plus branch only',
          indO_p == 0 and indL_p == 0 and indO_m == Fr(49, 144)
          and indL_m == Fr(49, 144) and all_int_p and any_nonint_m)

    # R7 ------------------------------------------------------------------
    TR = [g[0] for g in TS]; CS = [coset(g) for g in TS]
    def chi(j2, t):
        if j2 == 0: return Fr(1)
        a, b = Fr(1), Fr(t)
        for _ in range(2, j2 + 1): a, b = b, t * b - a
        return b
    def N(j2, q):
        A = [Fr(0)] * 3
        for i in range(24): A[CS[i]] += chi(j2, TR[i])
        return (A[0] + A[1] + A[2]) / 24 if q % 3 == 0 else (2 * A[0] - A[1] - A[2]) / 48
    P1 = [N(j2, 1) - N(j2, 0) for j2 in range(12)]
    okN = all(N(j2, q).denominator == 1 and N(j2, q) >= 0
              for j2 in range(25) for q in (0, 1, 2))
    check('O', 'R7: THE SHARED-DATA POINT, computational: the SAME class/coset arrays '
               'generate the bulk tower multiplicities N_{2j}(chi_q) (integral, spot '
               'anchors, Delta-N 12-periodic mean-zero) AND the cap-side eta/defect/index '
               'package above -- one committed group-data object feeds both sides of the '
               'weld',
          okN and N(0, 0) == 1 and N(1, 0) == 0 and sum(P1) == 0
          and all(N(j2, 1) - N(j2, 0) == P1[j2 % 12] for j2 in range(48)))

    # R8 ------------------------------------------------------------------
    exp626 = re.search(r'PAYLOAD_SHA256=([0-9a-f]{64})', n626).group(1)
    exp628 = re.search(r'PAYLOAD_SHA256=([0-9a-f]{64})', n628).group(1)
    outs = rerun_in_mimic()
    rc6, out6 = outs['626']; rc8, out8 = outs['628']
    check('P', 'R8: regression re-runs TODAY in a pre-reorg-layout sandbox (byte-identical '
               'copies; repo untouched): sc.626 15/15 EXIT A and sc.628 16/16 EXIT A with '
               'PAYLOAD hashes BYTE-MATCHING the committed 2026-08-16 records -- the reorg '
               'altered no consumed byte (in-place runs fail only on the pre-reorg root '
               'paths, the pre-declared environmental class; run-1 disclosure)',
          rc6 == 0 and rc8 == 0
          and 'EXIT A -- LINKING DEFECT FIXED' in out6
          and "FRACTIONAL_PART_BY_CLASS={'0': '0', '1': '1/3', '2': '1/3'}" in out6
          and ('PAYLOAD_SHA256=' + exp626) in out6
          and 'EXIT A -- CANONICAL CAP INDEX' in out8
          and 'INDEX_TRIVIAL=0' in out8
          and ('PAYLOAD_SHA256=' + exp628) in out8,
          'payloads match sc626-%s / sc628-%s' % (exp626[:8], exp628[:8]))

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'CALIBRATION VERDICT: every committed identity of the weld''s '
                         'topological layer reproduced independently from one rebuilt '
                         'group-data object => CAL-PASS; gate 682 (Track-C forcing: does '
                         'the CONTINUOUS matching layer pin an interface datum?) is ARMED',
                    ok)
    ex = ('EXIT CAL-PASS -- THE MUST-PASS PASSES: g.626 and g.628 reproduced; the '
          'shared-data matching point exhibited; 682 armed') if (ok and verdict) else \
         'EXIT K-CAL -- CALIBRATION FAILURE: Track C dies at calibration'
    payload = {'gate': 681,
               'eta': {'chi0': '167/144', 'chi1': '-25/144', 'chi2': '-25/144'},
               'eta_sign': '49/36', 'int_Ahat': {'plus': '167/288', 'minus': '265/288'},
               'coincidence': 'int Ahat = 167/288 = eta(chi0)/2',
               'linking': {'diag': [str(x) for x in diagQ], 'classes': cls,
                           'by_class': {str(k): sorted(str(x) for x in v)
                                        for k, v in byclass.items()}},
               'indices': {'O': str(indO_p), 'L': str(indL_p),
                           'minus_branch': str(indO_m)},
               'rerun': {'626': rc6, '628': rc8}, 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc681-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
