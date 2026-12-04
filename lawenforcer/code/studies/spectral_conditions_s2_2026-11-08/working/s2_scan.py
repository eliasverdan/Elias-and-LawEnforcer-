"""s2_scan.py -- Test S2, the decisive scan (PROTOCOL.txt secs. 4-5). Asserts the frozen prefix hash at start.

Parts (one python process per part; at most two at once):
  P   primary: A_PS, one family, Euclidean D_E, complex Cl, Y-SM generic draws (24) x f in {0.1, 0.7, 5} x 14 orbits;
      conditions (a) Hodge, (b) second order, (b') DDS (i); f = 0 reference on the same draws; T3A's implementation on
      every tenth case (RB6).
  L   special loci on A_PS: T3A's 121-point grid x 14 orbits at f = 0.7 (K2b = the D5 row), and L1 (r = 0 line),
      L2 (one zero Yukawa), L3 (degenerate pairs), at f = 0.7.
  V   the reading V-EQ (A = the orbit's own first-order equalizer), as P; V-EQF (equalizer of the full D_F) at
      f = 0.7; alignment (3 random G_PS rotations per orbit); C-SM (A_SM fixed, control); K5.
  F   three families: A_PS (x) 1_3 and A_EQ (x) 1_3, Y-SM 3x3, W1 patterns S/H/D, f = 0.7.
  RB  robustness, one family, f = 0.7: RB1 (6,1,1) removed / alone, RB2 Krein form D_L, RB3 real Cl_R,
      RB4 the other carrier (Pi_F), RB5 colour-breaking Dirac blocks (Y-ALL).
Usage: python s2_scan.py P > s2_scan_P_run1_output.txt   (from working/; OMP/OPENBLAS/MKL threads = 2)
Records: s2_scan_<part>.jsonl (one line per case).
"""
import sys
import time
import json
import hashlib
import pathlib
import itertools

sys.dont_write_bytecode = True
import numpy as np
import scipy
from scipy.linalg import expm

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s2_lib as L

PROTO = HERE.parent / 'PROTOCOL.txt'
MARKER = b'----- marker: everything above this line is frozen -----'
EXPECTED = '8113243840f02ebdea428e0dfab58ae2ec15066bc5400f0b97bc6b0467b10058'


def say(*a):
    print(*a, flush=True)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix_hash():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


PART = sys.argv[1] if len(sys.argv) > 1 else 'P'
DRY = 'DRY' in sys.argv          # machinery test: random non-orbit blocks, one draw, one scale; no hash check
T0 = time.time()
say('s2_scan.py part %s started (UTC) %s%s' % (PART, time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()),
                                               '  [DRY machinery test]' if DRY else ''))
if not DRY:
    h = prefix_hash()
    say('protocol PROTOCOL.txt frozen_prefix_sha256 =', h)
    if h != EXPECTED:
        say('ABORT: frozen prefix hash differs from', EXPECTED)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
say('source_sha256 s2_scan.py =', sha(__file__))
say('source_sha256 s2_lib.py  =', sha(HERE / 's2_lib.py'))
say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)

R = L.orbit_reps()
SCALES = (0.1, 0.7, 5.0)
NDRAW = 24
GRID = [-1.0, -0.5, -0.3, -0.0584, 0.0, 0.2, 1 / 3, 0.6, 1.0, 1.2835, 2.0]
if DRY:
    _r = np.random.default_rng(99)
    _X = [_r.normal(size=(8, 8)) for _ in range(2)]
    R = {'D5': _X[0] + _X[0].T, 'DRY2': _X[1] + _X[1].T}     # random symmetric blocks, not record orbits
    SCALES = (0.7,)
    NDRAW = 1
    GRID = [0.2]
N8, N4, N3R, NROT = (1, 1, 1, 1) if DRY else (8, 4, 3, 3)
ORBITS = list(R.keys())
RIVALS = [k for k in ORBITS if k != 'D5']
OUT = open(HERE / ('s2_scan_%s%s.jsonl' % (PART, '_DRY' if DRY else '')), 'w', encoding='utf-8')


def rec(**kw):
    OUT.write(json.dumps(kw, default=lambda o: o.item() if hasattr(o, 'item') else str(o)) + '\n')
    OUT.flush()


def cg(rng, shape=None):
    if shape is None:
        return complex(rng.normal(), rng.normal())
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def ysm_draw(k):
    """Y-SM draw k: (y_u, y_nu, y_d, y_e) from independent complex Gaussian Phi1_u, Phi15_u, Phi1_d, Phi15_d."""
    rng = np.random.default_rng(20261108 + k)
    return L.ps_yukawas(cg(rng), cg(rng), cg(rng), cg(rng))


def ysm3_draw(k):
    rng = np.random.default_rng(20261208 + k)
    p1u, p15u, p1d, p15d = (cg(rng, (3, 3)) for _ in range(4))
    return (p1u + p15u, p1u - 3 * p15u, p1d + p15d, p1d - 3 * p15d)


def yuk_T3A(ru, rd, yu=1.0, yd=0.37):
    return (yu * (1 + ru), yu * (1 - 3 * ru), yd * (1 + rd), yd * (1 - 3 * rd))


def evaluate(D, Ab, Jcf, n, seed, hermitian_D=True):
    rng = np.random.default_rng(seed)
    S, _ = L.generators(D, Ab, hermitian_D)
    o = L.cond_orders(D, Ab, Jcf)
    Cp, info = L.commutant_basis(S, n, rng)
    dCp, dC, comps, ok_struct = L.structure(Cp, n, rng)
    fallback = ''
    if not ok_struct:                      # non-generic random element: retry, then (n = 32) T3A's implementation
        Cp, info = L.commutant_basis(S, n, np.random.default_rng(seed + 7919))
        dCp, dC, comps, ok_struct = L.structure(Cp, n, np.random.default_rng(seed + 104729))
        fallback = 'retry'
        if not ok_struct and n == L.N1 and hermitian_D:
            ok3, dCp, dC = L.hodge_T3A(D, Ab, Jcf, n)
            fallback = 'T3A'
    a = bool(o['okbp'] and dC == dCp)
    return dict(a=a, b=bool(o['okb']), bp=bool(o['okbp']), dimClp=dCp, dimCl=dC, struct_ok=bool(ok_struct),
                fallback=fallback, r0=o['r0'], r1=o['r1'], r2=o['r2'], rank2=o['rank2'], gap=info['gap'])


def status_of(frac_by_f):
    """PASS if >= 90 % at every f, FAIL if <= 10 % at every f, else MIXED."""
    fr = list(frac_by_f.values())
    if all(x >= 0.9 for x in fr):
        return 'PASS'
    if all(x <= 0.1 for x in fr):
        return 'FAIL'
    return 'MIXED'


def verdict(st):
    d5 = st['D5']
    riv = [st[k] for k in st if k != 'D5']
    if d5 == 'PASS' and all(v == 'FAIL' for v in riv):
        return 'SELECTS-D5'
    if d5 == 'FAIL' and any(v == 'PASS' for v in riv):
        return 'SELECTS-RIVAL'
    if d5 == 'PASS' and any(v == 'PASS' for v in riv) and any(v == 'FAIL' for v in riv):
        return 'PARTIAL'
    if all(v == 'PASS' for v in st.values()) or all(v == 'FAIL' for v in st.values()):
        return 'BLIND'
    return 'UNRESOLVED'


def table(results, conds=('a', 'b', 'bp'), scales=SCALES, orbits=None):
    """results[(orbit, f)] = list of case dicts. Prints per-orbit fractions and returns statuses and verdicts."""
    orbits = ORBITS if orbits is None else orbits
    out = {}
    for c in conds:
        st = {}
        say('  condition (%s): fraction of draws where it holds, per f %s' % (c, scales))
        for o in orbits:
            fr = {f: np.mean([x[c] for x in results[(o, f)]]) for f in scales}
            st[o] = status_of(fr)
            dims = sorted(set((x['dimClp'], x['dimCl']) for f in scales for x in results[(o, f)]))
            r1 = [x['r1'] for f in scales for x in results[(o, f)]]
            r2 = [x['r2'] for f in scales for x in results[(o, f)]]
            say('    %-11s %s -> %-5s | (dim Cl\', dim Cl) seen %s | r1 [%.1e, %.1e] r2 [%.1e, %.1e]'
                % (o, ' '.join('%.2f' % fr[f] for f in scales), st[o], dims[:4] + (['...'] if len(dims) > 4 else []),
                   min(r1), max(r1), min(r2), max(r2)))
        v = verdict(st)
        say('  => verdict (%s): %s ; passing orbits: %s' % (c, v, [o for o in orbits if st[o] == 'PASS']))
        out[c] = dict(status=st, verdict=v)
    return out


# ======================================================================================================================
A_PS = L.piA_PS
A_SM = L.equalizer(L.maj_L(R['D5']))
say('A_PS dim %d ; A_SM (equalizer of the D5 line) dim %d' % (len(A_PS), len(A_SM)))
SUMMARY = {}

if PART == 'P':
    say('\n==== P: primary (A_PS, one family, D_E, complex Cl, Y-SM) ====')
    results = {}
    t3a_checks, t3a_agree = 0, 0
    struct_bad = 0
    ref0 = []
    for k in range(NDRAW):
        yuk = ysm_draw(k)
        e0 = evaluate(L.D_F(None, 0.0, yuk, 'E'), A_PS, L.Jc, L.N1, seed=900000 + k)
        ref0.append(e0)
        rec(part='P', kind='f0', draw=k, **e0)
    say('  f = 0 reference (orbit-independent): (a) holds at %d of %d draws, (b) at %d, (b\') at %d'
        % (sum(x['a'] for x in ref0), NDRAW, sum(x['b'] for x in ref0), sum(x['bp'] for x in ref0)))
    case = 0
    for o in ORBITS:
        t1 = time.time()
        for f in SCALES:
            results[(o, f)] = []
            for k in range(NDRAW):
                yuk = ysm_draw(k)
                D = L.D_F(R[o], f, yuk, 'E')
                e = evaluate(D, A_PS, L.Jc, L.N1, seed=case)
                struct_bad += (not e['struct_ok'])
                if case % 10 == 0:
                    ok3, dS, dC = L.hodge_T3A(D, A_PS)
                    t3a_checks += 1
                    t3a_agree += (ok3 == e['a'] and dS == e['dimClp'] and dC == e['dimCl'])
                results[(o, f)].append(e)
                rec(part='P', orbit=o, f=f, draw=k, **e)
                case += 1
        say('  %-11s done (%.0f s)' % (o, time.time() - t1))
    say('  structure-method genericity flags: %d of %d cases ; RB6 (T3A implementation, every 10th case): %d of %d agree'
        % (struct_bad, case, t3a_agree, t3a_checks))
    # K10: F2 check -- the first-order residual is nonzero in every f != 0 case
    r1min = min(x['r1'] for v in results.values() for x in v)
    say('  K10 (F2): smallest first-order residual over all f != 0 cases %.2e (> 1e-9: %s)' % (r1min, r1min > 1e-9))
    SUMMARY['P'] = table(results)

elif PART == 'L':
    say('\n==== L: special loci on A_PS (f = 0.7) ====')
    f = 0.7
    loci = {}
    t1 = time.time()
    for o in ORBITS:
        held = {'a': [], 'b': [], 'bp': []}
        for ru in GRID:
            for rd in GRID:
                D = L.D_F(R[o], f, yuk_T3A(ru, rd), 'E')
                e = evaluate(D, A_PS, L.Jc, L.N1,
                             seed=10000 + 1000 * ORBITS.index(o) + 11 * GRID.index(ru) + GRID.index(rd))
                for c in held:
                    if e[c]:
                        held[c].append((ru, rd))
                loci[(o, 'grid', ru, rd)] = e
                rec(part='L', locus='grid', orbit=o, ru=ru, rd=rd, **e)
        say('  %-11s T3A grid: (a) holds at %d of 121, (b) at %d, (b\') at %d ; (a) points %s (%.0f s)'
            % (o, len(held['a']), len(held['b']), len(held['bp']), held['a'][:6], time.time() - t1))
        if o == 'D5':
            say('  K2b (T3A A_PS, f = 0.7, nu_R line: 0 of 121): %s' % ('PASS' if len(held['a']) == 0 else 'FAIL'))
    # L1-L3
    rngL = np.random.default_rng(424242)
    LOCI = {}
    LOCI['L1 r=0'] = [(lambda p1u, p1d: (p1u, p1u, p1d, p1d))(cg(rngL), cg(rngL)) for _ in range(N8)]
    z = []
    for which in range(4):
        for _ in range(N4):
            y = list(L.ps_yukawas(cg(rngL), cg(rngL), cg(rngL), cg(rngL)))
            y[which] = 0.0
            z.append(tuple(y))
    LOCI['L2 one zero'] = z
    both, one = [], []
    for _ in range(N4):
        yu, yd = cg(rngL), cg(rngL)
        both.append((yu, yu * np.exp(1j * rngL.uniform(0, 6.3)), yd, yd * np.exp(1j * rngL.uniform(0, 6.3))))
        one.append((yu, yu * np.exp(1j * rngL.uniform(0, 6.3)), yd, cg(rngL)))
    LOCI['L3 both pairs degenerate'] = both
    LOCI['L3 one pair degenerate'] = one
    for name, ys in LOCI.items():
        line = []
        for o in ORBITS:
            cnt = {'a': 0, 'b': 0, 'bp': 0}
            for j, yuk in enumerate(ys):
                e = evaluate(L.D_F(R[o], f, yuk, 'E'), A_PS, L.Jc, L.N1, seed=7000 + j)
                for c in cnt:
                    cnt[c] += e[c]
                loci[(o, name, j)] = e
                rec(part='L', locus=name, orbit=o, j=j, **e)
            line.append('%s %d/%d/%d' % (o, cnt['a'], cnt['b'], cnt['bp']))
        say('  %-26s (%d draws; holds (a)/(b)/(b\')): %s' % (name, len(ys), '; '.join(line)))
        e0 = [evaluate(L.D_F(None, 0.0, yuk, 'E'), A_PS, L.Jc, L.N1, seed=8000 + j) for j, yuk in enumerate(ys)]
        say('  %-26s f = 0 reference: (a) %d, (b) %d, (b\') %d of %d' % (
            name, sum(x['a'] for x in e0), sum(x['b'] for x in e0), sum(x['bp'] for x in e0), len(ys)))
    # DEGENERATE test (protocol 5.2): loci where the orbits split (D5 holds and a rival fails, or the reverse)
    say('\n  orbit splits on the special loci (protocol 5.2, DEGENERATE):')
    keys = sorted(set(k[1:] for k in loci))
    for c in ('a', 'b', 'bp'):
        splits = []
        for kk in keys:
            hold = [o for o in ORBITS if loci[(o,) + kk][c]]
            if 0 < len(hold) < len(ORBITS) and (('D5' in hold) or len(hold) > 0):
                if ('D5' in hold and len(hold) < len(ORBITS)) or ('D5' not in hold and len(hold) > 0):
                    splits.append((kk, hold))
        say('    (%s): %d split loci%s' % (c, len(splits), (': ' + str(splits[:12])) if splits else ''))
        SUMMARY.setdefault('L', {})[c] = dict(status={'n_split_loci': len(splits)},
                                             verdict='DEGENERATE-candidate' if splits else 'no split')

elif PART == 'V':
    say('\n==== V: the reading V-EQ (A = the orbit\'s own first-order equalizer) ====')
    AEQ = {}
    for o in ORBITS:
        DM = L.maj_L(R[o] / np.linalg.norm(R[o]))
        AEQ[o] = L.equalizer(DM)
        cm = L.commutant_in(DM, A_PS)
        say('  %-11s dim A_EQ = %2d (commutant of D_M in A_PS: %2d)' % (o, len(AEQ[o]), len(cm)))
    results = {}
    case = 0
    for o in ORBITS:
        t1 = time.time()
        for f in SCALES:
            results[(o, f)] = []
            for k in range(NDRAW):
                D = L.D_F(R[o], f, ysm_draw(k), 'E')
                e = evaluate(D, AEQ[o], L.Jc, L.N1, seed=100000 + case)
                results[(o, f)].append(e)
                rec(part='V', reading='V-EQ', orbit=o, f=f, draw=k, dimA=len(AEQ[o]), **e)
                case += 1
        say('  %-11s done (%.0f s)' % (o, time.time() - t1))
    SUMMARY['V-EQ'] = table(results)
    # V-EQ on T3A's grid (special loci), f = 0.7
    say('\n  ---- V-EQ on T3A\'s grid (y_u = 1, y_d = 0.37), f = 0.7: where (a) / (b) hold ----')
    for o in ORBITS:
        rows_a, n_a, n_b = [], 0, 0
        for ru in GRID:
            row = ''
            for rd in GRID:
                D = L.D_F(R[o], 0.7, yuk_T3A(ru, rd), 'E')
                e = evaluate(D, AEQ[o], L.Jc, L.N1,
                             seed=150000 + 1000 * ORBITS.index(o) + 11 * GRID.index(ru) + GRID.index(rd))
                n_a += e['a']
                n_b += e['b']
                row += 'A' if e['a'] else ('b' if e['b'] else '.')
                rec(part='V', reading='V-EQ-grid', orbit=o, ru=ru, rd=rd, **e)
            rows_a.append(row)
        say('    %-11s (a) at %3d of 121, (b) at %3d ; rows r_u (A = (a) holds, b = only (b)): %s'
            % (o, n_a, n_b, ' '.join(rows_a)))
    # V-EQF: equalizer of the full D_F (per draw), f = 0.7
    say('\n  ---- V-EQF (A = equalizer of the full D_F), f = 0.7 ----')
    resF = {}
    for o in ORBITS:
        resF[(o, 0.7)] = []
        dimsA = []
        for k in range(NDRAW):
            D = L.D_F(R[o], 0.7, ysm_draw(k), 'E')
            Af = L.equalizer(D)
            dimsA.append(len(Af))
            e = evaluate(D, Af, L.Jc, L.N1, seed=200000 + k) if len(Af) > 0 else dict(a=False, b=True, bp=True,
                                                                                    dimClp=-1, dimCl=-1, r1=0, r2=0)
            resF[(o, 0.7)].append(e)
            rec(part='V', reading='V-EQF', orbit=o, f=0.7, draw=k, dimA=len(Af), **e)
        say('    %-11s dim A_EQF over draws %s' % (o, sorted(set(dimsA))))
    SUMMARY['V-EQF'] = table(resF, scales=(0.7,))
    # alignment: random G_PS rotations of each representative (Dirac block fixed), 8 draws, f = 0.7
    say('\n  ---- V-EQ alignment: 3 random G_PS rotations per orbit, 8 draws, f = 0.7 ----')
    rngA = np.random.default_rng(31337)
    for o in ORBITS:
        line = []
        for rot in range(NROT):
            X = sum(rngA.normal() * G for G in L.PS_GENS)
            U = expm(X)
            DMr = U @ L.maj_L(R[o] / np.linalg.norm(R[o])) @ U.conj().T
            Ar = L.equalizer(DMr)
            cnt = {'a': 0, 'b': 0}
            for k in range(N8):
                D = L.beta @ (L.dirac_L(*ysm_draw(k)) + 0.7 * DMr)
                e = evaluate(D, Ar, L.Jc, L.N1, seed=300000 + 10 * rot + k)
                cnt['a'] += e['a']
                cnt['b'] += e['b']
                rec(part='V', reading='align', orbit=o, rot=rot, draw=k, dimA=len(Ar), **e)
            line.append('rot%d dimA %d: (a) %d/8 (b) %d/8' % (rot, len(Ar), cnt['a'], cnt['b']))
        say('    %-11s %s' % (o, ' | '.join(line)))
    # C-SM: A_SM fixed for all orbits (presupposes D5; control), and K5
    say('\n  ---- C-SM (A = A_SM for every orbit; presupposes D5; control) and K5, 8 draws, f = 0.7 ----')
    resC = {}
    for o in ORBITS:
        resC[(o, 0.7)] = []
        for k in range(N8):
            D = L.D_F(R[o], 0.7, ysm_draw(k), 'E')
            e = evaluate(D, A_SM, L.Jc, L.N1, seed=400000 + k)
            resC[(o, 0.7)].append(e)
            rec(part='V', reading='C-SM', orbit=o, f=0.7, draw=k, **e)
    SUMMARY['C-SM'] = table(resC, scales=(0.7,))
    k5 = all(x['b'] for x in resC[('D5', 0.7)]) and all(x['a'] for x in resC[('D5', 0.7)])
    say('  K5 (A_SM with the D5 block, generic Y-SM: (b) and (a) hold at all 8 draws): %s' % ('PASS' if k5 else 'FAIL'))

elif PART == 'F':
    say('\n==== F: three families (W1 patterns), f = 0.7 ====')
    ND3 = 1 if DRY else (int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 6)
    A_PS3 = L.lift3(A_PS)
    for pat, w in L.PATS.items():
        F = np.diag(w).astype(complex)
        resP, resV = {}, {}
        t1 = time.time()
        for o in ORBITS:
            resP[(o, 0.7)], resV[(o, 0.7)] = [], []
            AEQ3 = L.lift3(L.equalizer(L.maj_L(R[o] / np.linalg.norm(R[o]))))
            for k in range(ND3):
                D = L.D_F3(R[o], 0.7, F, ysm3_draw(k), 'E')
                e = evaluate(D, A_PS3, L.Jc3, L.N3, seed=500000 + k)
                resP[(o, 0.7)].append(e)
                rec(part='F', reading='A_PS', pattern=pat, orbit=o, draw=k, **e)
                e = evaluate(D, AEQ3, L.Jc3, L.N3, seed=600000 + k)
                resV[(o, 0.7)].append(e)
                rec(part='F', reading='V-EQ', pattern=pat, orbit=o, draw=k, **e)
            say('  pattern %s orbit %-11s done (%.0f s)' % (pat, o, time.time() - t1))
        say('\n  ---- pattern %s: A_PS (x) 1_3 ----' % pat)
        SUMMARY['F-%s-PS' % pat] = table(resP, scales=(0.7,))
        say('\n  ---- pattern %s: V-EQ (x) 1_3 ----' % pat)
        SUMMARY['F-%s-VEQ' % pat] = table(resV, scales=(0.7,))

elif PART == 'RB':
    f = 0.7
    ND = N8
    say('\n==== RB: robustness (one family, f = 0.7, %d draws) ====' % ND)
    # RB1: the (6,1,1) part removed / alone
    say('  ---- RB1: (6,1,1) part removed (10 only) / alone (6 only); A_PS and V-EQ ----')
    for o in ORBITS:
        ten, six = L.sym_parts(R[o])
        for lab, Hx in (('10 only', ten), ('6 only', six)):
            if np.linalg.norm(Hx) < 1e-12 or np.linalg.norm(Hx - R[o]) < 1e-12:
                continue
            Aeq = L.equalizer(L.maj_L(Hx / np.linalg.norm(Hx)))
            cP = {'a': 0, 'b': 0}
            cV = {'a': 0, 'b': 0}
            for k in range(ND):
                D = L.D_F(Hx, f, ysm_draw(k), 'E')
                e = evaluate(D, A_PS, L.Jc, L.N1, seed=700000 + k)
                cP['a'] += e['a']; cP['b'] += e['b']
                rec(part='RB1', orbit=o, variant=lab, alg='A_PS', draw=k, **e)
                e = evaluate(D, Aeq, L.Jc, L.N1, seed=710000 + k)
                cV['a'] += e['a']; cV['b'] += e['b']
                rec(part='RB1', orbit=o, variant=lab, alg='V-EQ', draw=k, dimA=len(Aeq), **e)
            say('    %-11s %-8s stab %2d: A_PS (a) %d/%d (b) %d/%d ; V-EQ (dim %d) (a) %d/%d (b) %d/%d'
                % (o, lab, L.stabiliser_dim(L.maj_L(Hx / np.linalg.norm(Hx))), cP['a'], ND, cP['b'], ND, len(Aeq),
                   cV['a'], ND, cV['b'], ND))
    # RB2: Krein form D_L (adjoints added to the generators)
    say('  ---- RB2: Krein form D_L; A_PS and V-EQ ----')
    for o in ORBITS:
        Aeq = L.equalizer(L.maj_L(R[o] / np.linalg.norm(R[o])))
        cP = {'a': 0, 'b': 0}
        cV = {'a': 0, 'b': 0}
        for k in range(ND):
            D = L.D_F(R[o], f, ysm_draw(k), 'L')
            e = evaluate(D, A_PS, L.Jc, L.N1, seed=720000 + k, hermitian_D=False)
            cP['a'] += e['a']; cP['b'] += e['b']
            rec(part='RB2', orbit=o, alg='A_PS', draw=k, **e)
            e = evaluate(D, Aeq, L.Jc, L.N1, seed=730000 + k, hermitian_D=False)
            cV['a'] += e['a']; cV['b'] += e['b']
            rec(part='RB2', orbit=o, alg='V-EQ', draw=k, **e)
        say('    %-11s A_PS (a) %d/%d (b) %d/%d ; V-EQ (a) %d/%d (b) %d/%d' % (o, cP['a'], ND, cP['b'], ND, cV['a'], ND,
                                                                             cV['b'], ND))
    # RB3: real Cl_R (V-EQ cases where (a) holds; first 3 draws)
    say('  ---- RB3: real Cl_R: dim_R Cl_R against 2 dim_C Cl (V-EQ, 3 draws) ----')
    for o in ORBITS:
        Aeq = L.equalizer(L.maj_L(R[o] / np.linalg.norm(R[o])))
        line = []
        for k in range(N3R):
            D = L.D_F(R[o], f, ysm_draw(k), 'E')
            e = evaluate(D, Aeq, L.Jc, L.N1, seed=740000 + k)
            S, _ = L.generators(D, Aeq)
            dR = L.real_algebra_dim(S, L.N1, maxdim=2 * 1024)
            real_holds = e['a'] and (dR == 2 * e['dimCl'])
            line.append('(dimR %d, 2 dimC %d, complex (a) %s, real (a) %s)' % (dR, 2 * e['dimCl'], e['a'], real_holds))
            rec(part='RB3', orbit=o, draw=k, dimR=dR, real_a=real_holds, **e)
        say('    %-11s %s' % (o, ' '.join(line)))
    # RB4: the other carrier (Pi_F), its 40-dim assignments
    say('  ---- RB4: the gamma_F-halves carrier (Pi_F, Test MC), 40-dim assignments; (a), (b) ----')
    for e3 in itertools.product('PA', repeat=3):
        eps = dict(zip('clr', e3))
        B = L.carrier_algebra('Pi_F', eps)
        if len(B) != 40:
            continue
        line = []
        for o in ORBITS:
            cnt = {'a': 0, 'b': 0}
            for k in range(N4):
                D = L.D_F(R[o], f, ysm_draw(k), 'E')
                e = evaluate(D, B, L.Jc, L.N1, seed=750000 + k)
                cnt['a'] += e['a']; cnt['b'] += e['b']
                rec(part='RB4', eps=''.join(e3), orbit=o, draw=k, **e)
            line.append('%s %d/%d' % (o, cnt['a'], cnt['b']))
        say('    Pi_F eps %s: (a)/(b) of 4: %s' % (''.join(e3), '; '.join(line)))
    # RB5: colour-breaking Dirac blocks (Y-ALL) on A_PS
    say('  ---- RB5: colour-breaking Dirac blocks (1 (x) Phi1 + sum_A lambda_A (x) Phi15_A, random), A_PS ----')
    lam = []
    for i in range(4):
        for j in range(4):
            M = np.zeros((4, 4), complex)
            if i < j:
                M[i, j] = M[j, i] = 1
                lam.append(M.copy())
                M[i, j], M[j, i] = -1j, 1j
                lam.append(M.copy())
    for d in range(3):
        M = np.zeros((4, 4))
        M[:d + 1, :d + 1] = np.eye(d + 1)
        M[d + 1, d + 1] = -(d + 1)
        lam.append(M.astype(complex))
    for o in ORBITS:
        cnt = {'a': 0, 'b': 0, 'bp': 0}
        for k in range(N4):
            rng = np.random.default_rng(760000 + k)
            DL = L.dirac_L_menu(np.eye(4), cg(rng, (2, 2)))
            for Lm in lam:
                DL = DL + L.dirac_L_menu(Lm, cg(rng, (2, 2)) * 0.5)
            DL = DL + f * L.maj_L(R[o] / np.linalg.norm(R[o]))
            D = L.beta @ DL
            e = evaluate(D, A_PS, L.Jc, L.N1, seed=770000 + k)
            for c in cnt:
                cnt[c] += e[c]
            rec(part='RB5', orbit=o, draw=k, **e)
        say('    %-11s (a) %d/4 (b) %d/4 (b\') %d/4' % (o, cnt['a'], cnt['b'], cnt['bp']))

json.dump({k: {c: dict(status=v[c]['status'], verdict=v[c]['verdict']) for c in v} for k, v in SUMMARY.items()},
          open(HERE / ('s2_scan_%s%s_summary.json' % (PART, '_DRY' if DRY else '')), 'w', encoding='utf-8'), indent=1)
OUT.close()
say('\nSUMMARY part %s: %s' % (PART, {k: {c: v[c]['verdict'] for c in v} for k, v in SUMMARY.items()}))
say('done, %.0f s ; finished (UTC) %s' % (time.time() - T0, time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
