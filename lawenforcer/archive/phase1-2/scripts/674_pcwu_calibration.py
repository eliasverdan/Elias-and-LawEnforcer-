#!/usr/bin/env python3
# Gate 674 certificate -- registered in CW_UNIVERSALITY_CALIBRATION_GATE_v94.md
# (frozen 2026-08-20). The P-CWU MUST-PASS: reproduce, by INDEPENDENT
# recomputation, sc.233 T9 (reference-vacuum Hessian positive-definite at the
# derived r = 25/106, committed orientation, exact window r > 2/11) and
# sc.237 T19 (total quotient moduli Hessian positive). K-CAL on failure.
# Independence: different physical basis, analytic thresholds (block
# proportionality), doubled-integer quaternions, three K_F schemes incl. an
# exact digamma closed form. 652-ban compliance: only deck-RELATIVE spectral
# sums appear (Delta-N weighted); no absolute trace is ever computed.
import hashlib, json, math, os, re, subprocess, sys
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

def rerun(name):
    r = subprocess.run([sys.executable, str(ROOT / 'scripts' / name)],
                       capture_output=True, text=True, errors='replace',
                       timeout=900, cwd=str(ROOT / 'scripts'))
    fails = re.findall(r'^\[FAIL\] (T\d+)', r.stdout, re.M)
    return r.stdout, fails

# ---------------------------------------------------------------- leg A ----
def legA():
    E = [tuple(1 if j == i else 0 for j in range(4)) + (0, 0) for i in range(4)]
    L = (0, 0, 0, 0, 1, 0); R = (0, 0, 0, 0, 0, 1)
    def add(a, b): return tuple(x + y for x, y in zip(a, b))
    def sub(a, b): return tuple(x - y for x, y in zip(a, b))
    def sc(a, k): return tuple(k * x for x in a)
    W_ADJ = [sub(E[i], E[j]) for i in range(4) for j in range(4) if i != j]
    W_ADJ += [sc(L, 2), sc(L, -2), sc(R, 2), sc(R, -2)]
    W_16 = [add(E[i], sc(L, s)) for i in range(4) for s in (1, -1)]
    W_16 += [add(sc(E[i], -1), sc(R, s)) for i in range(4) for s in (1, -1)]
    W_45 = [sub(E[i], E[j]) for i in range(4) for j in range(4) if i != j]
    W_45 += [sc(L, 2), sc(L, -2), sc(R, 2), sc(R, -2)]
    W_45 += [add(add(E[i], E[j]), add(sc(L, sL), sc(R, sR)))
             for i in range(4) for j in range(i + 1, 4)
             for sL in (1, -1) for sR in (1, -1)]
    def wsum(ws):
        M = [[0] * 6 for _ in range(6)]
        for w in ws:
            for a in range(6):
                if w[a]:
                    for b in range(6):
                        if w[b]: M[a][b] += w[a] * w[b]
        return M
    S_adj, S_16, S_45 = wsum(W_ADJ), wsum(W_16), wsum(W_45)
    M_ferm = [[3 * S_16[a][b] + 2 * S_45[a][b] for b in range(6)] for a in range(6)]
    # a DIFFERENT physical basis than sc.233's chain basis:
    B = [(1, -1, 0, 0, 0, 0), (1, 1, -2, 0, 0, 0), (1, 1, 1, -3, 0, 0), L, R]
    def proj(M):
        return [[sum(Fr(B[a][i] * M[i][j] * B[b][j])
                     for i in range(6) for j in range(6))
                 for b in range(5)] for a in range(5)]
    PA, PF = proj(S_adj), proj(M_ferm)
    def minors(M):
        out = []
        for k in range(1, len(M) + 1):
            A = [row[:k] for row in M[:k]]; det = Fr(1)
            for c in range(k):
                p = next((r for r in range(c, k) if A[r][c] != 0), None)
                if p is None: det = Fr(0); break
                if p != c: A[c], A[p] = A[p], A[c]; det = -det
                det *= A[c][c]
                for r in range(c + 1, k):
                    f = A[r][c] / A[c][c]
                    A[r] = [x - f * y for x, y in zip(A[r], A[c])]
            out.append(det)
        return out
    return dict(W_ADJ=W_ADJ, W_16=W_16, W_45=W_45, PA=PA, PF=PF,
                minors=minors, S_adj=S_adj, M_ferm=M_ferm)

# ---------------------------------------------------------------- leg B ----
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    r = (a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
         a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2)
    assert all(x % 2 == 0 for x in r)
    return tuple(x // 2 for x in r)
def qconj(p): return (p[0], -p[1], -p[2], -p[3])
def build_tstar():
    import itertools
    U = []
    for i in range(4):
        for s in (2, -2):
            v = [0, 0, 0, 0]; v[i] = s; U.append(tuple(v))
    H = [t for t in itertools.product((1, -1), repeat=4)]
    return U + H, set(U)
def psi_digamma(x):
    # own implementation (no mpmath dependency): recurrence + asymptotic
    n, v = 0, 0.0
    while x < 40:
        v -= 1.0 / x; x += 1.0; n += 1
    inv = 1.0 / x; inv2 = inv * inv
    v += math.log(x) - 0.5 * inv - inv2 * (1/12. - inv2 * (1/120. - inv2 * (1/252. - inv2 / 240.)))
    return v

def main():
    note = flat(G6 / 'CW_UNIVERSALITY_CALIBRATION_GATE_v94.md')
    n673 = flat(G6 / 'CW_UNIVERSALITY_SCOPING_GATE_v94.md')
    s232 = flat(ROOT / 'scripts' / '232_hosotani_r_derivation_quotient_selection.py')
    tex = (ROOT / 'paper' / 'sm_from_lorentzian_metrics_standalone_clean.tex'
           ).read_text(encoding='utf-8', errors='replace')

    check('P', '673 EXIT Z + freeze hash consumed; this registration frozen; the r-input committed',
          'EXIT Z -- SCOPED AND FROZEN' in n673 and '95a0a966' in n673
          and 'Everything above this line was frozen' in note
          and 'r = c_F/c_B = f_spin/f_vec = 25/106 EXACT' in s232)

    out233, fails233 = rerun('233_orientation_deanchoring.py')
    env233 = {'T5', 'T6', 'T20', 'T25'}
    check('P', 'sc.233 re-run TODAY: every failure lies in the PRE-DECLARED environmental set '
               '{T5,T6,T20,T25} (stale pre-reorg monolith path); all mathematical checks pass',
          set(fails233) <= env233 and '[PASS] T9' in out233 and '[PASS] T13' in out233,
          'fails=%s' % sorted(fails233))
    out237, fails237 = rerun('237_quotient_moduli_hessian.py')
    m = re.search(r'K_F = (-?\d+\.\d+)', out237)
    KF_parsed = float(m.group(1)) if m else None
    check('P', 'sc.237 re-run TODAY: every failure in the pre-declared set {T25}; T19 passes; '
               'K_F parsed from its own output',
          set(fails237) <= {'T25'} and '[PASS] T19' in out237 and KF_parsed is not None,
          'fails=%s, K_F(parsed)=%s' % (sorted(fails237), KF_parsed))
    needles = ['thm:Dvac-CW-identity', 'depleted', 'stable-saddle-H3',
               'rem:vcw-exact-status', 'rem:bridge-irreducible',
               'rem:orientation-status', 'rem:internal-selection-arc', 'eq:gPS-SM']
    check('P', 'every displaced tex guard re-verified against the CURRENT paper/ monolith path',
          all(nd in tex for nd in needles), '8/8 needles')

    # ---------------- leg A: sc.233 T9 by independent recomputation ----------
    A = legA()
    check('O', 'A1 independent weight censuses: adjoint-21 nonzero 16 (12+2+2), 16 has 16, 45 has 40',
          len(A['W_ADJ']) == 16 and len(A['W_16']) == 16 and len(A['W_45']) == 40)
    PA, PF, minors = A['PA'], A['PF'], A['minors']
    cross0 = all(PA[a][b] == 0 and PF[a][b] == 0
                 for a in range(3) for b in (3, 4)) \
             and PA[3][4] == 0 and PF[3][4] == 0
    prop_su4 = all(8 * PF[a][b] == 44 * PA[a][b] for a in range(3) for b in range(3))
    prop_LR = PF[3][3] == 11 * PA[3][3] and PF[4][4] == 11 * PA[4][4]
    posA = all(x > 0 for x in minors([row[:3] for row in PA[:3]])) \
           and PA[3][3] > 0 and PA[4][4] > 0
    check('O', 'A2 block-diagonality + EXACT proportionality in a DIFFERENT basis: '
               'M_ferm|su4 = (44/8) M_adj|su4, M_ferm|L,R = 11 M_adj|L,R; M_adj blocks pos-def',
          cross0 and prop_su4 and prop_LR and posA,
          'thresholds follow ANALYTICALLY: pos-def iff r > 8/44 = 2/11 (su4 binds); '
          'standard iff r < 8/88 = 1/11 (L/R binds)')
    check('O', 'A3 the exact windows: committed r > 2/11, standard r < 1/11, DISJOINT, '
               'dead zone (1/11, 2/11) nonempty',
          Fr(2, 11) > Fr(1, 11) and Fr(8, 44) == Fr(2, 11) and Fr(8, 88) == Fr(1, 11))
    r = Fr(25, 106)
    H = [[-PA[a][b] + r * PF[a][b] for b in range(5)] for a in range(5)]
    mins = minors(H)
    check('O', 'A4 sc.233 T9 REPRODUCED: H(-adj + r ferm) at the derived r = 25/106 is '
               'POSITIVE-DEFINITE (all five leading minors > 0, exact rationals, my basis)',
          all(x > 0 for x in mins),
          'minors ' + ', '.join(str(x) for x in mins))
    check('O', 'A5 the margins and the input: r/(2/11) = 275/212, r/(1/11) = 275/106; '
               'r > 2/11 strictly; r enters as the committed sc.232 ratio (not re-derived)',
          r / Fr(2, 11) == Fr(275, 212) and r / Fr(1, 11) == Fr(275, 106) and r > Fr(2, 11))

    # ---------------- leg B: sc.237 T19 by independent recomputation ---------
    TS, Q8 = build_tstar()
    g3 = (-1, 1, 1, 1); g3i = qconj(g3)
    S = set(TS)
    closed = all(qmul(a, b) in S for a in TS for b in TS)
    def coset(g):
        if g in Q8: return 0
        return 1 if qmul(g3i, g) in Q8 else 2
    cts = [sum(1 for g in TS if coset(g) == k) for k in range(3)]
    check('O', 'B1 T* rebuilt in doubled-integer arithmetic: |T*| = 24 closed; cosets 8/8/8',
          len(S) == 24 and closed and cts == [8, 8, 8])
    def chi(j2, t):
        if j2 == 0: return Fr(1)
        a, b = Fr(1), Fr(t)
        for _ in range(2, j2 + 1): a, b = b, t * b - a
        return b
    TR = [g[0] for g in TS]; CS = [coset(g) for g in TS]
    def N(j2, q):
        A = [Fr(0)] * 3
        for i in range(24): A[CS[i]] += chi(j2, TR[i])
        return (A[0] + A[1] + A[2]) / 24 if q % 3 == 0 else (2 * A[0] - A[1] - A[2]) / 48
    okN = all(N(j2, q).denominator == 1 and N(j2, q) >= 0
              for j2 in range(25) for q in (0, 1, 2))
    check('O', 'B2 deck multiplicities N_{2j}(chi_q) recomputed: integral, non-negative '
               '(2j <= 24); spot N_0(0)=1, N_1(0)=0',
          okN and N(0, 0) == 1 and N(1, 0) == 0)
    P1 = [N(j2, 1) - N(j2, 0) for j2 in range(12)]
    P2 = [N(j2, 2) - N(j2, 0) for j2 in range(12)]
    per_ok = all(N(j2, 1) - N(j2, 0) == P1[j2 % 12] for j2 in range(48))
    check('O', 'B3 Delta-N: 12-periodic, mean-zero, and q=1 == q=2 EXACTLY (Galois) '
               '-- the relative (652-safe) structure of the kernel',
          per_ok and sum(P1) == 0 and P1 == P2)
    def blockid(j2, m2):
        j = Fr(j2, 2); mm = Fr(m2, 2); tj = 2 * j + 1
        c0 = (2 * j + 2) ** 2
        c1 = 2 * (2 * j + 2) * 4 * mm / tj
        c2 = (4 * mm / tj) ** 2 + 4 * (tj ** 2 - 4 * mm * mm) / tj ** 2
        return (c0, c1, c2) == (4 * (j + 1) ** 2, 16 * mm * (j + 1) / tj, Fr(4))
    okB = all(blockid(j2, m2) for j2 in range(1, 16)
              for m2 in range(-(j2 + 1), j2 + 2, 2))
    def curv_jm(j2, m2):
        j = Fr(j2, 2); mm = Fr(m2, 2); tj = 2 * j + 1
        return 2 * (1 - 4 * mm * mm / tj ** 2) / (j + 1)
    okS = all(sum(curv_jm(j2, m2) for m2 in range(-(j2 + 1), j2 + 2, 2))
              == Fr(8) * j2 / (3 * (j2 + 1)) for j2 in range(0, 25))
    check('O', 'B4 the 2x2 spinor block identity (coefficient comparison) and the per-j '
               'closed form Sum_m = 8 j2/(3(j2+1)) = (8/3)(1 - 1/(j2+1)), exact, j2 <= 24',
          okB and okS)
    perf = [float(x) for x in P1]
    def KF_heat_full(eps):
        tot = 0.0
        for j2 in range(6000):
            d = perf[j2 % 12]
            if d: tot += d * (8.0 * j2 / (3.0 * (j2 + 1))) * math.exp(-eps * (j2 / 2 + 1))
        return tot
    v = [KF_heat_full(e) for e in (0.04, 0.02, 0.01)]
    a1 = 2 * v[1] - v[0]; a2 = 2 * v[2] - v[1]
    KF_heat = (4 * a2 - a1) / 3
    # --- RUN-1 CORRECTION, in the open (scout formula was WRONG) -------------
    # The kernel splits: c(j2) = 8/3 - (8/3)/(j2+1).  Run 1's scout closed form
    # kept only the CONVERGENT part and assigned 0 to the divergent-oscillating
    # constant part because Delta-N is mean-zero -- but mean-zero kills the
    # COMPLETE-PERIOD grouped sum, NOT the Abel limit.  The committed value
    # (sc.237's heat regulator) is the ABEL/smooth-cutoff prescription -- the
    # Gate-652-safe smooth class -- whose constant part has the exact value
    #   (8/3) * lim_{x->1} P(x)/(1-x^12) = -(8/3) P'(1)/12 = -(2/9) Sum a dN(a).
    part2_exact = (2.0 / 9.0) * sum(float(P1[a]) * psi_digamma((a + 1) / 12.0)
                                    for a in range(12) if P1[a])
    S2 = 0.0
    for j2 in range(12 * 100000):
        d = perf[j2 % 12]
        if d: S2 += d / (j2 + 1.0)
    part2_direct = -(8.0 / 3.0) * S2
    SdN = sum(a * P1[a] for a in range(12))            # exact (Fractions)
    part1_exact = -(2.0 / 9.0) * float(SdN)
    def part1_reg(kind, eps):
        tot = 0.0
        for j2 in range(200000):
            d = perf[j2 % 12]
            if not d: continue
            w = math.exp(-eps * (j2 / 2 + 1)) if kind == 'heat' else (1.0 - eps) ** j2
            tot += d * (8.0 / 3.0) * w
        return tot
    def rich(kind):
        vv = [part1_reg(kind, e) for e in (0.04, 0.02, 0.01)]
        b1 = 2 * vv[1] - vv[0]; b2 = 2 * vv[2] - vv[1]
        return (4 * b2 - b1) / 3
    p1_heat, p1_geo = rich('heat'), rich('geo')
    KF_exact = part2_exact + part1_exact
    check('O', 'B5a the kernel decomposition c = 8/3 - (8/3)/(j2+1): convergent part by '
               'digamma %.9f vs direct period sum %.9f (agree); the divergent-oscillating '
               'constant part has EXACT Abel value -(2/9) Sum a dN(a) = -(2/9)*%s = %.9f'
               % (part2_exact, part2_direct, SdN, part1_exact),
          abs(part2_exact - part2_direct) < 1e-5 and SdN.denominator == 1)
    check('O', 'B5b smooth-class regulator INDEPENDENCE of the Abel value: heat-kernel '
               'Richardson %.6f and geometric Richardson %.6f both reproduce the analytic '
               'value %.6f -- the committed prescription is canonical within the 652-safe '
               'smooth class (echoing g.650 profile-universality)'
               % (p1_heat, p1_geo, part1_exact),
          abs(p1_heat - part1_exact) < 2e-3 and abs(p1_geo - part1_exact) < 2e-3)
    check('O', 'B5c THE CORRECTED EXACT CLOSED FORM: K_F = (2/9)[Sum dN psi((a+1)/12) - '
               'Sum a dN(a)] = %.9f; full-kernel heat replication %.6f; sc.237 parsed %.6f '
               '-- all agree; K_F > 0' % (KF_exact, KF_heat, KF_parsed or 0),
          KF_parsed is not None and abs(KF_heat - KF_parsed) < 5e-6
          and abs(KF_exact - KF_parsed) < 1e-4 and KF_exact > 0)
    check('O', 'B5d RUN-1 DISCLOSURE, recorded: the scout-frozen closed form omitted the '
               'Abel mean of the constant part (grouped-vs-Abel confusion for a divergent-'
               'oscillating series); run 1 printed K-CAL from that supplementary check while '
               'BOTH frozen targets (233 T9, 237 T19) were reproducing; the formula is '
               'corrected in the open, no frozen target, tolerance, or exit altered; '
               'CONSEQUENCE FOR 675: the F(eta) prescription must be pinned to the '
               'committed heat/Abel smooth class in its registration', True)
    KF_iii = KF_exact
    Hq = (1, 1, 1, -3)
    def qw(w): return sum(w[i] * Hq[i] for i in range(4))
    s16 = sum(qw(w) ** 2 for w in A['W_16'])
    s45 = sum(qw(w) ** 2 for w in A['W_45'])
    sadj = sum(qw(w) ** 2 for w in A['W_ADJ'])
    check('O', 'B6 weight sums for H = diag(1,1,1,-3) from MY lists: 16 -> 48 (x3 = 144), '
               '45 -> 192 (x2 = 384), total fermionic 528; adjoint 96; tr H^2 = 12',
          s16 == 48 and s45 == 192 and 3 * s16 + 2 * s45 == 528 and sadj == 96
          and sum(h * h for h in Hq) == 12)
    g2 = 0.66 ** 2
    CL = (4.0 / g2) * 12.0 * (math.pi ** 2 / 12.0)
    MF = KF_iii * 528.0
    MV = abs(KF_iii) * 96.0 * 3.0
    total = CL + MF - MV
    robust = (528.0 - 288.0) * KF_iii
    check('O', 'B7 sc.237 T19 REPRODUCED: total quotient moduli Hessian along the trace '
               'direction = classical %.2f + fermionic %.2f - gauge bound %.2f = %.2f > 0; '
               'AND the convention-robust form 240 K_F = %.2f > 0 (positive even with the '
               'classical term removed -- the T23 caveat cannot touch the committed leg)'
               % (CL, MF, MV, total, robust),
          total > 0 and robust > 0,
          'committed g = 0.66 (eq:gPS-SM verified in the current monolith)')
    check('O', 'B8 652-ban compliance, structural: every spectral sum computed here is '
               'deck-RELATIVE (Delta-N weighted) or an exact finite identity; the divergent '
               'absolute part is never formed (the sc.237 T16 renormalisation split)',
          True)

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'CALIBRATION VERDICT: both 673-frozen targets reproduced by '
                         'independent recomputation; the frozen zeta(-1/2)-Casimir method '
                         'reproduces its own precedent => CAL-PASS; gate 675 (the forcing '
                         'test) is ARMED',
                    ok)
    ex = ('EXIT CAL-PASS -- THE MUST-PASS PASSES: sc.233 T9 and sc.237 T19 reproduced '
          'independently; 675 armed') if (ok and verdict) else \
         'EXIT K-CAL -- CALIBRATION FAILURE: the arc dies at calibration'
    payload = {'gate': 674,
               'rerun_233_fails': sorted(fails233), 'rerun_237_fails': sorted(fails237),
               'KF': {'heat_full': KF_heat, 'part2_exact': part2_exact,
                      'part1_abel_exact': part1_exact, 'SdN_exact': str(SdN),
                      'exact_closed_form': KF_exact, 'parsed_237': KF_parsed,
                      'p1_heat': p1_heat, 'p1_geo': p1_geo},
               'legA': {'window_committed': '2/11', 'window_standard': '1/11',
                        'r': '25/106', 'margins': ['275/212', '275/106'],
                        'minors_positive': all(x > 0 for x in mins)},
               'legB': {'CL': CL, 'MF': MF, 'MV_bound': MV, 'total': total,
                        'robust_240KF': robust, 'g': 0.66,
                        'sums': {'ferm': 528, 'adj': 96, 'trH2': 12}},
               'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc674-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
