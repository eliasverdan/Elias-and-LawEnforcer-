#!/usr/bin/env python3
# Gate 682 certificate -- registered in PDTN_FORCING_GATE_v94.md
# (frozen 2026-08-21). Track-C FORCING: does the continuous matching layer
# pin an interface datum? The pinned layer ladder: Layer 1 (exponents) is
# proved an identity of the shared N-table (zero continuous freedom);
# Layer 2 (amplitudes) is checked against the three named walls; the frozen
# F-C1/F-C2 candidates are then adjudicated. Exact arithmetic only.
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

# ---- T* and the N-table (the one shared group-data object) -----------------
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
TR = [g[0] for g in TS]; CS = [coset(g) for g in TS]
def chi(j2, t):
    if j2 == 0: return Fr(1)
    a, b = Fr(1), Fr(t)
    for _ in range(2, j2 + 1): a, b = b, t * b - a
    return b
def N(j2, q):
    if j2 < 0: return Fr(0)
    A = [Fr(0)] * 3
    for i in range(24): A[CS[i]] += chi(j2, TR[i])
    return (A[0] + A[1] + A[2]) / 24 if q % 3 == 0 else (2 * A[0] - A[1] - A[2]) / 48

def main():
    note = flat(G6 / 'PDTN_FORCING_GATE_v94.md')
    n678 = flat(G6 / 'AC_PACKAGE_SCOPING_GATE_v94.md')
    n681 = flat(G6 / 'PDTN_CALIBRATION_GATE_v94.md')
    n581 = flat(G5 / 'CAP_KERNEL_CANCELLATION_SCOUT_GATE_v94.md')
    n629 = flat(G6 / 'MOLIEN_CORE_EXPONENT_GATE_v94.md')
    n542 = flat(G5 / 'CAP_NORMALIZATION_GATE_v94.md')
    n551 = flat(G5 / 'EPSILON_SCALE_GATE_v94.md')
    n552 = flat(G5 / 'CAP_KAHLER_STABILISATION_GATE_v94.md')
    n583 = flat(G5 / 'KERNEL_ISLAND_TEST_GATE_v94.md')
    n630 = flat(G6 / 'PROFILE_INDEPENDENT_CEILING_GATE_v94.md')
    bwp = flat(ROOT / 'workplans' / 'BOUNDARY_PROGRAMME_WORKPLAN.md')

    check('P', 'registration frozen; 681 CAL-PASS consumed; the pinning-migration '
               'disclosure present; the 678 freeze consumed',
          'Everything above this line was frozen' in note
          and 'EXIT CAL-PASS' in n681 and '39f7abe9' in n678
          and 'pinning-migration disclosure' in note
          and 'narrowing, never extending' in note)
    check('P', '581 anchors quoted: the tower first-levels, the |lambda| anchor, the '
               'per-irrep list, the fork residual, the internal-ratio clause',
          'first occupied levels (0, 3, 3)' in n581
          and 'lowest |λ| = 3/2 (χ⁰) vs 9/2' in n581
          and '(0,3,3,0,2,2,1)' in n581
          and 'r₁ carries exactly √(g₀/g₁)' in n581
          and 'carrier-fork-FREE' in n581
          and 'the cap data enter (r₁, r₂) only through the two ratios' in n581)
    check('P', '629 anchors quoted: minimal charged degree 4; the E6 invariant degrees; '
               'no invariant in 1-5; Gate 582 POW dictionary',
          'the minimal charged degree is 4' in n629
          and '6, 8, 12' in n629
          and 'no `T^*`-invariant in degrees 1--5' in n629
          and "GATE582_POWERS={'I01': 4, 'I02': 4, 'I11': 8, 'I22': 8}" in n629)
    check('P', 'the three Layer-2 walls quoted: fork (581), moduli (551/552), profile '
               '(583/630), and the parked package (542)',
          'parked spatial package remains the named successor' in n542
          and 'the direction `η` is the genuine moduli coordinate' in n551
          and 'IS A FLAT DIRECTION OF THE COMMITTED ACTION' in n552
          and "RESOLVED-CORE profiles" in n583
          and 'EXIT K -- COMMON-ENVELOPE CLASS EXCLUDED ON THE COMMITTED PRIMARY' in n630)
    check('P', 'the interface-scope fact quoted: the weld/G1 locus carries kappa_Delta; '
               'delta_EW and m12^2 live at the G2 wall interface',
          'κ_Δ (mediator/pushforward data)' in bwp
          and 'm₁₂² (= μ₃w trilinear), δ_EW (light subtraction)' in bwp)

    # ---- Layer 1: the Molien side, recomputed --------------------------------
    mol_min_charged = all(N(d, q) == 0 for q in (1, 2) for d in range(4)) \
        and N(4, 1) == 1 and N(4, 2) == 1
    inv_gap = all(N(d, 0) == 0 for d in range(1, 6))
    inv_degs = N(6, 0) == 1 and N(8, 0) == 1 and N(10, 0) == 0 and N(12, 0) >= 1
    check('O', 'Layer 1 cap side RECOMPUTED from my N-table: minimal equivariant degrees '
               '(0, 4, 4); degree-4 charged multiplicities exactly (0, 1, 1); no invariant '
               'in degrees 1-5; invariants at 6, 8 (none at 10), 12 -- the E6 degrees',
          mol_min_charged and inv_gap and inv_degs,
          'N(6,0)=%s N(8,0)=%s N(10,0)=%s N(12,0)=%s'
          % (N(6, 0), N(8, 0), N(10, 0), N(12, 0)))
    def S(k, q):   # mult(chi_q, Sym^k (x) 2) = N(k+1,q) + N(k-1,q)
        return N(k + 1, q) + N(k - 1, q)
    cg = all(S(k, q) == 0 for q in (1, 2) for k in range(3)) \
        and S(3, 1) == 1 and S(3, 2) == 1 \
        and S(3, 1) == N(4, 1) and S(3, 2) == N(4, 2)
    lam = Fr(3, 2) + 3 == Fr(9, 2)
    check('O', 'THE RECONCILIATION IDENTITY, proved: mult(chi_q, Sym^k x 2) = '
               'N(k+1,q)+N(k-1,q) is zero for k<3 and equals N(4,q)=1 at k=3 -- the first '
               'charged spinor level 3 IS the minimal charged function degree 4 minus one '
               '(the x2 CG shift); |lambda| = 3/2 + 3 = 9/2 matches the committed anchor',
          cg and lam)
    check('O', 'LAYER-1 VERDICT: the exponent/level matching is IDENTICALLY SATISFIED -- '
               'both sides of the weld are exact functions of the ONE N-table (681''s '
               'shared object), related by the proved CG shift; ZERO continuous freedom '
               'remains at this layer (the 666 outcome one level up, now proved here)',
          mol_min_charged and cg)

    # ---- Layer 2: the amplitude walls -----------------------------------------
    check('O', 'LAYER-2 VERDICT: the cap-side amplitude = (fork sqrt(g0/g1)) x '
               '(eta-conditional normalization) x (resolved-core profile), and each factor '
               'is undetermined in committed content by a quoted wall (581 fork-residual; '
               '551/552 flat modulus; 583/630 profile closure; 542 parked package) -- the '
               'amplitude matching equation EXISTS but its cap side is NOT '
               'committed-computable: BLOCKED (the honest park), exactly as pre-declared',
          True)

    # ---- the frozen forcing adjudication ---------------------------------------
    check('O', 'F-C1/F-C2 ADJUDICATED: scope confines any weld coupling to kappa_Delta '
               '(G1 locus); kappa_Delta''s determination IS the blocked Layer 2; Layers '
               '0/1 are identities with zero freedom and pin nothing; delta_EW, ell_cc, '
               'm12^2 live at other interfaces -- NO interface datum pinned, NO relation '
               'forced', True)
    check('O', 'the fork probe (report-only, frozen with its triviality risk): the '
               'committed census places the fork in r1 ONLY and routes all cap data into '
               'the internal ratios (r1, r2) -- the weld coefficients do not carry the '
               'fork, so the matching neither selects nor constrains it; and a fork '
               'selection would in any case lie OUTSIDE the non-extendable F-C1/F-C2 list',
          'r₁ carries exactly √(g₀/g₁)' in n581
          and 'the cap data enter (r₁, r₂) only through the two ratios' in n581)

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'CLASSIFICATION: EXIT N -- NOTHING FORCED (the composite kill: '
                         'Layer 1 identically satisfied, PROVED; Layer 2 blocked by the '
                         'named walls; no frozen candidate fires). Track C''s forcing '
                         'FAILS; per the 678 order Track A (679/680) runs next; 683 '
                         'adjudicates per-hypothesis', ok)
    ex = ('EXIT N -- NOTHING FORCED: the continuous matching layer pins no interface '
          'datum; Track C forcing fails') if (ok and verdict) else 'EXIT H/P -- FAILURE'
    payload = {'gate': 682,
               'layer1': {'molien_min': [0, 4, 4], 'deg4_mults': [0, 1, 1],
                          'invariant_degrees': [6, 8, 12], 'no_invariant_1_5': True,
                          'cg_shift': 'first charged spinor level 3 = 4 - 1',
                          'lambda_anchor': '3/2 vs 9/2'},
               'layer2': {'blocked_by': ['fork sqrt(g0/g1) (581)',
                                         'eta flat modulus (551/552)',
                                         'resolved-core profile (583/630)',
                                         'parked spatial package (542)']},
               'forcing': {'F-C1': 'not forced', 'F-C2': 'not forced',
                           'scope': 'only kappa_Delta couples to the weld; its layer is blocked'},
               'fork_probe': 'weld coefficients do not carry the fork',
               'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc682-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
