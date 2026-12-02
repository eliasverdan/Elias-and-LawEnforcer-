#!/usr/bin/env python3
# Gate 678 certificate -- registered in AC_PACKAGE_SCOPING_GATE_v94.md
# (frozen 2026-08-20; author approved the registration as frozen, in-session).
# Scoping gate in the 662/673 idiom: quotation-verification of both tracks'
# grounding + the freeze of the seven objects gates 679-683 consume.
# No evaluation of either hypothesis; no numeric comparison to any interface
# value anywhere in this certificate.
import hashlib, json, os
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

def main():
    note = flat(G6 / 'AC_PACKAGE_SCOPING_GATE_v94.md')
    plan = flat(ROOT / 'workplans' / 'W_AC_WORKPLAN.md')
    n663 = flat(G6 / 'WMOD_CALIBRATION_GATE_v94.md')
    n664 = flat(G6 / 'WMOD_FORCING_GATE_v94.md')
    n662 = flat(G6 / 'WMOD_SCOPING_GATE_v94.md')
    n665 = flat(G6 / 'WMOD_ADJUDICATION_GATE_v94.md')
    n666 = flat(G6 / 'INFLOW_BOOTSTRAP_COUNT_GATE_v94.md')
    n626 = flat(G6 / 'CHARGED_LINKING_DEFECT_GATE_v94.md')
    n628 = flat(G6 / 'CANONICAL_CAP_INDEX_GATE_v94.md')
    n675 = flat(G6 / 'CW_UNIVERSALITY_FORCING_GATE_v94.md')
    n582 = flat(G5 / 'CAP_KERNEL_CONSTRUCTION_GATE_v94.md')
    n583 = flat(G5 / 'KERNEL_ISLAND_TEST_GATE_v94.md')
    n542 = flat(G5 / 'CAP_NORMALIZATION_GATE_v94.md')
    n650 = flat(G6 / 'IR_HOLONOMY_FIRST_PRINCIPLES_GATE_v94.md')
    bwp = flat(ROOT / 'workplans' / 'BOUNDARY_PROGRAMME_WORKPLAN.md')
    chain = flat(ROOT / 'canon' / 'LOGICAL_CHAIN_v94.md')
    ledger = flat(ROOT / 'ledger' / '600-699.md')

    check('P', 'registration frozen + held-for-review; the workplan carries both hypotheses, '
               'the 664-autopsy design rule, and the anti-tuning table',
          'Everything above this line was frozen' in note
          and 'HELD FOR AUTHOR REVIEW' in note
          and 'P-GMA: the state is selected, not declared' in plan
          and 'P-DTN: the weld data satisfy a matching law' in plan
          and 'must never be "re-derive the committed evolution"' in plan
          and 'ln(Λ_det/v) ≈ 28.74' in plan)

    # ---- Track A grounding ---------------------------------------------------
    check('P', 'A-ground 1: g.663 CAL-PASS -- the modular machinery exists and is '
               'calibrated (Takesaki / quasi-free CAR; the g.604 DECLARED polarization)',
          'EXIT CAL-PASS -- CALIBRATION PASSED; GATE 664 IS ARMED' in n663
          and 'quasi-free CAR' in n663
          and 'positive Hilbert space is the g.604 DECLARED polarization' in n663)
    check('P', 'A-ground 2: g.664 -- the conservativity finding, the no-horizon kill, '
               'the disjointness kill (Araki +infinity), and the interface ledger set',
          'CONSERVATIVITY' in n664
          and 'hence no derived temperature' in n664
          and 'relative entropy `= +infinity` at every' in n664
          and '{kappa_Delta, delta_EW, ell_cc, m12^2}' in n664
          and 'EXIT D' in n665)
    check('P', 'A-ground 3: the new-input door, quoted from the 664 ledger row: forcing '
               'requires NEW INPUT (horizon/boundary/content) -- Track A supplies the '
               'BOUNDARY input as declared structure, not a re-reading',
          'forcing requires NEW INPUT (horizon/boundary/content)' in ledger)
    hits = []
    for tag, txt in (('662', n662), ('663', n663), ('664', n664), ('665', n665),
                     ('chain', chain)):
        low = txt.lower()
        for nd in ('subalgebra', 'half-sided', 'modular inclusion'):
            if nd in low: hits.append((tag, nd))
    # every hit must be inspected and classified; a hit disqualifies the
    # declared-price status ONLY if it names an operator-algebra inclusion of
    # the tower.  Run-1 disclosure: the needle fired once, on the chain's
    # LIE-ALGEBRA usage in the connection-obstruction paragraph ("order 4
    # first touches su(4) ... only through an abelian subalgebra") -- not an
    # operator-algebra object; classified benign with its own verification
    # needle below.
    BENIGN = {('chain', 'subalgebra'): 'only through an abelian subalgebra'}
    unclassified = [h for h in hits if h not in BENIGN]
    benign_ok = all(BENIGN[h] in (chain if h[0] == 'chain' else '') for h in hits
                    if h in BENIGN)
    check('O', 'A-ground 4: the registered needle-search (subalgebra / half-sided / '
               'modular inclusion) over the W-MOD notes + LOGICAL_CHAIN finds NO committed '
               'OPERATOR-ALGEBRA inclusion object; every hit inspected and classified '
               '(one Lie-algebra usage, benign, verification needle matched) -- the weld '
               'inclusion enters as DECLARED PRICE (the 671 not-found idiom)',
          len(unclassified) == 0 and benign_ok,
          'hits=%s, unclassified=%s' % (hits, unclassified))
    check('P', 'A-ground 5: the comparison class is committed: Hadamard universality '
               '(g.535) in the chain; the boundary locus + full ledger quotable: '
               '{I3, Λ, σ} ∪ {κ_Δ, δ_EW, ℓ_cc, m₁₂²}',
          'Hadamard universality (g.535)' in chain
          and 'ledger {I3, Λ, σ} ∪ {κ_Δ, δ_EW, ℓ_cc, m₁₂²}' in bwp)

    # ---- Track C grounding ---------------------------------------------------
    check('P', 'C-ground 1: g.666 closed ONLY the integer/torsion layer (identities '
               'vanish IDENTICALLY) -- the continuous gluing layer was never formalized',
          'integer/torsion-valued' in n666 and 'vanish IDENTICALLY' in n666)
    check('P', 'C-ground 2: the machinery exists -- 582 collar tier with the diagonal '
               'pairing EXACT at this grade; the g.650 exact bulk tower; 675''s '
               'well-posedness of the KN spectral functional',
          'collar tier' in n582
          and 'diagonal pairing EXACT at this grade' in n582
          and 'redistributes multiplicities and never moves an eigenvalue' in n650
          and 'Well-posedness PASSED' in n675)
    check('P', 'C-ground 3: the calibration targets are committed -- g.626 fractional '
               'parts 1/3 and 2/3; g.628 the whole APS index on the cap is canonical',
          'fractional parts `1/3` and `2/3`' in n626
          and 'the whole APS index on the cap is canonical' in n628)
    check('P', 'C-ground 4: the walls are named in-record -- g.542 (the parked spatial '
               'package remains the named successor) and g.583 (the charged kernels'' '
               'RESOLVED-CORE profiles)',
          'parked spatial package remains the named successor' in n542
          and "RESOLVED-CORE profiles" in n583)

    # ---- the freeze ------------------------------------------------------------
    FROZEN = {
        'A1_inclusion': ('Two-item list, non-extendable: (i) TIME-FUTURE inclusion '
                         'N_t = A(t>0) in M on the committed ultrastatic tower with the '
                         'g.604 declared state -- constructible from committed structure '
                         'alone; conservativity-doomed for forcing BY DESIGN, admitted for '
                         'calibration only. (ii) WELD-SPATIAL inclusion N_w = modes '
                         'supported cap-side of the weld -- the needle-search verdict '
                         '(recorded in this certificate) is NOT COMMITTED, so N_w enters '
                         'as ONE declared mode-support split, part of P-GMA''s price; '
                         'whether the split is constructible at collar grade (581/582 '
                         'tier) or needs the parked spatial package is 679/680 '
                         'registration business, with PARK the honest outcome if the '
                         'latter.'),
        'A2_class_protocol': ('State class = quasi-free (Bogoliubov-class) perturbations '
                              'of the g.604 declared state on the committed tower, inside '
                              'the g.535 Hadamard-universality comparison class. Test = '
                              'standardness + half-sided modular compression of the frozen '
                              'inclusion w.r.t. the candidate state. CALIBRATION (679 '
                              'must-pass): the DECLARED state passes on inclusion (i) -- '
                              'expected by the 663 theorem, explicitly NON-forcing (the '
                              'design rule).'),
        'A3_forcing': ('Non-extendable: (F-A1) PROPER CUT -- the GMA/hsm condition selects '
                       'a proper nonempty subclass of the frozen state class (selection '
                       'content beyond Hadamard universality). (F-A2) FINITE RELATIVE '
                       'DATUM -- an Araki relative entropy or modular-spectral datum of a '
                       '(selected, declared) pair equals a committed interface datum or '
                       'committed scale ratio at record precision. Kills: all-pass '
                       '(conservative -> decline); none-pass (empty); all pairs '
                       'disjoint/infinite (the 664 mode-mismatch repeating).'),
        'C1_matching': ('Cap-side = the 581/582 collar-tier boundary-tower data (exact '
                        'leading boundary-tower; diagonal pairing EXACT at this grade); '
                        'bulk-side = the g.650 exact half-line tower on S3/T*; matching = '
                        'agreement of the frozen leading collar coefficients at the weld '
                        'sphere; 652-safe (relative/finite coefficients only; any '
                        'log-weighted absolute trace anywhere = automatic H/P). The exact '
                        'coefficient list is pinned in 681''s registration FROM the '
                        'committed 581/582 constructions -- pinning may narrow but never '
                        'extend this object.'),
        'C2_calibration': ('Frozen targets, both required: the matching machinery''s '
                           'topological layer reproduces g.626''s relative-defect '
                           'fractional parts (the 1/3 and 2/3 pattern) AND g.628''s '
                           'canonical-cap-index statement.'),
        'C3_forcing': ('Non-extendable: (F-C1) the continuous matching pins at least one '
                       'of {kappa_Delta, delta_EW, ell_cc, m12^2}; (F-C2) one sharp '
                       'relation among them. Kills: identically satisfiable (the 666 '
                       'outcome one level up); parked-package-blocked (honest park); '
                       'contradiction with committed content.'),
        'P1_order_bar': ('Named-exception count at this gate: Track A = 2 (declared-price '
                         'inclusion; time-inclusion conservativity-doom), Track C = 1 '
                         '(collar-constructibility risk, the g.542/583 walls) => by the '
                         'frozen rule TRACK C RUNS FIRST (681/682 before 679/680; gate '
                         'numbers keep their track assignments). The 683 bar: adopt a '
                         'hypothesis iff its calibration passed AND its forcing gate '
                         'forced a frozen candidate; else DECLINE as curation.'),
    }
    fh = hashlib.sha256(json.dumps(FROZEN, sort_keys=True).encode()).hexdigest()
    check('O', 'the seven objects FROZEN and hashed; 679-683 consume the hash and may '
               'narrow but never extend them', len(FROZEN) == 7
          and all(len(v) > 120 for v in FROZEN.values()),
          'FREEZE_SHA256=' + fh[:20])
    for k in sorted(FROZEN):
        print('  [FROZEN] ' + k + ': ' + FROZEN[k])

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'BOTH TRACKS SURVIVE SCOPING, with THREE NAMED EXCEPTIONS carried '
                         'explicitly (A: declared-price inclusion + conservativity-doomed '
                         'calibration object; C: collar-constructibility risk). '
                         'TRACK C FIRST. 681 is the next gate',
                    ok)
    ex = ('EXIT Z -- SCOPED AND FROZEN WITH THREE NAMED EXCEPTIONS; both tracks armed; '
          'order: C (681/682) then A (679/680)') if (ok and verdict) else \
         'EXIT X -- GROUNDING FAILURE'
    payload = {'gate': 678, 'frozen': FROZEN, 'freeze_sha256': fh,
               'subalgebra_search_hits': hits,
               'exceptions': ['A: weld inclusion not committed -> declared price',
                              'A: time-future inclusion non-forcing by design',
                              'C: collar-grade constructibility (g.542/583 walls)'],
               'order': ['681', '682', '679', '680', '683'], 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc678-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
