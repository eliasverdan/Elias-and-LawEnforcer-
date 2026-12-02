"""apply_record_fixes_2026-10-31.py -- the record-turn referee's fixes (working/referee_record_2026-10-31.txt:
1 MUST, 6 SHOULD, 16 MINOR), applied after apply_record_2026-10-31.py. Same conventions: exact-match expectations
against the CURRENT (post-turn) lines, dated notes appended so the notes' line numbers hold, line endings kept.
Beyond the note's sec. 6 list (the referee's S1, S2(f), m12; they record the same two regrades where older text still
gave the old grades): ITL sec. 3.1 l.229 and l.235, BP l.1344, vacuum_bit_loop_2026-10/CLOSED.md l.32 and l.124,
dynamics_last_round_2026-10-27/NOTE.md l.210, obstruction_audit_2026-10-28/NOTE.md l.337, premise_audit_2026-10-25/
NOTE.md l.67.
Run:  python apply_record_fixes_2026-10-31.py           (check only; writes diff_record_fixes_2026-10-31.txt)
      python apply_record_fixes_2026-10-31.py --apply   (writes the files)
"""
import difflib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
NOTES = ROOT / "code/studies"
HERE = Path(__file__).resolve().parent
UC = '`../untested_corners_2026-10-31/NOTE.md`'
RR = '`../untested_corners_2026-10-31/working/referee_record_2026-10-31.txt`'

BP = NOTES / 'dynamics_blueprint_2026-10' / 'NOTE.md'
NAS = NOTES / 'nonadditive_spectral_2026-10' / 'NOTE.md'
ITL = NOTES / 'indefinite_trace_lemma_2026-10-28' / 'NOTE.md'
SAA = NOTES / 'spectral_action_audit_2026-10-30' / 'NOTE.md'
P1 = NOTES / 'missing_ingredients_2026-09-22' / 'working' / 'P1_ncg.md'
VBL = NOTES / 'vacuum_bit_loop_2026-10' / 'CLOSED.md'
LR = NOTES / 'dynamics_last_round_2026-10-27' / 'NOTE.md'
OA = NOTES / 'obstruction_audit_2026-10-28' / 'NOTE.md'
PA = NOTES / 'premise_audit_2026-10-25' / 'NOTE.md'
SH = ROOT / 'archive/record/START_HERE.md'
PK_SR = ROOT / "archive/record/context/spectral_route.md"
PK_CS = ROOT / "archive/record/context/current_state.md"

SH_ENTRY = [
    '- **The untested spectral-action corners (31 Oct; the author\'s "lets try the things we havent tested yet").**',
    '  After the 30 Oct survey of spectral-action reformulations, the five corners the record had left untested were',
    '  pre-registered (frozen protocols in `spectral_route_2026-09/notes/untested_corners_2026-10-31/`, with the',
    '  synthesis `NOTE.md`), run by the main session and four agents, and checked by three referees. All five close for',
    "  the constructions tested, apart from PSG's wider MODEL-BUILDING class and two objects the literature leaves",
    "  undefined (JOR; TWR's ρ-adjoint action). None lowers the input count.",
    '  - **H17, finite Dirac ensembles (Test DE).** No weight or coupling tested puts any weight near rank one, and',
    '    averaging over extra geometries with a convex cutoff keeps the spread. As registered INCONCLUSIVE (one check',
    '    was mis-designed); with a stated deviation, CLOSED (theorem + tested). Repulsion makes the spectrum less equal',
    "    and suppresses rank one: the record's [S] was half right.",
    "  - **Functionals built from the PS generators (Test PSG).** The gauge sector's own trace gives η > 0 only for a",
    '    positive weight and the Li sign only below −7/54, while healthy gauge kinetic terms need more than −1/22, for',
    '    the cutoffs tested: CLOSED (tested), the vector-supertrace lock. Quadratic members are Li-blind (theorem); the',
    '    wider class selects D5 only through declared quartic combinations (MODEL-BUILDING).',
    '  - **Per-sector cutoffs (Test PSC).** None of 1396 route-B2 pairs is healthy at D5: CLOSED (tested). Two new',
    '    theorems, for one family, φ = 0 and flat ℝ⁴: the Majorana kinetic lock (a rank-one preference forces the',
    "    Majorana field's own form factor negative below 2m_R) and the partner lock (at a stationary D5 the 56 partners",
    '    have a negative Euclidean kernel below 2m_R for every admissible cutoff, whatever holds the radius, when the',
    '    trace that induces the Majorana kinetic term carries all the H-dependence apart from functions of tr HH†; a',
    '    declared extra H-dependent term escapes it).',
    '  - **A relaxed twisted phase (Test TWR).** From the D5 seed the twisted fluctuations reach the composite cone,',
    '    where the action still prefers the spread; the ρ-adjoint action is not defined: CLOSED (tested), with that',
    "    action NOT-DEFINED. This answers the first half of VACUUM_PRIORITIES_2026-09-21.md l.153's open item for the",
    '    grading twist; its "justified grand representation" half stays with ASA L6\'s inference.',
    '  - **Jordan geometry (Test JOR).** Boyle–Farnsworth define no condition on D, no fluctuations and no action:',
    '    NOT-DEFINED; under the natural completion, CLOSED (tested).',
    "  - **Applied** (the note's §6, with the record-turn referee's fixes): the blueprint's H17 row (to CLOSED (tested),",
    '    for the finite-ensemble and averaged-geometry readings) and H14′ row (to CLOSED (theorem)), with its counts',
    '    (closed 17, MODEL-BUILDING 8, OPEN-GENERIC 4, UNTESTED 3); dated notes in the blueprint, the non-additive',
    '    scoping, the indefinite-trace lemma (with a relabelling of its rc1 example: the intended pair gives 3.3800 and',
    "    0.8450), the audit note and the 22 Sep P1 and A3 files; this file and the two packs. Beyond the note's list,",
    "    dated notes record the same regrades in the lemma's §3.1, the vacuum-bit loop's CLOSED.md and the last-round,",
    '    obstruction-audit and premise-audit notes. VACUUM_PRIORITIES_2026-09-21.md stays unchanged (its hash is',
    "    recorded and the archive plan lists it), and so does the restatement (the author's call).",
]

PK_SR_271 = (
    '- `spectral_route_2026-09/notes/untested_corners_2026-10-31/NOTE.md` — the five corners the 30 Oct survey left '
    'untested, pre-registered and refereed: finite Dirac ensembles (door H17), functionals built from the PS generators, '
    'per-sector cutoffs, a relaxed twisted phase and Jordan geometry. All close for the constructions tested, apart from '
    "a MODEL-BUILDING class (PSG's generator insertions) and two objects the literature leaves undefined (JOR; TWR's "
    "ρ-adjoint action); DE's closure rests on a declared deviation from one mis-designed registered check. New "
    'theorems, for one family, φ = 0 and flat ℝ⁴: the Majorana kinetic lock, and the partner lock (the 56 partners at a '
    'stationary D5 have a negative Euclidean kernel below 2m_R for every admissible cutoff, whatever holds the radius, '
    'whenever the trace that induces the Majorana kinetic term carries all the H-dependence apart from functions of '
    'tr HH†; a declared extra H-dependent term escapes it, door H13). And the vector-supertrace lock (η and the Li sign '
    "need opposite signs of the gauge sector's own trace, for the cutoffs tested). The blueprint regrades H17 to CLOSED "
    '(tested), for the finite-ensemble and averaged-geometry readings, and H14′ to CLOSED (theorem)')

PK_CS_53 = (
    '- `spectral_route_2026-09/notes/untested_corners_2026-10-31/NOTE.md` — 31 Oct: the five spectral-action corners '
    'the record had left untested ("lets try the things we havent tested yet"), pre-registered and refereed. All five '
    'close for the constructions tested, apart from a MODEL-BUILDING class (PSG) and two objects the literature leaves '
    "undefined (JOR; TWR's ρ-adjoint action); DE's closure rests on a declared deviation from one mis-designed check. "
    'Two new theorems (the Majorana kinetic lock and the partner lock; one family, φ = 0, flat ℝ⁴) close door H14′ '
    '(f₂ < 0, or the radius held from outside the trace) whenever the trace that induces the Majorana kinetic term '
    "carries all the H-dependence apart from functions of tr HH†. The blueprint's door counts become closed 17, "
    'MODEL-BUILDING 8, OPEN-GENERIC 4, UNTESTED 3')

EDITS = {
    BP: [
        ('append', 97, '   which the record does not apply to the separated reading (if dropped: closed 14, 9 + 5 and 4).*',
         f"*31 Oct ({UC} §6, refereed): H14′ moves to CLOSED (theorem) and H17 to CLOSED (tested); the counts are "
         "closed 17 (theorem 7, data 4, tested 6), 8 + 4 and 3 (if §3.2 item 5's criterion is dropped: closed 16, "
         "8 + 5 and 3).*"),
        ('append', 302, ">     rank one is never the global minimum, is OPT §1.3's own check [I in the record].",
         f'*31 Oct: at a stationary D5 the partner lock ({UC} §0 item 1, refereed THEOREM under its hypotheses) gives '
         'the 56 partners of the linear arena a negative Euclidean kernel below 2m_R for every admissible cutoff and '
         'either sign of f₂.*'),
        ('append', 369, '>   H13, H15 or H16 dropped; and dropping H6 one way runs into H7.',
         "*31 Oct: after H14′'s regrade (CLOSED (theorem), the partner lock) the first disjunct no longer passes, unless "
         'the Majorana kinetic term or another H-dependent term is declared, which is H13.*'),
        ('sub', 711, '§0 item 1 and §3; PSC §3.5; refereed)',
         '§0 item 1 and §3; `../untested_corners_2026-10-31/PSC/REPORT.txt` §3.5.2; refereed)'),
        ('sub', 711, 'in both ways the 56 partners at D5 have', 'in both ways the 56 partners at D5 (on the linear arena) have'),
        ('sub', 711, 'A declared extra H-dependent term is H13 (MODEL-BUILDING).*',
         'A declared extra H-dependent term, or a declared Majorana kinetic term, is H13 (MODEL-BUILDING).*'),
        ('append', 731, '      (ASA-L6, ASA-T9–T10) [R].',
         f"*31 Oct (Test TWR, {UC} §4, refereed): for the grading twist with 2103.15643's relaxed fluctuations, "
         "A1 = A3 is Laplace type (KS G4) and prefers the composite cone's spread, the ρ-adjoint action is not defined, "
         'and the fermionic-form action is a convex 3D density: CLOSED (tested).*'),
        ('sub', 742, f'*31 Oct (Test DE, {UC} §1, refereed): CLOSED (tested) for the finite-ensemble',
         f'*31 Oct (Test DE, {UC} §1, refereed; as registered INCONCLUSIVE, one check mis-designed; with the declared '
         'deviation D1, CLOSED (theorem + tested); graded tested here): CLOSED (tested) for the finite-ensemble'),
        ('sub', 742, "The 4D path integral at the spectral action's couplings is the perturbative H17 (loops).*",
         "The 4D path integral at the spectral action's perturbative couplings is the perturbative H17 (loops), as DE's "
         'protocol registered (its §4) [I].*'),
        ('sub', 868, 'the 56 partners at D5 have a negative Euclidean kernel below 2m_R for every admissible cutoff, whatever '
         'holds the radius; a declared extra H-dependent term is H13 |',
         'the 56 partners at D5 (on the linear arena) have a negative Euclidean kernel below 2m_R for every admissible '
         'cutoff, whatever holds the radius; a declared extra H-dependent term, or a declared Majorana kinetic term, is '
         'H13 |'),
        ('sub', 869, 'Not examined: the one-loop carriers with per-sector cutoffs.',
         'Not examined: the one-loop carriers with per-sector cutoffs (31 Oct: examined by Test PSC; no route-B2 pair in '
         'the registered family is healthy at D5, so they do not arise there).'),
        ('sub', 871, '31 Oct (Test DE, untested-corners note §1, refereed):',
         '31 Oct (Test DE, untested-corners note §1, refereed; as registered INCONCLUSIVE, CLOSED with the declared '
         'deviation D1):'),
        ('sub', 871, "The 4D path integral at the spectral action's couplings is the perturbative H17 (loops) |",
         "The 4D path integral at the spectral action's perturbative couplings is the perturbative H17 (loops), as DE's "
         'protocol registered [I] |'),
        ('sub', 904, 'for its finite-ensemble and averaged-geometry readings (Test DE). The counts become:',
         'for its finite-ensemble and averaged-geometry readings (Test DE; as registered INCONCLUSIVE, CLOSED with the '
         'declared deviation D1). The counts become:'),
        ('append', 929, '6. **Non-perturbative spectral quantisation (H17).** Expected wrong sign.',
         '*31 Oct: its finite-ensemble and averaged-geometry readings are CLOSED (tested) (Test DE), so H17 leaves this '
         'list.*'),
        ('append', 1176, '  are H4, H7, H10 and H17.*',
         "*31 Oct: H4, H7 and H10 (H17's tested readings are CLOSED (tested), Test DE).*"),
        ('sub', 1226, 'UNTESTED 3 (§3.1, the 31 Oct update).*',
         'UNTESTED 3 (§3.1, the 31 Oct update); if question (c) is answered no, closed 16 (theorem 6) and OPEN-GENERIC '
         '5.*'),
        ('sub', 1241, "that class was tested. Where it sees the bit, the gauge sector's own trace needs opposite signs of its "
         'weight for η and for the Li sign (the vector-supertrace lock).*',
         "that class was tested. Its principled member, the gauge sector's own trace, needs opposite signs of its weight "
         'for η and for the Li sign, for the cutoffs tested (the vector-supertrace lock); the wider generator-insertion '
         'class selects D5 only through declared quartic combinations (MODEL-BUILDING).*'),
        ('sub', 1252, 'at a stationary D5 the 56 partners have a negative',
         'at a stationary D5 the 56 partners of the linear arena have a negative'),
        ('sub', 1301, '*31 Oct: nor with the radius held from outside the trace, by the partner lock (untested-corners note '
         '§0 item 1).*',
         '*31 Oct: nor with the radius held from outside the trace by any function of tr HH†, by the partner lock '
         '(untested-corners note §0 item 1), as long as the trace that induces the Majorana kinetic term carries all '
         'the other H-dependence (one family, φ = 0, flat ℝ⁴).*'),
        ('sub', 1332, "*31 Oct: Test DE closes H17's finite-ensemble and averaged-geometry readings: CLOSED (tested) (the "
         'untested-corners note §1).*',
         "*31 Oct: Test DE closes H17's finite-ensemble and averaged-geometry readings: CLOSED (tested) (the "
         'untested-corners note §1; as registered INCONCLUSIVE, CLOSED with the declared deviation D1), so H17 leaves '
         'this list.*'),
        ('append', 1335, '  - The nine MODEL-BUILDING doors are open only as declared input.',
         '*31 Oct: eight, since H14′ is now CLOSED (theorem).*'),
        ('append', 1344, '  O3, O5 and O17 as the ones with a computation attached.',
         "*31 Oct: O8 (H17) has been taken up too: Test DE closes its finite-ensemble and averaged-geometry readings.*"),
        ('sub', 1347, 'so the carriers do not arise there.*',
         "so the carriers do not arise there. With per-sector cutoffs the bidoublet's tree fluctuation operator stays "
         "affine in ρ_B, but BT's sign theorem also needs it positive, which a sign-changing f_R does not guarantee "
         '(PSC part 6a).*'),
    ],
    NAS: [
        ('sub', 78, "its quadratic members are Li-blind (theorem), and the gauge sector's own trace is CLOSED (the "
         'vector-supertrace lock).*',
         "its quadratic members are Li-blind (theorem), the gauge sector's own trace is CLOSED (the vector-supertrace "
         'lock), and the wider generator-insertion class selects D5 only through declared quartic combinations '
         '(MODEL-BUILDING).*'),
        ('sub', 154, '*31 Oct: tested for finite ensembles and averaged geometries (Test DE): CLOSED (tested). On the '
         'restricted span the bidoublet favours D5 at every coupling for the Barrett–Glaser weight, but leaves the Li '
         'gap.*',
         '*31 Oct: tested for finite ensembles and averaged geometries (Test DE): CLOSED (tested), with the declared '
         'deviation D1 (as registered INCONCLUSIVE: one check was mis-designed). On the restricted span the bidoublet '
         'favours D5 at every coupling for the Barrett–Glaser weight; a supplementary, unregistered check finds that it '
         'leaves the Li gap.*'),
    ],
    ITL: [
        ('sub', 61, 'so the carriers do not arise there.*',
         "so the carriers do not arise there. The bidoublet's tree fluctuation operator stays affine in ρ_B with "
         "per-sector cutoffs, but BT's sign theorem also needs it positive, which a sign-changing f_R does not "
         'guarantee (PSC part 6a).*'),
        ('sub', 70, 'in the 56 partners and in W_R',
         f'in the 56 partners (on the cone, its six colour-triplet ones: the record-turn referee, {RR} §1.1) and in W_R'),
        ('append', 229, '  - Then B1 and B2 are a declared bosonic term: a sign-flipped single trace.',
         f'*31 Oct (the partner lock, {UC} §0 item 1; BP H14′): with only the gauge kinetic terms declared, B1 and B2 '
         'still induce the Majorana kinetic term from the same trace, and at a stationary D5 the 56 partners then have a '
         'Euclidean zero below 2m_R; they land in H13 only if the Majorana kinetic term, or another H-dependent term, is '
         'declared too.*'),
        ('append', 235, '    - So the partners can be stable while gravity stays attractive through L and L̄.',
         '*31 Oct: stable at q = 0 only. By the partner lock the kernel turns negative below 2m_R; for f_R = −e^{−u} at '
         f'M = 0.01 it is +0.0199 at q = 0, crosses zero at q = 2M and is −0.0198 at 4M (units 8/16π²; {RR} S1).*'),
    ],
    SAA: [
        ('sub', 183, '(the 56 partners by the partner lock, W_R in every pair)',
         '(the 56 partners of the linear arena by the partner lock, which the record-turn referee also found to hold '
         f"for the cone's six colour-triplet partners, {RR} §1.1; W_R in every pair)"),
    ],
    P1: [
        ('sub', 191, '*31 Oct (Test TWR, `../../untested_corners_2026-10-31/NOTE.md` §4, refereed): the relaxed-first-order '
         'grading twist was computed;',
         '*31 Oct (Test TWR, `../../untested_corners_2026-10-31/NOTE.md` §4, refereed; this answers the first half of '
         "VACUUM_PRIORITIES_2026-09-21.md l.153, which stays unchanged, while its grand-representation half stays with ASA "
         "L6's inference): the relaxed-first-order grading twist was computed;"),
    ],
    VBL: [
        ('append', 32, '   - H17, non-perturbative quantisation (X57, UNTESTED, expected wrong sign).',
         f'*31 Oct: its finite-ensemble and averaged-geometry readings are CLOSED (tested) (Test DE, {UC} §1).*'),
        ('replace', 124, '| O8 | H17, non-perturbative spectral quantisation | untested, expected wrong sign |',
         '| O8 | H17, non-perturbative spectral quantisation | untested, expected wrong sign. 31 Oct: the finite-ensemble '
         f'and averaged-geometry readings are CLOSED (tested) (Test DE, {UC} §1) |'),
    ],
    LR: [
        ('append', 210, '  MODEL-BUILDING too (the partner-slope lemma, refereed 25 Oct).*',
         f'*31 Oct: H14′ is now CLOSED (theorem), by the partner lock ({UC} §0 item 1); H13 and H16 stay '
         'MODEL-BUILDING.*'),
    ],
    OA: [
        ('append', 337, "     MODEL-BUILDING doors H13, H14′ and H16 add declared structure that is not the bundle's local "
         'geometry.',
         f'*31 Oct: H14′ is now CLOSED (theorem), by the partner lock ({UC} §0 item 1).*'),
    ],
    PA: [
        ('sub', 67, '| H11†, H13, H14′, H16, H19, H21, H22†, H23;',
         f'| H11†, H13, H14′ (31 Oct: CLOSED (theorem), the partner lock: {UC} §0 item 1), H16, H19, H21, H22†, H23;'),
    ],
    SH: [
        ('block', 37, 39, '*31 Oct: the five spectral-action corners the record had left untested were tested, '
         'pre-registered and', "the audit's.*",
         ['*31 Oct: the five spectral-action corners the record had left untested were pre-registered, tested and refereed;',
          'all five close for the constructions tested, apart from a MODEL-BUILDING class and two objects the literature',
          'leaves undefined; none lowers the input count. The entry "The untested spectral-action corners" follows the',
          "audit's.*"]),
        ('append', 969, '      mathematics.',
         '*31 Oct: the carriers were examined (Test PSC; see "The untested spectral-action corners").*'),
        ('append', 1000, '    race.',
         "*31 Oct: H17's tested readings are now CLOSED (tested), so the untested doors are H4, H7 and H10 (see \"The "
         'untested spectral-action corners").*'),
        ('block', 1060, 1088, SH_ENTRY[0], "    and so does the restatement (the author's call).", SH_ENTRY),
    ],
    PK_SR: [
        ('append', 31, '- `spectral_route_2026-09/VACUUM_PRIORITIES_2026-09-21.md` — the 40-coordinate general image; the '
         "obstruction's scope was corrected by the audit",
         '(31 Oct: the first half of its l.153 open item is answered for the grading twist by Test TWR, '
         '`spectral_route_2026-09/notes/untested_corners_2026-10-31/NOTE.md` §4; the grand-representation half stays '
         "with ASA L6's inference)"),
        ('replace_if', 271, "The blueprint's H17 and H14′ rows were regraded", PK_SR_271),
    ],
    PK_CS: [
        ('sub', 3, 'with the steps since then to 2026-10-29:', 'with the steps since then to 2026-10-31:'),
        ('replace_if', 53, 'two new theorems (the Majorana kinetic lock and the partner lock) close the route that holds the '
         'radius from outside the trace', PK_CS_53),
    ],
}


def run(apply):
    diffs, problems = [], []
    for path, ops in EDITS.items():
        text = path.read_bytes().decode('utf-8')
        nl = '\r\n' if '\r\n' in text else '\n'
        old = text.split(nl)
        new = list(old)
        for op in sorted(ops, key=lambda o: -o[1]):
            kind, n = op[0], op[1]
            cur = new[n - 1]
            if kind == 'append':
                if cur != op[2]:
                    problems.append(f'{path.name} l.{n}: expected {op[2]!r}, found {cur!r}')
                    continue
                new[n - 1] = cur + ' ' + op[3]
            elif kind == 'replace':
                if cur != op[2]:
                    problems.append(f'{path.name} l.{n}: expected {op[2]!r}, found {cur!r}')
                    continue
                new[n - 1] = op[3]
            elif kind == 'sub':
                if cur.count(op[2]) != 1:
                    problems.append(f'{path.name} l.{n}: substring found {cur.count(op[2])} times: {op[2][:70]!r}')
                    continue
                new[n - 1] = cur.replace(op[2], op[3])
            elif kind == 'replace_if':
                if cur.count(op[2]) != 1:
                    problems.append(f'{path.name} l.{n}: key phrase found {cur.count(op[2])} times: {op[2][:70]!r}')
                    continue
                new[n - 1] = op[3]
            elif kind == 'block':
                _, start, end, first, last, lines = op
                if new[start - 1] != first or new[end - 1] != last:
                    problems.append(f'{path.name} l.{start}-{end}: block ends do not match: {new[start - 1][:60]!r} / '
                                    f'{new[end - 1][:60]!r}')
                    continue
                new[start - 1:end] = lines
        rel = path.relative_to(ROOT).as_posix()
        diffs.extend(difflib.unified_diff(old, new, fromfile='a/' + rel, tofile='b/' + rel, lineterm='', n=0))
        if apply and not problems:
            path.write_bytes(nl.join(new).encode('utf-8'))
    (HERE / 'diff_record_fixes_2026-10-31.txt').write_text('\n'.join(diffs) + '\n', encoding='utf-8')
    return problems


if __name__ == '__main__':
    probs = run(apply=False)
    if probs:
        print('EXPECTATIONS FAILED; nothing written:')
        for p in probs:
            print('  ' + p)
        sys.exit(1)
    if '--apply' in sys.argv:
        probs = run(apply=True)
        print('applied' if not probs else 'FAILED: ' + '; '.join(probs))
    else:
        print('check passed: every expectation matches; diff in diff_record_fixes_2026-10-31.txt (nothing written)')
