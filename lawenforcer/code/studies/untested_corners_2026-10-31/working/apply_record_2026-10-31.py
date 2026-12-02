"""apply_record_2026-10-31.py -- the record turn for the untested-corners note (the author, 31 Oct: "Apply them").

Applies ../NOTE.md sec. 6 to the record. Conventions follow the 30 Oct audit's apply scripts:
- every edit is an exact match against the current line (the run stops if any expectation fails);
- dated notes are APPENDED to the end of an existing line, so the notes' line numbers, which the record cites, do not
  change; only START_HERE.md and the two context packs get new lines;
- line endings are kept per file (P1_ncg.md and START_HERE.md are CRLF).
Not edited, on purpose: VACUUM_PRIORITIES_2026-09-21.md (its sha256 is recorded in results/vacuum_priorities_manifest.json
and the archive plan lists it as certificate A.2 [35]); the restatement (the author's call); this folder's frozen copy of
the 30 Oct survey (FREEZE.txt).
Run:  python apply_record_2026-10-31.py           (check only; writes diff_record_2026-10-31.txt)
      python apply_record_2026-10-31.py --apply   (writes the files)
"""
import difflib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]          # .../v94
NOTES = ROOT / "code/studies"
HERE = Path(__file__).resolve().parent
UC = '`../untested_corners_2026-10-31/NOTE.md`'
UC2 = '`../../untested_corners_2026-10-31/NOTE.md`'

BP = NOTES / 'dynamics_blueprint_2026-10' / 'NOTE.md'
NAS = NOTES / 'nonadditive_spectral_2026-10' / 'NOTE.md'
ITL = NOTES / 'indefinite_trace_lemma_2026-10-28' / 'NOTE.md'
SAA = NOTES / 'spectral_action_audit_2026-10-30' / 'NOTE.md'
P1 = NOTES / 'missing_ingredients_2026-09-22' / 'working' / 'P1_ncg.md'
A3 = NOTES / 'missing_ingredients_2026-09-22' / 'working' / 'A3_literature.md'
SH = ROOT / 'archive/record/START_HERE.md'
PK_SR = ROOT / "archive/record/context/spectral_route.md"
PK_CS = ROOT / "archive/record/context/current_state.md"

EDITS = {
    BP: [
        ('append', 711, '    - **Status: MODEL-BUILDING**, and only with H14 dropped too.',
         f'*31 Oct: CLOSED (theorem), by the partner lock ({UC} §0 item 1 and §3; PSC §3.5; refereed), whenever the '
         'trace that induces the Majorana kinetic term carries all the H-dependence apart from functions of tr HH†: in '
         'both ways the 56 partners at D5 have a negative Euclidean kernel below 2m_R, for every admissible cutoff. A '
         'declared extra H-dependent term is H13 (MODEL-BUILDING).*'),
        ('append', 742, '    favours the spread, so the expected sign is wrong (ASA-A5, marked [S] there; GBM A5d) [R]. '
         '**Status: UNTESTED.**',
         f'*31 Oct (Test DE, {UC} §1, refereed): CLOSED (tested) for the finite-ensemble (random NCG) and '
         'averaged-geometry readings: no weight or coupling tested puts weight near rank one, and averaging over extra '
         'geometries with a convex cutoff keeps the spread. Repulsion makes typical spectra less equal, so the [S] is '
         'wrong as worded; it also suppresses the rank-one stratum (21 of the 28 powers of ε), so its conclusion holds. '
         "The 4D path integral at the spectral action's couplings is the perturbative H17 (loops).*"),
        ('replace', 868, '| H14′ same-trace gravity | f₂ < 0; radius from outside (with H14 dropped) | f carries m_R | '
         'MODEL-BUILDING |',
         '| H14′ same-trace gravity | f₂ < 0; radius from outside (with H14 dropped) | f carries m_R. 31 Oct '
         '(untested-corners note §0 item 1, refereed THEOREM): whenever the trace that induces the Majorana kinetic term '
         'carries all the H-dependence apart from functions of tr HH†, the 56 partners at D5 have a negative Euclidean '
         'kernel below 2m_R for every admissible cutoff, whatever holds the radius; a declared extra H-dependent term '
         'is H13 | CLOSED (theorem) (31 Oct; was MODEL-BUILDING) |'),
        ('replace', 871, '| H17 perturbative | random NCG, non-perturbative | expected wrong sign (repulsion) | UNTESTED |',
         '| H17 perturbative | random NCG, non-perturbative | expected wrong sign (repulsion). 31 Oct (Test DE, '
         'untested-corners note §1, refereed): finite Dirac ensembles on the strict-K2 linear arena put no weight near '
         'rank one at any coupling tested (the measure vanishes there as ε²⁸, and the classical action prefers S8); '
         'averaging over extra geometries with a convex cutoff keeps the spread; the [S] was half right. The 4D path '
         "integral at the spectral action's couplings is the perturbative H17 (loops) | CLOSED (tested) (31 Oct, for "
         'the finite-ensemble and averaged-geometry readings; was UNTESTED) |'),
        ('append', 904, 'OPEN-GENERIC 5.*',
         f'*Updated 31 Oct ({UC} §6, refereed): H14′ moves from MODEL-BUILDING to CLOSED (theorem), by the partner '
         'lock, and H17 from UNTESTED to CLOSED (tested), for its finite-ensemble and averaged-geometry readings (Test '
         'DE). The counts become: closed 17 (theorem 7, adding H14′; data 4; tested 6, adding H17); MODEL-BUILDING 8; '
         "OPEN-GENERIC 4; UNTESTED 3 (H4, H7, H10). If §3.2 item 5's criterion is dropped: closed 16 (theorem 6) and "
         'OPEN-GENERIC 5.*'),
        ('append', 1226, '  (§0 item 3, 28 Oct note). If question (c) of §9.3 is answered no: closed 14 (theorem 5) and '
         'OPEN-GENERIC 5.',
         '*31 Oct: closed 17 (theorem 7, data 4, tested 6), MODEL-BUILDING 8, OPEN-GENERIC 4, UNTESTED 3 (§3.1, '
         'the 31 Oct update).*'),
        ('append', 1241, '     horn 1; H6). Fact 1 fails for functionals built from the PS generators (ITL §2(b)).',
         f'*31 Oct (Test PSG, {UC} §2): that class was tested. Where it sees the bit, the gauge sector\'s own trace '
         'needs opposite signs of its weight for η and for the Li sign (the vector-supertrace lock).*'),
        ('append', 1252, '     2m_R, a gauge ghost (`thm:lock`, `prop:schur`). *(30 Oct, spectral-action audit: at φ = 0, in '
         'flat space with constant fields.)*',
         '*(31 Oct, untested-corners note, refereed: the same holds for the Majorana field\'s own form factor π_H, by an '
         'exact identity for every cutoff; and at a stationary D5 the 56 partners have a negative Euclidean kernel below '
         '2m_R for every admissible cutoff, whatever holds the radius, when the trace carries all the H-dependence apart '
         'from functions of tr HH† (the partner lock).)*'),
        ('append', 1301, "  - The Li sign cannot come from a fermion-induced functional in `thm:lock`'s class without a "
         'ghost.',
         '*31 Oct: nor with the radius held from outside the trace, by the partner lock (untested-corners note §0 '
         'item 1).*'),
        ('append', 1332, '    change to the H17 row is not applied.',
         "*31 Oct: Test DE closes H17's finite-ensemble and averaged-geometry readings: CLOSED (tested) (the "
         'untested-corners note §1).*'),
        ('append', 1347, '    - the one-loop U(8)-breaking carriers with per-sector effective cutoffs (not examined);',
         '*31 Oct: examined (Test PSC, the untested-corners note §3): no route-B2 per-sector cutoff in the registered '
         'family is healthy at D5 (0 of 1396 pairs), so the carriers do not arise there.*'),
        ('append', 1349, '    - functionals built from the PS generators;',
         "*31 Oct: tested (Test PSG, the untested-corners note §2): quadratic members are Li-blind (theorem); the gauge "
         "sector's own trace is CLOSED (tested), the vector-supertrace lock; the wider class is MODEL-BUILDING.*"),
    ],
    NAS: [
        ('append', 78, "  from the PS generators, such as Σ_a Tr(T_a D T_a D) (the lemma's §2(b)).*",
         f'*31 Oct (Test PSG, {UC} §2): that class is tested: its quadratic members are Li-blind (theorem), and the gauge '
         "sector's own trace is CLOSED (the vector-supertrace lock).*"),
        ('append', 127, '  the fluctuation determinant can pull the other way.',
         f'*31 Oct (Test DE, {UC} §1, refereed): for finite Dirac ensembles repulsion makes typical spectra less equal '
         '(so the [S] is wrong as worded) and suppresses the rank-one stratum (21 of the 28 powers of ε); no weight or '
         'coupling tested puts weight near rank one.*'),
        ('append', 154, '  - The record leaves them untested (BCR O8).',
         '*31 Oct: tested for finite ensembles and averaged geometries (Test DE): CLOSED (tested). On the restricted span '
         'the bidoublet favours D5 at every coupling for the Barrett–Glaser weight, but leaves the Li gap.*'),
    ],
    ITL: [
        ('append', 61, '    effective cutoffs.',
         f'*31 Oct (Test PSC, {UC} §3): examined for route B2: no per-sector cutoff in the registered family is healthy '
         'at D5, so the carriers do not arise there.*'),
        ('append', 70, "  - The cone: closed within §2(d)'s class. B3 is tachyonic, and B4 is a regulator choice. *(30 Oct, "
         "spectral-action audit, its §3 L-1: with sector-dependent cutoffs `thm:lock` forces only the symmetric-phase "
         "SU(2)_R form factor negative in route B2, and the unbroken sector stays healthy if π_L ≥ 4|π_R|; only the cone "
         "is affected, and strict K2 excludes it.)*",
         '*(31 Oct, Test PSC, refereed: L-1 answered. A ghost or tachyon does result at D5, in the 56 partners and in '
         'W_R, for every kept pair; the partner lock is a theorem for every admissible cutoff under its hypotheses.)*'),
        ('append', 71, '  - The one-loop carriers with per-sector cutoffs: not examined.',
         '*31 Oct: examined, Test PSC (see l.61).*'),
        ('append', 142, '  the product line from the isospectral entangled line, 1.4529 against 1.2300 (rc1 R6).',
         '*31 Oct (Test PSG, its control C1, confirmed by its referee): the two lines are mislabelled. With H = l lᵀ the '
         "Majorana block pairs Σ conj(l_a) r_a, which in rc1's random complex basis is neither product nor maximally "
         'entangled ((6,1,1) fractions 0.1901 and 0.2120). The intended product and entangled pair gives 3.3800 against '
         '0.8450. The conclusion, that such functionals are not U(8)-invariant, stands.*'),
        ('append', 344, '  - Not examined: the one-loop U(8)-breaking carriers with per-sector effective cutoffs (§2(e)).',
         '*31 Oct: examined, Test PSC (see l.61).*'),
        ('append', 368, '  - The one-loop U(8)-breaking carriers with per-sector effective cutoffs (§2(e), §4).',
         f'*31 Oct: Test PSC ({UC} §3).*'),
        ('append', 370, '  - Functionals that use the PS generators (§2(b)).',
         f'*31 Oct: Test PSG ({UC} §2).*'),
    ],
    SAA: [
        ('replace', 6, 'unchanged. Not committed at writing.*', 'unchanged. Committed b96fe2c (31 Oct).*'),
        ('append', 183, '  - Only the cone is affected, and strict K2 excludes it.',
         f'*31 Oct (Test PSC, {UC} §3, refereed): a ghost or tachyon does result at the vacuum. None of 1396 kept '
         'route-B2 pairs is healthy at D5 (the 56 partners by the partner lock, W_R in every pair), though the unbroken '
         'sector can stay healthy.*'),
    ],
    P1: [
        ('append', 177, '  differ from the single trace. Not a supplier (nothing to test). [E]',
         f'*31 Oct (Test JOR, {UC2} §5, refereed): under the natural completion the Jordan action is in thm:lock\'s class '
         '(minimum S8, η = 0), and the Jordan analogue of the maximal-commutant datum prefers S8 (17) to D5 (16): '
         'NOT-DEFINED as Boyle–Farnsworth stand, CLOSED (tested) under the completion.*'),
        ('append', 191, '  supplier of M1(a).',
         f'*31 Oct (Test TWR, {UC2} §4, refereed): the relaxed-first-order grading twist was computed; from the D5 seed '
         'its fluctuations reach the composite cone, where the twisted action still prefers the spread, and the '
         'ρ-adjoint action is not defined.*'),
    ],
    A3: [
        ('append', 410, '  single trace was not checked.',
         f'*31 Oct (Test JOR, {UC2} §5): the paper defines no action; under the natural completion the potential is a '
         "function of spec D_F, in the single trace's class.*"),
    ],
    SH: [
        ('sub', 3, 'last brought up to date on **2026-10-29**.', 'last brought up to date on **2026-10-31**.'),
        ('replace', 27, '## Where things stand (30 October 2026)', '## Where things stand (31 October 2026)'),
        ('insert_after', 35, 'corrections were applied the same day; the entry "The spectral-action audit" follows the '
         'SO(10) one.*',
         ['',
          '*31 Oct: the five spectral-action corners the record had left untested were tested, pre-registered and',
          'refereed; all five close for the constructions tested. The entry "The untested spectral-action corners" follows',
          "the audit's.*"]),
        ('replace', 37, '### Since 27 September (28 Sep – 30 Oct)', '### Since 27 September (28 Sep – 31 Oct)'),
        ('insert_after', 1055, "    file and the two DIP protocol drafts; their errata are the note's §7 and the DIP erratum.",
         ['- **The untested spectral-action corners (31 Oct; the author\'s "lets try the things we havent tested yet").**',
          '  After the 30 Oct survey of spectral-action reformulations, the five corners the record had left untested were',
          '  tested: pre-registered (`spectral_route_2026-09/notes/untested_corners_2026-10-31/`: frozen protocols and',
          '  `NOTE.md`), run by the main session and four agents, and checked by three referees. All five close, for the',
          '  constructions tested; none lowers the input count.',
          '  - **H17, finite Dirac ensembles (Test DE).** No weight or coupling tested puts any weight near rank one, and',
          '    averaging over extra geometries with a convex cutoff keeps the spread. As registered INCONCLUSIVE (one check',
          '    was mis-designed); with a stated deviation, CLOSED (theorem + tested). Repulsion makes the spectrum less equal',
          "    and suppresses rank one: the record's [S] was half right.",
          '  - **Functionals built from the PS generators (Test PSG).** The gauge sector\'s own trace gives η > 0 only for a',
          '    positive weight and the Li sign only below −7/54, while healthy gauge kinetic terms need more than −1/22:',
          '    CLOSED (tested), the vector-supertrace lock. Quadratic members are Li-blind (theorem); the wider class is',
          '    MODEL-BUILDING.',
          '  - **Per-sector cutoffs (Test PSC).** None of 1396 route-B2 pairs is healthy at D5: CLOSED (tested). Two new',
          "    theorems: the Majorana kinetic lock (a rank-one preference forces the Majorana field's own form factor",
          '    negative below 2m_R) and the partner lock (at a stationary D5 the 56 partners have a negative Euclidean kernel',
          '    below 2m_R for every admissible cutoff, whatever holds the radius, when the trace carries all the',
          '    H-dependence apart from functions of tr HH†).',
          '  - **A relaxed twisted phase (Test TWR).** From the D5 seed the twisted fluctuations reach the composite cone,',
          '    where the action still prefers the spread; the ρ-adjoint action is not defined: CLOSED (tested), with that',
          '    action NOT-DEFINED.',
          '  - **Jordan geometry (Test JOR).** Boyle–Farnsworth define no condition on D, no fluctuations and no action:',
          '    NOT-DEFINED; under the natural completion, CLOSED (tested).',
          "  - **Applied** (the note's §6): the blueprint's H17 row (to CLOSED (tested)) and H14′ row (to CLOSED",
          '    (theorem)), with its counts (closed 17, MODEL-BUILDING 8, OPEN-GENERIC 4, UNTESTED 3); dated notes in the',
          '    blueprint, the non-additive scoping, the indefinite-trace lemma (with a relabelling of its rc1 example: the',
          '    intended pair gives 3.3800 and 0.8450), the audit note, and the 22 Sep P1 and A3 files; this file and the two',
          "    packs. VACUUM_PRIORITIES_2026-09-21.md stays unchanged (its hash is recorded and the archive plan lists it),",
          "    and so does the restatement (the author's call)."]),
    ],
    PK_SR: [
        ('sub', 3, '14 Sep – 30 Oct 2026;', '14 Sep – 31 Oct 2026;'),
        ('insert_after', 268, None,
         ['',
          '## 31 Oct: the untested spectral-action corners',
          '- `spectral_route_2026-09/notes/untested_corners_2026-10-31/NOTE.md` — the five corners the 30 Oct survey left '
          'untested, pre-registered and refereed: finite Dirac ensembles (door H17), functionals built from the PS '
          'generators, per-sector cutoffs, a relaxed twisted phase and Jordan geometry. All close for the constructions '
          'tested. New: the Majorana kinetic lock and the partner lock (theorems; the 56 partners at a stationary D5 have '
          'a negative Euclidean kernel below 2m_R for every admissible cutoff, whatever holds the radius), and the '
          "vector-supertrace lock (η and the Li sign need opposite signs of the gauge sector's own trace). The blueprint's "
          'H17 and H14′ rows were regraded']),
    ],
    PK_CS: [
        ('insert_after', 52, None,
         ['- `spectral_route_2026-09/notes/untested_corners_2026-10-31/NOTE.md` — 31 Oct: the five spectral-action corners '
          'the record had left untested ("lets try the things we havent tested yet"), pre-registered and refereed. All '
          'five close for the constructions tested; two new theorems (the Majorana kinetic lock and the partner lock) '
          'close the route that holds the radius from outside the trace. The blueprint\'s door counts become closed 17, '
          'MODEL-BUILDING 8, OPEN-GENERIC 4, UNTESTED 3']),
    ],
}


def run(apply):
    diffs, problems = [], []
    for path, ops in EDITS.items():
        raw = path.read_bytes()
        text = raw.decode('utf-8')
        nl = '\r\n' if '\r\n' in text else '\n'
        old = text.split(nl)
        new = list(old)
        for op in sorted(ops, key=lambda o: -o[1]):
            kind, n = op[0], op[1]
            cur = new[n - 1]
            if kind == 'append':
                _, _, exp, add = op
                if cur != exp:
                    problems.append(f'{path.name} l.{n}: expected {exp!r}, found {cur!r}')
                    continue
                new[n - 1] = cur + ' ' + add
            elif kind == 'replace':
                _, _, exp, rep = op
                if cur != exp:
                    problems.append(f'{path.name} l.{n}: expected {exp!r}, found {cur!r}')
                    continue
                new[n - 1] = rep
            elif kind == 'sub':
                _, _, a, b = op
                if cur.count(a) != 1:
                    problems.append(f'{path.name} l.{n}: substring {a!r} found {cur.count(a)} times')
                    continue
                new[n - 1] = cur.replace(a, b)
            elif kind == 'insert_after':
                _, _, exp, lines = op
                if exp is not None and cur != exp:
                    problems.append(f'{path.name} l.{n}: expected {exp!r}, found {cur!r}')
                    continue
                if exp is None and not cur.startswith('- `'):
                    problems.append(f'{path.name} l.{n}: expected a pack bullet, found {cur!r}')
                    continue
                new[n:n] = lines
        rel = path.relative_to(ROOT).as_posix()
        diffs.extend(difflib.unified_diff(old, new, fromfile='a/' + rel, tofile='b/' + rel, lineterm='', n=0))
        if apply and not problems:
            path.write_bytes(nl.join(new).encode('utf-8'))
    (HERE / 'diff_record_2026-10-31.txt').write_text('\n'.join(diffs) + '\n', encoding='utf-8')
    return problems


if __name__ == '__main__':
    do_apply = '--apply' in sys.argv
    probs = run(apply=False)
    if probs:
        print('EXPECTATIONS FAILED; nothing written:')
        for p in probs:
            print('  ' + p)
        sys.exit(1)
    if do_apply:
        probs = run(apply=True)
        print('applied' if not probs else 'FAILED: ' + '; '.join(probs))
    else:
        print('check passed: every expectation matches; diff in diff_record_2026-10-31.txt (nothing written)')
