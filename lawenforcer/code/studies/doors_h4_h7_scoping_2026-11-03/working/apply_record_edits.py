"""Apply the doors H4/H7 note's PROPOSED_EDITS (its §8.1-8.7) to the record, 3 Nov 2026, at the author's request.

Each edit is an exact anchor that must occur once in the file as it stands now; otherwise the edit is skipped and
reported. Files are CRLF; they are normalised to LF for matching and written back with their own line ending.
Run from the repo root: python apply_record_edits.py
"""
import sys

N = 'code/studies/'
BP = N + 'dynamics_blueprint_2026-10/NOTE.md'
SH = 'archive/record/START_HERE.md'
OA = N + 'obstruction_audit_2026-10-28/NOTE.md'
FD = N + 'framework_design_2026-10-26/NOTE.md'
ITL = N + 'indefinite_trace_lemma_2026-10-28/NOTE.md'
H3N = N + 'door_h3_nonlocal_2026-10/NOTE.md'
NC = N + 'necessary_conditions_2026-10-28/NOTE.md'
LR = N + 'dynamics_last_round_2026-10-27/NOTE.md'
LN = N + 'lorentzian_naturality_2026-10-12/NOTE.md'
P = '`../doors_h4_h7_scoping_2026-11-03/NOTE.md`'
PSH = '`spectral_route_2026-09/notes/doors_h4_h7_scoping_2026-11-03/NOTE.md`'

H4ROW_OLD = '| H4 regularity | non-smooth rules; wild groups | not examined | UNTESTED |'
H4ROW_NEW = ('| H4 regularity | non-smooth rules; wild groups | not examined. 3 Nov (doors H4/H7 scoping, refereed twice): a '
             'rule differentiable at η in the door H3 note\'s sense (its (P2), (P3)) has F⁽¹⁾ = 0 whatever its order or '
             'class (its Prop. 1(c)); Lemma W makes clause (b) redundant for every structure group with a positive '
             'Yang–Mills term invariant under the whole group, so Prop. 1 covers wild groups; a rule outside Prop. 1 '
             '(not differentiable at η, or non-local with a non-tempered kernel) has, like every functional of the '
             'metric, no quanta of its own (door H3 note, C2), a closure by definition. The door reduces to H5 | '
             'CLOSED (data), given 𝒦 (3 Nov; was UNTESTED) |')
H7ROW_OLD = ('| H7 spin-two premises | massive or higher-derivative spin-2 multiplets | not examined. 29 Oct (Test FPS, '
             'refereed): σ\'s Fierz–Pauli branch CLOSED (tested; Part V exact); massive charged towers MODEL-BUILDING '
             '(FD §8.4); higher-derivative and non-local still not examined | UNTESTED |')
H7A_ROW = ('| H7a spin-two premises, as the record uses them | PS on the metric\'s fibre V (or its spinor module) without '
           'BDGH, Weinberg–Witten or Coleman–Mandula; an internal algebra identified with Lorentz symmetry | 3 Nov (doors '
           'H4/H7 scoping, refereed twice): the four uses that put PS on V (NG-G2\'s "any other way", cor:separate, the '
           'indefinite-trace lemma\'s horn 1, FD §7\'s P1) close without H7. Lemma G: in a theory whose gauge symmetries '
           'shifting h are those of Diff, TDiff or WTDiff (or Diff × Weyl), a compact connected group acting pointwise '
           'on h must preserve every pure-gauge plane, which only a solvable algebra with real spectra does (for Diff, '
           'the scalars), so it acts trivially; a vector frame or a scalar time function does not change this (joint '
           'gauge planes). Lemma F: given H0b and H2, the same for any dynamics. Graviweak closes on its H7-free legs '
           '(complexification; no real so(1,3) → so(4)), and the design report\'s Fact 2(b) by Lemma G; the conformal '
           'identification is H8\'s, and its Coleman–Mandula branch rests on the door H8 note\'s [I] (the tower scale). '
           'Left: frames or foliations that break diffeomorphism invariance, H0b\'s branch, where H7\'s theorems do not '
           'apply as stated; a second metric\'s massive combination is H7b\'s | CLOSED (theorem), given 𝒦 (3 Nov; was '
           'UNTESTED, inside the H7 row) |')
H7B_ROW = ('| H7b PS-charged spin-two content | massive, higher-derivative or non-local spin-2 multiplets | 29 Oct (Test '
           'FPS, refereed): σ\'s Fierz–Pauli branch CLOSED (tested; Part V exact, for constant classical vevs); massive '
           'charged towers MODEL-BUILDING (FD §8.4). 3 Nov (doors H4/H7 scoping, refereed twice): given H0b (Lemma F), '
           'or for gauge spin-two fields given 𝒦 (Lemma G), the colour of a spin-two field is a species index, as for a '
           'second metric\'s massive combination; higher-derivative, a ghost with Feynman\'s prescription (H0a), its '
           'fakeon branch untested and bounded at MODEL-BUILDING; non-local, the creative round\'s Konstein–Vasiliev '
           'candidate, MODEL-BUILDING / CLOSED as a source of numbers (its §3.10) | MODEL-BUILDING (3 Nov; was UNTESTED, '
           'inside the H7 row) |')

COUNTS_NOTE = ('*Updated 3 Nov (' + P + ', refereed twice): H7\'s row is split into H7a, the record\'s uses of H7, and '
               'H7b, PS-charged spin-two content, so the table has 33 rows. H4 moves from UNTESTED to CLOSED (data), '
               'given 𝒦; H7a is CLOSED (theorem), given 𝒦; H7b is MODEL-BUILDING. The counts become: closed 19 (theorem '
               '8, adding H7a; data 5, adding H4; tested 6); MODEL-BUILDING 9, adding H7b; OPEN-GENERIC 4; UNTESTED 1 '
               '(H10, low prior). If §3.2 item 5\'s criterion is dropped: closed 18 (theorem 7) and OPEN-GENERIC 5.*')
H4_BODY = ('CLOSED (data), given 𝒦. Rules differentiable at η have F⁽¹⁾ = 0 (door H3 note, Prop. 1(c)); clause (b) is '
           'redundant for every structure group with a positive Yang–Mills term invariant under the whole group (Lemma '
           'W); the rules outside Prop. 1 have no quanta of their own (C2), a closure by definition.')
H7_BODY = ('H7 splits. H7a, the record\'s uses, is CLOSED (theorem), given 𝒦. In a theory whose gauge symmetries are those '
           'the record considers with 𝒦 (Diff, TDiff, WTDiff), a compact group acting on h acts trivially, with a vector '
           'frame or a scalar time function too (Lemma G); given H0b and H2 the same holds for any dynamics (Lemma F). '
           'Graviweak and Fact 2(b) close on H7-free legs; the conformal identification\'s Coleman–Mandula branch is '
           'H8\'s, on an [I]. H7b, PS-charged spin-two content, is MODEL-BUILDING. Its higher-derivative row is a ghost '
           'with Feynman\'s prescription (H0a), and its fakeon branch is untested for PS-charged spin two and bounded at '
           'MODEL-BUILDING. Its non-local row has the creative round\'s Konstein–Vasiliev candidate, MODEL-BUILDING / '
           'CLOSED as a source of numbers (`../creative_round_so10_2026-10-29/NOTE.md` §3.10).')
SH_NOTE = ('*3 Nov: doors H4 and H7 are graded (' + PSH + ', refereed twice; neither lowers the input count). H4 is '
           'CLOSED (data), given 𝒦. H7 splits in two. Its uses in the record (PS on the metric\'s fibre; Coleman–Mandula '
           'against internal–spacetime identifications) are CLOSED (theorem), given 𝒦: in a theory with the gauge '
           'structures the record considers with 𝒦, a compact group acting on the graviton\'s fibre acts trivially, with '
           'a vector frame or a scalar time function too (Lemma G), and with H0b and H2 the same holds for any dynamics '
           '(Lemma F). The PS-charged spin-two content it would admit is MODEL-BUILDING: σ\'s Fierz–Pauli branch CLOSED '
           '(tested, for constant classical vevs), towers MODEL-BUILDING, higher-derivative a ghost given H0a (its fakeon '
           'branch untested, bounded at MODEL-BUILDING), non-local the creative round\'s Konstein–Vasiliev candidate, '
           'MODEL-BUILDING / CLOSED as a source of numbers. The one untested door left is H10, rated low prior.*')
OA_NOTE = ('   - *3 Nov (' + P + ', refereed twice): H7 is now split and graded. Its record uses are CLOSED (theorem), '
           'given 𝒦 (Lemma G; Lemma F given H0b and H2). The two lemmas say where a PS charge of spin-two fields can '
           'sit: given H0b, or for gauge spin-two fields given 𝒦, on a species index, not on V. The multiplets\' own '
           'grades come from Test FPS, FD §8.4, the creative round §3.10 and that note: σ\'s Fierz–Pauli branch CLOSED '
           '(tested, for constant classical vevs), towers MODEL-BUILDING, higher-derivative a ghost given H0a, non-local '
           'MODEL-BUILDING / CLOSED as a source of numbers; as a row, MODEL-BUILDING.*')
HORN1 = (' *3 Nov: or given 𝒦 (Lemma G), or given H0b and H2 (Lemma F), under the Clifford compatibility the record '
         'states (' + P + ').*')
H4PTR = ' *3 Nov: H4 is graded CLOSED (data), given 𝒦 (' + P + ').*'

E = []  # (file, label, old, new)
def add(f, label, old, new):
    E.append((f, label, old, new))

# BP
add(BP, '8.1 H4 row', H4ROW_OLD, H4ROW_NEW)
add(BP, '8.2 H7 row split', H7ROW_OLD, H7A_ROW + '\n' + H7B_ROW)
add(BP, '8.3 counts note (after the 31 Oct update)',
    "If §3.2 item 5's criterion is dropped: closed 16 (theorem 6) and OPEN-GENERIC 5.*",
    "If §3.2 item 5's criterion is dropped: closed 16 (theorem 6) and OPEN-GENERIC 5.* " + COUNTS_NOTE)
add(BP, '8.4 §9.3 first note (end of the opening paragraph)',
    'rated model building, generic or low-prior [I; §8; OA §0 item 3; HG §0].',
    'rated model building, generic or low-prior [I; §8; OA §0 item 3; HG §0]. *3 Nov: H4 and H7 are now graded (' + P +
    ', refereed twice), so the one untested door left is H10, rated low prior (§3.2 item 4). Neither grade lowers the '
    'input count.*')
add(BP, '8.4 §9.3 H4 item',
    '  - H4, non-regular rules; clause (b) is unexamined.\n',
    '  - H4, non-regular rules; clause (b) is unexamined.\n    - *3 Nov: ' + H4_BODY + ' H4 leaves this list.*\n')
add(BP, '8.4 §9.3 H7 item (after its 29 Oct note)',
    "      part is now graded. σ's Fierz–Pauli branch is CLOSED (tested; Part V exact), and the towers are MODEL-BUILDING\n"
    "      (FD §8.4).*\n",
    "      part is now graded. σ's Fierz–Pauli branch is CLOSED (tested; Part V exact), and the towers are MODEL-BUILDING\n"
    "      (FD §8.4).*\n    - *3 Nov: " + H7_BODY + " H7 leaves this list, and H7b joins the MODEL-BUILDING doors below.*\n")
add(BP, '8.4 §9.3 MODEL-BUILDING count',
    '*31 Oct: eight, since H14′ is now CLOSED (theorem).*',
    '*31 Oct: eight, since H14′ is now CLOSED (theorem).* *3 Nov: nine again, with H7b (doors H4/H7 note).*')
add(BP, '8.4 §9.3 ITL residue',
    '    - H7, for horn 1.\n',
    '    - H7, for horn 1. *3 Nov: horn 1 closes without H7, given 𝒦 (Lemma G) or given H0b and H2 (Lemma F), under the '
    'Clifford compatibility the record states (doors H4/H7 note §3.1).*\n')
add(BP, '8.7 §2.1 H4 door status',
    '    components acting discontinuously. **Status: UNTESTED.**',
    '    components acting discontinuously. **Status: UNTESTED.** *3 Nov (' + P + ', refereed twice): ' + H4_BODY + '*')
add(BP, '8.7 §2.2 H6 second way status',
    '    - **Status: CLOSED, given H7.** This door therefore leads to H7.',
    '    - **Status: CLOSED, given H7.** This door therefore leads to H7. *3 Nov: also given 𝒦 alone, by Lemma G, which '
    'extends the door H9 note\'s gauge-plane argument (`../door_h9_redundancy_2026-10-15/NOTE.md` l.174–177, which this '
    'row never cited) and design-report Fact 2(a) to the whole group, to TDiff and WTDiff, and to vector frames and '
    'scalar time functions; and given H0b and H2 for any dynamics, by Lemma F (' + P + '). CGB row 1\'s "EXCLUDED" rests '
    'on H7 and the untuned frame bound; Lemma G does not.*')
add(BP, '8.7 §2.2 H7 door (after its 29 Oct note)',
    '      - *H7 stays UNTESTED, through its higher-derivative and non-local rows. The door counts are unchanged.*\n',
    '      - *H7 stays UNTESTED, through its higher-derivative and non-local rows. The door counts are unchanged.*\n'
    '    - *3 Nov (' + P + ', refereed twice): ' + H7_BODY + ' The door counts change (§3.1, the 3 Nov update).*\n')
add(BP, '8.7 H6 row',
    '| H6 fibre action | PS on V, not commuting with Lorentz | charged graviton, given H7 | CLOSED (theorem) |',
    '| H6 fibre action | PS on V, not commuting with Lorentz | charged graviton, given H7. 3 Nov (doors H4/H7 scoping, '
    'refereed twice): also given 𝒦 (Lemma G) or given H0b and H2 (Lemma F) | CLOSED (theorem) |')
add(BP, '8.7 H15 row',
    "on the fibre's own spinor module the trace is the charged graviton, closed given H7. The lock extends",
    "on the fibre's own spinor module the trace is the charged graviton, closed given H7 (3 Nov: closed without H7 too; "
    "doors H4/H7 note, Lemmas F and G). The lock extends")
add(BP, '8.7 §1.4 corollary (iii)',
    'the first disjunct no longer passes, unless the Majorana kinetic term or another H-dependent term is declared, '
    'which is H13.*',
    'the first disjunct no longer passes, unless the Majorana kinetic term or another H-dependent term is declared, '
    'which is H13.* *3 Nov: dropping H6 that way also runs into 𝒦, by Lemma G, and into H0b and H2, by Lemma F (' + P +
    ').*')
add(BP, '8.7 §3.2 item 2 (H4)',
    '2. **Non-regular rules (H4).** Clause (a) alone looks empty, since without a linearisation there is no linear field\n'
    '   strength. Clause (b) is unexamined.\n',
    '2. **Non-regular rules (H4).** Clause (a) alone looks empty, since without a linearisation there is no linear field\n'
    '   strength. Clause (b) is unexamined.\n'
    '   *3 Nov (' + P + ', refereed twice): answered. H4 is CLOSED (data), given 𝒦 (§3.1), so it leaves this list.*\n')
add(BP, '8.7 §3.2 item 3 (H7)',
    '   What stays untested is higher-derivative and non-local PS-charged spin two (§2.2, 29 Oct note).*\n',
    '   What stays untested is higher-derivative and non-local PS-charged spin two (§2.2, 29 Oct note).*\n'
    '   *3 Nov (doors H4/H7 note): answered. H7 splits into H7a, CLOSED (theorem), given 𝒦, and H7b, MODEL-BUILDING '
    '(§3.1), so it leaves this list.*\n')
add(BP, '8.7 §3.2 "Open only as declared input"',
    '  fields (H11†).\n\nClosed only by an argument, an unrefereed lemma, or a premise:',
    '  fields (H11†).\n- PS-charged spin-two content (H7b), as declared fields with declared masses (*3 Nov*, doors '
    'H4/H7 note).\n\nClosed only by an argument, an unrefereed lemma, or a premise:')
add(BP, '8.7 §3.2 H6 line',
    "- H6, through H7's physical theorems, whose door is untested;",
    "- H6, through H7's physical theorems, whose door is untested; *3 Nov: H6's second way now closes given 𝒦 (Lemma G) "
    "and given H0b and H2 (Lemma F), without H7's dynamical premises.*")
add(BP, '8.7 §3.2 new line for H4 and H7a',
    "- H3's non-local rules (*24 Oct*), through the door H3 note's Proposition 1, refereed only there, and through H5, a\n"
    "  premise for SU(2)_R (via LR parity) and B−L.\n",
    "- H3's non-local rules (*24 Oct*), through the door H3 note's Proposition 1, refereed only there, and through H5, a\n"
    "  premise for SU(2)_R (via LR parity) and B−L.\n"
    "- H4 and H7a (*3 Nov*): H4 through the door H3 note's Proposition 1(c), Lemma W and C2; H7a through Lemmas G and F. "
    "Both lemmas are refereed only in the doors H4/H7 note (" + P + ").\n")
add(BP, '8.7 §3.3 H4 line',
    "- H3's non-local rules (*24 Oct*): they reduce to H5 (door H3 note, Q2), so they close with it.\n",
    "- H3's non-local rules (*24 Oct*): they reduce to H5 (door H3 note, Q2), so they close with it.\n"
    "- H4 (*3 Nov*): it reduces to H5 (doors H4/H7 note), so it closes with it, as H3's non-local rules do.\n")
add(BP, '8.7 §6 H4 clause analysis',
    "  - H4's clause analysis;\n",
    "  - H4's clause analysis; *3 Nov: checked and refereed in the doors H4/H7 note (" + P + ").*\n")
add(BP, '8.7 counts elsewhere: §0 item 3',
    "(if §3.2 item 5's criterion is dropped: closed 16, 8 + 5 and 3).*",
    "(if §3.2 item 5's criterion is dropped: closed 16, 8 + 5 and 3).* *3 Nov (" + P + ", refereed twice): H4 moves to "
    "CLOSED (data), and H7's row splits into H7a, CLOSED (theorem), and H7b, MODEL-BUILDING; the counts are closed 19 "
    "(theorem 8, data 5, tested 6), 9 + 4 and 1, out of 33 rows (if §3.2 item 5's criterion is dropped: closed 18, "
    "9 + 5 and 1).*")
add(BP, '8.7 counts elsewhere: §8 "Still open"',
    "*31 Oct: H4, H7 and H10 (H17's tested readings are CLOSED (tested), Test DE).*",
    "*31 Oct: H4, H7 and H10 (H17's tested readings are CLOSED (tested), Test DE).* *3 Nov: H10 only; H4 and H7 are "
    "graded (" + P + ").*")
add(BP, '8.7 counts elsewhere: §9 "What stays"',
    "if question (c) is answered no, closed 16 (theorem 6) and OPEN-GENERIC 5.*",
    "if question (c) is answered no, closed 16 (theorem 6) and OPEN-GENERIC 5.* *3 Nov: closed 19 (theorem 8, data 5, "
    "tested 6), MODEL-BUILDING 9, OPEN-GENERIC 4, UNTESTED 1, out of 33 rows (§3.1, the 3 Nov update); if question (c) "
    "is answered no, closed 18 (theorem 7) and OPEN-GENERIC 5.*")

# START_HERE
add(SH, '8.5 What stays open',
    '*3 Nov: gap 4 done at fixed order (SPS-F-DEAD with residue), so all six of the audit\'s gaps are closed.*',
    '*3 Nov: gap 4 done at fixed order (SPS-F-DEAD with residue), so all six of the audit\'s gaps are closed.* ' + SH_NOTE)
add(SH, '8.7 door H3 entry (H4, untested)',
    "    other ontologies (H11†, H10, door 0); the record's answer remains the separated reading.",
    "    other ontologies (H11†, H10, door 0); the record's answer remains the separated reading. *3 Nov: H4 is now "
    "CLOSED (data), given 𝒦 (" + PSH + ").*")
add(SH, '8.7 ITL entry (closed given H7)',
    "the lemma's class. On the fibre's own spinor module the trace is the charged graviton, closed given H7.",
    "the lemma's class. On the fibre's own spinor module the trace is the charged graviton, closed given H7. *3 Nov: also "
    "without H7 (" + PSH + ", Lemmas F and G).*")

# OA
add(OA, '8.6 after "the zero centraliser (NG-G2, given H7);"',
    '   - the zero centraliser (NG-G2, given H7);',
    '   - the zero centraliser (NG-G2, given H7); *3 Nov: NG-G2\'s physical step also holds without H7, given 𝒦 (Lemma '
    'G) or given H0b and H2 (Lemma F) (' + P + ' §3.3).*')
add(OA, '8.6 after §4 item 3',
    '     untested doors anyway, so this is imprecise rather than a mis-citation.\n',
    '     untested doors anyway, so this is imprecise rather than a mis-citation.\n' + OA_NOTE + '\n')

# FD
add(FD, '8.7 §7 paragraph (excluded physically only ... given H7)',
    '  with BDGH, Weinberg–Witten and Coleman–Mandula (`cor:separate`), i.e. given H7 (REF2 9).',
    '  with BDGH, Weinberg–Witten and Coleman–Mandula (`cor:separate`), i.e. given H7 (REF2 9). *3 Nov: also excluded '
    'given 𝒦 (Lemma G) or given H0b and H2 (Lemma F), without H7 (' + P + ').*')
add(FD, '8.7 §7 P1 row',
    '[R: `../../RESULTS_2026-10-16_testKS_null_direction_signature.md`; REF2 12] |',
    '[R: `../../RESULTS_2026-10-16_testKS_null_direction_signature.md`; REF2 12]. *3 Nov: also excluded given 𝒦 (Lemma '
    'G) or given H0b and H2 (Lemma F), without H7 (' + P + ').* |')
add(FD, '8.7 §8.4 higher-derivative row',
    "| higher-derivative PS-charged spin two | **UNTESTED** (REF2 7) | expected ghosts (Stelle-type), but H0a's record "
    "tests concern the gauge-sector lock, not spin two |",
    "| higher-derivative PS-charged spin two | **UNTESTED** (REF2 7) | expected ghosts (Stelle-type), but H0a's record "
    "tests concern the gauge-sector lock, not spin two. *3 Nov (" + P + " §3.5, refereed twice): CLOSED, given H0a, "
    "with Feynman's prescription; its fakeon branch is untested and bounded at MODEL-BUILDING, in H7b.* |")
add(FD, '8.7 §8.4 non-local row',
    '| non-local PS-charged spin two | **UNTESTED, with no candidate** | — |',
    '| non-local PS-charged spin two | **UNTESTED, with no candidate** | — *3 Nov: the creative round\'s Konstein–Vasiliev '
    'candidate, MODEL-BUILDING / CLOSED as a source of numbers (`../creative_round_so10_2026-10-29/NOTE.md` §3.10; '
    'doors H4/H7 note §3.5).* |')
add(FD, '8.7 §8.4 "H7 stays UNTESTED"',
    "  *29 Oct (Test FPS): still true. H7 stays UNTESTED through its higher-derivative and non-local rows, after σ's row\n"
    "  above was closed.*",
    "  *29 Oct (Test FPS): still true. H7 stays UNTESTED through its higher-derivative and non-local rows, after σ's row\n"
    "  above was closed.* *3 Nov (" + P + ", refereed twice): H7 is now split: H7a, the record's uses, CLOSED (theorem), "
    "given 𝒦; H7b, PS-charged spin-two content, MODEL-BUILDING. H4 is CLOSED (data), given 𝒦, so the one untested door "
    "left is H10.*")

# ITL
add(ITL, '8.7 l.68 horn 1',
    '- **Proposed grade** [I, for the author, scoped as the referee proposed]:\n  - Horn 1: CLOSED (theorem), given H7.',
    '- **Proposed grade** [I, for the author, scoped as the referee proposed]:\n  - Horn 1: CLOSED (theorem), given H7.' +
    HORN1)
add(ITL, '8.7 l.340 horn 1',
    "- **Verdict** [I, proposed; the referee's scoping]:\n  - Horn 1: CLOSED (theorem), given H7.",
    "- **Verdict** [I, proposed; the referee's scoping]:\n  - Horn 1: CLOSED (theorem), given H7." + HORN1)

# H3N, NC, LR, LN pointers
add(H3N, '8.7 §0 pointer', '    (H11†), hidden symmetries (H10) and matrix models (door 0).',
    '    (H11†), hidden symmetries (H10) and matrix models (door 0).' + H4PTR)
add(H3N, '8.7 §6 pointer',
    '  Rules that are not differentiable at the flat metric, and wild groups acting discontinuously, belong to H4, which\n'
    '  stays UNTESTED.',
    '  Rules that are not differentiable at the flat metric, and wild groups acting discontinuously, belong to H4, which\n'
    '  stays UNTESTED.' + H4PTR)
add(NC, '8.7 §3 pointer',
    '- **Untested doors:** H4; H7 (model-building, FD §8); the H10 algebras beyond E10 and T₂,₄,₆; H17, which reduces to H13\n'
    '  (LR §2.4).',
    '- **Untested doors:** H4; H7 (model-building, FD §8); the H10 algebras beyond E10 and T₂,₄,₆; H17, which reduces to H13\n'
    '  (LR §2.4). *3 Nov: H4 and H7 are graded (' + P + '): H4 CLOSED (data), given 𝒦; H7 split into H7a, CLOSED '
    '(theorem), given 𝒦, and H7b, MODEL-BUILDING.*')
add(LR, '8.7 §1 pointer', 'non-regular (H4, untested) |',
    'non-regular (H4, untested; 3 Nov: CLOSED (data), given 𝒦, doors H4/H7 note) |')
add(LN, '8.7 §4 pointer', '  - non-regular rules for C and D.', '  - non-regular rules for C and D.' + H4PTR)

files = []
for f, *_ in E:
    if f not in files:
        files.append(f)
ok_all = True
for f in files:
    raw = open(f, 'rb').read()
    crlf = raw.count(b'\r\n')
    lf = raw.count(b'\n')
    if crlf not in (0, lf):
        print('SKIP FILE', f, ': mixed line endings', crlf, lf)
        ok_all = False
        continue
    text = raw.decode('utf-8').replace('\r\n', '\n')
    applied = 0
    for g, label, old, new in E:
        if g != f:
            continue
        c = text.count(old)
        if c != 1:
            print('SKIP', f, '|', label, '| anchor occurs', c, 'times')
            ok_all = False
            continue
        text = text.replace(old, new, 1)
        applied += 1
        print('OK  ', f, '|', label)
    if applied:
        out = text.replace('\n', '\r\n') if crlf else text
        open(f, 'wb').write(out.encode('utf-8'))
print('ALL APPLIED' if ok_all else 'SOME SKIPPED', '|', len(E), 'edits in', len(files), 'files')
