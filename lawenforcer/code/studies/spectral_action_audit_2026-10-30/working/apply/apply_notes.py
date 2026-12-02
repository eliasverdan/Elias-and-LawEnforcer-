"""Dated notes in the research notes that the spectral-action audit corrects (NOTE.md sec. 4, "Notes").

    python apply_notes.py [--check]

Each edit names a file, a line number, a substring that line must contain, and either text to append at the end of
that line or a replacement of the substring within it. Nothing is inserted between lines, so the line numbers that
other notes cite stay valid. None of these files is hash-pinned (checked 30 Oct by grepping their sha256 prefixes).

Revised 31 Oct after the record referee (../referee_record.txt): the DIP protocol drafts protocol_v2.txt and
protocol_v3.txt are left unchanged, since v3 is a byte copy of the DIP RESULTS file's frozen prefix, made from v2 by
orch_make_v3.py (R1); the DIP erratum covers them. Also R4 (a date on DIAGNOSIS l.167), R5 (the Ua-1 notes name the
pairing, since 16 is right in the conventions those lines state), R6, R10 and R11.
"""
import sys
from pathlib import Path

N = Path(__file__).resolve().parents[3]
A = '30 Oct, spectral-action audit'
UA1 = (f'[{A}, Ua-1: these conventions pair the doublet W_R with the triplet Majorana normalisation; the spectral'
       f' single-carrier value is 8]')
EDITS = [
    # L-1: sector-dependent cutoffs (route B2 of sec. 3.1).
    ('indefinite_trace_lemma_2026-10-28/NOTE.md', 70, 'B4 is a regulator choice.', 'append',
     f' *({A}, its §3 L-1: with sector-dependent cutoffs `thm:lock` forces only the symmetric-phase SU(2)_R form'
     f' factor negative in route B2, and the unbroken sector stays healthy if π_L ≥ 4|π_R|; only the cone is'
     f' affected, and strict K2 excludes it.)*'),
    ('indefinite_trace_lemma_2026-10-28/NOTE.md', 343, 'B4 is a regulator choice.', 'append',
     f' *({A} L-1: see l.70.)*'),
    # L-9: 34 of the 40 random cutoffs change sign.
    ('missing_ingredients_2026-09-22/SYNTHESIS.md', 28, '16 of 40 random sign-changing cutoffs', 'replace',
     f'16 of 40 random cutoffs (34 of them sign-changing, the 16 among them; {A})'),
    ('missing_ingredients_2026-09-22/README.md', 102, '16 of 40 random sign-changing cutoffs', 'replace',
     f'16 of 40 random cutoffs (34 sign-changing, the 16 among them; {A})'),
    ('nonadditive_spectral_2026-10/working/A_record.txt', 86, '16 of 40 random sign-changing cutoffs', 'replace',
     f'16 of 40 random cutoffs (34 sign-changing, the 16 among them; {A})'),
    # "At any order": the 28 Oct obstruction audit's §3 item 5, never applied here.
    ('dynamics_options_2026-10-13/OPTIONS.md', 61, 'only gauge loops break U(8));', 'append',
     f' *({A}: "at any order" is overstated, as the 28 Oct obstruction audit found (its §0 item 1 and §3 item 5).'
     f' What holds is that η cannot cross zero towards the Li sign at one loop, given the spectral boundary data;'
     f' see the blueprint NOTE l.317.)*'),
    ('dynamics_options_2026-10-13/working/A_spectral_action.txt', 88, 'break U(8) (P2_qft.md l.321-326).', 'replace',
     f'break U(8) (P2_qft.md l.321-326). [{A}: "at any order" is overstated (obstruction audit 28 Oct, §3 item 5):'
     f' eta cannot cross zero towards the Li sign at one loop, given the spectral boundary data.]'),
    # Cutoff classes and the setting of the extensions.
    ('dynamics_options_2026-10-13/OPTIONS.md', 86, 'background);', 'append',
     f' *({A}: "every background" means every Riemannian background with gravity and SU(2)_L fields (Test B), and'
     f' every flat connection class by class, with constant finite fields and the bidoublet off.)*'),
    ('dynamics_options_2026-10-13/OPTIONS.md', 147, 'any positive trace on Y prefers the spread vacuum.', 'append',
     f' *({A}: in flat space with constant fields. On a compact background a positive non-monotone cutoff breaks'
     f' convexity (a circle at LΛ = 2–4); completely monotone cutoffs prefer the spread on every Riemannian'
     f' background.)*'),
    ('dynamics_diagnosis_2026-09-25/DIAGNOSIS.md', 100, 'is Schur-convex.', 'replace',
     f'is Schur-convex *({A}: in flat space with constant fields; at φ = 0 for the Majorana reading)*.'),
    ('dynamics_diagnosis_2026-09-25/DIAGNOSIS.md', 104, 'modes (same, §5).', 'append',
     f' *({A}: the curved, compact and flat-connection extensions are for completely monotone cutoffs, the last'
     f' class by class.)*'),
    ('dynamics_diagnosis_2026-09-25/DIAGNOSIS.md', 167, 'lock theorem; class-weighted lock;', 'replace',
     f'lock theorem; class-weighted lock (completely monotone cutoffs; {A});'),
    ('outside_dynamics_2026-09-30/S2_topological_vacuum.txt', 23, 'Twisted-profile condensates are outside its scope.',
     'append', f' [{A}: for completely monotone cutoffs.]'),
    ('outside_dynamics_2026-09-30/S5_purity_principle.txt', 69, '(class-weighted lock).', 'append',
     f' [{A}: for completely monotone cutoffs.]'),
    ('topology_cosmology_2026-09-29/SCOPING.md', 457, 'Hosotani monotonicity).', 'append',
     f' *({A}: the class-weighted lock is for completely monotone cutoffs.)*'),
    # The lock stated for every configuration: it is a phi = 0, flat-space, constant-field result.
    ('brainstorm_dynamics_2026-09-28/BRAINSTORM.md', 28, 'is the concentrated one.', 'append',
     f' *({A}: for ghost-free cutoffs, in flat space with constant fields and the bidoublet off; with it on the'
     f' preference can tip, by an amount ∝ (|φ|/m_R)².)*'),
    ('dynamics_blueprint_2026-10/NOTE.md', 1252, '(`thm:lock`, `prop:schur`).', 'append',
     f' *({A}: at φ = 0, in flat space with constant fields.)*'),
    ('austermann_gauss_2026-09-26/README.md', 54, 'no healthy spectral action supplies.', 'append',
     f' *({A}: for admissible cutoffs, in flat space with constant fields and the bidoublet off.)*'),
    # Ua-1: the spectral single-carrier value of sum (M_N/M_WR)^2 is 8; 16 holds only in the mixed conventions.
    ('outside_dynamics_2026-09-30/S2_topological_vacuum.txt', 50, 'failed (Test A).', 'append', ' ' + UA1),
    ('outside_dynamics_2026-09-30/S2_topological_vacuum.txt', 83, 'sum (M_Ni/M_WR)^2 >= 16', 'replace',
     f'sum (M_Ni/M_WR)^2 >= 16 [{A}: >= 8 in the spectral single-carrier normalisation; see A7]'),
    ('declared_predictions_2026-09-28/inventory.txt', 271, '= 16 at Lambda, tree level.', 'replace',
     f'= 16 at Lambda, tree level {UA1}.'),
    ('declared_predictions_2026-09-28/inventory.txt', 667, "in Test A's composite convention;", 'append', ' ' + UA1),
    ('declared_predictions_2026-09-28/design.txt', 409, '= 16 at Lambda', 'append', ' ' + UA1),
    ('declared_predictions_2026-09-28/design.txt', 473, '= 16 at Lambda recorded OUTSIDE-BRIEF.', 'replace',
     f'= 16 {UA1} at Lambda recorded OUTSIDE-BRIEF.'),
    # Ua-10 and F-2: K-units against physical units.
    ('test_s_nu_2026-10-13/SCOPING.md', 12, 'tachyons at −2c₂ = −2M_eff².', 'replace',
     f'tachyons at −2c₂ in K-units, −2M_eff² physically *({A}: the equality mixed the two; Test S converts'
     f' correctly)*.'),
    # Ua-8, an optional pointer: the vacuum tests' Majorana stand-in at w = M_N.
    ('vacuum_e2e_2026-10/NOTE.md', 108, 'R: μ₀ = Λ, w = M_N, a = 0.', 'append',
     f' *({A}, Ua-8: w = M_N takes Test M\'s M_N/M_WR = 3.34 where this model gives √8. At the consistent w the'
     f' rank-one orientation note\'s total one-loop tilt is 0.095–0.104 b (0.089–0.097 b at w = M_N), and this'
     f' note\'s NLL band edge moves from about 1.063 to about 1.057, away from κ_ref = 1.07, an interpolation; no'
     f' verdict changes.)*'),
]


def main():
    check = '--check' in sys.argv
    lines = {}
    bad = []
    for name, ln, sub, mode, text in EDITS:
        if name not in lines:
            raw = (N / name).read_bytes()
            assert b'\r\n' not in raw, name
            lines[name] = raw.decode('utf-8').split('\n')
        line = lines[name][ln - 1]
        n = line.count(sub)
        print(f'{name:58s} l.{ln:<5d} {mode:7s} count={n}')
        if n != 1:
            bad.append((name, ln, n))
            continue
        lines[name][ln - 1] = line + text if mode == 'append' else line.replace(sub, text)
    if bad:
        print('FAILED:', bad)
        sys.exit(1)
    if not check:
        for name, ls in lines.items():
            (N / name).write_bytes('\n'.join(ls).encode('utf-8'))
        print('applied', len(EDITS), 'edits in', len(lines), 'files')


if __name__ == '__main__':
    main()
