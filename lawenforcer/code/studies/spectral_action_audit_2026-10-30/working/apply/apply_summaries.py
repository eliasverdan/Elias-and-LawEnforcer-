"""The spectral-action audit's corrections and record lines in the summaries (NOTE.md sec. 4, "Summaries").

    python apply_summaries.py [--check]

Exact-match edits, each matching once; inserted text takes the file's line endings (START_HERE.md and PAPERS.md are
CRLF). Besides the corrections it adds the audit's own record lines: a status line and an entry in START_HERE, one
entry in each context pack.

Revised 31 Oct after the record referee (../referee_record.txt): edits inside START_HERE's block "The record to 27
September" carry "30 Oct audit" (R13); the entry's counts and file list (R14); U5-d and "one family" (R20); the
packs' wording (R8, R15); the PAPERS.md RS row's order (R9); the restatement README's classes (R12).
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]
AUD = 'code/studies/spectral_action_audit_2026-10-30/NOTE.md'
EDITS = []


def E(name, old, new):
    EDITS.append((name, old, new))


SH = 'archive/record/START_HERE.md'
E(SH, """*30 Oct: the SO(10) line, explored on 29 Oct at the author's request, is closed too; its entry follows that one.*""",
  """*30 Oct: the SO(10) line, explored on 29 Oct at the author's request, is closed too; its entry follows that one.*

*30 Oct: an audit of every use of the spectral action found no error that changes a conclusion, verdict or grade. Its
corrections were applied the same day; the entry "The spectral-action audit" follows the SO(10) one.*""")
E(SH, """- **Housekeeping.** Git now ignores the `*_checkpoint.jsonl` run checkpoints (`.gitignore`).""",
  f"""- **The spectral-action audit (30 Oct; corrections applied 30–31 Oct, the author's "record and correct").** The
  author asked for an audit of everything that uses the spectral action ("it's possible we made a mistake
  somewhere"). Six independent auditors re-derived their parts with their own scripts and controls, and two
  verifiers tried to refute every finding (`{AUD}`).
  - **No error changes a conclusion, a verdict or a grade.** Schur convexity and `thm:lock` were re-derived two ways,
    with no counterexample in 1,200 comparisons. The finite triple, the a₄ traces, C = 12 and the boundary relations
    match CCM and CCvS. The RG engines match an independent three-loop benchmark. The Lorentzian repair leaves what
    the spectral action sees unchanged, and the one-loop vacuum tests use the spectral kinetic coefficient 2c₄.
  - **Seven local errors.**
    - `pt_engine.py` reads the couplings at the fixed scale 172.57 GeV, not at μ = M_t: Test A gives 181.3 GeV (was
      181.7), C.1 176.7 (176.9), the finite-Higgs hybrid about 185.6 (186.2), LR.3 about 181.8 and J.4 about 181.7.
      Test M, T4 and Q are self-consistent and unaffected; every verdict stands.
    - Reading A's "strictly decreasing" proposition lacks "for a positive cutoff, below the cutoff".
    - The 28 Sep declared-input file's Σ(M_N/M_WR)² is 8 in the spectral single-carrier normalisation, not 16.
    - Three frozen phase I–II papers: A2 (a factor 2 in Newton's constant; m_A = 1.14 × 10¹⁸ GeV), H (mixed
      normalisations; n = 0.524) and D (the F₂ moment, and truncation-minimum verdicts). Each conclusion survives.
  - **Scope and conventions.** The lock, and Schur convexity read on the Majorana block, hold with the bidoublet off
    (φ = 0); with it on, a positive cutoff can prefer rank one by an amount ∝ (|φ|/m_R)², negligible at the physical
    hierarchy. The shape masses quoted as "canonically normalised" are in the units of K = ½Tr(D_μD)²: divide by 2c₄.
  - **Applied** (the note's §4), and checked by two referees whose fixes are in: the restatement and its submission
    copy; the three split papers (`SPLIT.md` §13, rebuilt and refrozen); this file, PAPERS.md, the packs and the two
    READMEs; errata appended to eleven frozen RESULTS and dated files; 26 dated notes in 17 note files. Reading A
    stays unchanged, as the archive plan keeps it, and so do the hash-pinned frozen papers, Test S's pinned Hessian
    file and the two DIP protocol drafts; their errata are the note's §7 and the DIP erratum.
- **Housekeeping.** Git now ignores the `*_checkpoint.jsonl` run checkpoints (`.gitignore`).""")
# Inside the block "The record to 27 September": each edit carries "30 Oct audit" (R13).
E(SH, """y_M² = 8g², y² = g²/2, and at the cutoff η = −4α.""",
  """y_M² = 8g², y² = g²/2 (three-family values, one dominant family; 30 Oct audit), and at the cutoff η = −4α.""")
E(SH, """just as it disfavours the Majorana shape for every ghost-free cutoff""",
  """just as it disfavours the Majorana shape for every ghost-free admissible cutoff at φ = 0""")
E(SH, """constant finite fields, one Dirac-type sector, the gauge form factor at""",
  """constant finite fields with the bidoublet off (φ = 0), one family (30 Oct audit), one Dirac-type sector, the gauge
  form factor at""")
E(SH, """for every cutoff function F, the energy of rank one minus that of any""",
  """for every admissible cutoff function F (f in the papers; 30 Oct audit), the energy of rank one minus that of any""")
E(SH, """  - An independent spot-check found no counterexample: 16 of 40 random
    sign-changing cutoffs prefer rank one, and all 16 have π < 0 in that""",
  """  - An independent spot-check found no counterexample: 16 of 40 random
    cutoffs prefer rank one (34 of the 40 change sign, the 16 among them; 30 Oct audit), and all 16 have π < 0 in that""")
E(SH, """    - The shape mass is m² = −2c₂ + 4c₄(m(e_R)² + m(u_R)²). It is""",
  """    - The shape mass is m² = −2c₂ + 4c₄(m(e_R)² + m(u_R)²), in the units of K (physical m² = value/2c₄; 30 Oct
      audit). It is""")
E(SH, """the best top mass is 186.2 GeV, against""",
  """the best top mass is about 185.6 GeV (186.2 with the engine's fixed-scale read-out; 30 Oct audit), against""")
E(SH, """Fitting M_h predicts M_t = 181.7 ± 0.6 GeV; the cause is the""",
  """Fitting M_h predicts M_t = 181.3 ± 0.6 GeV (181.7 with the fixed-scale read-out; 30 Oct audit); the cause is the""")
E(SH, """C (Planck-scale vanishing quartics): M_t = 176.9 GeV, excluded;""",
  """C (Planck-scale vanishing quartics): M_t = 176.7 GeV (176.9 before the 30 Oct audit), excluded;""")
E(SH, """M_t and M_h (A 181.7, C.1 176.9, Q 179.4 GeV);""",
  """M_t and M_h (A 181.3, C.1 176.7, Q 179.4 GeV; A and C.1 corrected by the 30 Oct audit);""")
E(SH, """Majorana-shape tachyons at −2c₂. So D5 cannot be a mere choice of""",
  """Majorana-shape tachyons at −2c₂ (K-units; 30 Oct audit). So D5 cannot be a mere choice of""")
E(SH, """    Schur-convex functional cannot supply the sign without a gauge ghost.""",
  """    Schur-convex functional cannot supply the sign without a gauge ghost (in the lock's setting: flat space,
    constant fields, φ = 0; 30 Oct audit).""")
# Outside that block, in living sections.
E(SH, """The 25 Sep class-weighted lock (an argument, topology review §2) covers every flat connection.""",
  """The 25 Sep class-weighted lock (an argument, topology review §2) covers every flat connection, for completely
    monotone cutoffs.""")
E(SH, """SADDLE at the physical hierarchy (six shape tachyons at −2c₂);""",
  """SADDLE at the physical hierarchy (six shape tachyons at −2c₂ in the units of K, −2M_R² physically);""")

PP = 'archive/record/PAPERS.md'
E(PP, """the integrated manuscript is unchanged) |""",
  f"""the integrated manuscript is unchanged; its 30 Oct erratum is §7.1 of `{AUD}`) |""")
E(PP, """| 29 | yes (24 Oct) | 22–24 Oct: Reading A's Secs 1–6""",
  """| 29 | yes (31 Oct) | 30–31 Oct: the spectral-action audit's correction (`SPLIT.md` §13). 22–24 Oct: Reading A's Secs 1–6""")
E(PP, """| 21 | yes (24 Oct) | 22–24 Oct: Reading A's Secs 3.7–3.9""",
  """| 22 | yes (31 Oct) | 30–31 Oct: the spectral-action audit's corrections (`SPLIT.md` §13). 22–24 Oct: Reading A's Secs 3.7–3.9""")
E(PP, """| 39 | yes (24 Oct) | 22–24 Oct: the rest of Reading A""",
  """| 39 | yes (31 Oct) | 30–31 Oct: the spectral-action audit's corrections (`SPLIT.md` §13). 22–24 Oct: the rest of Reading A""")
E(PP, """| `restatement_paper/restatement.tex` | 41 | yes (16 Oct) |""",
  """| `restatement_paper/restatement.tex` | 42 | yes (31 Oct) |""")
E(PP, """; committed 95becf1); `restatement.tex` is unchanged |""",
  f"""; committed 95becf1); `restatement.tex` was not changed by it. 30–31 Oct: the spectral-action audit's corrections, in both copies (top masses 181.3, 176.7 and about 185.6 GeV; scope and convention lines; `{AUD}` §4) |""")
for key, src in (('D', 'y14_dynamical_spectral_action'), ('H', 'y14_h15_threshold_note'), ('A2', 'y14_activation_f2_note')):
    E(PP, f"""| FROZEN | `spectral_algebra_paper/{src}.tex` |""",
      f"""| FROZEN (erratum of 30 Oct: §7.3 of `{AUD}`) | `spectral_algebra_paper/{src}.tex` |""")
E(PP, """vacuum is a saddle with six shape tachyons at −2c₂, CCvS's point is exactly marginal, and""",
  """vacuum is a saddle with six shape tachyons at −2c₂ (K-units; −2M_R² physically), CCvS's point is exactly marginal, and""")
E(PP, """wall (Schur convexity, the lock theorem and its extension to curved and""",
  """wall (Schur convexity, the lock theorem and, for completely monotone cutoffs, its extension to curved and""")
E(PP, """constrained spectral model predicts M_t = 181.7 GeV once M_h is fitted, and""",
  """constrained spectral model predicts M_t = 181.3 GeV once M_h is fitted, and""")
E(PP, """Planck-scale quartics give 176.9 GeV. Both are excluded.""",
  """Planck-scale quartics give 176.7 GeV (both with the couplings read at μ = M_t; 30 Oct audit). Both are excluded.""")

CS = 'archive/record/context/spectral_route.md'
E(CS, """B closed (the lock on curved and compact backgrounds, right-handed-trivial gauge backgrounds only)""",
  """B closed (the lock on curved and compact backgrounds for completely monotone cutoffs, right-handed-trivial gauge backgrounds only)""")
E(CS, """six Majorana-shape tachyons at −2c₂(1 − O(ε²));""",
  """six Majorana-shape tachyons at −2c₂(1 − O(ε²)) in the units of K (−2M_R² physically);""")
E(CS, """best M_t 186.2 GeV (K_L = 0 limit), bound 1.09 GeV;""",
  """best M_t about 185.6 GeV with the couplings read at μ = M_t (186.2 as run; K_L = 0 limit), bound 1.09 GeV;""")
E(CS, """

## 22–23 Sep working reports (the referees' reports are the checked versions)""",
  f"""

## 30 Oct: the spectral-action audit (corrections applied 30–31 Oct)
- `{AUD}` — every use of the spectral action audited by six independent auditors and two verifiers: no conclusion, verdict or grade changes. Seven local errors: the top-mass read-out (couplings at a fixed scale; Test A 181.3 GeV, C.1 176.7, the hybrid about 185.6), Reading A's "strictly decreasing" wording, DIP's Σ(M_N/M_WR)² = 8 in the single-carrier normalisation (not 16), and three frozen phase I–II papers (A2, H, D). The lock and the Majorana reading of Schur convexity are φ = 0 results; the "canonical" shape masses are in K-units (divide by 2c₄). Corrections applied and refereed (§4); errata for Reading A, the pinned Hessian RESULTS file and the frozen papers in §7

## 22–23 Sep working reports (the referees' reports are the checked versions)""")

CU = 'archive/record/context/current_state.md'
E(CU, """

## Where the papers are""",
  f"""
- `{AUD}` — 30 Oct: an audit of every use of the spectral action ("it's possible we made a mistake somewhere") found no error that changes a conclusion, verdict or grade. It corrected the top masses (Test A 181.3 GeV, not 181.7) and stated the lock's φ = 0 scope and the K-unit masses; it gave dated errata for three frozen phase I–II papers, which stay unchanged. The corrections were applied and refereed on 30–31 Oct

## Where the papers are""")

SR = 'archive/record/spectral_route_README.md'
E(SR, """one Schur-convexity wall, and the lock theorem shows that, in flat space
  with constant fields, a spectral action can prefer the SM vacuum only with""",
  """one Schur-convexity wall, and the lock theorem shows that, in flat space
  with constant fields and the bidoublet off, a spectral action with an
  admissible cutoff can prefer the SM vacuum only with""")

RR = 'archive/papers/restatement_paper/README.md'
E(RR, """  - The extensions to curved, compact and flat gauge backgrounds and to Lorentzian signature are stated
    in Remark 7.6 and proved in the full draft.""",
  """  - The extensions to curved, compact and flat gauge backgrounds and to Lorentzian signature are stated
    in Remark 7.6 and proved in the full draft: curved and compact backgrounds for completely monotone
    cutoffs (a scan for other admissible ones), flat gauge backgrounds class by class for completely
    monotone cutoffs, and Lorentzian signature for the one-sided cutoff class whose profile vanishes to
    second order.""")


def main():
    check = '--check' in sys.argv
    texts, crlf, bad = {}, {}, []
    for name, old, new in EDITS:
        if name not in texts:
            raw = (ROOT / name).read_bytes()
            crlf[name] = b'\r\n' in raw
            texts[name] = raw.decode('utf-8')
        if crlf[name]:
            old = old.replace('\r\n', '\n').replace('\n', '\r\n')
            new = new.replace('\r\n', '\n').replace('\n', '\r\n')
        n = texts[name].count(old)
        print(f'{name:36s} count={n}  {ascii(old[:60])}')
        if n != 1:
            bad.append((name, ascii(old[:60]), n))
            continue
        texts[name] = texts[name].replace(old, new)
    if bad:
        print('FAILED:', bad)
        sys.exit(1)
    if not check:
        for name, t in texts.items():
            (ROOT / name).write_bytes(t.encode('utf-8'))
        print('applied', len(EDITS), 'edits in', len(texts), 'files')


if __name__ == '__main__':
    main()
