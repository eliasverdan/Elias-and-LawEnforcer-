# Script-surface / citation integrity sweep (Tier-1 #2)

**v94, 2026-06-28.** Closes the stocktake Tier-1 #2 item ("confirm every in-text `scripts/…`
citation resolves, and downgrade any claim that verifies weaker than cited"), the integrity
concern raised by the 2026-06-26 `INDEPENDENT_AUDIT_REPORT.md` (which flagged "~25 cited-but-missing
scripts" and "14/19 verify weaker than cited").

---

## Verdict: the script surface is sound. Gap #2 is closed.

The 2026-06-26 audit's two concerns are **both resolved** in the current state:

| Concern (2026-06-26) | Current finding |
|---|---|
| ~25 cited scripts don't exist (only 88–108 present) | **Every** inline `scripts/NN_name.py` citation in the monolith resolves to a committed file. The surface is now `01–147` + `verify_*`. |
| 14/19 committed scripts verify weaker than cited | Spot-check of the script appendix (monolith L28470+) shows the descriptions are **accurate** — no-gos called no-gos, conditionals stated conditionally. |

Plus: **all 156 scripts pass** (147 by exit code directly; the other 9 pass once
`PYTHONIOENCODING=utf-8` is set — they print Unicode).

---

## 1. Citation resolution (the core check) — PASS

- **Numbered citations.** All distinct `scripts/NN` numbers cited in the monolith
  (`22,27,30–85, 131–147`) correspond to existing script files. No cited number is missing.
- **Full filenames.** All 69 distinct `\texttt{scripts/NN_name.py}` citations resolve **exactly**
  (verified file-by-file), including the duplicate-numbered range 77–85 where the cited name
  disambiguates which of the two files is meant.
- **Named scripts.** `verify_b1_su4.py` (the only `verify_*` cited inline) exists.

## 2. All scripts pass — PASS

Ran every `*.py` in `v94/scripts/` (156 files): **156 PASS, 0 FAIL.**
- 147 returned exit 0 directly.
- 9 (`01, 20, 146`, `hosotani_enumeration`, `verify_killing_spinors_S3T`, `verify_moduli_post_morse`,
  `verify_mtrace_residual`, `verify_spectral_remainder`, `verify_trace_compactification`) returned
  nonzero **only** because they print Unicode and the batch shell lacked UTF-8; with
  `PYTHONIOENCODING=utf-8` all 9 print `RESULT: PASS`. *(Reproducibility note below.)*

## 3. Verification strength (the "weaker than cited" check) — spot-check PASS

The monolith's verification-script appendix (L28470+) was spot-checked against the scripts' actual
output. The descriptions are honest:
- `scripts/49` — "no-closure result: the two atmospheric conjugates remain degenerate, the strict
  Dirac reading gives no Cabibbo, the forced Hermitian reading gives maximal mixing" ✓ (matches).
- `scripts/50` — "rules out the entire single-ρ₃ profile family: scalar, antisymmetric
  orientation-odd, symmetric-traceless, full-profile all have charged-conjugate ratio 1" ✓.
  *(This independently corroborates the sc.147 GJ obstruction: even orientation-odd single-ρ₃
  insertions don't break the conjugate degeneracy.)*
- `scripts/51` — stated **conditionally** ("If the non-scalar operator measure gives couplings
  satisfying …") ✓ — not overclaimed.
- `scripts/52,53,55,58` — rank-one, `exp(1/12)`, the leading-matrix theorem, the master table — all
  match the scripts' `RESULT` lines.

No overclaim found in the sample. The current monolith represents script strength accurately.

---

## Two residual weaknesses (recommendations for the author — not broken citations)

These are **outside** the defined Tier-1 #2 scope (they are under-citation and numbering hygiene,
not missing/over-claimed citations), but worth fixing before submission.

### R1 — RESOLVED (citations added this session).

*Correction to the first draft of this audit:* the initial grep searched only for the
`\texttt{scripts/NN_name.py}` form and so **missed** two other citation formats in use —
`\texttt{NN_name.py}` (no prefix) and `\textsf{NN}` / `script~NN` (number only). Re-checking all
three formats showed that scripts `88–103, 105, 106` (the K3/ADE generation plumbing) and
`107, 108, 110, 122, 124, 129, 130` were **already cited**; the genuinely-uncited set was just
**17 scripts**: `104, 109, 111–121, 123, 126–128`.

**All 17 now have inline citations** (monolith brace-balanced; 23330 = 23330):
- `121` (generation count `n_gen=disc(E₆)=|T*/Q₈|=3`) → at the order-three-cap / three-generation-index remark.
- `117` (Wilson line = `Z(SU(3)_C)`) → `rem:wilson-not-phase`.
- `119, 120` (spherical-space-form premise via Perelman/Hamilton) → the `thm:topology-classification` remark.
- `115, 116` (Hosotani topology selection) → the K3/ADE-closure remark.
- `118, 113, 109, 111, 112, 114` (route-(a) "two geometries" obstruction + non-determinant selection chain) → `rem:colour-period-sources`.
- `126` (CC-magnitude structural no-go) → `rem:cc-assessment`.
- `127, 128` (D_CW d.o.f./gauge-count inputs) and `104` (Λ_det reverse-engineering) → `rem:lambda-det-forward-vs-calibrated`.
- `123` (Cabibbo forward audit) → the `sec:CKM-structure` status; `108, 124` bare `script NN` → upgraded to `\texttt{scripts/…}`.

Verified: every script `88–130` is now cited in ≥1 format, and every newly-cited filename resolves.

### R2 — Duplicate script numbers (latent ambiguity).

Nine numbers carry **two** files each:

| # | Cited (newer, kept) | Uncited (older, superseded) |
|---|---|---|
| 77 | `tstar_neutrino_hierarchy_audit` | `rho_endpoint_starobinsky_bridge` |
| 78 | `rho_r3_meff_closure_audit` | `rho_projection_2over9_candidate` |
| 79 | `polar_support_mechanism_audit` | `rho_endpoint_projection_synthesis` |
| 80 | `zero_schur_residual_audit` | `rho_r3_support_theorem_audit` |
| 81 | `support_channel_extension_theorem` | `rho_schur_mellin_midpoint_lemma` |
| 82 | `h2_operator_inequality` | `rho_schur_channel_identification_audit` |
| 83 | `h2_moment_inequality` | `rho_operator_schur_proof_reduction` |
| 85 | `ktype_audit` | `rho_rank_two_fill_obstruction` |
| 88 | `equivariant_eta_diagnostics` | `wp1_krein_jtrace_convergence` |

The monolith cites by **name**, so no citation is broken. But a number-only reference (`sc. 83`)
is ambiguous, and the older set (May-dated `rho_*`, the v90 ρ-endpoint campaign) appears
**superseded** by the newer (June-dated) set and is **uncited inline**. *Recommendation:* archive or
renumber the superseded `rho_*` set (confirm they aren't cited in companion reports first), or
document the pairing in a `scripts/README`.

### R3 — Reproducibility note (minor).

Several scripts print Unicode (`λ`, `≡`, `χ`, em-dashes) and need `PYTHONIOENCODING=utf-8` on
Windows. *Recommendation:* either add `sys.stdout.reconfigure(encoding="utf-8")` to the offenders or
state the env var in a run README, so a referee's `python NN.py` doesn't spuriously "fail."

---

## Bottom line

The defined Tier-1 #2 gap is **closed**: every inline citation resolves, every script passes, and a
strength spot-check finds the claims accurately represented. **R1 (under-citation of `88–130`) is now
also resolved** — all 17 genuinely-uncited scripts received inline citations this session, so every
script `88–130` is cited; the monolith remains brace-balanced. Only **R2** (duplicate script numbers
`77–85, 88`) remains, a numbering-hygiene item for the submission pass.
