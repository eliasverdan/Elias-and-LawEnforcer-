# Manuscript update: the independent-audit revision (22 September 2026)

`paper_reading_A/` now incorporates the independent audit of 2026-09-22 and
the two notes of 21 September that the previous revision left out. The draft
goes from 53 to **60 pages**, dated "22 September 2026 (independent-audit
revision)". No new computation was run: this integration reports the results
already frozen in the RESULTS notes, and the QA is in
`scripts/audit_integration_delivery.py` (8/8 checks) with the record in
`results/audit_integration_manifest.json`. The pre-edit sources are in
`results/audit_integration_before/`.

## What changed, against the audit's change list

`AUDIT_2026-09-22_independent.md` §4 proposed five changes. All five are
applied, with one departure noted below.

**Item 1 — the tree-vacuum verdicts.** The claim that the strict trace
potential "selects the wrong vacuum" is withdrawn in more places than the
change list named: the abstract (`main.tex`), the introduction's summary and
its input inventory (`sec1_intro.tex`), `sec3b_correlated.tex`,
`sec8_status.tex`, the two passages in `sec7_spectral.tex` that cited the old
proposition as an obstruction, the certificate register (`appA_numerics.tex`)
and the corresponding statement for the fundamental-scalar potential in
`sec9_dynamics.tex`. A reviewer found five of these after the first pass, so
the QA check for them tests literal strings and is not a substitute for
reading. In its place, a new
`Proposition (The exact homogeneous action has no stationary point)` in
`sec3b_correlated.tex` states Stage A: the exact flat homogeneous density is
non-increasing along every ray, the a₂/a₄ truncation is its second-order
Taylor polynomial, and the truncation's stationary points sit at
D_F² ≈ (f₂/f₀)Λ², at the cutoff. The old vacuum proposition keeps its algebra
and is retitled *Stationary points of the truncated trace potential*. The
tree level now decides nothing in either direction — for this seed, the
general seed or the twist.

**Item 2 — the boundary relations.** A new subsection
`\label{sec:rg}`, *Spectral boundary data and the renormalisation-group
question*, states g₄ = g_L = g_R, g² = π²/(2f₀) with C = 12 for three
families, λ = 8g²ρ, the Majorana loop weight 64g⁴ρ and ρ = b/a² ∈ [1/3, 1],
with the shape decomposition α z⁴ + η z²d + κ d² and η(Λ) = −4α(Λ).

**Item 3 — the twist.** There was no twist section, so one was written:
`\label{sec:twist}`, *Twisted extensions and the reality sector*. It states
P1 as confirmed within the Hermitian slice, cites the survey's statement that
the twisted bosonic action is unsettled (new bibliography entry
`TwistSurvey`, arXiv:2301.08346), and reports Stage G: the Krein sector is
realised and kinetically healthy, and shares η/α = −4, with the single-trace
reason.

**Item 4 — the quantum narrative.** The "closure failure" passage in
`sec3b_correlated.tex` (subsection `sec:correlated-quantum`) now reads as the
one-loop generation of the restricted shape invariants with computed signs.
**Departure:** the item also asks to record the leading-log result from
`CANDIDATES_2026-09-22.md`. Stages D and F withdrew that inference later the
same day, so the manuscript records the stage D–H outcome instead, as
`SUMMARY_2026-09-22_return.md` directs.

**Item 5 — the quantum field space.** `sec3b_correlated.tex` now says
explicitly that the composite image is a tree-level statement, that the
constraint H = H(X) is not protected by any symmetry exhibited here, and that
the field space for loops is therefore the linear symmetric field unless such
a protection is supplied.

## What was integrated beyond the change list

- **The general seed** (`VACUUM_PRIORITIES_2026-09-21.md`): the 40-coordinate
  image, with the 20 coordinates as its equal-Yukawa degeneration. The
  family-independent obstruction of that note is not restated as a
  proposition; what the manuscript keeps is its surviving content, the
  single-trace quartic's preference for spread condensates, which
  `sec3b_correlated.tex` records as an alignment statement and
  Section `sec:rg` then examines as boundary data.
- **The renormalisation-group answer** (stages C–F) in `sec:rg`: the one-loop
  shape coefficients and their sign; the coupled flow on the linear field
  (η/α from −4.000 to −4.542, unbounded along a rank-eight maximally spread
  decuplet direction at g₀²t = −0.61); the cone with its covariant Hessian
  (B_η + 4B_α = −908 against +3204, flip and loss of boundedness coincident);
  and the improved cone flow (no crossing at any scale, ratio 0.250 → 0.32
  where a crossing needs 1, far more stable than the linear field). The
  stated limits: one loop, leading logarithm, frozen bidoublet, one Yukawa
  family, low-order Galerkin projection; the absence of a crossing is the
  truncation-independent part.
- **The fibre-curvature test** (stage H) as a new subsection `\label{sec:a6}`:
  C_R = −(27/16)·1, so the only candidate a₆ coupling is shape-blind, with
  the Lorentz-holonomy reason, the (ℓ_FΛ)^−6 caveat on higher terms, and the
  connection to the charged-graviton obstruction.
- **Two appendix certificate entries**, A.23 (general seed and twisted
  extension) and A.24 (audit stages A–H), with scripts, checks, numbers and
  the declared deviations, including the replacement of the frozen
  collocation scheme by a Galerkin projection.
- **The status section** now separates the geometric content from the
  dynamical claims, and its "what a complete account requires" list gains the
  author decision the audit leaves open: the high-scale vacuum as an input, or
  a declared functional outside the spectral action principle (multi-trace, or
  a Wilson-line Higgs rebuild). The manuscript does not choose between them.

## What was deliberately not done

- No new computation, and no re-run of any script: the QA script only reads.
- No claim is promoted to the canonical programme; the work stays
  non-canonical.
- The items the audit left unreviewed are not presented as settled: the twist
  symbol argument, the 80-field theorem and its numbers, the fermionic
  prescription and Wick/Krein consistency, and the L0 re-derivation.
- The earlier delivery manifests keep their absolute paths; only the new
  manifest uses workplan-relative paths.

## Erratum (30 October 2026, spectral-action audit; not part of the original record)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (finding F-1), confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **"Strictly decreasing" (F-1).** The proposition added on 22 Sep, "The exact homogeneous action has no stationary
  point" (l.27), holds for a positive cutoff, below the cutoff: its density is strictly decreasing while some nonzero
  eigenvalue of t²D_F²/Λ² lies below the upper end of f's support. Reading A keeps the unqualified wording (the audit
  note's §7.1 gives its erratum); the restatement's `prop:notree` and the lock paper's Prop. 3.3 carry the
  qualifiers.
