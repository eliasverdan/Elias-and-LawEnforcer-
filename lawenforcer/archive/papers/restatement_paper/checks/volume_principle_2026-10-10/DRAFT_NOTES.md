# Draft: the volume principle (10 October 2026)

*Status: superseded the same day, then applied. The proposition went into `restatement.tex` as the second
characterisation of the gauge-metric addition (`../gauge_metric_2026-10-10/`, block `sec2_volume_block.tex`; check
A27). The "Edits to apply" below are historical; the applied edits are listed in `../gauge_metric_2026-10-10/DRAFT_NOTES.md`.
Written at the author's request: "draft the volume principle proposition". The source of the idea is
`spectral_route_2026-09/notes/cosmology_2026-10-10/BRAINSTORM.md` §10.*

## Files

| file | purpose |
|---|---|
| `prop_volume.tex` | Proposition `prop:volume` (parts i–v), its proof, and Remark `rem:volume`; to be inserted in §2 |
| `volume_principle_checks.py` | check (A27): 21 exact (sympy) or rank checks of every claim in the proposition |
| `volume_principle_checks_run1_output.txt` | run-1 log, 21/21 PASS |
| `compile_test.tex` | standalone wrapper: the restatement's preamble with stub labels, inputs the block; compiles it |

## Edits to apply (only after the author approves)

1. **§2, after Remark `rem:lambda`** (currently ends at l.375 of `restatement.tex`): insert `prop_volume.tex`, without
   its three comment lines.
2. **§3, the polarisation paragraph** (l.411–413). Replace

   `(Proposition~\ref{prop:inertia}; at \(\lambda=-1/2\) this is the observer's Euclideanisation \cite[Prop.~2.1]{ReadingA}).`

   with

   `(Proposition~\ref{prop:inertia}; at \(\lambda=-1/2\) this is the observer's Euclideanisation \cite[Prop.~2.1]{ReadingA}, and by Proposition~\ref{prop:volume}(v) its involution is \(\tau_uT_g\)).`
3. **Conventions** (l.290): `(A1)--(A26)` becomes `(A1)--(A27)`.
4. **Appendix `app:sources`**: add after the A26 row

   `A27 & The volume element (Proposition~\ref{prop:volume}): second variation of \(|\det|^p\); gradient and stabilisers (\(36\), \(18\)); the gothic involution for \(n=2\)--\(7\); trace reversal in dimension \(n\); the observer polarisation (stabiliser \(21\)); the cosmological-term expansion: \texttt{restatement\_paper/checks/volume\_principle\_2026-10-10/volume\_principle\_checks.py}, 21 checks, output beside the script\\`
5. **Bibliography**: add

   `\bibitem{LL} L.~D.~Landau, E.~M.~Lifshitz, \emph{The Classical Theory of Fields}, 4th ed., Pergamon, Oxford, 1975.`

   Check the section that introduces \(\sqrt{-g}\,g^{ik}\) before adding a section number (§96 is a guess, not verified).
6. **Optional, §9 Kac–Moody paragraph** (l.1881–1883), after "induces the DeWitt metric \(G_{-1/2}\) on the metrics
   \cite{EHTW,EnglertHouart}": add ", the second variation of the volume element
   (Proposition~\ref{prop:volume})".
7. **Optional, Main result A or the introduction**: one sentence, for example "The value \(\lambda=-1/2\) and the
   involution behind the observer's polarisation both come from the volume element, the density of the cosmological
   term (Proposition~\ref{prop:volume})."

After applying:
- rebuild (`pdflatex` twice);
- rerun the QA scripts (`checks/restatement_delivery_2026-10-07_ke10.py` and its predecessors);
- add a delivery check for the new block, in the pattern of `ke10_paragraph_2026-10-07_apply.py` with a manifest;
- update `README.md`, PAPERS and START_HERE.

## Points for the author to decide or check

- **Strength of the claim.** The remark says the proposition *replaces* the value of Remark `rem:lambda` with a
  principle. It does not say it derives λ from the bundle. This follows Gate 588's rule (a numerical match does not
  delete an input). If the author prefers, the remark can be shortened to the derivations alone.
- **Novelty.** The identities are elementary.
  - The second variation of the volume is a textbook computation.
  - That the densitised inverse metric has the same determinant as \(g\) only in four dimensions is known from the
    Landau–Lifshitz formulation.
  - A 10 Oct web search found no statement of the combination: the fibre metric as the volume's Hessian, its gradient
    map as the involution, and the observer polarisation as τ∘T. A proper literature check is still advisable.
- **Unimodular sentence.** The last paragraph of the remark keeps the type statement and says explicitly that it does
  not exclude unimodular formulations. That follows the referee finding on the 10 Oct brainstorm.
- **Not included:** the lapse-reduction bridge to Giulini–Kiefer (brainstorm §2.3, B3). It is a separate item, and it
  would sit beside the record's Giulini–Kiefer bound in the monolith and paper 1, not in the restatement.
