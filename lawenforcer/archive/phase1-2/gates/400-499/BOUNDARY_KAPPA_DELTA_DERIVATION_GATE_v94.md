# Boundary derivation of the rank-one selector kappa_Delta (v94)

**Gate:** 413 — 2026-08-03
**Certificate:** `scripts/413_boundary_kappa_delta_accounting.py` (18/18; numpy only)
**Consumes:** Gates 308/320/323/324/330/332/334 (committed boundary arc),
sc.409–412 (dynamical spectral-action programme)
**Addresses:** the first continuation named in the sc.412 verdict — derive
the Gate-342 selector \(\kappa_\Delta q\) (\(\kappa_\Delta>0\)) from the
committed boundary sector, given that the bulk fluctuation calculus
generates it with the anti-selecting sign.

## Executive verdict

**\(\kappa_\Delta\) is not derived.**  The execution nevertheless produces
three sharp new results:

1. **Unification theorem (exact).**  The three committed wrong-sign
   objects are ONE object, with every normalization matching:
   the Gate-308/320 parent-potential rank-two preference
   (\(-2\mu^2\) vs \(-\mu^2/2\): factor 4), the sc.410 bulk
   crossed-composite quartic \((r^2-2q)^2\) (factor 4, structural), and
   Gate-324's bare purity-channel curvature \(-2\mu\kappa^2\).
   Dictionary: for \(X=(\mathrm{crossed}\ \Delta\Delta)^\dagger
   (\mathrm{crossed}\ \Delta\Delta)\),
   \[
   \operatorname{tr}X=r^2,\qquad
   \operatorname{tr}X^2=(r^2-2q)^2,\qquad
   Q(X)=(\operatorname{tr}X)^2-\operatorname{tr}X^2=4q(r^2-q),
   \]
   and \(P_0(X,0)=\tfrac12\operatorname{tr}X^2-\mu\operatorname{tr}X\) is
   \emph{exactly} the sc.410 spectral-action \(\Delta\)-potential.  The
   Gate-324 background \(w^4=\mu/\kappa^2\), the bare slope
   \(dP_0/dq=-2\mu\kappa^2\) (matched to 6 digits), the fluctuation
   dictionary \(q=\|A\|^2\), and the Cauchy–Binet identity
   \(q=\sum|p_{IJ}|^2\) (Gate 323's Plücker norm) are all reproduced.
   Consequence: what sc.410 added to the committed record is not a new
   defect but the **derivation** of the known defect from the
   fluctuation calculus — the anti-selection is the transferred quartic
   itself, seen on the honest crossed cone.

2. **The calculable one-loop shell is an error band, not a decision
   (new computation).**  The 4d one-loop contribution to the
   purity-channel slope at the conditional rank-one background,
   per species and per scale (in units of the threshold
   \(2\mu\kappa^2\)):

   | Q | scalars | vectors | fermions | total |
   |---|---|---|---|---|
   | 0.3 m_V | −0.149 | −0.035 | +0.009 | **−0.176** |
   | 1.0 m_V | +0.006 | +0.006 | −0.018 | **−0.006** |
   | 3.0 m_V | +0.147 | +0.044 | −0.043 | **+0.148** |

   The shell contribution is subthreshold and flips sign with the
   scale (band \(\pm0.18\); the dominant scalar channel sits at a
   tachyonic background and is scheme-limited, flagged).  The
   **total** (tree + loop) slope stays negative at every scale (worst
   \(-0.72\)): the anti-selection stands at one loop.  Gate-324's
   schematic sign audit is hereby replaced, for the 4d part, by
   numbers: the mediator requirement \(c_6>\mu\kappa^2/75\) carries a
   \(\pm18\%\) loop band and the decision object remains the
   microscopic \(\Pi_6\).  (The pre-registered expectation that the
   shell would uniformly deepen the deficit was wrong and is corrected
   in the certificate: B2b.)

3. **The orientation-bit escape is quantified and fails in the 4d
   shell.**  Gate-324 §3 left one sign escape: a nontrivial
   determinant-line orientation flipping the charged APS factor
   \(\omega+\bar\omega=-1\to+1\) would reverse the fermion-determinant
   sign in the six-channel.  The certificate computes the most that
   flip could supply from the calculable fermion shell:
   \(\le0.043\) of the required threshold (max over scales).  The
   single-bit escape is therefore **quantitatively insufficient at the
   4d level**; it survives only as a possible microscopic boundary/ALE
   contribution (the Gate-327/328 unpaired-determinant home), whose
   magnitude is not fixed by this computation.

## Committed-route ledger (restated, machine-checked where cheap)

- bare matching: \(\Pi_S=\Pi_6=0\), \(a=c=G_4=0\) (Gates 320/324) — both
  channels fail;
- \(\omega+\bar\omega=-1\) verified; Schur: the invariant sesquilinear
  form on the \(\mathbf6\) of \(SU(4)\) is unique (1-dimensional) — one
  tensor cannot supply two independent channel normalizations
  (the Gate-330/332 proportionality obstruction);
- Gate-334 mediator thresholds re-derived exactly:
  \(c_S>2\mu/9\) (rank-18 \(P_z\)), \(c_6>\mu\kappa^2/75\)
  (rank-300 \(P_{ss}\));
- Gate-320 global theorem regression: at \((a,c)=(2.5\mu,0.8)\) the
  global minimum over the psd cone is \(-\mu^2/2\) on the rank-one ray.

## Standing after this gate

\[
\boxed{\ \kappa_\Delta\ \text{remains an EFT input.}\ }
\]

The derivation problem is now fully quantified: any completion must
supply \(\Pi_6>2\mu\kappa^2\) (\(c>1/2\)) against a floor that is one
unified, thrice-derived object; the calculable 4d shell moves the
requirement by at most \(\pm18\%\); and the only surviving routes are
(i) the Gate-334 two-mediator plane with supercritical new data, or
(ii) a microscopic boundary/ALE shell term in the
orientation/wall-crossing channel — the one named escape, now with a
quantitative bar the 4d part cannot reach.  A future gate on (ii) should
decide whether the charged determinant-line orientation bit is fixed by
the committed (S)-principle (the sc.244/245 precedent fixed exactly one
such bit in the wall sector); if it is, and it fixes the canonical sign,
the escape closes and the mediator plane is the unique survivor.

**ADDENDUM (same day, Gate 414 —
`S_PRINCIPLE_ORIENTATION_BIT_GATE_v94.md`, sc.414 15/15):** the named
gate was executed and the question DISSOLVES: there is no charged
orientation bit (J-conjugate pairing makes the charged determinant line
canonically oriented; the only possible Pfaffian bit is neutral/global
and drops from every self-energy — it is the sc.244/245 (S)-bit).  The
orientation escape is closed structurally, not just quantitatively;
the Gate-334 mediator plane is the unique surviving route, and bosonic
exchange has the right sign automatically (Gate 336).
