# The mediator existence gate: one invariant scalar, one threshold (v94)

**Gate:** 415 — 2026-08-03
**Certificate:** `scripts/415_mediator_existence_single_scalar.py` (19/19; numpy only)
**Consumes:** Gates 413/414 (kappa_Delta floor + sign closure), Gates
320/324/329/330/332/334/335/336/337 (committed boundary-mediator arc)
**Question:** after the sign side of the rank-one selector was settled
(kappa_Delta > 0 ⟺ supercritical bosonic exchange in the exterior-square
channel), does such an exchange exist in the committed record — and if
not, what is the smallest completion that supplies it?

## Executive verdict

**Existence is not derived from the bare committed data — the Gate-336
no-go stands, now quantified against the correct critical.  But the
geometry of the remaining question is now fully derived, and it is
smaller than the committed record assumed:**

1. **Single-channel restructuring (T1).**  With the sign settled
   (sc.414) and the floor quantified (sc.413), a positive **rank-one**
   exchange with nonzero exterior-square component already supplies
   \(\Pi_6>0\).  The committed two-channel/nonproportionality
   obstructions (Gates 330/332/335–337 killed *pairs* of independent
   tensors) do not obstruct this weaker question.
2. **Weyl forcing of the orientation (T2).**  The committed scalar wall
   commutant (Gate 330) forces every canonical exchange tensor onto
   \(T=c\,\mathbf 1_{318}=c(P_z+P_{ss})\) — the projectors are
   complementary (\(18+300=318\)).  Channel yields are committed-fixed,
   \((C_S,C_6)=(9c,150c)\), exterior-square fraction \(300/318=50/53\):
   **no canonical exchange can miss the \(\kappa_\Delta\) channel.**
   The orientation half of the existence question closes positively.
3. **One scalar repairs the entire parent vacuum (T3).**  A single
   Weyl-invariant boundary scalar coupled to the moment-map square (the
   Gate-329 canonical reflection-covariant form) with strength
   \[
   c>\max\!\bigl(2\mu/9,\ \mu\kappa^2/75\bigr)
   \qquad(\text{S-channel binds iff }\kappa^2<150/9)
   \]
   passes **both** Gate-320 inequalities at once: at \(c=1.2c_*\) the
   global cone minimum is \(-\mu^2/2\) on the rank-one/SM ray (verified),
   and below threshold the exact S-channel curvature \(a-2\mu<0\)
   reproduces the Gate-320 necessity.  The Gate-334 two-mediator plane
   is therefore **vacuum-overcomplete**: its second mediator is
   flavour-motivated (noncommuting species Grams), not vacuum-motivated.
   The Schur stability window is nonempty.
4. **Criticality ledger (T4).**  The Gate-335 diagonal criticals are
   recovered (\(8\pi^2/9\), \(4\pi^2/75\)); the Weyl-permitted
   (invariant) channel has critical coupling
   \[
   g_{\rm inv}=16\pi^2/159=0.9932
   \]
   (the Gate-332 normalization \(159=318/2\) reappears), a factor
   \(300/159=1.887\) above the free-direction minimum: the committed
   symmetry *raises* the composite-formation bar.  The bare kernel is
   zero — subcritical by the full gap: **no composite mediator exists in
   the bare theory.**  The unique canonical candidate is the Gate-337
   collective mode: Weyl-forced onto the invariant direction, exchange
   strength \(g_{\rm coll}=24c_\ell^2/M^4\), supercritical iff
   \[
   \boxed{\ c_\ell^2/M^4>2\pi^2/477=0.0414\ }
   \]
   — one inequality in the one remaining polarization datum (the
   FI-ray/framed-node selector of Gate 337).

## The two supercriticality forks of the programme

| channel | object | threshold | bare value |
|---|---|---|---|
| fermionic (Majorana activation) | \(G_4\Lambda^2\) | \(4\pi^2\cdot167/39=169.0486\) | 0 (sc.310/402) |
| bosonic (selector + S-mass) | \(g_Q\) | \(16\pi^2/159=0.9932\) | 0 (Gate 336) |

Both remaining activation objects are now single-scalar supercriticality
statements with committed thresholds and vanishing bare values.

## Resting state of the kappa_Delta arc (sc.413 → 414 → 415)

Sign settled (no fermionic route; orientation bit dissolved), channel
orientation derived (Weyl-forced, fraction 50/53), both-channel repair
by one field proved, magnitude reduced to one named positive number
against one committed threshold.  The selector is supplied by the
FI-ray/framed-node polarization datum if it exists — the sharpest
remaining target in the boundary sector — and is otherwise a declared
boundary datum of the theory.  Either way, the vacuum-selection input
ledger of the dynamical programme (sc.409–412) is now minimal in a
provable sense at every entry.

**ADDENDUM (same day, Gate 416 —
`FI_RAY_POLARIZATION_DATUM_GATE_v94.md`, sc.416 13/13):** the residual
datum is re-identified.  The FI-ray/framed-node selector DISSOLVES (its
only consumer was the obsolete rank-two demand; in the unique
class-uniform quartic lift class the exchange is exactly
\(\varepsilon\)-free, Weyl-flip invariant, and ray-independent for
covariant lifts — the committed wall point \(\zeta=0\) is regular).
The true residual is ONE dimensionless ratio
\(\hat\gamma=\hat a^2/\hat M^4\) of the absent non-mm quartic lift
functional, threshold \(\hat\gamma>2\pi^2/477\); mixed dilation classes
are wall-suppressed (\(\gamma\sim\varepsilon^2\)), a new derived
constraint on any future lift.

## Scope and honesty

- No new physics is claimed: every positive statement is a consequence
  of committed facts (rank data, wall commutant, susceptibility
  normalization, threshold forms), assembled under the 413/414
  restructuring; the certificate verifies each step exactly.
- The Gate-337 candidate remains conditional on its polarization datum;
  this gate neither supplies nor bounds that datum.
- \(\kappa^2<150/9\) (S-channel binding) is stated as a condition, not
  asserted for the committed \(\kappa\); both branches are covered by
  the threshold formula.
