# Gate 632: the curved-fibre Lichnerowicz endomorphism (v94)

**Planned certificate:** `scripts/632_curved_fibre_lichnerowicz.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  All
other gates, the monolith and the contract are read-only inputs; in particular
this gate **edits no manuscript**, and any change to `prop:nu-mass` is an author
decision taken separately on this evidence.

**Disclosure: a hand scout preceded this registration** (gate-473 idiom).  The
construction of §3--§5 was run by hand before this note was written, so the
exits below are not blind.  What the certificate must still do honestly is
derive every anchor rather than import it, and report the residual in full.

## 1. Question

`FOUNDATION_CONTRACT_v94.md` row `F1-NOFLAT` records a discovered error: the
affine coordinate space `Sym^2T^*_pX` and the `q`-dependent homogeneous DeWitt
metric were conflated, so the fibre is **not** flat, and

> "the 'flat fibre' tree-mass argument is therefore unavailable ... Claims
> relying on `R_{ijkl}=0` for the physical fibre are suspended pending
> recomputation on the curved coset."

Monolith `prop:nu-mass` states the consequence: the former `m_\nu^2 = 0` does
not follow, and a replacement "requires the correctly specified Dirac operator
and **Lichnerowicz endomorphism on the curved homogeneous fibre**", concluding
"the selected physical computation is open; no canonical computation is
presently defined."

`FOUNDATION_RESET_GATE_v94.md` records the same: "the tree-mass section now
records the curved-fibre computation as **open**."

This gate performs the geometric half of that recomputation.

> On the curved coset, what is the Lichnerowicz curvature endomorphism, and
> what does it do to the former masslessness claim?

## 2. What this gate does and does not attempt

It computes the **geometric** term in the Lichnerowicz formula
`D^2 = \nabla^*\nabla + R/4` on the fibre.  It does **not** construct the
physical Dirac operator, choose a polarization or domain, supply the twisting
curvature of a coefficient bundle, or compute a four-dimensional mass.  Those
remain `S0-KREIN`, `E1-PHYS`/`AX-PHYS` and the propagation input, and the
certificate must name them as residual rather than absorb them.

## 3. Obligation 1 -- the symmetric pair, built not assumed

With `\eta = \mathrm{diag}(1,-1,-1,-1)` and the Cartan involution
`\theta(X) = -\eta X^{\mathsf T}\eta`, build

\[
 \mathfrak{gl}(4,\mathbb R) = \mathfrak h \oplus \mathfrak m,
 \qquad \mathfrak h = \mathfrak{o}(3,1), \qquad
 \mathfrak m = \{X : X^{\mathsf T} = \eta X\eta\}.
\]

Verify from the construction: `\dim\mathfrak m = 10`; `\theta = -1` on
`\mathfrak m`; `\theta = +1` on `\mathfrak h`; and `[\mathfrak m,\mathfrak m]
\subseteq \mathfrak h`, which is what makes the pair symmetric and licenses the
curvature formula of §5.

## 4. Obligation 2 -- the DeWitt family and its signature

On `\mathfrak m` take `G_\lambda(X,Y) = \operatorname{tr}(XY) + \lambda
\operatorname{tr}X\operatorname{tr}Y`.  Verify against contract row `F1-SIG`,
**deriving each inertia rather than quoting it**: signature `(6,4)` at
`\lambda=-1/2`; degenerate `(6,3,1)` at `\lambda=-1/4`; `(7,3)` for
`\lambda>-1/4`.

## 5. Obligation 3 -- curvature, and the two anchors

For a symmetric pair the curvature is `R(X,Y)Z = -[[X,Y],Z]`, metric-free as a
`(1,3)` tensor.  Compute `\operatorname{Ric}(Y,Z) = \operatorname{tr}(X\mapsto
R(X,Y)Z)` and `R_F = G^{-1}\!\cdot\!\operatorname{Ric}`.

Two anchors must be **reproduced, not imported**:

1. `R_F = -36`, and `\partial_\lambda R_F = 0` --- monolith
   `prop:fibre-R` and contract `F1-CURV`;
2. the Ricci tensor **annihilates the trace direction** --- `F1-CURV`.

Failure of either is `EXIT C`: it would mean this construction is not the one
the contract describes, and nothing downstream could be trusted.

## 6. Obligation 4 -- the Lichnerowicz endomorphism and the verdict

Report `R_F/4`.  State explicitly:

1. its value in the registered normalization;
2. that under `G\mapsto cG` it scales as `1/c`, so the **magnitude is
   normalization-dependent and the sign is not**;
3. the consequence for the former claim.  The Lichnerowicz vanishing theorem
   forbids harmonic spinors when `R>0`.  The certificate must report which side
   of that threshold the computed `R_F` falls on, and therefore whether the
   mechanism that would have delivered masslessness is present, absent, or
   reversed.

The certificate may **not** report a neutrino mass, and may not describe
`R_F/4` as one.

## 7. Obligation 5 -- the Einstein census

Solve `\operatorname{Ric} = cG_\lambda` for `(c,\lambda)` over the DeWitt
family and report every solution.  If the only solution sits at a `\lambda`
that `F1-SIG` marks degenerate, the certificate must say so plainly: the fibre
is then not Einstein at any nondegenerate member, including the selected one.

## 8. Obligation 6 -- the residual, named

List what still stands between this result and a physical mass: the
`S0-KREIN` polarization/domain obstruction, the twisting curvature of the
coefficient bundle absent from the untwisted formula, and the `AX-PHYS`
propagation input.  The certificate must state that this gate closes the
**geometric** half of `prop:nu-mass` only.

## 9. Registered exits

1. **EXIT A -- CURVED-FIBRE LICHNEROWICZ COMPUTED:** the pair, the signatures,
   both curvature anchors, the endomorphism and the Einstein census all pass.
2. **EXIT H -- HARD STOP:** a required object is not derivable.
3. **EXIT C -- ANCHOR FAILURE:** a signature, `R_F=-36`, `\lambda`-independence
   or the trace-direction property fails.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE.**

No exit edits the monolith, alters `prop:nu-mass`, computes a mass, or promotes
any predictions-ledger row.

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-16)

Two complete `--json` runs were byte-identical.  Final report:

```text
13/13 checks passed
EXIT A -- CURVED-FIBRE LICHNEROWICZ COMPUTED
R_F=-36   LICHNEROWICZ_R_OVER_4=-9   VANISHING_THEOREM_APPLIES=False
COMMON_ID=sc632-ba899a3ab25f52e876a0
PAYLOAD_SHA256=ba899a3ab25f52e876a01735e676df0d96dfa3e4f56107dc387e19c1086ba841
```

### 10.1 Disclosed correction

The first run returned `12/13` and `EXIT C`.  The failing row was the
trace-direction anchor, and the fault was mine: I supplied the test vector
`(1,1,1,1,0,\dots)` by hand.  In this basis `\mathfrak m = \{\eta S\}` the
identity element `X = I` corresponds to `S = \eta`, so the trace direction is
`(1,-1,-1,-1,0,\dots)`.  The certificate now **derives** it by expanding the
identity in the basis rather than accepting a typed guess, and the anchor holds
identically.  The mathematics was never in question; the check was.

### 10.2 The four anchors

Each is reproduced from the construction, none imported:

```text
dim m = 10, dim h = 6, theta = -1 on m, [m,m] in o(3,1)   symmetric pair
lam=-1/2 -> (6,4,0)   lam=-1/4 -> (6,3,1)   lam=0 -> (7,3,0)   contract F1-SIG
R_F = -36, lambda-independent                             prop:fibre-R, F1-CURV
Ric annihilates the trace direction (1,-1,-1,-1,0,...)    contract F1-CURV
```

The scalar curvature agreeing with the registered `-36` on the nose, from
`R(X,Y)Z = -[[X,Y],Z]` and the Cartan decomposition alone, is what licenses
everything below: the construction is demonstrably the one the contract
describes.

### 10.3 The result

\[
 \boxed{\;\frac{R_F}{4} \;=\; -9\;}
\]

in the registered normalization.  Under `G\mapsto cG` this scales as `1/c`, so
the **magnitude is normalization-dependent and the sign is not**.

**The verdict on `prop:nu-mass`.**  The Lichnerowicz vanishing theorem forbids
harmonic spinors only when `R>0`.  Here `R_F<0`, so it does not apply.  The
geometric term is nonzero **and negative** --- the wrong sign to protect
masslessness.  So the former `m_\nu^2=0` is not merely unproven on the curved
fibre: the curvature works against it, and no replacement mechanism exists at
this level.

**New structural fact.**  The Einstein condition `\operatorname{Ric}=cG_\lambda`
has exactly one solution over the whole DeWitt family, `(c,\lambda)=(-4,-1/4)`
--- and `\lambda=-1/4` is precisely the member `F1-SIG` marks **degenerate**
`(6,3,1)`.  The fibre is therefore Einstein at **no nondegenerate DeWitt
member**, including the selected `\lambda=-1/2`.  The Ricci spectrum there is
`(-4)^3, 0, 8^3, (-8)^3` --- indefinite, with the single null direction being
the trace.

### 10.4 What this closes, and what it does not

This closes the **geometric half** of `prop:nu-mass`.  That proposition said
"the selected physical computation is open; no canonical computation is
presently defined"; the curvature input to the Lichnerowicz endomorphism is now
defined and computed.

It does **not** produce a mass.  Three things stand between this and one, and
the certificate names all three:

1. `S0-KREIN` --- no invariant positive Hilbert majorant and no canonical
   Krein--Dirac realization; a polarization and domain must be chosen;
2. the **twisting curvature** of the coefficient bundle, absent from the
   untwisted formula used here;
3. `AX-PHYS` --- the physical propagation input.

No mass is computed, no Dirac operator constructed, no polarization chosen, and
**no manuscript edited**.  Whether `prop:nu-mass` should now be rewritten is an
author decision on this evidence.

## 11. Post-gate author action (2026-08-16)

The author decision was taken and the manuscript edited.  **The certificate
above remains read-only and unchanged**; this section records an action outside
it.  Backup: `sm_from_lorentzian_metrics_standalone_clean.tex.bak_20260816_pre_632`.

Four edits:

1. **`prop:nu-mass` rewritten** from "Status of the former tree-level $\nu$ mass
   claim" to "Curved-fibre Lichnerowicz endomorphism", now stating the Cartan
   decomposition, the computed `R_F/4 = -9` as
   `eq:nu-lichnerowicz`, the failure of the vanishing theorem for `R<0`, and
   the Einstein census.  A proof environment attributes the computation to Gate
   632 and records that the anchors are reproduced rather than imported.  The
   subsection title changes from "suspended" to "recomputed", and the closing
   paragraph now says flat-fibre protection is **withdrawn rather than merely
   suspended**, because the recomputation has been performed and returns none.

2. **A live staleness bug fixed.**  The "Term (b): fibre Dirac operator"
   passage still read *"the fibre is an open subset of `R^10` with constant
   DeWitt metric, so `D_fibre` is the flat-space operator ... recovering the
   tree-level masslessness of the `\nu`-field"* --- and cited `prop:nu-mass` as
   if that proposition supported it, when the proposition withdraws it.  This
   was the retracted `F1-NOFLAT` conflation still asserted in the body text.  It
   now states that the metric depends on `q^{-1}`, that constant sections are
   not zero modes, and that the correct endomorphism removes rather than
   supplies protection.

3. Two consequential references updated, at the SUSY-comparison remark and the
   degree-counting passage, which described the calculation as "open" or
   "required".  Both now record it as performed and negative.  The remaining
   three references --- the withdrawal at the Wilson-line passage, and the
   Flensted--Jensen statement that the zero-mode question is not closed ---
   were checked and remain accurate unchanged, since the **operator** question
   is still open even though the geometry is not.

**Integrity check after editing:** all environments balanced
(`proposition` 182/182, `proof` 276/276, `equation` 545/545, `enumerate`
71/71); deltas exactly `+1` proof, `+1` equation, `+1` enumerate and `+0`
propositions, as intended for a replacement; **zero undefined references**
before and after; no label removed; one label added
(`eq:nu-lichnerowicz`).
