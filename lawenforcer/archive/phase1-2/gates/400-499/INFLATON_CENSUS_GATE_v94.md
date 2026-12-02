# The inflaton census (v94, script 479)

**Registered 2026-08-04, before evaluation.**  Sections 0-4 were written and
saved before the code ran.  Section 5 records the result.

## 0. Why this gate exists

Gates 469 and 471 closed both named revival routes for an $R^2$-driven
scalaron.  The monolith's `rem:BI-status` now records the consequence
honestly, and it deliberately stops short:

> the framework makes no CMB-scale prediction at all; since SC469/SC471
> this is a closed structural gap with both named revival routes attempted
> and neither surviving --- **but still a gap, not a prediction of null
> results.**

*(Accuracy note added post-run: an earlier draft of this section quoted the
monolith as also naming "an inflaton census over the committed scalar
content, which is not performed here".  That clause was in a drafted
propagation edit that was shortened before being applied, so the monolith
never carried it.  The quotation above is the text that is actually in the
manuscript.  The census is still the right response to the sentence that IS
there --- "still a gap, not a prediction of null results" is precisely the
claim a successful census overturns --- but the gate should not quote words
the paper does not contain.)*

This gate performs that census.  The question is narrow and answerable:
**does the committed derived scalar content contain anything that could
drive inflation at all?**  If it does not, the gap becomes a stated null
prediction with a near-term falsifier.  If it does, the candidate is named
and the inflation sector reopens along a route nobody has tried.

## 1. What the census runs over

`rem:no-rolling-modulus` (script 191) already enumerated the derived
continuous scalar spectrum, for a different purpose (the ALE-modulus
rolling objection).  Its entries are re-used verbatim as the census
population, and the gate verifies that it is quoting them correctly:

1. metric-section $\mathbf{10}$: two EW doublets $+$ coloured triplets;
2. the propagating $\nu$-doublet Higgs, SM-charged
   $(\mathbf1,\mathbf2)_{-1/2}$;
3. all 24 coset scalars, coloured;
4. all 8 Wilson-line moduli, SM-charged and CW-massed, the phase itself
   $\Z_3$-superselected;
5. the trace/radion direction, Morse-confined at
   $M_X=1.03\times10^{16}$ GeV;
6. the $\nu_R$ condensate, locked at the seesaw scale;
7. the ALE enhancement class itself --- not a propagating field
   (script 191's category error).

Two further committed objects are added because they are scalars in the
low-energy theory even though script 191 had no reason to list them:

8. the $\sigma$ boundary condensate (an irreducible boundary datum, not a
   bulk field);
9. the $\Delta$ mixing field of the two-sector Higgs structure
   (gates 423-429).

## 2. The four criteria (declared before evaluation)

A viable inflaton must satisfy **all four**:

- **C-a  gauge singlet.**  Neutral under the gauge group unbroken during
  inflation.  A charged scalar traversing a large field range breaks that
  group along the way.
- **C-b  light.**  $m \ll H_{\rm inf}$.  The ceiling is computed in-script
  from the measured $A_s=2.1\times10^{-9}$ and the BICEP/Keck bound
  $r<0.036$: $H_{\rm inf} < 4.70\times10^{13}$ GeV.  A field with
  $m \gtrsim H_{\rm inf}$ does not roll; it sits.
- **C-c  a potential, and a flat one.**  The committed tree potential is
  $V(\phi)=0$ exactly, protected by the fibre's transitive isometry, so the
  only available potential is radiative (Coleman--Weinberg).  The field must
  possess a non-zero potential with a slow-roll region --- and must be a
  free direction, not a locked or superselected one.
- **C-d  healthy kinetic term.**  Positive-norm and propagating.  This is a
  live criterion here rather than a formality: the framework's one genuine
  gauge-singlet direction is the conformal/trace mode, which carries the
  usual wrong-sign gravitational kinetic term and is handled in this
  framework by Krein/GHP machinery.

## 3. Scope, stated in advance

- The census is over the **4d derived continuous scalar spectrum**.  It is
  committed-record-conditional, exactly as script 191's was.
- **KK/tower states are explicitly out of scope**, and this is a real
  scoping decision, not an oversight: the conformal-desert corollary
  (prediction row 16, $\Delta N_{\rm eff}=0$) states there is no
  relativistic content below $M_{\rm KK}$, and the status of the spatial
  tower is branch-dependent (gates 434-437, branch G vs branch L).  A
  tower-based inflaton would have to be argued on the global branch and is
  not covered here.
- The census bears on **inflationary** tensor modes only.  Other primordial
  tensor sources (phase transitions, the boundary state itself) are
  separate questions and are not excluded by anything here.

## 4. Exits (declared before evaluation)

- **EXIT A -- NO CANDIDATE.**  Every census entry fails at least one
  criterion, with the failing criterion named for each.  Reading: combined
  with gates 469/471, the framework supplies **no inflationary mechanism of
  either type** --- no scalaron and no fundamental inflaton --- so it
  predicts **no inflationary tensor signal, $r=0$**.  Promotable to a null
  prediction row (author decision), with the falsifier being a confirmed
  primordial $r$ at LiteBIRD sensitivity.
- **EXIT B -- CANDIDATE FOUND.**  At least one entry passes all four.
  Reading: name it; the inflation sector reopens along that route and
  gates 469/471 are bypassed rather than contradicted.
- **EXIT C -- CENSUS INCOMPLETE.**  The committed record does not fix some
  entry well enough to adjudicate.  Reading: name the entry and what is
  missing; no verdict.

**Mandatory consequence to record either way.**  If EXIT A fires, the
framework owes an account of the primordial perturbations --- $n_s\approx
0.965$ and $A_s=2.1\times10^{-9}$ are measured and something must produce
them.  That is a *vulnerability the census exposes*, not a bonus, and the
gate must say so plainly rather than presenting $r=0$ as pure gain.

## 5. Result (script 479, 7/7 -- **EXIT A, NO CANDIDATE**)

### 5.1 The census

Every entry fails at least one criterion.  Flags below are the four
criteria (a) singlet, (b) light, (c) free flat potential, (d) healthy
kinetic term; a dot marks failure.

| entry | flags | failing criterion |
|---|---|---|
| metric-section 10 | `.bcd` | C-a SM-charged |
| propagating nu-doublet Higgs | `.bcd` | C-a SM-charged |
| 24 coset scalars | `.bcd` | C-a all coloured |
| 8 Wilson-line moduli | `.b.d` | C-a charged; C-c phase Z_3-superselected |
| trace / radion | `a.c.` | C-b M_X/H_inf = **219**; C-d wrong-sign conformal mode |
| nu_R condensate | `ab.d` | C-c locked at the seesaw scale |
| ALE enhancement class | `ab..` | C-c/C-d not a propagating field |
| sigma boundary condensate | `ab..` | C-c/C-d boundary datum, not a bulk field |
| Delta mixing field | `.bcd` | C-a charged |

### 5.2 The structure of the result

The failures are not a list of coincidences.  Reading the flag column
gives a clean **dichotomy**:

> every gauge-singlet direction is locked, non-propagating, or the
> wrong-sign conformal mode; and every direction with a healthy free
> potential is gauge-charged.

Nothing in the committed content sits in the intersection.  The one genuine
gauge-singlet bulk direction, the trace/radion, misses the mass criterion
by a factor of **219** and independently fails the kinetic criterion --- it
is the conformal mode, handled here by Krein/GHP machinery.

The census population is script 191's, grep-verified verbatim against
`rem:no-rolling-modulus` (5/5 probes), so this gate re-uses a committed
enumeration rather than inventing one.

### 5.3 Combination, and the prediction

With gates 469 (no local scalaron at any heat-kernel order, by dimension)
and 471 (anomaly route excluded in every reading, exactly), the framework
supplies **no inflationary mechanism of either type**: no induced scalaron
and no fundamental inflaton.

```
PREDICTION:  r = 0  --  no inflationary tensor modes.
FALSIFIER :  a confirmed primordial r at LiteBIRD sensitivity
             (sigma(r) ~ 0.001) refutes the census, i.e. proves the
             committed content incomplete.
```

Promotable to a null-prediction row; that is an author decision and is not
taken here.

### 5.4 The debt this exposes (not optional)

`n_s = 0.9649` and `A_s = 2.1e-9` are measured facts about the primordial
perturbations, and with no inflaton and no scalaron **the framework now has
no source for them.**  This is a vulnerability the census exposes, not a
bonus it delivers.  `r = 0` is a genuine prediction; the origin of `n_s`
and `A_s` is an open structural debt.  Gate 480 is the scout sent after it.

