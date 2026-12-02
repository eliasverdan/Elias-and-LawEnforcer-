# Gate 630: the profile-independent ceiling on the cap ratio (v94)

**Planned certificate:** `scripts/630_profile_independent_ceiling.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
581--583 and 607--629, their scripts, notes and artifacts are read-only inputs.

## 0. Disclosure: a hand scout preceded this registration

Following the gate-473 idiom, this is registered **with full disclosure that a
hand scout ran first**.  Before writing this note I evaluated the ceiling
formula of §3 on the cached shells and saw its values.  The registration is
therefore not blind, and the exits below are written knowing roughly where the
numbers fall.  What the certificate must still do honestly is derive the bound
rather than assert it, read every comparison target from its own gate, and
report the outcome per branch without selecting a favourable branch.

## 1. Question

Gate 583 tested 60 declared cells against the kernel island and found 0 hits,
naming the charged resolved-core profile as the one surviving object, with a
revival price of roughly a factor two in the diagonal channel.  Row 10 of the
predictions ledger carries an explicit stop condition: *"Stop if it cannot
provide the required enhancement."*

Testing more cells is a declared stop condition.  So the question is not "does
this profile work" but:

> Is there **any** profile that works?

## 2. The registered scope of the freedom

Gate 582 builds each overlap as

```text
I_key = sum_r  D[channel(key)](r) * (r/R)^POW[key] * KFACT[key] * env(r)^2
```

with `env` the radial envelope, `D` the committed channel density, and `POW`
the Gate-629 core exponents, `4` for the two bridge channels and `8` for the
two diagonal channels.  The cap ratio is

```text
R1_cap = mean(I11, I22) / mean(I01, I02).
```

The unknown profile is `env`.  This gate quantifies over **all** non-negative
envelopes, which is the class Gate 582 itself varies over and the class Gate
583 sampled 60 members of.

## 3. Obligation 1 -- the ceiling, derived

For non-negative integrands `\int f / \int g \le \sup (f/g)`.  Applying it,
with `x = r/R`:

\[
 R_{1,\rm cap}
 = \frac{\kappa\int D_{BC}\,x^{8}\,{\rm env}^2}
        {\int D_{\rm mix}\,x^{4}\,{\rm env}^2}
 \;\le\;
 \kappa \cdot \max_{x}\left[\frac{D_{BC}(x)}{D_{\rm mix}(x)}\,x^{4}\right],
 \qquad D_{\rm mix} = \tfrac12\bigl(D_{AB}+D_{CA}\bigr).
\]

The certificate must exhibit that **both `env` and the flux density cancel
identically** in the pointwise ratio --- `env` because it appears squared in
numerator and denominator alike, and `\rho_F` because it is a common factor of
the Gram-class channels --- so the right-hand side is a **profile-independent
constant**.  It must also verify the bound numerically against Gate 582's own
recorded `R1` values, every one of which must lie at or below the ceiling for
its branch.

## 4. Obligation 2 -- the comparison targets, read not retyped

The required band and the fork multipliers must be read from their own gates:
the island band and the committed `R1_cap` values from Gate 583's note and
Gate 582's saved table, the fork multipliers `sqrt(g0/g1)` from Gate 581's
note.  The certificate must convert the island band on `r_1` into a required
band on `R1_cap` per fork, and report per branch whether the ceiling clears it.

## 5. Obligation 3 -- where the ceiling is attained

Report the radius attaining the maximum for every branch.  If it sits at the
outer edge of the integration domain, the certificate must say plainly that the
maximizing envelope is **edge-concentrated** --- all weight at the cap edge and
none in the core --- and is therefore not a resolved-**core** enhancement in any
recognizable sense.  A ceiling cleared only by such an envelope may not be
reported as a surviving revival route without that qualification.

## 6. Obligation 4 -- the asymmetry escape, quantified

The cancellation in §3 assumes a **common** envelope across channels.
Physically the bridge channels carry one charged section and the diagonals
carry two, so a profile distinguishing the charged from the neutral correction
would leave a residual factor `\sup(u/v)`.  The certificate must:

1. state that the §3 ceiling is a theorem about the **common-envelope class**,
   not about every conceivable profile;
2. compute, per branch, the asymmetry `\sup(u/v)` that would be required to
   lift the ceiling to the island floor.

This converts the residual freedom into one number per branch rather than
leaving it as an open qualitative escape.

## 7. Obligation 5 -- the honest reading

The certificate must state that a ceiling is an **upper bound, not a
prediction**; that clearing it is necessary and not sufficient; and that
nothing here computes a profile, an overlap, a metric or any Gate-583
observable.

## 8. Registered exits

1. **EXIT A -- CEILING COMPUTED:** the bound is derived, verified against Gate
   582's recorded values, and compared per branch.  Report which branches are
   excluded outright and which survive only edge-concentrated.
2. **EXIT K -- COMMON-ENVELOPE CLASS EXCLUDED ON THE COMMITTED PRIMARY:** as
   EXIT A, and in addition the committed primary branch has a ceiling strictly
   below its required band, so **no** common envelope reaches the island there.
   This strengthens Gate 583 from a 60-cell sample to the whole class and is
   the finding row 10's stop condition asks for.
3. **EXIT H -- CEILING HARD STOP:** a required input or comparison target is
   not derivable.
4. **EXIT C -- EXACT FAILURE:** the bound is violated by a Gate-582 recorded
   value, which would mean the derivation is wrong.
5. **EXIT P -- PROVENANCE/SCOPE FAILURE.**

No exit computes a profile, an overlap integral, a metric or a Gate-583
observable, and no exit un-parks a predictions-ledger row: that is an author
decision on the evidence, not a certificate output.

Everything above this line was frozen before the certificate was created or
run.

## 9. Audited evaluation record (2026-08-16)

Two complete `--json` runs were byte-identical.  Final report:

```text
14/14 checks passed
EXIT K -- COMMON-ENVELOPE CLASS EXCLUDED ON THE COMMITTED PRIMARY
PRIMARY_CEILING=0.5557  REQUIRED_FLOOR=0.6191  PRIMARY_EXCLUDED=True
COMMON_ID=sc630-c3cc82e3d1a36d409b55
PAYLOAD_SHA256=c3cc82e3d1a36d409b55b26157cf8c1e722492968c47392995ae9de523e9a60e
```

### 9.1 Disclosed correction

The first run returned `12/14` and `EXIT P` on two provenance rows.  One was
ordering --- Gate 629's evaluation record had not yet been written, so its exit
needle did not exist.  The other was a needle of mine that **spanned a line
break** in this hard-wrapped note, so the scout disclosure failed to match its
own source.  Both were fixed in the certificate; the note's disclosure text was
not altered to suit the check.

### 9.2 The bound

The required floor is derived, not chosen: the island floor `r_1 = 1.60` read
from Gate 583, divided by the largest fork multiplier `2.5846` read from Gate
581 (with inverses carried, as Gate 581 does), giving `R_{1,\rm cap} \ge 0.6191`.

The ceiling is `\kappa\max_x[(D_{BC}/D_{\rm mix})x^4]`, and the certificate
verifies that **both** cancellations are real: `env` because it appears squared
above and below, and `\rho_F` because it is a common factor of the Gram
channels.  The ceiling therefore carries no model index --- models `A` and `Bp`
share one ceiling per class and radius, six ceilings covering all twelve
recorded branches.

**All twelve of Gate 582's recorded `R1` values lie at or below their branch
ceiling**, with zero violations.  That is the derivation's verification, not an
assumption.

### 9.3 The result

```text
branch      ceiling   attained at        verdict                   asymmetry
gram|1.5     0.6831   r=1.443  x=0.962   clears, EDGE-concentrated    0.906
gram|2.0     0.5557   r=1.774  x=0.887   EXCLUDED                     1.114
gram|3.0     0.6564   r=2.681  x=0.894   clears, EDGE-concentrated    0.943
curv|1.5     0.9952   r=1.443  x=0.962   clears, EDGE-concentrated    0.622
curv|2.0     1.5267   r=1.774  x=0.887   clears, EDGE-concentrated    0.405
curv|3.0     2.7011   r=2.681  x=0.894   clears, EDGE-concentrated    0.229
```

**The committed primary branch is excluded outright.**  Its ceiling `0.5557`
lies strictly below the required floor `0.6191`, so **no common envelope
whatsoever** reaches the island there.  This strengthens Gate 583 from a
60-cell sample to a statement about the entire class.

Every branch that does clear the floor attains its maximum at `x \ge 0.887`,
i.e. **at the cap edge**.  The maximizing envelope puts all its weight at the
outer boundary and none in the core, which is not a resolved-**core**
enhancement in any recognizable sense.  The certificate reports that
qualification alongside each clearance rather than recording a bare pass.

### 9.4 The residual, quantified

The bound is a theorem about the **common-envelope** class.  Bridges carry one
charged section and diagonals two, so a profile distinguishing the charged from
the neutral core correction leaves a residual factor `\sup(u/v)`.  The
certificate reports the asymmetry needed per branch; for the committed primary
it is **1.114**, i.e. about an eleven percent channel asymmetry would breach the
ceiling.

That is the honest shape of the residual freedom: not "unknown profile" but a
single number per branch.  It is modest, and this gate does not claim it is
unavailable --- only that nothing in the committed machinery supplies it.

### 9.5 The honest reading

A ceiling is an upper bound, not a prediction; clearing it is necessary and not
sufficient.  Nothing here computes a profile, an overlap, a metric or any
Gate-583 observable.

**No predictions-ledger row is un-parked or retired by this certificate.**  Row
10's stop condition asks whether the required enhancement can be provided; this
gate supplies the evidence for that judgement on the common-envelope class, but
acting on it is an author decision, not a certificate output.
