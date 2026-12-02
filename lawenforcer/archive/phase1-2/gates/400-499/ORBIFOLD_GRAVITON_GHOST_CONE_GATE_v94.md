# The orbifold graviton–ghost cone gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 455 — 2026-08-04 (boundary programme Gate D continuation)**  
**Certificate:** `scripts/455_orbifold_graviton_ghost_cone.py`  
**Consumes:** gate 454 (exact suspended-T* scalar cone spectrum and the
honest OPEN verdict), gate 437 (two fixed B⁴/T* cones; no free smooth
S⁴/T* quotient), gate 453 (the committed boundary-counterterm census),
gate 452 (torsion real weight), and gate 436 (relative-weight logic).

## 1. Declared question and scope

Gate 454 left five gravitational ingredients open.  Gate 455 attacks the
first obstruction in the order forced by renormalization:

> Does the gauge-fixed graviton–ghost complex have a nonzero isolated-cone
> logarithmic heat coefficient, and, if so, does the committed Gate-C census
> provide its finite localized matching value?

This is a **leading-symbol/fixed-point gate**, not a claim to have evaluated
the complete finite spin-2 determinant.  It is nevertheless decisive for
parameter-free topology selection: a nonzero topology-selective logarithmic
coefficient requires a local cone counterterm.  Computing more finite
eigenvalues cannot determine that counterterm’s renormalized finite part.

## 2. Declared graviton–ghost complex

Use the standard all-mode de Donder one-loop complex on the Einstein
background.  At leading symbol its effective heat character is

\[
 W(g)=\frac12\,\chi_{\operatorname{Sym}^2 T^*}(g)-\chi_{T^*}(g),
\]

where the first term is the real symmetric metric fluctuation and the second
is the complex Grassmann vector ghost.  For tangent action A_g,

\[
 \chi_{\operatorname{Sym}^2}(g)
 =\frac{(\operatorname{tr}A_g)^2+\operatorname{tr}(A_g^2)}{2}.
\]

The identity check is fixed in advance: W(1)=1, equal to two physical
graviton polarizations with determinant exponent 1/2.  This check prevents
an all-mode/TT-mode mismatch.

For the suspended binary-tetrahedral action, the nonidentity tangent-angle
classes are fixed by gate 454:

| α | multiplicity | det(I−A_g) |
|---:|---:|---:|
| π | 1 | 16 |
| π/2 | 6 | 4 |
| π/3 | 8 | 1 |
| 2π/3 | 8 | 9 |

With two fixed poles, the declared coefficient is

\[
 C_{\rm gh}=\frac{2}{24}\sum_{g\ne1}
 \frac{W(g)}{\det(I-A_g)}.
\]

Endomorphism/curvature terms enter later coefficients and the finite
determinant; they cannot change this leading isolated-fixed-point character.

## 3. Declared counterterm adjudication

Three exits are fixed before the certificate run:

1. **Exit (a), cancellation:** C_gh=0.  No leading cone-tension matching
   datum is exposed; continue to the full finite determinant.
2. **Exit (b), already matched:** C_gh≠0, but Gate C explicitly contains an
   orbifold-point/isotropy-supported slot and supplies its finite matching
   value.  Continue to the finite determinant with that value.
3. **Exit (c), structural matching obstruction:** C_gh≠0 and Gate C has only
   the smooth/global S-VI constant, without an orbifold-point support label or
   matching condition.  The census remains correct on its committed smooth
   scope but must be refined for the orbifold extension.  The relative HH
   weight then contains at least one new finite cone datum, so no
   parameter-free Σ_cosm selection follows from the orbifold saddle.

The support test is strict: a common additive boundary constant cancels in a
relative topology ratio; a point term present at the two T* poles and absent
on smooth S⁴ does not.

## 4. Declared checks

- exact class census and tangent determinants;
- exact vector and Sym² characters on all four classes;
- W(1)=1 physical-degree anchor;
- exact rational C_gh and noncancellation;
- gate-454 scalar coefficient regression;
- robustness under removing/rotating the conformal trace magnitude;
- exact cancellation coefficient for a hypothetical additional scalar;
- Gate-C support/isotropy vocabulary and S-VI filling audit;
- topology-selective counterterm test;
- comparison with the classical volume separation only after the structural
  decision, explicitly labelled a naturalness statement rather than a bound.

*(Everything above this line was fixed before the final script run.)*

---

## 5. Results (final run of 2026-08-04; script 455, 22/22)

The exact class arithmetic is:

| α | χ_T | χ_Sym² | W = ½χ_Sym²−χ_T | two-pole class term |
|---:|---:|---:|---:|---:|
| π | −4 | 10 | 9 | 3/64 |
| π/2 | 0 | −2 | −1 | −1/8 |
| π/3 | 2 | 1 | −3/2 | −1 |
| 2π/3 | −2 | 1 | 5/2 | 5/27 |

Therefore

\[
 \boxed{C_{\rm gh}=-\frac{1543}{1728}=-0.8929398148\ldots}\,.
\]

All representation anchors pass.  In particular W(1)=1, so the all-mode
de Donder complex has the correct net identity weight: two physical graviton
polarizations with determinant exponent 1/2.  The gate-454 scalar image sum
is independently reproduced as 1505/1728.

The result is not an artifact of retaining the Euclidean conformal trace.
Removing/rotating its determinant magnitude changes the coefficient to

\[
 C_{\rm gh}-\frac12 C_{\rm scalar}
 =-\frac{4591}{3456}\ne0.
\]

A hypothetical extra scalar determinant cancels the coefficient only with
the specifically tuned exponent 1543/1505, not with 0 or ±1/2.

## 6. Counterterm theorem and Gate-C refinement

An isolated zero-dimensional orbifold stratum contributes at order t⁰ to
the four-dimensional heat trace.  Since C_gh≠0, the graviton–ghost effective
action has a logarithmic fixed-point renormalization.  Its finite completion
requires a point-supported coupling c_T* at the two poles.

That term is absent on smooth S⁴ and present twice on the suspended quotient:

\[
 \Delta\Gamma_{\rm point}=2c_{T^*}(\mu).
\]

It is therefore topology-selective and cannot disappear through gate 436’s
common-additive-shift cancellation.

Gate C contains S-VI, filled by the global/state datum σ/ℓ_cc, but does not
classify support by orbifold isotropy and supplies no finite point-matching
condition.  The correct refinement on extending the configuration space is

- **S-VI-a:** smooth/global boundary constant — σ/ℓ_cc, already filled;
- **S-VI-b:** T*-isotropy point coupling — c_T*(μ), unfilled unless a smooth
  resolution or UV matching prescription derives it.

This does **not** refute Gate C on its declared committed-content scope.  It
proves that the orbifold extension enlarges that scope and exposes at least
one additional matching condition.

## 7. Verdict — exit (c), structural matching obstruction

The relative orbifold Hartle–Hawking amplitude is not parameter-free.  A
complete finite spin-2 spectral sum would still depend on c_T*(μ), so doing
that sum first cannot close topology selection.

Numerically, a finite point value capable of reversing the gate-454 volume
preference would require

\[
 |c_{T^*}|\gtrsim 3.15\times10^{124}
\]

per pole.  Thus every ordinary O(1)–O(10³) semiclassical matching leaves S³
overwhelmingly preferred.  This is a powerful naturalness statement, but it
is not a bound on an unfixed renormalized coupling and is not promoted to a
topology theorem.

The leading gravitational cone sector is neutral and adds no χ₁-vs-χ₂ deck
decoration selector.

## 8. Recommendation fixed by the result

Do **not** spend the next script on the remaining finite orbifold spin-2
determinant.  First test whether the programme’s already committed smooth
negative-E₆ resolution canonically matches c_T*.  Script 456 should compare
the regulated B⁴/T* cone with the smooth E₆ plumbing/ALE cap, including the
Einstein–Hilbert, Gibbons–Hawking/transmission and curvature-squared terms,
and ask whether the shrinking-resolution limit leaves a unique finite
constant.

- Unique finite limit: c_T* is derived; return to the finite determinant.
- Scheme-dependent finite limit: carry one new cone datum and close topology
  selection negative at the current framework level.
- No controlled limit/saddle: retain gate 437’s orbifold-open status and stop
  the HH topology lane.

Next free script: 456.

---

## Postscript — gate 456 resolved-cap matching

Script 456 executed the prescribed negative-(E_6) test (29/29).  The smooth
ALE cap fixes the exact universal curvature energy (167\pi^2/3); its EH,
volume, subtracted neck and curvature-tail contributions vanish in the
shrinking limit.  The surviving finite constant is nevertheless
scheme-dependent: a finite Weyl-squared/Euler shift changes it while
preserving the hyper-Kähler/Bach-flat saddle and all boundary/spectral data.
The committed record provides no renormalized map to (c_{T^*}(\mu)).

Thus the second predeclared exit fires.  Carry one continuous cone datum and
close Gate D negative for parameter-free topology selection.  The remaining
finite spin-2 determinant is not decision-relevant unless a new UV matching
prescription is declared first.  Next free script: 457.
