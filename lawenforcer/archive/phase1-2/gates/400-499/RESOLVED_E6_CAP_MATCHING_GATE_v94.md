# The resolved negative-E6 cap-matching gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 456 — 2026-08-04 (boundary programme Gate D terminal matching gate)**  
**Certificate:** `scripts/456_resolved_e6_cap_matching.py`  
**Consumes:** gate 455 (the nonzero graviton–ghost cone coefficient and its
unfilled finite point coupling), gate 454 (the suspended-T* scalar layer), the
negative-E6 ALE/BPS action theorem in the monolith, and
`ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md` (the cutoff-preglued
Kronheimer regulator and the exact/action-selected-family caveat).

## 1. Declared question

Gate 455 showed that the singular orbifold amplitude contains a
topology-selective finite point coupling (c_{T^*}(\mu)).  Gate 456 asks the
only potentially parameter-free matching question left before a finite
spin-2 determinant could be useful:

> Does shrinking the programme's committed smooth negative-(E_6) ALE cap
> determine a unique finite value of (c_{T^*}(\mu)), independent of the
> gluing regulator and finite curvature-squared subtraction?

This gate separates three objects that must not be conflated:

1. the universal on-shell curvature energy of a smooth (E_6) ALE cap;
2. the vanishing Einstein–Hilbert, cosmological-volume and neck terms in the
   shrinking limit;
3. the renormalized finite point coefficient in the singular one-loop
   effective action.

## 2. Frozen geometric conventions and exact target

For negative (E_6), fix

\[
 r=6,\qquad |T^*|=24,\qquad \chi=7,\qquad \sigma=-6.
\]

The monolith's APS convention gives

\[
 \eta_{\rm sign}
 =\frac{r-2}{3}+\frac{2}{3|T^*|}
 =\frac{49}{36}.
\]

Hence the Gauss–Bonnet/signature coherence identity fixes

\[
 E_{E_6}:=\int_{X_{E_6}}|W|^2
 =8\pi^2\left(\chi-\frac1{24}\right)
 =12\pi^2|\sigma+\eta_{\rm sign}|
 =\boxed{\frac{167}{3}\pi^2}.
\]

The Kronheimer metric is Ricci-flat and anti-self-dual in the committed cap
orientation, so it saturates this value.  In four dimensions
(g_t=t^2g) leaves (int|W|^2\,dV) invariant.

## 3. Frozen shrinking-cap estimates

Use the already certified pregluing radius

\[
 r_t=t^\alpha,\qquad 0<\alpha<\frac23,
\]

and the ALE metric error (g_t-g_0=O(t^4r^{-4})).  The declared limiting
tests are:

- Ricci-flatness makes the bulk Einstein–Hilbert term zero;
- the cap cosmological-volume contribution is (O(r_t^4)=O(t^{4\alpha}));
- a background-subtracted Gibbons–Hawking/transmission neck contribution
  scales as area times normal derivative of the metric error,
  (O(r_t^3t^4r_t^{-5})=O(t^{4-2\alpha}));
- the ALE cutoff radius is (R_t=r_t/t=t^{\alpha-1}\to\infty), and the
  curvature tail vanishes by ALE decay;
- the scale-invariant curvature-squared/topological term alone can leave an
  (O(1)) smooth-cap constant.

These are power-counting statements on the certified regulator, not a claim
that the preglued metric is an exact global saddle.

## 4. Matching-identifiability test

On the Ricci-flat anti-self-dual cap, both the Weyl-squared density and the
Euler density integrate to the same fixed curvature number in the monolith's
normalization.  Write the finite quadratic contribution schematically as

\[
 S_{\rm cap}^{(4)}=(\gamma_W+\gamma_{\rm GB})E_{E_6}.
\]

The test is whether the committed record fixes the *renormalized finite*
combination that matches the singular point term.  A finite change

\[
 (\gamma_W,\gamma_{\rm GB})\mapsto
 (\gamma_W+\delta_W,\gamma_{\rm GB}+\delta_{\rm GB})
\]

changes the cap constant by

\[
 \Delta S_{\rm cap}^{(4)}
 =(\delta_W+\delta_{\rm GB})\frac{167}{3}\pi^2,
\]

while preserving the boundary link, topology, Ricci-flat hyper-Kähler
saddle, BPS saturation, and the Dirac/Riesz data.  The Euler shift is
topological, and an Einstein metric is Bach-flat, so neither finite shift
selects a different local saddle.

The spectral action may supply a bare curvature-squared coefficient.  That
does not by itself identify the renormalized finite one-loop cone coupling:
a matching scale, subtraction prescription, measure normalization and a
map from the smooth regulator to (c_{T^*}(\mu)) must be declared.  The
existing tame-resolution theorem explicitly supplies only a legitimate
cutoff-preglued regulator; it does not supply an exact/action-selected global
family or the missing weighted comparison estimate.

## 5. Predeclared exits

1. **Unique limit:** all positive-power terms vanish and the record fixes a
   regulator- and finite-subtraction-independent constant.  Derive
   (c_{T^*}(\mu)) and return to the finite graviton determinant.
2. **Scheme-dependent finite limit:** the universal geometric number exists,
   but an allowed finite curvature-squared shift changes its matching value
   without changing any committed geometry or saddle equation.  Carry one
   new cone datum and close parameter-free topology selection negative at the
   present framework level.
3. **No controlled limit:** the regulator lacks even the needed asymptotic
   control.  Retain the amplitude as open and stop the HH topology lane.

The decisive discriminator is *uniqueness of the finite matching value*, not
existence of a smooth resolution and not smallness of ordinary finite
counterterms.

## 6. Declared checks

- exact (E_6) topology, signature eta and the two curvature identities;
- four-dimensional scale invariance of the curvature energy;
- vanishing EH, volume, neck and curvature-tail contributions;
- exact nonuniqueness under two explicit finite coefficient choices;
- invariance of all committed geometric/spectral labels under that shift;
- source-text audit of the preglued-versus-action-selected distinction;
- strict separation of the bare spectral coefficient from a renormalized
  point-matching prescription;
- exit selection and the resulting Gate-D recommendation.

*(Everything above this line was fixed before the final script run.)*

---

## 7. Results

**Final run: 29/29 PASS.**  The exact negative-(E_6) data are

\[
(\chi,\sigma,\eta_{\rm sign})=
\left(7,-6,\frac{49}{36}\right),
\qquad
E_{E_6}=\frac{167}{3}\pi^2
=549.4079783273\ldots .
\]

Both the Gauss–Bonnet and APS-signature routes reproduce this value exactly.
The four-dimensional scaling check confirms that it survives the shrinking
limit unchanged.  By contrast, every lower-derivative or gluing contribution
tested here vanishes:

| contribution | shrinking behaviour | result |
|---|---:|---|
| Einstein–Hilbert bulk | (R=0) | zero exactly |
| cap volume | (t^{4\alpha}) | vanishes |
| subtracted GHY/transmission neck | (t^{4-2\alpha}) | vanishes |
| ALE curvature tail | (R_t^{-4}), (R_t=t^{\alpha-1}\to\infty) | vanishes |
| curvature-squared cap energy | (t^0) | (167\pi^2/3) survives |

Thus the cap has a controlled universal geometric constant.  This is stronger
than the “no controlled limit” exit.

## 8. The finite-matching obstruction

The explicit finite-scheme witness is decisive.  Compare

\[
(\gamma_W,\gamma_{\rm GB})=(0,0)
\quad\hbox{and}\quad
(\gamma_W,\gamma_{\rm GB})=(1,0).
\]

Both choices leave the same negative-(E_6) topology, boundary (S^3/T^*),
Ricci-flat anti-self-dual hyper-Kähler metric, BPS equality, Bach-flat saddle,
and Dirac/Riesz data.  Their finite cap constants nevertheless differ by

\[
\boxed{\Delta S_{\rm cap}=\frac{167}{3}\pi^2}.
\]

This is not an ambiguity in the geometric energy; it is an ambiguity in the
finite coefficient multiplying that energy.  A bare spectral-action
coefficient does not remove it because the record contains no declared
renormalized matching map to (c_{T^*}(\mu)).  The source audit also confirms
that the available smooth family is cutoff-preglued, while an exact or
action-selected global family still lacks the comparison estimate (5.7).

## 9. Verdict — resolved negative

\[
\boxed{\text{SCHEME-DEPENDENT FINITE LIMIT — 29/29 PASS}.}
\]

The resolved negative-(E_6) cap fixes the universal number
(167\pi^2/3), but it does **not** canonically fix the renormalized
orbifold-point coupling (c_{T^*}(\mu)).  Gate 455's new point slot therefore
remains one independent continuous datum.

Consequences:

- Gate D closes **negative** for parameter-free topology selection at the
  current framework level;
- (Sigma_{\rm cosm}) remains an underived global datum and prediction row
  12 remains OPEN;
- the enormous gate-454 smooth-(S^3) preference remains a naturalness result
  for ordinary finite matching, not a theorem;
- the remaining finite graviton determinant is not decision-relevant while
  (c_{T^*}(\mu)) is free;
- Gate C remains complete on its declared smooth content, with the already
  recorded orbifold-extension refinement S-VI-b.

## 10. Recommendation

Stop the HH topology-selection calculation here.  The next useful work is the
verification panel over gates 441–456 and then the boundary-programme paper
integration/deposit refresh.  Reopen the finite determinant only if the
framework first commits an external UV matching prescription (fixed
subtraction scheme, measure normalization and smooth-to-orbifold matching
map); that would be a new physical assumption and must be counted as such.

Next free script: 457.
