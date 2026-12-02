# Gate 605: canonical wall-operator kernel completeness

**Status:** COMPLETE -- selected APS branch remains index-only; the exact
transmission branch is auxiliary and conditional.  
**Registration date:** 2026-08-15.  
**Scope:** this gate may create or modify only this note and
`scripts/605_canonical_wall_kernel_completeness.py`.  It does not propagate
claims, edit ledgers, build PDFs, or alter the Gate 604 package.

## 1. Question

Can one operator selected independently of the desired family count prove

\[
 \ker D_{\rm wall}^{+}
 \simeq V_{16}\otimes
 (\chi _0\oplus\chi _1\oplus\chi _2),
 \qquad
 \operatorname{coker}D_{\rm wall}^{+}=0,
\]

with a uniform gap, no additional low-energy particle modes, no finite
amplification, and a physical intertwiner to the benchmark Lorentzian matter
operator?

The target is stronger than an index calculation and stronger than an exact
kernel calculation for a separately chosen auxiliary transmission problem.
It must establish both the actual kernel and its exhaustive physical meaning.

## 2. Frozen upstream facts

The gate treats the following as already established but does not strengthen
them.

1. The three scalar relative blocks have index one.
2. Index one permits
   \((\dim\ker,\dim\operatorname{coker})=(1+r,r)\) for arbitrary
   \(r\geq0\).
3. For a fixed smooth product problem, cokernel vanishing is equivalent to an
   adjoint gap and to Calderon/APS transversality.
4. The rigid-root cap transmission domain has an exact auxiliary
   kernel-gluing theorem under its named geometric hypotheses.
5. That transmission domain is not automatically the old spectral APS domain;
   a sign/comparison and no-crossing theorem are required.
6. The familiar \(3V_{16}\) formula uses \(V_{16}\) as an external spectator.
   Honest twisting of the auxiliary filling by the physical cocharacter bundle
   has different index data.
7. The boundary cover detects the quotient
   \(T^*/Q_8\simeq\mathbb Z_3\).  Both the regular character sum and the
   three-dimensional \(T^*\) irrep restrict to the same regular
   \(\mathbb Z_3\) carrier.
8. Gates 584, 592 and 595 leave no-amplification and quotient factorisation as
   separate physical inputs unless this gate supplies a genuinely new
   operator-level reason.

## 3. Gate 604 dependency

Before the certificate is written, the final Gate 604 note must state:

- the physical connected global form, line/theta data and coefficient bundle;
- the independent connection and propagating chiral matter field;
- the observer/reflection, Hilbert majorant and closed physical domain;
- any auxiliary wall/index-completion geometry, metric and connection;
- collar orientation and spectral-APS versus transmission domain;
- spectator versus honestly twisted use of \(V_{16}\);
- the proposed map, if any, from the auxiliary kernel to the physical
  one-particle space.

If Gate 604 does not select auxiliary data, Gate 605 records that seam rather
than filling it silently.

## 4. Registered tests

### W0 -- dependency and declaration audit

Every load-bearing object must be classified as theorem, conditional theorem,
or declared benchmark input.  A declared rank-one family coefficient or a
declared three-sector direct sum receives no derivation credit.

### W1 -- definite Fredholm operator

The wall metric, coefficient connection, collar convention and domain must
define a single closed Fredholm operator.  Stable index data alone fail W1.

### W2 -- actual per-sector kernel

For each \(a=0,1,2\), require either a proved adjoint coercive estimate

\[
 \|D^-_{a,\rm ad}\phi\|^2\geq
 \varepsilon_a\|\phi\|^2,
 \qquad \varepsilon_a>0,
\]

or the exact hypotheses of the rigid-root transmission theorem.  A bare
index-one assertion fails W2.

### W3 -- domain comparison

If the benchmark uses the old named spectral APS domain while W2 uses the cap
transmission domain, require a proved equality/comparison with no zero
crossing.  Equality of principal symbols or indices is insufficient.

### W4 -- physical realization

Require an explicit isometric grading- and gauge-intertwining map from the
auxiliary particle kernel to the physical one-particle solution space.  An
external tensor product is a valid construction only if it is labelled as a
physical input; it is not an index-to-particle theorem.

### W5 -- exhaustiveness

Require a theorem that every retained low-energy chiral particle state lies
in the image of W4.  A statement about three protected lines does not exclude
additional unprotected or vectorlike modes.

### W6 -- amplification test

For every \(m\geq2\), form

\[
 D_{\rm wall}^{(m)}=D_{\rm wall}\otimes 1_m .
\]

The certificate checks that covariance, Fredholmness, adjoint gap and domain
properties tensor with \(\mathbb C^m\), while kernel and cokernel multiply.
Any proposed selector that survives this operation does not derive \(m=1\).
W6 passes only if an independently justified construction forbids the
amplified object rather than naming simplicity, haploidity, irreducibility or
"one copy" as an assumption.

### W7 -- full-\(T^*\) fork

The certificate compares the restrictions, along a chosen order-three
complement \(C_3\subset T^*\), of

\[
 K_{\rm reg}=\chi_0\oplus\chi_1\oplus\chi_2
 \quad\hbox{and}\quad \tau
\]

to the boundary deck action.  The triplet \(\tau\) does not factor through
\(T^*/Q_8\): \(Q_8\) acts nontrivially on it.  Gate 604 already declares
the characters \(\chi_a:T^*\to U(1)\), hence trivial \(Q_8\) action and the
\(K_{\rm reg}\) extension, as input.  The wall's deck-\(C_3\) character data
alone cannot derive that full-\(T^*\) extension.  W7 passes only with a
separately proved \(Q_8\)-sensitive operator action or factorisation theorem.

### W8 -- honest-twist firewall

The external-spectator index and the honestly (V_{16})-twisted auxiliary
index must not be interchanged.  The gate checks that the benchmark declares
which branch it uses and does not import the spectator value into the twisted
branch.

### W9 -- completeness verdict

The strong physical theorem passes only if W1--W8 all pass without assuming
the desired multiplicity or factorisation.  Otherwise the gate reports the
maximal conditional result and the exact surviving inputs.

## 5. Exact certificate design

The standard-library certificate will check:

1. index/kernel/cokernel arithmetic for a finite range of (r);
2. direct-sum and tensor-product kernel/cokernel dimensions;
3. preservation of a positive gap under finite amplification;
4. the three deck characters and their regular character;
5. equality of the characters of \(K_{\rm reg}\) and \(\tau\) after
   restriction along a chosen order-three complement \(C_3\subset T^*\);
6. the distinction between a spectator tensor product and an honest twist;
7. the presence and exact scope of the Gate 604 declarations;
8. source anchors for every non-computed analytic statement;
9. regression guards against converting a chosen transmission domain,
   external coefficient, or no-amplification postulate into a theorem.

Computed checks and sourced assertions will be reported separately.

## 6. Success, conditional and kill exits

- **EXIT P -- PHYSICAL COMPLETE:** W1--W8 are independently proved; the
  actual physical kernel is exactly (V_{16}\otimes K_{\rm reg}), with no
  amplification or (\tau\) branch.
- **EXIT C -- AUXILIARY/CONDITIONAL ONLY:** an exact chosen auxiliary kernel is
  available, but physical realization, exhaustiveness, no amplification or
  full-(T^*\) factorisation remains input.
- **EXIT I -- INDEX ONLY:** no actual-kernel theorem applies to the selected
  domain/operator.
- **EXIT X -- INCONSISTENT:** the benchmark mixes incompatible domains,
  spectator and honest twists, or physical and auxiliary operators.

No ledger reduction is granted merely because a benchmark package declares
the missing data.

## 7. Hard stops

Stop the positive derivation if any of the following occurs:

- the operator is selected by first declaring three family sectors;
- the (V_{16}) factor is an external spectator with no physical realization
  theorem;
- a transmission result is described as a theorem for a different APS domain;
- finite amplification preserves every registered hypothesis;
- \(K_{\rm reg}\) and \(\tau\) remain indistinguishable after restriction
  to the wall's chosen \(C_3\), with no \(Q_8\)-sensitive operator action;
- only a virtual index, not an actual exhaustive kernel, is fixed.

## 8. Sources to be audited

- `interface_work/proof_round6/actual_kernel_theorem.md`;
- `interface_work/proof_round6/descent_kernel_integration.md`;
- `interface_work/proof_round6/cover_descent_theorem.md`;
- `interface_work/family_boundary_bulk_map.md`;
- `RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md`;
- `RANK_FREE_FAMILY_MODULE_GATE_v94.md`;
- `OPERATOR_ALGEBRAIC_COVER_PRIMITIVITY_GATE_v94.md`;
- `BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md` once finalized.

The verdict and result section will be appended only after Gate 604 is final
and the registered certificate has been run.

---

## 9. Evaluation record

Gate 604 completed first with `EXIT B` and 89/89 checks.  Only then was
`scripts/605_canonical_wall_kernel_completeness.py` created and executed.  Its
first run was clean:

- **77/77 computed and static checks passed**;
- **8/8 analytic/source assertions passed separately**;
- **0 failures**;
- final script SHA-256
  `2AF9C5E273A82D0C286198E22DDD08208C6DD7F50A242CCEEAFE64FB2ACCBD37`.

An independent post-run representation audit corrected one scope sentence:
\(\tau\) agrees with \(K_{\rm reg}\) only after restriction along a chosen
order-three complement; it does not factor through \(T^*/Q_8\).  The finite
\(m\leq6\) amplification loop was also labelled explicitly as a regression
witness for the all-finite-\(m\) direct-sum identity.  The mathematical tests,
counts and `EXIT I` verdict were unchanged, and the final script reran 77/77
plus 8/8.

No source, ledger, publication file or earlier gate was changed by the
certificate.

## 10. Result by registered wall

### W0--W1: a coherent benchmark exists

Gate 604 fixes a physical ultrastatic Weyl Hamiltonian and a logically
separate auxiliary chiral wall problem.  On the wall it declares a smooth
resolved partial-\(E_6\) metric/connection choice, product collar, outward
normal and spectral APS domain.  Standard APS theory therefore supplies a
closed Fredholm operator.

This is a fixed-choice mathematical package, not a canonical or numerically
displayed representative: \(\eta_0\), the detailed smoothing and the
connections \(\alpha_a\) are named benchmark choices.  Consequently W1 passes
at the abstract declared-operator level, but it supplies no eigenvalue or
profile computation by itself.

### W2: the selected APS kernel is not determined

For each sector the maintained theorem is

\[
 \operatorname{ind}D^+_{a,\mathrm{APS}}=1.
\]

The exact possibilities remain

\[
 (\dim\ker,\dim\operatorname{coker})=(1+r_a,r_a),
 \qquad r_a\geq0.
\]

Thus the three-sector scalar index is always three, while the actual
spectator-particle ranks are

\[
 \dim\ker=16\left(3+\sum_a r_a\right),
 \qquad
 \dim\operatorname{coker}=16\sum_a r_a.
\]

Gate 604 neither computes an adjoint coercive bound nor proves the
Calderon/APS transversality needed to set every \(r_a=0\).  W2 therefore
remains open for its selected domain.

### W3: the exact transmission theorem concerns a different operator

The rigid-root theorem does give

\[
 \ker D^{+,\mathrm{tr}}_{W,a}\cong\mathbb C,
 \qquad
 \operatorname{coker}D^{+,\mathrm{tr}}_{W,a}=0
\]

for a smooth Kahler K3, rigid effective root line, Chern connection and the
cap Calderon transmission domain.  This is an exact positive auxiliary
result.  The selected Gate-604 operator instead uses a productized metric and
the outward spectral APS domain.  The two have the same principal-symbol
class only after the appropriate setup; they can still have different
kernels.  Transferring the theorem requires both:

1. a metric/connection no-crossing theorem from the Kahler operator to the
   selected productized operator; and
2. an actual boundary-domain comparison, quantitative projector estimate or
   long-neck gap theorem.

Neither bridge is present, so W3 fails for the selected benchmark.

### W4--W5: the auxiliary kernel is not the physical matter space

The auxiliary block is explicitly

\[
 D^+_{a,\mathrm{APS}}\widehat\otimes1_{V_{16}}.
\]

Here \(V_{16}\) is an external spectator.  The physical
\((P_\Delta,A)\) on \(X_{604}\) has no canonical extension over the auxiliary
wall, and no grading-, gauge- and dynamics-intertwining map identifies the
auxiliary harmonic spinors with the physical one-particle solutions of
\(H_A\).  There is likewise no theorem that every physical low-energy mode
lies in this image.  The honest \(K_\Delta\)-twisted auxiliary filling is a
different index problem and cannot inherit the spectator value.

Hence W4 and W5 remain open even on the exact transmission alternative.

### W6: the analytic conditions are amplification-stable

The general proof is the direct-sum identity, valid for every finite \(m\),

\[
 \ker(D\otimes1_m)\cong\ker D\otimes\mathbb C^m,
 \qquad
 \operatorname{coker}(D\otimes1_m)
 \cong\operatorname{coker}D\otimes\mathbb C^m.
\]

The certificate checks \(m=1,\ldots,6\) only as finite regression witnesses
of this exact identity.

Fredholmness, covariance, the chosen domain type and a positive adjoint gap
all survive finite amplification, while a cokernel-free regular triple gives
\(48m\) spectator particle modes.  No registered wall condition fails at
\(m>1\).  Therefore the wall theorem, even if W2--W3 were closed, would not
derive no amplification without an independent physical universal property.

### W7: the wall's chosen \(C_3\) data do not derive the full-\(T^*\) extension

The exact cyclotomic check gives

\[
 \left.K_{\rm reg}\right|_{C_3}
 \cong
 \left.\tau\right|_{C_3}
 \cong 1\oplus\omega\oplus\omega^2,
\]

with character \((3,0,0)\).  This equality is only a restriction statement:
\(\tau\) does not factor through \(T^*/Q_8\).  Gate 604's declared
\(\chi_a:T^*\to U(1)\) already choose trivial \(Q_8\) action, hence the
\(K_{\rm reg}\) extension, as input.  The chosen deck-\(C_3\) operator data do
not derive that extension or exclude \(\tau\) before the declaration.
Quotient factorisation remains separate from no amplification.

### W8: the firewall succeeds

The benchmark consistently keeps the physical Hamiltonian, auxiliary APS
operator, transmission alternative, external spectator and honest twist
distinct.  No incorrect spectator index is imported into the twisted branch.

## 11. Verdict

**EXIT I -- INDEX ONLY / TRANSMISSION ALTERNATIVE CONDITIONAL.**

The selected outward-APS benchmark has a well-defined Fredholm operator and a
three-sector virtual index, but not a proved actual kernel.  The rigid-root
transmission theorem supplies three exact auxiliary kernel lines only for a
different, cap-dependent operator under named geometric inputs.  Neither
route supplies:

- the physical index-to-particle intertwiner;
- exhaustiveness of the physical low-energy kernel;
- a reason to forbid finite amplification; or
- a \(Q_8\)-sensitive reason to select \(K_{\rm reg}\) over \(\tau\).

Consequently no generation input is deleted.  `GEN3-COV` and `GEN3-FAC`
remain independent premises, and an actual wall theorem cannot become a
physical three-generation theorem merely by proving cokernel vanishing.

## 12. Most efficient successor

If the wall route is continued, the next analytic target is narrow: choose an
explicit resolved representative and prove a quantitative adjoint gap plus
APS/transmission comparison.  That could promote the chosen auxiliary
spectral-APS index to three exact auxiliary lines.  It would still leave the
physical realization and amplification/factorisation problems untouched.

For phenomenological leverage, the same explicit representative is better
used next to compute the charged resolved-core profiles and overlaps.  That
calculation can falsify or support the committed neutrino mechanism without
pretending to derive the family coefficient.
