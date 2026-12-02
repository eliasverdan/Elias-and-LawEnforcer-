# Algebra and numerical-certificate repair handoff

7 September 2026. Noncanonical repair within the authorized whole-construction task. No monolith, canon, README, Card, coefficient trajectory or frozen determinant engine was edited by this subtask.

## Outcome

The finite algebra paper now states the inputs its classification requires. The two lepton scripts and their current consumers no longer equate sampled evidence with an all-q or all-W certificate. Their existing numerical calculations were rerun successfully: both have `diagnostics_passed: true` and `analytical_status: NOT_CERTIFIED`. This fixes the invalid claims; it does not manufacture the missing analytical estimates.

All eight pre-existing edited files were snapshotted before their changes in `tmp/whole_construction_repair_2026-09-07/algebra_certificates/`. The bounded scope and acceptance rule are recorded in [the registration](ALGEBRA_CERTIFICATE_REPAIR_REGISTRATION_2026-09-07.md).

## 1. Finite algebra paper

Changed `spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex`, especially its abstract, D1--D6 ledger, `rem:dimension-input`, `prop:cartan-gauge`, `thm:variational`, `prop:yukawa-selection`, the finite-module introduction and `thm:main`.

- D2 remains a KO-six selection premise. Equivalence with the negative-trace lambda ray characterizes that premise; it does not derive it.
- Contractibility and orthogonal conjugacy establish equivalence of the finite constructions and their isomorphism classes. They do not establish invariance of a physical action, functional measure, regulator or operator domain under changes of Cartan splitting.
- D4 retains its envelope/support-assignment category and carrier-nondegeneracy premise. The equivalence with a dimension-minimum characterization is retained as a conditional result.
- D5 is the additional maximal-equalizer selection principle. The 24-versus-13 classification identifies its maximizers; the existence of a maximum does not derive a reason to impose it. D5 and the category are now explicit hypotheses of the main reconstruction theorem.
- The standard finite module is inequivalent to the Cartan carrier. The demonstrated Yukawa-active/sterile distinction compares those two modules; it does not classify all faithful KO-six modules. The unsupported universal-uniqueness and automatic physical-carrier-transition claims have been removed, including the consumer in the finite-module introduction.

The algebraic dimension tables, explicit representations, equalizer calculations, conjugacy statements, inequivalence witness and lattice pairing were preserved. This repair is premise and conclusion accounting, not a new exhaustive proof audit of every finite-classification calculation.

## 2. UV/IR diagnostic repair

Changed the historical `GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_CERTIFICATE.py` and regenerated its `_RESULT.json`.

- `sup_constants_C_m` became `sample_maxima_C_m`.
- `explicit_tail_bound_q_ge_8` became `sample_envelope_tail_extrapolation_q_ge_8`, with `is_certified_bound: false`.
- Infrared fitted slopes are identified as sampled slopes rather than certified orders/remainders.
- Hash-pinned zero-set status strings are provenance, not an automatic enlargement or independent composition of certificate domains.
- The contract is `OPEN`; absolute integrability and regulator independence are not certified.
- The emitted result is `DIAGNOSTICS_PASS__LEPTON_UV_IR_INTEGRABILITY_NOT_CERTIFIED` on the successful rerun.

Numerical evidence retained includes transcription error `6.222965311699312e-16`; sample C values `1.8518603586457625` and `1.3840668018331108` for m=2; sampled log-decay slopes `-1.9704468456283681` and `-1.9690864970822393`; and envelope extrapolation `0.014923419125799193`. None is presented as a continuous-domain bound.

## 3. Large-W diagnostic repair

Changed the historical `GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_CERTIFICATE.py`, regenerated its `_RESULT.json`, and rewrote its direct `_AUDIT.md` with current scope and preserved-history pointers.

- H1's self-subtraction is correctly identified as tautological; its structural support statement comes from the high-response formula lacking a theta argument.
- H2 measures the bare high response. It does not compute a passivity or contractivity bound for the complete canonically normalized reduced response. That latter obligation remains open.
- H3 measures maxima over finitely many q and W values relative to `LIMIT_W = 2*pi*2^22`. No true infinite-W response, uniform error, or proxy-to-limit estimate is computed.
- H4 uses finite differences on a finite grid. Fixed long-edge data remove explicit W dependence but do not provide a continuous q/theta estimate or a finite-difference remainder. All 96 sampled rows are now retained in the JSON, instead of displaying only every sixth row.
- H5's charged inertia is sampled at theta=0. Near-origin rank is evaluated at q=1e-12 with singular-value threshold 1e-10, not exactly at q=0. The separate neutral atlases retain only their stated box domains at selected W values.
- The quadrature is explicitly over q<24. Gauss--Legendre orders 8 and 16 have non-nested nodes; their agreement is not a certified remainder. There is no proved omitted tail or all-W convergence theorem.
- H6 is not evaluated by these constant-background determinants; the result avoids equating this limitation with a universal assertion that fermions can never affect a derivative coefficient.

The result is `DIAGNOSTICS_PASS__LEPTON_LARGE_W_HYPOTHESES_NOT_CERTIFIED`. Schema version 2 removes ambiguous hypothesis `pass` fields and continuous `sup` names, keeps numerical diagnostics, and records exact sample domains and open proof obligations. A zero exit code means successful execution and passing the existing numerical criteria; downstream code must inspect analytical status before claiming certification.

## 4. Current consumers and provenance

Also corrected:

- `GATE761B_COMMON_REGULATOR_CONTRACT_v1_NONCANONICAL.md`: clause C remains open for leptons; the no-regulator exemption and its purported trivial closure of phase conditions are withdrawn. The prior dated decision code remains clearly marked as superseded history.
- `GATE761B_REMAINING_DYNAMICS_LEDGER.md`: added a current correction, repaired the hard-verdict paragraph, the two affected evidence rows and the next-step paragraph, and updated all six affected artifact hashes. The old stop-line code is labeled superseded. The full relative Pfaffian domain and complex eta/CS phase retain their separate obligations.

The current parent canon supplement should point to these repaired scopes. The regenerated certificate-result schema is deliberately different; any future machine consumer must not interpret an exit code or a sampled diagnostic as a uniform proof. The targeted repository search found the directly affected result/certificate consumers in these two audit documents and the owned large-W audit; it found no numerical code importer requiring migration.

## 5. Validation

- Both numerical scripts passed Python syntax compilation.
- Both full original-grid runs completed with exit code 0 against their pinned inputs.
- [The repair-validation script](ALGEBRA_CERTIFICATE_REPAIR_VALIDATION_2026-09-07.py) compares the regenerated numerical evidence against the pre-edit snapshots, validates current input/script hashes, and checks that the relevant certification flags remain false. **1,443 numeric values compared; maximum absolute before/after difference: 0.0.** It reports `PASS_REPAIR_VALIDATION__NO_UNIFORM_THEOREM_CERTIFIED`.
- The updated algebra paper compiled successfully using the repository's `paper/tectonic.exe -C --keep-logs`. Output: `tmp/whole_construction_repair_2026-09-07/algebra_certificates/texbuild/y14_cartan_spin_finite_algebra.pdf`. The build reports an underfull paragraph at the existing character-convention discussion and a Fontconfig configuration warning; it completes without undefined references or TeX errors. Visual QA is left to the parent artifact review; compilation is not a mathematical validation.

## 6. Exact remaining proof obligations and a tractable route

### UV/IR integrability

Work with a normalized determinant block B whose theta-independent row/column scaling cancels in the ratio. If `B(theta)=B(0)+Delta(theta)` and one proves

`norm(B(0)^(-1) Delta(theta)) <= r(q) < 1`

throughout the specified continuous domain, then for an N-dimensional block

`abs(log abs det(B(theta)/B(0))) <= -N log(1-r(q)) <= N r(q)/(1-r(q))`.

An exponential-polynomial estimate for r gives an actual determinant bound. The unresolved step is precisely the complete inverse-response control; the long-edge propagation factor alone is insufficient. Common theta-independent scaling and chart regularity must be shown, not assumed. Continuous theta endpoints and q beyond the sampled range must be covered.

Once an outward-rounded coefficient bound is available, integrate its polynomial times exponential tail analytically, with the stated overall radial normalization. At the infrared endpoint, prove nonvanishing leading determinant/Schur coefficients with controlled remainders. Fixed-angle integrability and any needed joint q/theta uniformity are distinct obligations. The existing atlas pieces can be reused on their exact domains; their zero-freeness does not by itself bound the inverse norm needed by the logarithm estimate.

### Uniform large-W decoupling

First identify the canonical boundary metric and complete reduced response including junction and mixing terms. Then use s=W0/W and a consistent rescaling of high slots to derive the actual s=0 limit. Inverses singular before that rescaling must not be replaced by their naive limits. A continuous s enclosure or analytic remainder theorem is needed on the moving q window; selected W atlases cannot substitute for it.

Compute theta derivatives algebraically using the inverse-response identities instead of finite differences, and bound them with the same inverse estimates. Prove the zero-mode prescription and exclusion domains throughout the continuous family. Finally certify numerical integration and the omitted tail. Only after these steps and the separate H6/full-sector conditions are supplied does the decoupling theorem license its convergence conclusion.

## 7. Additional issues exposed and parent spectral review

Newly sharpened issues beyond the original high-level review were the omitted D5/category in the algebra paper's main theorem; an unproved global uniqueness claim based only on two module examples; the H1 self-comparison; H2's use of the wrong response object; finite-tolerance origin-rank language; non-nested quadrature described as nested; and q<24 integration described as integration to infinity. Those claims were corrected in this scope.

A read-only adversarial review of the parent's rebuilt `rem:cutoff-function`, `prop:cutoff-from-fibre`, `cor:spectral-truncation` and `prop:starobinsky` found the new core scope appropriate: the physical profile remains input, the regularized benchmark is a family indexed by an unselected positive tau, and divergent moments prove no truncation. The following residual consumers were sent to the parent for its monolith edits (labels are more stable than line numbers during concurrent work):

- `prop:moment-ratio` still used an exact physical-f formula derived only for the unnormalized asymptotic density. The full-density .0855 versus asymptotic .1 already demonstrates the difference.
- The cosmology introduction around former line 12914 and the `eq:a2-EH` discussion around former line 15510 still invoked an exact three-term truncation and a Starobinsky source.
- The dimension/mass discussion around former lines 13480--13590, the Stelle/ghost consumers around former lines 25905 and 25962, and the appendix summary around former line 35701 retained physical or truncation language for historical benchmark ratios.

Those are propagation checks, not a claim that the main text was exhaustively re-audited after every concurrent edit. No physical cutoff, gauge-complete response theorem, all-W limit, or carrier-transport construction has been derived by this repair.
