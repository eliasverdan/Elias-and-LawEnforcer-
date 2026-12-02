# Gate 748 spectral Majorana fork and triality-closure workplan (v94)

**Date:** 2026-08-28  
**Dependency:** Gate 747  
**Mode:** theorem-first, no-fit completion gate

## Purpose

Gate 747 derived the canonical particle/CPT grading and the associated
closed-walk charge theorem, but stopped because Gate 742's independent
\(X_R=(10,1,3)\) had not been obtained as a finite-calculus arrow and the
faithful product anomaly had not been closed.

Gate 748 tests the only two spectral Majorana completions available on the
recovered Pati--Salam finite module:

1. the Standard-Model-first-order seed, whose generalized fluctuation has a
   composite right-Majorana arrow \(H_R\sim\Delta_R\Delta_R\); and
2. a generic right-Majorana seed, whose generalized fluctuation makes the
   whole right-Majorana arrow a fundamental field.

The gate asks whether either branch derives exact baryon protection, what
extra scalar content is forced, and whether the Gate-742
\(\Delta_R+X_R\)-only hybrid is itself a spectral branch.  No coefficient,
mass, threshold, scale, vacuum angle or proton lifetime may be fitted.

## Frozen inputs

- The algebra, module, grading and real structure remain
  \(\mathbb H_R\oplus\mathbb H_L\oplus M_4(\mathbb C)\) on the four sectors
  \(PL\oplus PR\oplus AL\oplus AR\).
- The generalized inner fluctuation is
  \(D_A=D+A_{(1)}+JA_{(1)}J^{-1}+A_{(2)}\), with the quadratic term retained
  whenever the first-order condition fails.
- Gate 747's canonical \(Q_{PA}\), arrow charges and trace-word theorem are
  immutable.
- The faithful gauge group is
  \(K_\Delta=(SU(4)\times SU(2)_L\times SU(2)_R)/\mathbb Z_2\).
- The family deck is independent of the particle/CPT grading.  It is not
  silently promoted to a gauge symmetry.
- A representation may not be removed merely because it is inconvenient.
  Any projection must follow from an invariant subspace of the finite Dirac
  seed and must be stated as an additional restriction if not forced.

## Required derivations

1. Decompose the symmetric right-Majorana arrow exactly:
   \[
   \operatorname{Sym}^2(2_R\otimes4)
   =(3_R,10)\oplus(1_R,6).
   \]
2. Verify that a generic non-first-order finite Dirac seed produces this
   entire fundamental arrow and that its left analogue can be removed only by
   the invariant zero-block condition.
3. Verify that the Standard-Model-first-order seed instead produces
   \(H_R=k_R\Delta_R\Delta_R\), so the independent \(X_R\) mediator is absent.
4. Decide whether the Gate-742 field set
   \(\Phi+\Delta_R+X_R\), with the \(6\), \((15,2,2)\) and other companions
   excluded, is a closed generalized-inner-fluctuation branch.
5. Prove or refute exact \(Q_{PA}\) covariance of the full fluctuated arrow,
   the fermion action and the cyclic spectral action.
6. Recheck required Majorana/Yukawa vertices and every dangerous operator,
   including operators involving the forced \((6,1,1)\) companion and VEV
   insertions.
7. Determine the faithful combined group.  Test the splitting
   \[
   (K_\Delta\times\mathbb Z_{12}^{PA})/\mathbb Z_4
   \cong K_\Delta\times\mathbb Z_3^{PA}
   \]
   and close the odd-primary Dai--Freed characters, including mixed gauge,
   gravity, deck and cubic classes, or retain an explicit obstruction.
8. Check that the physical order-three remnant survives the allowed
   Pati--Salam-breaking VEV by a compensating gauge transformation.
9. State separately what this result does and does not do for the Higgs mass.

## Evaluation clarification

The block audit distinguishes genericity of the right-Majorana seed from
genericity of the independent Dirac seed.  Changing only the former forces
\((10,1,3)\oplus(6,1,1)\) but may retain the committed tied \(\Phi\);
\((15,2,2)\) is forced only when the Dirac seed is also made generic.  The
preregistered hybrid test therefore fails already because it combines an
independent \(\Delta_R\) with only the \(10\) summand of a fundamental
Majorana arrow; it does not require an overclaim that \(H_{15}\) accompanies
every right-Majorana seed change.

## Preregistered kills

- **K1 -- hybrid selection:** claiming \(\Delta_R+X_R\) is derived while
  omitting a scalar forced by the same finite arrow.
- **K2 -- linear-only fluctuation:** dropping \(A_{(2)}\) when the seed fails
  the first-order condition.
- **K3 -- fixed-seed conflation:** treating a fixed Majorana matrix as an
  invariant field rather than using covariance of the full fluctuation space.
- **K4 -- trace overclaim:** inferring absence of arbitrary non-spectral EFT
  counterterms from cyclicity without an exact Ward symmetry.
- **K5 -- quotient shortcut:** replacing the faithful \(\mathbb Z_2\) gauge
  quotient by the product cover without an odd-primary argument.
- **K6 -- VEV blindness:** calling \(\mathbb Z_3^{PA}\) unbroken without an
  explicit compensating gauge representative.
- **K7 -- Higgs conflation:** using baryon triality, under which the bidoublet
  is neutral, as Higgs-mass protection.

## Preregistered exits

- **EXIT D:** a closed spectral Majorana branch and the full faithful
  triality anomaly/VEV theorem are derived; the dangerous baryon operators
  vanish to all orders in the symmetry-closed EFT.
- **EXIT C:** a closed spectral branch and classical operator theorem are
  derived, but a specified faithful anomaly or VEV obstruction remains.
- **EXIT F:** the spectral calculus gives a strict composite/fundamental fork
  and excludes the Gate-742 hybrid; no branch closes exact protection.
- **EXIT N:** no equivariant Majorana completion follows from the recovered
  finite geometry.
- **EXIT X:** dependency, representation, arithmetic, source or payload
  integrity fails.

## Stop rule

If the composite branch closes exact triality, select it as the most-derived
no-fit Majorana completion even if its Wilson coefficient or vacuum is not
numerically known.  If the fundamental branch forces companions, retain them
all and supersede the truncated hybrid rather than deleting them.  In either
case, do not claim Higgs insulation: the neutral bidoublet and its spectral
quadratic remain a separate obstruction.
