# Vacuum selection after the full-fermion and twist tests

## Outcome and scope

The two priorities have now been tested at the level of actual fluctuation maps and necessary consistency conditions. Restoring the standard charge-preserving fermion seed gives a larger correlated scalar image, generically **40 real coordinates before gauge quotient**, and does not remove the high-scale Standard-Model vacuum obstruction. The obstruction is independent of all four Dirac Yukawa matrices and survives every nonzero symmetric family Majorana matrix in this seed class.

A nontrivial twist cannot be attached to the unchanged faithful product representation. Two concrete doubled representations were also checked. Spin-chirality doubling fails full twisted first order. The more natural **full-product-grading twist passes boundedness**, but its diagonal Pati--Salam subalgebra retains the ordinary first-order obstruction. Relaxing first order retains the old unstable slice for the ordinary trace action. A different phase or bosonic action in such an extension remains open; the whole twisted route has not been disproved. The older grand-symmetry result also needs a material literature correction, recorded below.

The conditional fallback tests exclude a rank-one restriction alone in the old quaternionic model, a universal dilaton alone in the pure-Majorana sector, and an exact positive-cutoff spectral density as a cure for the same homogeneous shape instability. The last statement is a new sign theorem, not an extrapolation from a truncated polynomial. A complete radiative vacuum calculation and a genuinely derived observer/scalar joint action remain open.

There is still no demonstrated viable vacuum or realistic parameter point. These results identify assumptions that must change; they do not establish failure of every dynamical completion of the geometry.

## Reproducibility and status

The frozen protocol is `RESULTS_2026-09-21_vacuum_priorities.md`, with a separately frozen B3 addendum written before its execution.

| Item | Outcome | Evidence |
|---|---|---|
| A1: general-seed correlated map | PASS; generic rank 40 under the hypotheses below | `vacuum_general_seed.py`, run 2, 20 named exact checks across A1--A3 |
| A2: desired high-scale vacuum | FAIL in the specified seed/action class, for arbitrary Dirac Yukawas | Same script: six physical directions with mass squared `-2*c2` |
| A3: trace action and kinetic pullback | PASS | Same script: direct 96-by-96 traces 46368 and 63195696; exact residuals zero |
| B1: twist on unchanged representation | FAIL for a nonidentity automorphism | `vacuum_twist_and_alternatives.py`, run 2; symbol proof below |
| B2: independent spin-chirality doubling | Boundedness PASS; full twisted first order FAIL | Residual squared norms 8 (Majorana only), 136 (with the unit Dirac block) |
| B3: full-product-grading doubling | Boundedness PASS; inherited PS first-order obstruction remains | `vacuum_full_grading_twist.py`, run 1: residual squared norm 8; 576 SM positive-control pairs |
| B4: published grand-algebra correction and relaxed fixed slice | Non-closure verified; old unstable slice still present in the stated trace-action extension | `vacuum_twist_closure.py`, run 1, 7 exact checks |
| C1: impose rank-one X, unchanged quaternionic action | FAIL | Required stationary `t=-2*c2/(3*c4)` is negative |
| C2: universal positive dilaton rescaling alone | FAIL for shape stabilization | Fixed-dilaton negative mass remains `-2*c2(s)` |
| C3: exact homogeneous positive-cutoff action | Shape obstruction, strict for the usual cutoff positive near zero | General sign proof; exponential and sharp-cutoff exact controls |
| C4: radiative shape interaction | Necessary target identified; full vacuum OPEN | A positive shape mass requires `eta>8*c4*b` in the displayed restricted completion |

There are **54 named exact checks** across the four successful scripts (20+19+8+7). The physical FAIL outcomes are supported by checks that PASS: an algebraic identity can certify an instability. No parameter search or experimental fit is represented by these numbers.

## 1. Exact image of a general charge-preserving family seed

Let the finite algebra be the existing real algebra

    A = M4(C) + H_L + H_R,
    pi(m,qL,qR) = diag(I4 tensor diag(qL,qR), m tensor I4) tensor I_N.

The real structure exchanges particle and antiparticle blocks and conjugates. The family multiplicity N is an input. Write the unfluctuated left-to-right Dirac block as

    B0 = I4 tensor [Pu tensor Yu + Pd tensor Yd]
         + P_lepton tensor [Pu tensor (Ynu-Yu) + Pd tensor (Ye-Yd)],

where Pu=diag(1,0), Pd=diag(0,1), and P_lepton projects onto the fourth colour. All four family matrices are arbitrary complex N-by-N matrices. The symmetric Majorana seed is the original right-neutrino line tensor a fixed nonzero symmetric matrix R. No left-Majorana or additional leptoquark seed slots are introduced.

**Proposition 1.** The normalized self-adjoint real perturbation semigroup has exactly the following block image for this seed:

    F in M2(C),   S=S^dagger in M4(C),   X in M_(4x2)(C),
    tilde(F) = epsilon conjugate(F) epsilon^(-1), epsilon=[[0,1],[-1,0]],
    B = I4 tensor [F tensor Yu + tilde(F) tensor Yd]
        + S tensor [F tensor (Ynu-Yu) + tilde(F) tensor (Ye-Yd)],
    Hcal = H(X) tensor R,     H(X)_(Ia,Jb)=X_(Ja) X_(Ib).

All three coordinates F,S,X can be prescribed independently. They need not remain independent as *observable Dirac-operator coordinates* on exceptional strata.

**Necessity.** Resolve a perturbation tensor P into its central C,L,R sectors. Only its L--R sector acts on the particle Dirac block in the first map. If its terms are q_i tensor p_i, put F=sum q_i Pu p_i. Quaternionic reality gives sum q_i Pd p_i=tilde(F). The opposite colour--colour sector gives a complex-linear unital map on colour matrices. It sends I4 to I4 by normalization and sends P_lepton to a Hermitian S by tensor self-adjointness. Applying these two maps gives B above. The R--C cross sector produces X; self-adjointness pairs the two Majorana factors exactly as in the previously proved crossed quadratic map. Family matrices commute with all algebra factors, so R remains a common factor.

**Sufficiency over the real algebra.** For the quaternion basis Q=(I,diag(i,-i),epsilon,[[0,i],[i,0]]), the real linear map

    (w_ab) -> sum_ab w_ab Q_a Pu Q_b

has rank eight. Thus it realizes any complex F; pair each L--R tensor with its adjoint-flipped R--L tensor. These cross-sector additions have zero product.

For the colour map, write the Hermitian matrices conjugate(S) and I-conjugate(S) as signed sums c vv^dagger with real c. A term with K=v e4^dagger acts on the lepton projector; a term with K=v e1^dagger acts on the first quark projector. Use the real tensors cK tensor K^dagger in the colour sector. Their products sum to I4, and their opposite action sends P_lepton to S. Each is tensor self-adjoint because c is real. This avoids incorrectly moving a complex coefficient between factors of a tensor product over R.

Add eL tensor eL and eR tensor eR. Finally append the already established R--C cross terms realizing any X. The three constructions occupy distinct central sectors and preserve normalization. The script checks tensor self-adjointness in the full 40-dimensional real algebra basis and compares the resulting full fluctuation with the proposed blocks for a 96-by-96 three-family operator.

**Generic coordinate count.** Suppose Yu, Yd, Ynu-Yu, Ye-Yd are linearly independent over C as family matrices, F is nonzero, and X is nonzero. Projection onto the first family coefficient recovers F; projection onto the third then recovers S. Their infinitesimal versions force dF=dS=0 whenever dB=0. The previous Majorana immersion forces dX=0 when dHcal=0, with the discrete duplication X~-X. Thus the generic real dimension is

    8 (complex weak matrix) + 16 (Hermitian colour matrix) + 16 (precursor) = 40.

The exact certificate gives Dirac differential rank 24 and Majorana rank 16. This statement is not a family-count derivation, a spectrum of 40 uneaten particles, or a claim that every flavour texture has the same rank. At F=0, S disappears from B; the putative colour scalar is not an independent propagating adjoint with its own high-scale potential there. In the equal-Yukawa special case, S drops out and F+tilde(F) is quaternionic, recovering the previous 20-coordinate image.

This sharpens the relevance of the colour scalar in Eq. (24) of [Chamseddine--Connes--van Suijlekom](https://arxiv.org/html/1304.8050v4): restoring it does not authorize treating it as a freely propagating conventional GUT adjoint independently of the weak block.

## 2. General action and the family-independent obstruction

Put K=B^dagger B and Hcal=H(X) tensor R. For the specified Hermitian, J-real finite embedding, block multiplication gives

    Tr D^2 = 4 tr K + 2 tr(Hcal^dagger Hcal),
    Tr D^4 = 4 tr K^2 + 8 tr(K Hcal Hcal^dagger)
             + 2 tr[(Hcal^dagger Hcal)^2],
    kinetic = (1/2) Tr(dD)^2
            = 2 tr(dB^dagger dB) + tr(dHcal^dagger dHcal).

These equations give the full leading trace potential on this image by V=c4 Tr D^4-c2 Tr D^2. Derivatives may be replaced with the induced gauge-covariant derivatives. With a=tr(R^dagger R), z=tr(X^dagger X), the Majorana kinetic term is

    2a z tr(dX^dagger dX) + 2a |tr(X^dagger dX)|^2.

No independent scalar potential for S has been inserted. The direct three-family check gives Tr D^2=46368 and Tr D^4=63195696, agreeing exactly with the block identities. The test Yukawas are noncommuting complex matrices chosen to certify algebraic generality, not fitted particle data.

All displayed scalar masses use the same unit trace-kinetic normalization as the preceding correlated-fluctuation work. Restoring an overall positive kinetic prefactor rescales their magnitudes and leaves their signs unchanged.

**Proposition 2.** For c2,c4>0 and any nonzero symmetric family R, no nonzero exactly SM-preserving high-scale vacuum is a local minimum of this leading trace action within the stated seed class, regardless of Yu,Yd,Ynu,Ye.

**Proof.** An exactly SM-preserving high-scale background cannot contain a nonzero left-to-right weak doublet block: invariance under unbroken SU(2)L requires B=0. The SM-invariant right-Majorana entry is the neutral lepton line. A candidate is therefore X=r e4 e0^T, up to gauge and the family matrix R.

Setting the L--R cross tensor to zero makes B=0 for arbitrary input Yukawas while leaving the full X sector available. This is an actual family of admissible perturbations, not an ambient variation of independent matrix entries. Define

    a=tr(R^dagger R)>0, b=tr[(R^dagger R)^2]>0.

On this slice,

    z=tr(X^dagger X), p2=tr[(X^dagger X)^2],
    V_M = 2 c4 b p2^2 -2 c2 a z^2.

Choose any quark colour i=1,2,3 and vary X=r e4 e0^T+epsilon e_i e1^T. Both real and imaginary epsilon directions are allowed. Then

    V_M(epsilon)=2c4 b(r^4+|epsilon|^4)^2
                 -2c2 a(r^2+|epsilon|^2)^2.

The second derivative along either real coordinate is -8c2 a r^2 and its kinetic metric entry is 4a r^2. Hence each of these six physical directions has

    m_shape^2 = -2 c2 < 0.

They are not gauge tangents: a gauge variation of a rank-one matrix changes its occupied colour or occupied weak direction separately, whereas these variations change both. The radial stationary condition is r^4=c2 a/(2c4 b), which does not change the sign. This proves the obstruction for every nonzero R. In the exact complex-family certificate a=18,b=194,r=1,c2=194/9, all six metric entries are 72 and all six masses squared are -388/9. QED.

This is stronger than a scan over realistic Yukawa values. It does not classify all simultaneous vacua with electroweak symmetry already broken, additional Majorana seed slots, or a different action. It rules out the proposed cure by ordinary flavour restoration for an exactly SM-preserving intermediate phase. A small smooth perturbative correction cannot be presumed to overcome the finite negative curvature.

## 3. What the twist tests establish

### Unchanged product representation

For constant a and the ordinary spacetime Dirac principal symbol gamma(xi),

    sigma([D,a]_rho)(xi) = gamma(xi) tensor [pi(a)-pi(rho(a))].

The finite Dirac term is order zero and cannot cancel this first-order differential coefficient. For nonzero Euclidean xi, gamma(xi) is invertible; faithfulness of pi therefore forces rho(a)=a for all a. A nonidentity automorphism gives an unbounded twisted commutator. The explicit weak-summand swap has squared principal-symbol norm 64 for each of four gamma matrices. Conjugation by the two checked existing finite gradings instead commutes with every algebra basis element and produces only the identity automorphism.

### Two different doublings

1. **Spacetime spin-chirality doubling:** represent A_PS+A_PS with P+ tensor pi(a+)+P- tensor pi(a-), and flip the two copies. All principal symbols cancel. But its fixed algebra is PS (real dimension 40), not SM (24). Moreover, for a=b=(1,0), the twisted first-order residual of gamma5 tensor D_F is gamma5 tensor D_F. It is nonzero even for the Majorana part alone. This is a failure of this specific candidate with the full twisted first-order prescription.

2. **Full-product-grading doubling:** use Gamma=gamma5 tensor gammaF and its projectors instead. Gamma anticommutes with the entire D, so the preceding central counterexample vanishes. This is a genuine bounded-twist candidate and must not be discarded using the spin-only calculation. However, rho fixes the diagonal PS subalgebra. On fixed elements, twisted first order reduces to ordinary first order, which our PS Majorana seed violates. The explicit witness a=eR,b=eC has ordinary squared norm 2 and product squared norm 8. Restricting to the embedded SM subalgebra makes all 576 ordinary first-order basis-pair checks pass; that restriction presupposes the desired algebra and does not derive a vacuum.

The full-grading construction is motivated by [Filaci--Martinetti, arXiv:2010.15367](https://sigma-journal.com/2020/109/). Adding a doubled algebra is new input, even though it can use the same fermionic Hilbert space.

### Correction to the earlier literature assessment

The [later critical survey, Sections 3.3--3.4](https://arxiv.org/html/2301.08346v2) identifies an error in the original grand-symmetry construction: the reduced algebra is not invariant under its proposed twist. The claim of generating the extra scalar while preserving twisted first order therefore needs correction. My earlier recommendation described that result too strongly. The survey retains an interpretation with first order relaxed, rather than validating the original restricted triple.

The exact closure control makes the issue transparent. Label the two weak complex entries c_l,c_r and the colour-lepton entry c. The restriction c=c_l admits (c_l,c_r,c)=(1,2,1). The partial flip gives (2,1,1), which violates that restriction. Identifying all three copies repairs closure, but the resulting 28-real-dimensional partial-doubled algebra has zero Majorana twisted commutator on every checked basis element. This verifies the stated obstruction without declaring all twisted models invalid.

The original reported potential computation also used a different representation, the free spacetime operator plus the Majorana operator, and a cutoff inequality in [Eq. (5.119)](https://arxiv.org/html/1411.1320v3). It cannot be transplanted as a vacuum theorem for our full Yukawa operator.

### Relaxed first order and the inherited unstable slice

A nonlinear twisted fluctuation and perturbation-semigroup formalism is available in [arXiv:2103.15643](https://arxiv.org/abs/2103.15643). It supplies a defined starting point for the relaxed extension. For the twist-fixed diagonal coefficients a=(a0,a0), b=(b0,b0), the twisted commutators and quadratic correction reduce to the ordinary ones. Hence the old correlated pure-Majorana fluctuation family is still included. The exact certificate verifies the quadratic expansion and direct map, and finds the common spin trace factor four for both Tr D^2 and Tr D^4.

Consequently, if the added twist fields vanish and the bosonic action restricts to the same ordinary trace action, the old rank-one candidate still has the accessible negative directions. Enlarging the field space cannot make a local saddle a minimum while leaving its old action unchanged on those paths. This inherited-slice argument does not exclude a different phase with nonzero additional backgrounds or a genuinely modified twisted bosonic action; those require a new derivation.

**Status of the priority:** no immediate twist cure within unchanged inputs or by merely doubling and returning to the same untwisted phase. A different relaxed-first-order twisted phase or a justified grand representation remains OPEN. The complete correlated image, kinetic action and potential of such a phase have not been calculated in this pass.

## 4. Conditional alternatives

### A purity/rank-one constraint by itself

In the previously established quaternionic model, impose rank(X)=1 and write u=|phi|^2,t=z^2. Its unchanged potential has the interior stationary solution

    u=7c2/(12c4), t=-2c2/(3c4).

The negative t is unphysical; the global minimum is still the X=0 phase. Removing the six forbidden shape directions therefore does not by itself produce a viable vacuum in that model. This does not test a newly derived joint observer action or prove the same statement for every enlarged flavour image. Such an action is still missing, and rank one is not a consequence of the full perturbation image.

### A universal dilaton by itself

Consider a dilaton s replacing c2,c4 with positive functions c2(s),c4(s), together with any dilaton-only U(s), while leaving the shape dependence above unchanged. Hold s fixed along the six admissible precursor variations. Their mass squared remains -2c2(s). Mixed derivatives with the dilaton cannot make a Hessian positive when this fixed-s direction is negative. A positive common conformal rescaling does not change the sign. Thus a dynamical scale alone cannot stabilize the desired shape. Non-universal dilaton interactions or anomaly-generated shape terms are outside this exclusion. The [scale-invariant spectral-action construction](https://arxiv.org/abs/hep-th/0512169) motivates the field; it is not a vacuum proof for our model.

### The exact positive-cutoff action: a sign theorem

This check does not truncate the homogeneous flat-background spectral action. For constant internal D_F on flat Euclidean R4, D^2=p^2+D_F^2. Integrating four-dimensional momenta gives, up to a common positive normalization,

    action density = Lambda^4 sum_i F(m_i^2/Lambda^2),
    F(s)=integral_s^infinity (v-s) f(v) dv,
    F'(s)=-integral_s^infinity f(v) dv,  F''(s)=f(s)>=0.

The hypotheses are a fixed nonnegative cutoff with convergent moments, a homogeneous pure-Majorana background, and the continuum flat-spacetime density. This is not a full curved/gravitational effective action or a renormalized quantum potential.

Let lambda_j be the nonnegative eigenvalues of R^dagger R. If X has singular values x,y, the nonzero eigenvalues of H(X)^dagger H(X) are

    x^4, x^2 y^2, x^2 y^2, y^4.

Keep z=x^2+y^2 fixed and put y^2=q,x^2=z-q. In units Lambda=1, the q-dependent contribution is

    2 sum_j [F(lambda_j(z-q)^2)
             +2F(lambda_j(z-q)q)+F(lambda_j q^2)].

The factor two is the finite particle/antiparticle trace. Its derivative at q=0 is

    4z sum_j lambda_j [F'(0)-F'(lambda_j z^2)]
    = -4z sum_j lambda_j integral_0^(lambda_j z^2) f(v) dv <= 0.

For a usual cutoff positive near zero, nonzero R and z make this strictly negative. Since q=epsilon^2 is an allowed smooth shape variation, the rank-one condensate is not a local minimum. Adding an arbitrary potential depending only on z and a fixed dilaton does not change this fixed-z sign.

Two exact controls are saved: f(v)=exp(-v) gives F(s)=exp(-s) and unit shape slope -4+4/e; the sharp cutoff gives F(s)=(1-s)^2/2 for s<1 and zero above, with shape slope -4z sum lambda_j min(lambda_j z^2,1). Smoothing is unnecessary for this sign argument and does not change its conclusion for a positive cutoff.

This explains why simply adding more correctly derived heat-kernel terms is not an automatic escape: the exact positive-cutoff homogeneous density already has the wrong shape preference. A hand-chosen stabilizing polynomial need not be the expansion of a single admissible cutoff. Spectral boundary conditions followed by quantum running, new geometric interactions, and other backgrounds remain distinct possibilities.

### A concrete target for quantum or geometric corrections

On the same precursor space let d=det(X^dagger X). It is nonnegative and vanishes at rank one. The gauge-invariant interaction

    Delta V = eta z^2 d

provides a useful diagnostic target. It is not derived here. Relative to rank one at fixed z, the completed pure-Majorana potential satisfies exactly

    V(z,d)-V(z,0) = (eta-8c4 b) z^2 d +8c4 b d^2.

Thus eta>8c4 b supplies strictly positive shape curvature; equality removes the quadratic instability but leaves a flat Hessian in those directions. At the unchanged radial stationary point,

    m_shape^2 = -2c2 + eta r^4/(2a).

The previous gauge logarithm demonstrates that independent shape interactions are generated. A divergence or logarithmic coefficient does not determine the finite renormalized eta at a chosen physical scale. The full potential, field-dependent kinetic/derivative counterterms, boundary prescription and hierarchy test remain necessary. Even a successful shape term alone does not stabilize the Higgs sector or establish a light Higgs/singlet mass.

## 5. Research decision after this pass

The missing mechanism must change the energetic preference for the condensate's *shape*, or derive a different admissible configuration space together with a different action. Restoring ordinary families, moving the overall scale and replacing the leading potential by its exact positive-cutoff homogeneous density do not supply that mechanism in the tested classes.

Two sharply defined routes remain: (i) construct a consistent enlarged/twisted geometry, with its actual correlated fluctuations and action, that produces a shape-selecting interaction; (ii) specify a renormalized constrained EFT and determine whether its quantum effective action produces such an interaction with controlled scale separation. The first retains a prospect of geometric determination; the second introduces boundary data unless those are independently derived. A coupled observer/pure-spinor action could also alter the admissible space, but it has not been obtained from the original construction.

This pass closes concrete proposed shortcuts and provides a required sign/size for a replacement mechanism. It does not claim that an unspecified extension is viable or that all natural completions have failed.

## Implementation repairs and artifacts

- `vacuum_general_seed.py`, run 1: the direct fluctuation and reality checks passed, but the unexpanded fourth matrix power caused excessive symbolic expression growth. The run was interrupted and its source/log retained. Run 2 expands the numerical complex entries of D^2 and computes Tr D^4 as its squared Frobenius norm. All 20 checks then completed.
- `vacuum_twist_and_alternatives.py`, run 1: SymPy rejected multiplication of a matrix by a Python Boolean in the Clifford control. The Boolean was converted to an integer. Before rerunning, stationary variables u,t were also declared real so the solver can return an unphysical negative solution for explicit screening. Run 2 passed all 19 checks.
- The separate full-grading twist passed all eight checks on its first run. Its distinction from spin-chirality doubling is an essential scope qualification, not a reason to label the whole twisted route failed. The closure and inherited-slice checks passed all seven checks on their first run.
- Successful complete logs: `results/vacuum_general_seed_run2_output.txt`, `results/vacuum_twist_and_alternatives_run2_output.txt`, `results/vacuum_full_grading_twist_run1_output.txt`, `results/vacuum_twist_closure_run1_output.txt`.
- Exact summaries: `results/vacuum_general_seed.json`, `results/vacuum_twist_and_alternatives.json`, `results/vacuum_full_grading_twist.json`, `results/vacuum_twist_closure.json`.

All work is confined to this non-canonical workplan. No manuscript PDF has been rebuilt in this pass, no prediction has been promoted, and the new results are recorded here with proofs rather than silently changing historical calculations.
