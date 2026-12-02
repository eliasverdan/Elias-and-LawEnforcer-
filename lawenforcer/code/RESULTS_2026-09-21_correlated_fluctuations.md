# Correlated inner fluctuations: frozen tests, 2026-09-21

Scope: reconstruct the actual image of Pert(A_F) for the precise one-family, colour-universal quaternionic Dirac block and Segre Majorana seed of paper_reading_A/sec3_triple.tex. Use the real algebra M4(C) + H_L + H_R, its normalized self-adjoint perturbation semigroup, and the full correlated first- plus second-order map. Do not identify its image with a complex linear span. This is not a claim about generic Dirac seeds or realistic flavour.

## Frozen tests

A1 PASS/FAIL: construct normalized self-adjoint perturbations with independently prescribed weak and Majorana coordinates; verify both normalization and tensor self-adjointness exactly on a real-algebra basis. Expected: four real quaternionic weak coordinates and sixteen real Majorana precursor coordinates, rather than eighty independent scalar coordinates. PASS requires constructive surjectivity onto these coordinates and a derivation excluding others; a different count is FAIL for the expectation and must be reported.

A2 PASS/FAIL: compare the direct semigroup map sum_ij a_i hat(a_j) D b_i hat(b_j) with D+A1+hat(A1)+A2 and with the proposed composite field map. Expected H_(Ia,Jb)=X_(Ja) X_(Ib), up to fixed convention conjugations, with X an arbitrary complex 4x2 matrix. PASS requires exact rational examples and a general algebraic proof; random checks alone are not proof. Test gauge covariance and a composed perturbation. The old linear-span dimensions remain statements about spans, not nonlinear image dimensions.

A3 PASS/FAIL: derive Tr(D^2), Tr(D^4), and the induced kinetic metric 1/2 Tr(dD)^2 on the actual image. Expected quaternionic weak block and a nonlinear Majorana kinetic metric, positive away from X=0 and degenerate at the cone vertex. PASS requires exact identities and independent directional checks. State conventions and discrete coordinate redundancy.

B1 INFORMATIVE: classify global minima of V=c4 Tr(D^4)-c2 Tr(D^2), c2,c4>0, on the derived field space. Determine whether a Standard-Model-preserving Pati-Salam-breaking vacuum exists and is locally stable, and whether the Higgs interaction survives. No favourable outcome is assumed. Give inequalities or a constructive instability and exact physical Hessian with induced metric where nonsingular.

B2 INFORMATIVE: compare the instability count and scalar spectrum with the independent 80-field EFT; do not import inaccessible variations or treat singular coordinates as massless particles.

C1 PASS/FAIL: determine whether the old 80-field one-loop equations apply. Expected NO if A1 succeeds. Derive at least one independent one-loop consistency diagnostic on the corrected field space (gauge logarithmic counterterm / closure test), with normalization checks, and assess whether the tree spectral coupling relations are closed under it. PASS means a valid diagnostic, not a claim of viability. Full quantum pole matching may proceed only about an appropriate stable vacuum with nondegenerate kinetic terms; otherwise explicitly report the obstruction rather than manufacture a running fit.

C2 INFORMATIVE: assess hierarchy sensitivity only where a physical light scalar and admissible background have actually been established. Separate off-shell counterterms from pole masses and quantum-vacuum predictions.

Deliverables: new scripts and complete foreground printed outputs in scripts/ and results/, an analytic results note with proof and limitations, and a concise research reassessment. Correct the misleading scalar-independence implication in the working manuscript if established; preserve the original span theorem and all independent-EFT results with their proper scope. No promotion, canonical files, or predictions-ledger edits.

(Results follow below; nothing above this line was edited after the run.)

## Results recorded after the runs

# The actual fluctuation space and its dynamics

The suggested distinction was real. For the precise colour-universal quaternionic Dirac seed and Segre Majorana seed used in the reconstruction, the actual correlated inner fluctuations have **20 independent real scalar coordinates away from the cone vertex**, not 80. Four belong to a quaternionic Higgs and sixteen to a complex 4-by-2 precursor X. The symmetric Majorana matrix is a quadratic composite of X. These are field coordinates before removing gauge directions, not twenty uneaten particles.

This corrects an implication in the working manuscript. The 80-dimensional complex-span/projection calculation remains correct for the space it defines. The later independent 80-field EFT, its stable vacuum theorem and its RG calculations remain valid for that explicitly enlarged theory. They are not the action and running of this particular geometric fluctuation image.

The correction does **not** yet produce a viable vacuum: the strict trace potential still destabilizes the Standard-Model-preserving Pati-Salam condensate. The Higgs portal survives, but there is no stable desired vacuum in this seed/action pair. Gauge loops require interactions beyond the tree trace potential.

## Frozen tests and evidence

The immutable protocol is `RESULTS_2026-09-21_correlated_fluctuations.md`.

| Item | Result | Certificate |
|---|---|---|
| A1: independent fields | PASS: 4 + 16 real coordinates | Constructive proof below; `correlated_exact.py`, 42 exact checks |
| A2: full correlated map | PASS: direct semigroup, first/second-order expansion, gauge covariance and composition agree | `results/correlated_exact_run3_output.txt`, zero residuals |
| A3: traces and kinetic metric | PASS: metric rank 20 for nonzero X, rank 4 at X=0 | Same script/output; 21 independent kinetic directions checked |
| B1: strict spectral vacuum | INFORMATIVE NEGATIVE: global minimum has X=0 and SU(4) x SU(2) diagonal symmetry | Analytic square certificate; `correlated_vacuum.py` |
| B2: physical instability | INFORMATIVE NEGATIVE: 10 negative, 9 gauge-zero, 1 positive scalar direction at the high-scale rank-one saddle | `results/correlated_vacuum_run3_output.txt`; exact generalized Hessian |
| C1: corrected quantum test | PASS as a diagnostic; negative for automatic spectral-coupling closure | `correlated_quantum.py`, 13 checks; `results/correlated_quantum_run4_output.txt` |
| C2: physical light-singlet matching | NOT APPLICABLE to the failed strict vacuum | No stable desired vacuum/light eigenstate established; the old 2.75e18 ratio is not transferred |

There are 65 named exact checks across the three successful scripts. The vacuum script additionally checks all 20 coordinate second derivatives independently at each of three backgrounds. These certificates support the proofs; finite sampling is not used to establish the image or global minimum.

## 1. The exact semigroup image

Use the canonical particle/antiparticle basis already certified by `core_blocks_II.py`. The real algebra acts as

    pi(m,qL,qR) = diag(I4 tensor diag(qL,qR), m tensor I4),
    J = exchange of particle/antiparticle blocks followed by conjugation.

The nonzero quaternionic Dirac seed can be brought to an off-diagonal identity weak block, absorbing its nonzero magnitude in the coordinate. The Majorana seed is the rank-one line e4 tensor e0. This is the precise special seed, not a general flavour/Yukawa operator.

For a real-algebra tensor P=sum a_i tensor b_i^op, require

    sum a_i b_i = 1,
    P = sum b_i^dagger tensor a_i^dagger,op.

These are normalization and tensor self-adjointness. The full fluctuation is

    D_P = sum_ij a_i hat(a_j) D b_i hat(b_j),   hat(a)=J a J^-1.

This equals D+A1+hat(A1)+A2 with A1=sum a_i[D,b_i] and A2=sum hat(a_i)[A1,hat(b_i)]. It is crucial that both terms use the same tensor P. Taking independent linear spans destroys this correlation. The framework is the perturbation semigroup of [Chamseddine, Connes and van Suijlekom, 1304.7583](https://arxiv.org/abs/1304.7583); the composite PS branch is discussed in [1304.8050, Sections II and V, Eq. (24)](https://arxiv.org/abs/1304.8050).

**Necessity.** Write a_i=(m_i,qLi,qRi), b_i=(n_i,pLi,pRi). Normalization removes the colour factor from the Dirac block, leaving

    phi = sum qLi pRi in H.

The Majorana factors are paired by tensor self-adjointness. With

    X_(I,a) = sum_i (qRi e0)_a (e4^T n_i)_I,

the upper symmetric Majorana block is exactly

    H_(Ia,Jb) = X_(Ja) X_(Ib).

There is no independent colour-adjoint Dirac field for this colour-universal seed. Its disappearance is also the equal quark/lepton-Yukawa special case of Eq. (24) in the source. The quaternionic condition is

    phi = [[alpha,beta],[-conj(beta),conj(alpha)]],
    phi^dagger phi = u I2,   u=|alpha|^2+|beta|^2.

Thus the weak block has four real coordinates, not an arbitrary complex bidoublet's eight. The old complexification plus Hermitian/J projection did not preserve this real-quaternion restriction.

**Constructive sufficiency and independence.** Let eC,eL,eR be the three central idempotents. Start from P0=sum eK tensor eK. For any quaternion phi add

    (0,phi,0) tensor eR + eR tensor (0,phi^dagger,0).

For each a=0,1 choose a quaternion Q_a with Q_a e0=e_a (Q0=I, Q1=[[0,-1],[1,0]]) and a colour matrix N_a whose fourth row is X_(:,a)^T and whose other rows vanish. Add

    (0,0,Q_a) tensor (N_a,0,0)
    + (N_a^dagger,0,0) tensor (0,0,Q_a^dagger).

Every added term has zero product because its factors lie in distinct summands; each pair is tensor self-adjoint. Hence normalization survives. The resulting nine-term perturbation gives exactly the independently prescribed phi and X. This is a global constructive proof, not a dimension guess. Exact rational complex examples, including zero and rank-one/rank-two X, verify the direct map and the expanded map. Composing two such perturbations stays in the same image.

**Geometry of the image.** Reshuffle the colour indices of H:

    R(H)_(Ia,Jb) = H_(Ja,Ib) = x_(Ia) x_(Jb),   x=vec(X).

Consequently R(H) is symmetric with rank at most one; conversely every such matrix is x x^T over C. This gives explicit algebraic constraints (all 2-by-2 minors of the reshuffled matrix vanish). Nonzero X and -X are the only coordinate duplication before gauge identification. The differential is injective for X nonzero: dx x^T+x dx^T=0 implies dx=0 by a nonzero diagonal coordinate followed by its row. At X=0 its differential vanishes.

The ordinary matrix H need not be rank one: rank-two X gives rank-four H in the exact examples. Therefore the old rank-two first-order counterexample never ruled out the correlated composite image. One must not impose ordinary rank-one H everywhere; that would be a different, smaller restriction.

Under SU(4) x SU(2)L x SU(2)R,

    phi -> U_L phi U_R^dagger,
    X -> U_4 X U_R^T,
    H -> (U_4 tensor U_R) H (U_4 tensor U_R)^T.

This supplies the covariant derivatives. Arbitrary extra seed Yukawas can change both the image and field count; no conclusion about their image is claimed here.

## 2. Derived kinetic terms and trace potential

Let Q=X^dagger X, z=tr Q=||X||^2, p2=tr Q^2, and u=tr(phi^dagger phi)/2. With the established 32-by-32 Euclidean finite Dirac embedding,

    Tr D^2 = 32u + 2z^2,
    Tr D^4 = 32u^2 + 8u z^2 + 2p2^2.

The trace kinetic convention is K=(1/2)Tr[(D_mu D_F)^2]. After pulling back to the independent fields,

    K = 8 tr[(D_mu phi)^dagger D_mu phi]
        + 2z tr[(D_mu X)^dagger D_mu X]
        + 2 |tr(X^dagger D_mu X)|^2.

For phi=sum u_A Q_A the first term is 16 sum(D_mu u_A)^2. The scalar target metric G is defined by K=(1/2)G_AB D_mu q^A D_mu q^B. At X=e4 tensor e0 it is diagonal: four weak entries 32; fourteen precursor entries 4; the real and imaginary coordinates along X have entries 8. Thus it is positive definite at every nonzero X. At X=0 the precursor metric vanishes and total rank is four. This is a singular cone vertex, not sixteen ordinary massless particles.

The identity behind the pullback is ||dH||^2=2z||dX||^2+2|tr(X^dagger dX)|^2, since reshuffling preserves the Frobenius norm. The induced target is intrinsically curved: a specified horizontal real two-plane at unit X has sectional curvature -1/4 with G=Tr(dD)^2, evaluated by the Gauss equation in `correlated_quantum.py`. Constant canonical field coordinates cannot flatten it everywhere.

Here fixed nonzero seed magnitudes are absorbed in phi and X; with dimension-one H, X has mass dimension one-half in this convenient coordinate convention. This is not a declaration of canonically normalized dimension-one elementary X fields. An overall positive spectral kinetic prefactor can be restored. The conclusions about image, signs and global minima do not rely on its chosen unit normalization.

On a flat spacetime background, the specified leading trace potential is

    V = c4(32u^2 + 8u z^2 + 2p2^2) - c2(32u + 2z^2), c2,c4>0.

The portal 8c4 u z^2 is present for the single quaternionic Higgs. There is no second independently adjustable doublet which must lose the portal. Curvature couplings and higher heat-kernel terms are not included in this flat-background truncation; this is not a derivation of a Lorentzian bosonic spectral action.

## 3. Exact vacuum result

Put t=z^2 and chi=p2/z^2 for nonzero X. The two nonnegative eigenvalues of Q imply 1/2<=chi<=1. The upper endpoint is rank-one X. The potential obeys the exact identity

    V + 8c2^2/c4
      = 32c4 [u-c2/(2c4)+t/8]^2
        + 2c2 t + c4(2chi^2-1/2)t^2.

Every term on the right is nonnegative, and c2>0 makes t=0 necessary for equality. Therefore the global minimum is

    X=0, u=c2/(2c4), Vmin=-8c2^2/c4.

The formula extends continuously to X=0 without defining chi there. A nonzero quaternionic phi locks SU(2)L and SU(2)R to their diagonal subgroup while leaving SU(4) intact. The unbroken Lie algebra is su(4)+su(2)diag, not the Standard Model. At the cone vertex ordinary perturbation theory in sixteen X coordinates is singular; no full particle spectrum is inferred there.

At the desired high-scale direction phi=0, X=r e4 tensor e0, stationarity requires r^4=c2/(2c4). The physically normalized mass-squared eigenvalues, including zero gauge directions, are

| Multiplicity | mass squared | Role |
|---:|---:|---|
| 4 | -7c2/4 | quaternionic Higgs instability |
| 6 | -2c2 | non-gauge precursor shape instability |
| 9 | 0 | broken gauge directions |
| 1 | 4c2 | positive radial mode |

The script verifies the full exact Hessian at c2=2,c4=1: {-7/2:4, -4:6, 0:9, 8:1}. Scaling and the displayed action give the general entries. An explicit accessible shape variation is X=e4 tensor e0+epsilon e1 tensor e1. Its exact potential at those units is -2-8epsilon^2+2epsilon^8, so the instability cannot be blamed on an ambient variation outside the correlated image.

A proposed simultaneous rank-one high-scale and Higgs condensate also fails: its interior stationarity equations give u=7c2/(12c4), t=-2c2/(3c4), outside t>=0. The equal-singular-value rank-two precursor stationary point has four negative Higgs directions, twelve gauge zeros and four positive modes (at the same units, {-2:4, 0:12, 8:4}). None supplies the required vacuum.

The old 56-negative-direction count concerned the unrestricted Majorana block. It must not be re-used here. The new negative result is smaller but decisive for this precise seed and trace action.

## 4. Quantum tests on the corrected space

The 80-field beta functions describe a different theory. For the present curved scalar target, quantum corrections must be computed from its pullback action, including derivative operators and the appropriate measure/counterterms. Keeping the fields constrained does not require keeping the tree spectral potential coefficients unchanged; new functions of the same constrained fields can be generated.

With canonical gauge kinetic terms and tr(T_a T_b)=delta_ab/2, compute the vector mass matrix directly from the induced metric:

    (M_V^2)_ab = G(k_a,k_b),

where k_a is the scalar variation generated by g_a T_a. The script cross-checks this against Tr(delta_a D delta_b D). In a gauge with phi=a I and X having real singular values x,y, u=a^2, z=x^2+y^2, d=x^2 y^2=det Q. Define L=5g4^4+4g4^2 gR^2+2gR^4. The complete gauge logarithmic polynomial is

    Tr M_V^4 = 192u^2(gL^2+gR^2)^2
      + 64u gR^4(z^2-d)
      + 3L z^4 - 8L z^2 d + 16(g4^2+gR^2)^2 d^2.

The ordinary Landau-gauge/MSbar vector contribution is 3/(64pi^2) times the sum of m_V^4[log(m_V^2/mu^2)-5/6]. For a primary-source implementation of this determinant convention see [PhaseTracer2](https://doi.org/10.1140/epjc/s10052-025-14258-y). The corrected matrices and polynomial above are this work's calculation. The pure SU(2)L term reproduces 16pi^2 beta_lambda=9gL^4/8 in the single-doublet normalization.

At phi=0, X unit rank one, vector masses squared are g4^2 (six), gR^2 (two), 3g4^2+2gR^2 (one), and zero (twelve). This independently checks the nine broken high-scale gauge generators.

**Closure failure.** The tree precursor quartic in composite H is 2c4(x^4+y^4)^2. The gauge logarithmic polynomial contains the absent monomial x^6 y^2 with positive coefficient 4(5g4^4+4g4^2gR^2+2gR^4). Even the separate gL^4 contribution changes only the Higgs quartic, violating the rank-one spectral quartic ratio under constant field rescalings (tangency residual -6 before the common loop factor). Thus generic gauge corrections cannot be represented simply by the same two trace coefficients and constant field normalizations. This does not establish failure of every conceivable generalized spectral action or quantum geometric prescription, nor compute all curved-target counterterms.

**Stationary-saddle determinant.** At c2=2,c4=1,g4=gL=gR=1, the scalar/vector/physical-Weyl-fermion contributions to Str M^4 are respectively 209, 99, -2, totaling 306. The fermion factor accounts for the particle/antiparticle doubling of D. The tachyonic scalar mass-fourth sum is 145, so the ordinary determinant has imaginary-part magnitude 145/(64pi) with a conventional logarithm branch. This records the instability; it is not a stable-vacuum Higgs mass, a pole calculation or a physical decay-rate prediction. The scalar and fermion counts at this stationary point supplement, rather than replace, the general vector functional.

There is consequently no justified repeat of a physical light-singlet mass fit, threshold matching or full Pati-Salam running around the desired vacuum within this strict action. The absence of that vacuum is an explicit result, not an unfinished parameter scan. Radiative symmetry breaking with a specified boundary prescription remains a different calculation; small-loop control cannot be assumed to reverse the order-one tree instabilities demonstrated here.

## 5. What changes in the research programme

1. The immediate field-count ambiguity is resolved for the precise seed: use the 20-coordinate correlated image for its geometric branch, and label the 80-coordinate model as an independent EFT throughout.
2. The earlier portal-loss argument and 80-field heavy-loop ratio cannot decide this corrected branch. The Higgs does retain its interaction, but the strict action still selects the wrong vacuum.
3. The next dynamical question is which justified seed/action or quantum boundary prescription changes that selection while respecting the actual fluctuation space. The existing realistic-flavour operator menu is relevant because the tested seed is highly degenerate; its actual image must be reconstructed before importing any spectrum or beta functions.
4. A general constrained EFT can use the derived 20-coordinate field space and additional invariant interactions. That is legitimate model construction, but their coefficients and any light-mass protection remain extra input until derived.

No canonical file, numbered gate or predictions ledger has been changed, and no result has been promoted.

## Reproducibility and defects corrected

- `correlated_model.py`: normalized perturbations, Dirac embedding and common exact utilities.
- `correlated_exact.py`: final output `correlated_exact_run3_output.txt` (42 checks). Initial rectangular matrix units mistakenly used the square E helper, making the sparse X0 and tangent units 4-by-4. The first two logs expose the mismatch; it was corrected with an explicit 4-by-2 constructor and all checks rerun.
- `correlated_vacuum.py`: final output `correlated_vacuum_run3_output.txt` (10 checks). The first symbolic solver rejected the negative formal stationary t because t had been declared positive; t was made real and physical inequalities imposed afterward. Full degree-eight expansion was then interrupted for excessive cost and replaced by an invariant chain-rule Hessian, independently checked on all coordinate directions. Its interrupted log and source are retained.
- `correlated_quantum.py`: final output `correlated_quantum_run4_output.txt` (13 checks). A structural dictionary comparison of equivalent symbolic eigenvalues was replaced by expanded residuals. JSON saving initially rejected symbolic eigenvalue keys; recursive string conversion of keys fixed serialization. All numerical identities survived the reruns. A nonexecuted comment anticipating positive sectional curvature was corrected after the exact result was negative; the executed test required nonzero curvature and passed unchanged.

All computations ran in the foreground with complete printed logs. The frozen criteria above the protocol marker were not changed after the first run.
