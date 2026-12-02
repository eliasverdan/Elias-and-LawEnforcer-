# Independent review: competing flavour orientations

Date: 2026-09-09. New research branch; no change to the reference action or previous results.

## 1. Conclusions and scope

The original independent-family symmetry admits a useful obstruction: adding only one Hermitian frame on each side of a rank-one bridge does not yield an isolated noncommuting minimum through a general renormalizable local invariant potential. A different, explicitly declared symmetry class does admit an open region of competing orientation minima. It uses common family conjugation, a charged nilpotent rank-one bridge at J, and two Hermitian fields at Fs. This is a classical and conditional Gaussian construction. Quantum anomaly cancellation, the complete coupled vacuum, and a physical second-family mass are separate requirements.

The new branch changes the symmetry and selected scalar branch. It does not invalidate the previous alignment obstruction under its previous assumptions. An angle determined by couplings is not a parameter-free flavour prediction.

## 2. Bounded obstruction with independent family groups

Let Y map B to A, transforming as U_A Y U_B^dagger, and let A and B be one Hermitian matrix in the respective family spaces. At fixed eigenvalues of A and B and fixed rank-one Y=s a b^dagger, the general renormalizable orientation-dependent invariants reduce to linear combinations of

    a† A a, a† A² a, b† B b, b† B² b,
    (a† A a)(b† B b).

Singlet traces only alter their coefficients. The mixed expression comes from Tr(Y† A Y B); expressions quadratic in either overlap alone require more than four elementary fields. In eigenbases of A and B, the orientation potential is bilinear in two probability vectors p_i=|a_i|² and q_j=|b_j|². A minimum therefore exists at a product vertex of the two simplices. A nonvertex stationary minimum can only be tied along a face, rather than strictly selected in an open coefficient region. This statement fixes the spectra and field content; it is not a global no-go for additional fields or higher-dimensional operators.

Placing independent noncommuting matrices on both sides at J also removes the intended locality protection: a local mass covariant A_J Y B_J can act outside the original left and right rank-one ranges. The projected correction can lift rank. Merely exhibiting a local scalar frustration potential does not establish a separated finite mass mechanism.

## 3. Common-family nilpotent bridge: a different protected local stratum

Declare common U(3), and a relative phase under which

    Y -> z U Y U†,   H_A -> U H_A U†,   H_B -> U H_B U†.

For the convention bar(psi_A) Y psi_B, take psi_A neutral and psi_B of charge -1. All other existing coefficient fields must transform compatibly with their actual source bilinears. Their local invariant potentials must leave no additional symmetry-breaking condensate at J. The original target selector does not automatically meet these requirements.

An explicit target-free bridge potential is

    V_Y = lambda (q-s²)² + kappa (q²-Tr[(YY†)²]) + xi |TrY|²,
    q=TrYY†,     lambda,kappa,xi,s² > 0.

Each term is nonnegative. Simultaneous zero requires one nonzero singular value s and TrY=0. Thus every minimum is Y=s a b† with unit a,b and a†b=0. These are one orbit under common conjugation and the relative phase. No family direction or angle is inserted. The orbit has dimension seven; the exact real 18-coordinate Hessian has seven orbit zeros and eleven positive normal directions at positive unit coefficients. Positive normal gaps are stable under sufficiently small invariant perturbations.

At a=e1,b=e2, Y=s E12. The residual transformations include arbitrary diagonal U with z=exp(i(phi_b-phi_a)). A charge-one mass tensor M transforms entrywise by exp(i(phi_b-phi_a+phi_i-phi_j)); invariance for all three phases permits only M_ab. Consequently any symmetry-covariant local mass function evaluated on this sole condensate is proportional to Y, including arbitrary polynomial counterterms. This proof is stronger than a list of low-degree words. For example TrY I is allowed but vanishes here, YY†Y=s²Y, and Y²=0. If the relative phase restriction is discarded, Y† becomes an allowed independent mass structure and the conclusion fails.

An exact Z_N relative symmetry is algebraically sufficient for N>=3. The continuous residual family phases first remove all entries connecting the a,b plane to its complement; a compensating discrete transformation removes diagonal entries and E_ba, whose residual phases are z and z². N=2 fails because E_ba survives. This is an algebraic statement, not an anomaly-cancellation result. Discrete symmetries can allow extra scalar terms such as TrY³ for Z_3; their effects on normal stiffness must be retained rather than silently treating the discrete potential as identical to the U(1) potential.

## 4. Exact geometry of the competing projector limit

On the rank-two far strata write C_A=I-u u†, C_B=I-v v†, with t=|u†v|². Their commutator norm is

    ||[C_A,C_B]||_F² = 2t(1-t).

The nilpotent bridge fixes orthogonal a,b. Define x=1-|a†u|² and z=1-|b†v|². Then

    x+z >= 1-sqrt(1-t).

Proof: for P=u u† and Q=v v†, the largest eigenvalue of P-Q is sqrt(1-t). Therefore

    <a|P|a>+<b|Q|b>
      = <a|(P-Q)|a>+<a|Q|a>+<b|Q|b>
      <= sqrt(1-t)+TrQ.

The bound is attained by symmetric rotations inside the a,b plane: u=cos(beta)a+sin(beta)b and v=sin(beta)a+cos(beta)b, with 0<=beta<=pi/4. Then t=sin²(2beta), x=z=sin²(beta). This also proves the inequality in three complex dimensions; it does not assume real vectors to obtain the bound.

For equal positive leading fermion alignment weights alpha and an attractive commutator coefficient gamma, the reduced potential is

    F(t) = -2 gamma t(1-t) + alpha [1-sqrt(1-t)].

It is strictly convex because F''=4gamma+alpha/[4(1-t)^(3/2)]>0. Its unique minimum is interior exactly when gamma>alpha/4. This is an open coefficient inequality and contains no prescribed target angle. On this minimum both x and z are positive. The limiting equality gamma=alpha/4 is a critical boundary, not part of the robust region.

The fixed radial strata and leading linear graph-force assumptions matter. The result is not a proof that the entire finite-coupling graph determinant has this form.

Unequal positive linear weights can in fact be handled exactly. For alpha x+beta z, the constrained minimum is

    C(t) = [alpha+beta-sqrt((alpha+beta)²-4 alpha beta t)]/2.

Replace P-Q in the proof above by alpha P-beta Q. Its maximal eigenvalue is [alpha-beta+sqrt((alpha+beta)²-4alpha beta t)]/2, and equality is attained by orthogonal eigenvectors within the u,v plane. Consequently -2gamma t(1-t)+C(t) is strictly convex, with

    C'(t)=alpha beta/sqrt((alpha+beta)²-4alpha beta t),
    C''(t)=2alpha²beta²/[(alpha+beta)²-4alpha beta t]^(3/2).

Its unique minimum lies in 0<t<1 exactly when gamma>alpha beta/[2(alpha+beta)]. Both x and z are then positive. To see the latter, write u=cos(r)a+sin(r)b and v=sin(s)a+cos(s)b with r+s=arcsin(sqrt(t)); minimizing alpha sin²(r)+beta sin²(s) gives an interior r,s because its derivatives at the two endpoints have opposite signs. A large weight ratio makes one overlap small, but does not force it to vanish. This exact leading-force extension is useful because the registered graph's two alignment slopes differ by many orders of magnitude.

## 5. Allowed operators and full scalar directions

Common U(3) permits Tr(H_A H_B), mixed cubic terms, and mixed quartics. On fixed projector strata their orientation contribution is a general polynomial c0+c1 t+c2 t². Hence it is not consistent to call the commutator coefficient the only allowed angular parameter. A simple open sufficient region for the leading reduced problem is c2>0 and c1<-alpha/2: the total angular potential is strictly convex with negative derivative at zero and positive divergent derivative at one. Small allowed operators preserve this region; large coefficients can destroy it.

The scalar author's new local potential uses

    sum_i {lambda Tr(Phi_i²-h Phi_i)² + eta(TrPhi_i²-2h²)²}
      + rho TrPhi_A² TrPhi_B² - gamma ||[Phi_A,Phi_B]||².

The Frobenius inequality ||[A,B]||²<=2 TrA² TrB² implies boundedness for rho>2gamma>0. The unmixed rank-two Hessian has four orbit zeros, four eigenvalues 2lambda h², and one radial eigenvalue 2(lambda+8eta)h². The added interactions generally shift all radial equations, so exact projectors are not the full-field solution. The author's full 18-variable numerical witness appropriately reports near-projector eigenvalues, seven common-orbit zeros, and eleven positive normal eigenvalues. It is a numerical local-stability diagnostic, not a directed interval or global-minimum certificate. It also contains no fermion determinant until the latter is explicitly added.

Scalar fluctuations and field normalization must be recomputed at the new minimum. The previous rank-one far witness's mass coefficient cannot be reused. Small normal shifts can be controlled by a positive radial gap, but an error estimate must accompany any use of the constrained expression as an approximation to the full field problem.

## 6. Locality and quantum symmetry remain explicit conditions

Both far Hermitian fields are gauge singlets, so their common-family mixed scalar potential is permitted at Fs. The full Pati-Salam endpoint gauge symmetry still forbids a direct local Psi_L/Psi_R mass there. At J the residual argument in section 3 preserves rank one, provided no other local condensate breaks it. Thus this new symmetry assignment can preserve the intended communication requirement. It uses the existing Y, H_F,L and H_F,R fields; it introduces new interaction restrictions, not new fields.

There is no anomaly-free quantum symmetry certificate yet. Calling the entire five-dimensional Psi_R phase a vector transformation does not by itself prove that the chiral boundary theory or its regulated graph domain has an anomaly-free phase. In orbifold theories, localized anomalies can exist even when zero modes are absent; this is an instructive warning, not a calculation for this graph. See [Scrucca et al., Anomalies in orbifold field theories](https://arxiv.org/abs/hep-th/0110073).

For an isolated four-dimensional Spin x Z_N chiral carrier representation, Hsieh's condition is (N²+3N+2) Delta s3=0 mod 6N and 2 Delta s1=0 mod N. Under the *conditional* simplified count of 24 same-chirality unit-charge components, Z_3 fails the cubic condition, whereas Z_4 passes these two pure/gravitational conditions. Passing these arithmetic tests is not full anomaly cancellation. See [Hsieh, Discrete gauge anomalies revisited, equation (1.2)](https://arxiv.org/abs/1808.02881).

There is a stronger conditional obstruction to this simple discrete fix. If these carriers are precisely three right-handed (4,1,2) multiplets, with all A carriers neutral, an SU(4) instanton has six charged fundamental zero modes: two per family. Invariance of its measure requires N to divide six. The only N>=3 possibilities are N=3 and N=6; both fail the pure cubic arithmetic above for Delta s3=24. Thus the isolated untwisted four-dimensional representation does not supply an anomaly-free Z_N of the required order. This is not a theorem for the actual graph: its complete carrier representation, admissible gauge backgrounds/global quotient, localized anomalies and any existing inflow must be calculated before importing that conclusion. No additional inflow term is supplied here.

Nor does a nonzero 't Hooft anomaly of a global symmetry alone prove explicit breaking: it can instead obstruct gauging and require anomaly matching. An anomaly with dynamical gauge fields has a different implication for the Ward identity. The present audit does not conflate these cases, add unprovided inflow terms, or claim a quantum-gravity completion.

## 7. Acceptance conditions for the integrated result

Accept the branch as a constructive classical/conditional Gaussian orientation mechanism if the report retains: its changed symmetry assumptions; the exact or quantitatively controlled graph force; full normal scalar stability; all residual orbit zero modes; allowed competing counterterms; and conditional quantum symmetry status. A finite nonzero radiative mass requires the new vacuum's actual normalized propagators and vertices. Neither that mass nor a mass ratio is established by the geometric lemma alone.

The accompanying checker establishes the finite-dimensional algebra, the nilpotent normal Hessian, the geometric saturation, the convexity condition, and the limited discrete arithmetic. It does not certify the complete graph vacuum or anomalies.
