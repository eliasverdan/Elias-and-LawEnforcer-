# Geometry-to-dynamics bridge: upstream source audit

9 September 2026. Independent read-only audit of existing arguments, with this new companion note as its only file change. No prior gate is rerun or rewritten, and no new physical construction is proposed. The anchors below refer to the inspected files and line numbers on this date.

**Verdict.** The metric bundle supplies genuine conditional geometry, a compact algebra type and spinor representation, and a reusable principal-bundle carrier in the induced topological sector. It does not yet supply the independent physical connection or its complete dynamics. That conclusion should be stated as the actual construction boundary. The stronger historical claim that a metric cannot admit a natural connection with a structure group larger than its Lorentz/rotation group is not established by Gate 538's arithmetic, and is false under ordinary connection covariance. Its additional orbit-reach hypothesis must not be conflated with covariance.

## 1. What is derived, and what has already been chosen

The canonical starting point assumes an oriented, time-oriented spin four-manifold. Its time-oriented Lorentz-metric bundle and vertical tangent are defined, and the invariant DeWitt family is classified. The exact member lambda=-1/2 remains a selector. The inertia (6,4) holds throughout lambda<-1/4, so the compact-algebra result does not itself select the exact member. The current normalization is scalar curvature -9 on actual metric variations; the older -36 belongs to the generator metric smaller by four. These facts and distinctions are explicit in [the foundation contract, lines 118–124](</<repo>/canon/FOUNDATION_CONTRACT_v94.md:118>) and [the normalization correction](</<repo>/canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md:23>).

Given this signature, the maximal compact Lie-algebra type is so(6)+so(4), equivalently su(4)+su(2)+su(2). The positive half-spin module branches into (4,2,1)+(conjugate 4,1,2). These are real representation-theoretic results. They establish candidate quantum-number slots, not a propagating chiral field, its multiplicity, or a selected physical gauge theory. A compact reduction, global gauge/line data and the physical field are separately marked inputs in [K1-ALG through E1-PHYS](</<repo>/canon/FOUNDATION_CONTRACT_v94.md:126>).

Three group actions must remain distinct: orthonormal rotations of a tangent-frame metric; isometries of the curved metric fibre; and an independent physical gauge action on coefficient fields. The compact tangent-frame algebra is not automatically an isometry group of that fibre. The maintained [C2-ACTION correction](</<repo>/canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md:24>) explicitly rejects that identification. In particular an O'Neill reduction requires an actual isometric group action and submersion data, not only a matching Lie-algebra name.

## 2. Gate 603 supplies a sound, restricted selector obstruction

The exact argument is local isotropy. A future unit observer assigned naturally to a flat Minkowski germ must be fixed by its proper-orthochronous Lorentz isotropy. That isotropy has no nonzero fixed vector or covector. Its commutant on the standard vector module is scalar, so no invariant rank-one timelike or rank-three spatial projector exists. The flat germ retains that symmetry at every finite jet order. This rules out a universal finite-order local observer selector on a domain containing the flat germ. It does not rule out choices on restricted classes, nonlocal prescriptions, matter clocks or a dynamically supplied extra field. See [Gate 603, tests T1–T3](</<repo>/gates/600-699/LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md:72>), particularly [the finite-jet argument and exclusions](</<repo>/gates/600-699/LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md:96>).

The ADM/HDA route consequently remains conditional. A supplied normal, canonical momentum space, momentum-to-fibre bridge and hypersurface-deformation/HKT premises give the stated lambda=-1/2 Hamiltonian match. Restricting the metric family and applying the momentum bridge alone transport every lambda. [The actual input list](</<repo>/gates/600-699/LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md:53>) and [tests T4–T5](</<repo>/gates/600-699/LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md:109>) show why this is an alternative physical premise package, not a metric-only deduction or removal of all selectors. This audit credits the flat-germ obstruction independently of Gate 538.

## 3. Gate 596 earns an actual carrier credit

For a physical metric section s_g, the pulled-back vertical bundle is

\[
V_g=s_g^*VY\simeq\operatorname{Sym}^2T^*X.
\]

Its full spin-frame bundle admits the selected maximal-compact reduction

\[
K_\Delta=(\operatorname{Spin}(6)\times\operatorname{Spin}(4))/\langle(-1,-1)\rangle.
\]

Identifying this reduction with the physical principal bundle reuses a carrier that would otherwise have been independently declared. The source construction and its explicit arbitrary-connection step are at [Gate 596, lines 152–188](</<repo>/gates/500-599/MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md:152>).

The topology credit is substantive. The splitting-principle calculation gives w1(Sym²E)=w1(E) and w2(Sym²E)=w1(E)² for rank-four E, so the total vertical spin obstruction vanishes on oriented X. That alone would not prove a product-cover lift. The corrected argument separately uses TX=1+H and

\[
V_-\simeq1+H,\qquad V_+\simeq1+\operatorname{Sym}^2_0H,
\qquad w_2(V_-)=w_2(V_+)=w_2(TX).
\]

The already assumed spacetime spin structure therefore induces a compatible product lift. There is no demonstrated need to charge an additional independent spin choice merely because abstract lifts form a torsor. Both the positive calculation and its induced-sector restriction are written at [lines 199–269](</<repo>/gates/500-599/MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md:199>), and incorporated in [the monolith's vertical-frame proposition](</<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:4298>).

What this earns is q_P:1 to 0. It does not select the compact reduction, connected global form, genuine lines/theta data, arbitrary connection, propagating field or action. The source explicitly requires adding A in the affine space of all connections on the selected bundle. Its claim of a least package is relative to the declared A1–A7 target, credit rules and componentwise ordering; it is not an absolute uniqueness or physical-selection theorem. See [the credit tests](</<repo>/gates/500-599/MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md:411>) and [the corrected result](</<repo>/gates/500-599/MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md:782>).

## 4. What the inspected connection arguments actually support

The direct Levi-Civita construction is restrictive for a precise reason: on Sym²T*X it acts through the induced representation rho(so(1,3)), a six-dimensional Lie algebra. Relative to the declared Cartan splitting, its intersection with the compact algebra is the three spatial rotations. The universal first-jet construction displayed in the manuscript pulls back to that same Levi-Civita connection because its contact form vanishes on a holonomic metric jet. These are concrete failures of the supplied construction to generate 21 independent compact gauge directions. See [the induced-holonomy argument](</<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:4748>) and [the holonomic pullback formula](</<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:4776>).

Gate 538 tries to generalize this into a numerical bound. Its definition N3 says the differential of g->A[g] must contain a generic gauge-orbit tangent. That is a **reach/surjectivity premise**, not the ordinary transformation law of a geometrically defined connection. [N1–N3 are at lines 47–55](</<repo>/gates/500-599/NATURALITY_BOUND_GENERAL_GATE_v94.md:47>). The argument then subtracts n diffeomorphism functions from n(n+1)/2 metric functions and compares the remainder with dim G.

There are three issues with treating this as the advertised universal theorem:

- [Lines 60–63](</<repo>/gates/500-599/NATURALITY_BOUND_GENERAL_GATE_v94.md:59>) do not establish the quotient/transversality needed to remove all diffeomorphism directions from the relevant image. In a local trivialization, the identity L_xi A=i_xi F+D_A(i_xi A) already shows that a diffeomorphism variation need not be disjoint from a gauge variation. Functional component arithmetic is not a substitute for that operator argument.
- The reducible-orbit count at [lines 64–67](</<repo>/gates/500-599/NATURALITY_BOUND_GENERAL_GATE_v94.md:64>) treats a stabilizer as dim H arbitrary functions. Stabilizers of a connection satisfy D_A epsilon=0; locally a parallel solution is determined by a point value. They are not arbitrary H-valued functions. Reducibility, holonomy reduction and gauge stabilizer must not be conflated.
- The claimed Levi-Civita saturation is checked only by the equality n(n+1)/2-n=dim so(n). [The checker, lines 90–101](</<repo>/scripts/538_naturality_bound_general.py:90>) never checks that Levi-Civita satisfies N3. Changing an orthonormal frame changes the connection coefficients while holding the geometric metric fixed; that transformation is not itself a variation of the metric argument. Equality of dimensions cannot prove the asserted reach property.

An exact counterexample clarifies the scope. On an oriented Riemannian four-manifold, E=Sym²T*X has rank ten and induced positive metric tr(g^-1 h g^-1 k). Its Levi-Civita-induced derivative

\[
\nabla^E h=dh-\Gamma^t h-h\Gamma
\]

is a local, diffeomorphism-natural metric connection on the **full SO(10) frame bundle**, whose structure group has dimension 45>6. It transforms as an ordinary SO(10) connection, while its holonomy is confined to the induced SO(4) image. The Lie-algebra representation is faithful; the group representation on Sym² has kernel containing +/-I. If group faithfulness is desired, TX+Sym²T*X supplies it with a rank-fourteen SO(14) frame bundle. The Lorentzian counterpart is the very DeWitt bundle in this programme, with structure group SO(6,4) of dimension 45 and an induced restricted-holonomy connection.

These examples refute the broad prose that Levi-Civita's rotation/Lorentz structure group is the largest structure group admitting a natural metric-derived connection. They do **not** meet N3 and therefore are not counterexamples to a properly formulated N3-conditional reach theorem. They also do not generate 21 independent Yang–Mills fields. The present audit finds that Gate 538's stronger conditional numerical/saturation claim needs a proper proof and precise identifications before being reused; its arithmetic certificate is insufficient.

The safe conclusion is therefore: **the inspected metric and induced-carrier constructions do not supply the arbitrary physical connection used downstream.** This is not a universal no-go against every geometric parent, enlarged field ontology, restricted background construction, nonlocal mechanism or emergent theory. The manuscript's [independent-connection scope remark](</<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:4821>) correctly keeps A as physical input, but its finite-jet language should not be enlarged using Gate 538's unsupported saturation wording.

## 5. Gate 539: conditional kinetic information, not complete dynamics

Gate 539 credits a genuine narrower result: with an independent connection and the specified representation already supplied, the invariant trace form is computable, and a specified elliptic operator produces gauge kinetic terms. Its source script 512 computes tr16(Sigma_A Sigma_B)=-4 delta_AB and the resulting Omega²/12 heat-coefficient summand. See [the actual calculation](</<repo>/scripts/512_killing_reduction_and_gauge_kinetic_term.py:105>) and [its output coefficient](</<repo>/scripts/512_killing_reduction_and_gauge_kinetic_term.py:137>).

Script 517 separately evaluates the full E²/2+Omega²/12 expression for a supplied four-dimensional twisted Dirac operator, including the spin trace, and obtains the positive logarithmic induced gauge term with explicit scale and generator conventions. See [the operator formula](</<repo>/scripts/517_emergent_gauge_induced_kinetic_term.py:330>) and [the induced matching coefficient](</<repo>/scripts/517_emergent_gauge_induced_kinetic_term.py:386>). These are compatible pieces of conditional operator theory; the Omega² summand alone is not the full physical Dirac coefficient.

The historical sentence claiming the “complete normalisation” with only existence as input is too strong: [Gate 539, lines 110–112](</<repo>/gates/500-599/ROUTE_A_POSITIVE_GATE_v94.md:110>). Operator, trace/profile, scale, reduction, bare and finite matching terms remain needed. A contribution to kinetic renormalization does not select an entire action or produce the missing field. The current contract makes this conditionality explicit in [S1-SA and S2-LOCAL](</<repo>/canon/FOUNDATION_CONTRACT_v94.md:138>). Gate 539 also records a failed historical coupling benchmark; neither that numerical failure nor its scope was re-evaluated here, and it is not an all-parent exclusion.

## 6. The earliest unclosed bridge

There are two distinct upstream choices: first, the exact metric member and physical polarization/reduction; second, promotion of the available frame/representation carrier into a theory with an independently variable gauge connection and propagating matter. Gate 596 genuinely reduces the bundle-carrier assumption. Gates 603 and the explicit Levi-Civita pullback identify limits of particular selection/construction routes. Gate 539 supplies conditional kinetic information once the independent field and operator are given.

No inspected source closes the remaining promotion by deriving the physical configuration space and action from the metric ontology. Equally, the inspected sources do not justify replacing that missing bridge with a universal impossibility claim. A defensible programme summary should credit the induced carrier, retain the independent connection/action premises, and separate the sound flat-germ and induced-holonomy obstructions from the unproved general counting/saturation assertion.
