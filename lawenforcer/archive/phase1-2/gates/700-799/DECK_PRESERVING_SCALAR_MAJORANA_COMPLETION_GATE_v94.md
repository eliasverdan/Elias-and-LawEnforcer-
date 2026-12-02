# Deck-preserving scalar/Majorana completion model-freeze gate (v94)

**Gate:** 742  
**Date:** 2026-08-28  
**Certificate:** `scripts/742_deck_preserving_scalar_majorana_completion.py`  
**Consumes:** Gates 308, 342, 736, 740 and 741  
**Exit:** **S — DECLARED MODEL FREEZE.**

## 0. Outcome

A minimal-plus-mediator scalar/Majorana hypothesis is now frozen well enough
to be falsified by vacuum, spectrum and RG calculations. Its active scalars
are

\[
 \Phi\sim(1,2,2),\qquad
 \Delta_0\sim(4,1,2),\qquad
 X_R\sim(10,1,3)
\]

for

\[
 G_{\rm PS}=[SU(4)\times SU(2)_L\times SU(2)_R]/\mathbb Z_2.
\]

Here (X_R) is a complex scalar Majorana mediator. The subscript is a sector
label: it is **not** the broken leptoquark vector (X_\mu) in Gate 342.

The decisive choice is an all-left-Weyl convention,

\[
 L_i\sim(4,2,1),\qquad R^c\sim(\bar 4,1,2).
\]

Then both

\[
 \frac12 y^X_{ij}R^c_iR^c_jX_R,
 \qquad
 \mu_X X_R^\dagger(\Delta_0\Delta_0)_{(10,3)}
\]

are gauge invariant. Integrating out (X_R) gives the first allowed
Majorana carrier (R^cR^c\Delta_0\Delta_0), as Gate 308 requires. All
prospective VEVs are deck neutral, so the completion retains the exact
texture-zero theorem.

This is a **declared model**, not a derivation from the metric bundle. Exit S
means that its field, representation, charge, operator and exclusion choices
are no longer ambiguous. It does not assert a stable vacuum, a viable
spectrum, proton safety or a closed numerical RG flow.

## 1. Representation and convention firewall

Use lower (SU(4)) indices for (R^c_{A\dot a}\in\bar4), upper indices for
(\Delta_0^{A\dot a}\in4), and a symmetric tensor
(X_R^{AB,(\dot a\dot b)}\in(10,3_R)). Then

\[
 \operatorname{Sym}^2(\bar4,2_R)\supset(\overline{10},3_R),
 \qquad
 \operatorname{Sym}^2(4,2_R)\supset(10,3_R).
\]

The first contracts with (X_R), the second with (X_R^\dagger). In
(SU(4)) centre-charge language,

\[
 3+3+2=8=0\pmod4,
 \qquad 2+1+1=4=0\pmod4.
\]

The symmetric (SU(2)_R) doublet product is the triplet and
(3\otimes3\supset1). Every active representation also descends to the
faithful central quotient.

Gate 342 writes a four-component right-handed field (F_R\sim(4,1,2)).
Charge conjugation gives the left-Weyl (R^c\sim(\bar4,1,2)) used here. If
an un-conjugated (4) is instead called a left-Weyl (R^c), the
representation that repairs (RRX) spoils (X^\dagger\Delta\Delta), or
vice versa. The certificate rejects that mismatch.

Gate 308 decomposes

\[
 \operatorname{Sym}^2(2_R,4)=(3_R,10)\oplus(1_R,6).
\]

This model selects the ((3_R,10)) carrier and does not add a fundamental
((6,1,1)) mediator.

## 2. Frozen field and charge ledger

| object | Lorentz type | (G_{\rm PS}) representation | total deck charge | multiplicity/normalization | VEV status |
|---|---|---|---:|---|---|
| (A_\mu^{4,L,R}) | gauge vectors | adjoints | 0 | canonical gauge terms | none |
| (L_{\tau,\mu,e}) | left Weyl | ((4,2,1)) | ((0,1,2)) | regular family triple | none |
| (R^c_{\tau,\mu,e}) | left Weyl | ((\bar4,1,2)) | ((1,2,0)) | regular family triple | none |
| (Phi) | complex scalar | ((1,2,2)) | 0 | one canonical field; 8 real components | electroweak VEV only in (h_{125}) |
| (Delta_0) | complex scalar | ((4,1,2)) | 0 | one canonical field; 16 real components | rank-one PS-breaking target |
| (X_R) | complex scalar | ((10,1,3)) | 0 | one canonical field; 60 real components | neutral component may be induced |

The VEV-carrying scalar is specifically the family-shifted neutral copy

\[
 q_W(\Delta_0)=2,\qquad
 q_{\rm fam}(\Delta_0)=1,\qquad
 q_{\rm diag}(\Delta_0)=0.
\]

Its stabilizer is the full (mathbb Z_3). The unshifted charge-two copy has
only the identity in its stabilizer and is not this model. Other character
copies are absent as propagating fields. All declared VEVs have total charge
zero; there is no charged coefficient line or hidden deck-breaking spurion.

## 3. Deck masks and independent coefficients

This section uses two left-Weyl fermions. The Dirac monomial is
(L_iR^c_j\Phi), not the visually similar four-component
(\bar F_{Li}\Phi F_{Rj}). Consistent charge conjugation makes the two
notations equivalent.

For (q(\Phi)=0), (q(L_i)+q(R^c_j)=0\pmod3) gives

\[
 Y_{\rm mask}=\begin{pmatrix}0&0&a\\0&b&0\\c&0&0\end{pmatrix}_{(\tau,\mu,e)}.
\]

For (q(X_R)=0), the symmetric Majorana rule gives

\[
 y^X=\begin{pmatrix}0&y_\alpha&0\\y_\alpha&0&0\\0&0&y_\beta\end{pmatrix}.
\]

The complex (y_\alpha) and (y_\beta) are independent. Neither deck
covariance nor the mediator imposes (y_\alpha=y_\beta), and therefore it
does not impose (M_{\tau\mu}=M_{ee}).

## 4. Majorana matching

In the displayed sign convention,

\[
 \begin{aligned}
 \mathcal L\supset{}&-M_X^2X_R^\dagger X_R\\
 &-\left[\frac12y^X_{ij}R^c_iR^c_jX_R
 +\mu_X X_R^\dagger(\Delta_0\Delta_0)_{(10,3)}
 +\mathrm{h.c.}\right].
 \end{aligned}
\]

Here (y^X) is dimensionless and ([\mu_X]=1). Tree elimination at leading
external momentum gives

\[
 \mathcal L_{\rm EFT}^{(5)}\supset
 \frac12 C^{(5)}_{ij}R^c_iR^c_j
 (\Delta_0\Delta_0)_{(10,3)}+\mathrm{h.c.},
 \qquad
 C^{(5)}_{ij}=-\frac{y^X_{ij}\mu_X}{M_X^2}.
\]

The overall sign follows the displayed convention; the scaling and matrix
support are invariant. With

\[
 \langle\Delta_0\rangle=w\,e_{R,+}\otimes e_\ell,
\]

one has (M_R=C^{(5)}w^2), up to the explicitly normalized Clebsch map, or
equivalently an induced neutral (X_R) VEV in the full theory. Cross-couplings
replace bare (M_X^2) by the background Hessian eigenvalue. Gate 743 must
calculate it; the decoupling formula is not blindly used when (M_X\sim w).

## 5. Scalar action and honest operator scope

Above the (X_R) threshold, the model contains **all independent local
Lorentz-scalar operators of engineering dimension at most four** invariant
under (G_{\rm PS}\times\mathbb Z_3) for exactly the fields in section 2.
Every allowed coefficient is independent unless a later symmetry is added.

The mandatory scalar sub-block is

\[
 \begin{aligned}
 V\supset{}&\lambda_\Delta(r-w^2)^2+\kappa_\Delta q
 +M_X^2X_R^\dagger X_R\\
 &+\left[\mu_X X_R^\dagger(\Delta_0\Delta_0)_{(10,3)}
 +\mathrm{h.c.}\right],
 \end{aligned}
\]

where

\[
 r=\operatorname{Tr}\Delta_0^\dagger\Delta_0,
 \quad q=\frac12\left[r^2-
 \operatorname{Tr}(\Delta_0^\dagger\Delta_0)^2\right].
\]

The complete potential also contains every independent (Phi)-only,
(X_R)-only and mixed invariant, including holomorphic invariants where they
exist. The Gate-342 expression is a target sub-block, not permission to set
other allowed couplings silently to zero.

No symbol (V_{\rm ct}) is used to pretend that enumeration has been done.
The invariant space is a finite definition of the model, but its independent
contraction basis count is not asserted by Gate 742. Gate 743 must produce
that basis and show that the desired vacuum occupies a nonempty region.
Until then, no complete scalar beta system or one-loop determinant is
licensed.

Below (X_R), tree matching generates the displayed dimension-five
Majorana carrier. If a resolved PS interval exists between (M_X) and (w),
Gate 744 must enumerate the **full** symmetry-allowed dimension-five mixing
basis. Running only the tree-generated coefficient is forbidden.

Thresholds occur at actual mass eigenvalues; no common threshold is assumed.
Conditional perturbative work uses canonical fields, dimensional
regularisation and (overline{\rm MS}).

## 6. Frozen light-Higgs identity

After PS breaking, write the two (Phi) doublets with common hypercharge as
(H_u) and (H_d^c), and freeze

\[
 \begin{aligned}
 h_{125}&=\cos\theta_H H_u+e^{i\delta_H}\sin\theta_H H_d^c,\\
 H_{\rm heavy}&=-e^{-i\delta_H}\sin\theta_H H_u
 +\cos\theta_H H_d^c.
 \end{aligned}
\]

They are orthonormal. The observed 125 GeV Higgs is the neutral CP-even
fluctuation along (h_{125}); (H_{\rm heavy}) is integrated at its actual
eigenvalue. The angle `theta_H`, phase, hierarchy tuning and heavy mass are
matching inputs. There is no two-sector (h_a/h_{nu}) mixture in this branch.

## 7. Charged-fermion/Yukawa firewall

This scalar/Majorana freeze is **not a four-matrix Pati--Salam Yukawa
completion**. A single renormalizable neutral (Phi) supplies the deck mask
but not four independent realistic (Y_u,Y_d,Y_e,Y_{nu}) matrices.

The baseline therefore treats those four broken-phase matrices as
independent deck-filtered boundary data at (M_3). It does not evolve an
invented (Phi)-only four-matrix theory above that boundary.

Gate 342 offers the field-minimal fork

\[
 1,\quad R_\Delta/\Lambda_*^2,\quad C_\Delta/\Lambda_*^2,
 \quad R_\Delta C_\Delta/\Lambda_*^4,
\]

of dimensions (4,6,6,8). It is **not selected**. Selecting it requires the
complete deck-resolved mixing/counterterm basis through dimension eight.
(H_{15}) is not silently restored.

## 8. Explicit propagating-field exclusions

This first branch excludes:

- (H_{15}=(15,2,2)) and (Sigma=(15,1,1));
- the historical trace mode, 24 coset scalars and eight Wilson-line moduli;
- a separate fibre-spinor nu/chi scalar;
- (sigma_z,sigma_{ss}), (Phi_{\rm gen}) and (s_{\rm inv});
- a fundamental ((6,1,1)) Majorana mediator; and
- the optional vectorlike (45).

They may return only in a new declared branch or through explicit matching
coefficients. They do not enter this branch's active loops or beta functions.
The exclusions do not remove components of active multiplets: the coloured
parts of (Delta_0) and (X_R) remain physical until their thresholds.

## 9. Baryon/proton-stability warning

Under (SU(3)_C\times U(1)_{B-L}),

\[
 10\longrightarrow(6,2/3)\oplus(3,-2/3)\oplus(1,-2).
\]

Thus (R^cR^cX_R) ties colour-sextet diquark, colour-triplet quark-lepton and
neutral Majorana couplings in one PS multiplet. The scalar and broken gauge
sectors may connect them after symmetry breaking.

No accidental baryon number for the full action and no proton-lifetime bound
has been proved. Proton stability is an **open hard consistency condition**.
A dangerous unavoidable operator excludes this minimal completion unless an
independently derived selection rule removes it. Gate 743 must expose the
coloured masses/mixings; the matching audit must enumerate induced
baryon-violating operators.

## 10. Parameter ledger

| class | examples | status |
|---|---|---|
| gauge | (g_4,g_L,g_R) | running boundary data |
| scalar | (w,\lambda_\Delta,\kappa_\Delta,M_X^2,\mu_X), plus every independent renormalizable invariant coefficient | matching data; explicit basis is Gate 743 work |
| Majorana | (y_\alpha,y_\beta) | independent complex coefficients |
| Higgs | `theta_H`, `delta_H`, (m_{H_{\rm heavy}}), light eigenvalue tuning | inputs |
| broken Dirac sector | (Y_u,Y_d,Y_e,Y_{nu}), including (a,b,c) | (M_3) boundary data, not a PS derivation |
| scales | (M_X,w,M_3), physical eigenvalues | no common threshold assumed |
| scheme | canonical fields, dimensional regularisation, (overline{\rm MS}) | frozen for conditional work |

No equality of independent allowed coefficients, especially
(alpha=\beta), is imposed.

## 11. Exits and successor falsification

- **S — declared model freeze:** orientation, neutral lift, field inventory,
  light-Higgs identity, operator rule and exclusions are mutually consistent.
- **O — obstruction:** either mediator vertex fails in one Weyl convention;
  the VEV scalar is charged; the field/exclusion ledgers overlap; the
  operator scope is not finite; or the Higgs identity is ill-defined.
- **X — integrity failure:** a dependency hash, canonical payload or
  certificate invariant fails.

Exit S licenses tests, not phenomenological acceptance. The completion is
excluded if successors find no stable desired vacuum region, an unavoidable
light coloured/tachyonic mode, loss of perturbativity, unacceptable proton
decay, or failure to match one light Higgs and viable boundary data.

**Gate 743** must enumerate the scalar invariant basis, solve stationarity,
Hessian and threshold order, and return a vacuum or an obstruction.
**Gate 744** must use only phases licensed by that spectrum and fail closed if
a required dimension-five basis, threshold map or boundary datum is missing.

## 12. Dependency pins

| dependency | SHA-256 |
|---|---|
| Gate 740 | `0be5f1ccd71c7aae804aeb989ba15bacb11a95c505f092a776ca7ca1c214e1f5` |
| Gate 741 | `5759a76bd948cf98a2edd2cae2e3b0acf4aa6ed83792699cd2fc54bc70b69c85` |
| Gate 736 | `2c0fbbdf132747eb07d1e42cd8256161eff6503a3fa31b7e4ed01250092b55c9` |
| Gate 308 | `a43822ca1de8a65f7283badec77228fb690a7c55d131c3f6033a7e7de8d28971` |
| Gate 342 | `209a0b9cbe1cb5a20be16ea90aaa1dc5bec5c8905d029afacfe9ffa2209d5678` |

## 13. Canonical payload

```json
{"active_scalar_real_components_before_breaking":84,"active_scalars":[{"canonical_kinetic":true,"deck_charge":0,"name":"Phi","rep":"(1,2,2)"},{"canonical_kinetic":true,"deck_charge":0,"name":"Delta_0","rep":"(4,1,2)"},{"canonical_kinetic":true,"deck_charge":0,"name":"X_R","rep":"(10,1,3)"}],"baryon_protection":{"established":false,"reason":"X_R contains sextet, triplet and singlet colour sectors tied by Pati-Salam; no accidental baryon symmetry or proton-lifetime bound is proved","required_successor_test":true,"su4_10_branching":["(6,2/3)","(3,-2/3)","(1,-2)"]},"deck":{"Delta_0":{"q_family":1,"q_total":0,"q_wilson":2},"L_tau_mu_e":[0,1,2],"Phi":0,"R_c_tau_mu_e":[1,2,0],"X_R":0,"unbroken_by_declared_vevs":true},"dirac_sector":{"broken_phase_Yf_status":"independent deck-filtered M3 matching data","full_Pati_Salam_four_matrix_completion":false,"minimal_neutral_Phi_mask":["tau-e","mu-mu","e-tau"],"projector_fork":{"dimensions":[4,6,6,8],"monomials":["1","R_Delta/Lambda_*^2","C_Delta/Lambda_*^2","R_Delta*C_Delta/Lambda_*^4"],"selected":false,"warning":"selection would require the complete deck-resolved operator and mixing basis through dimension 8"},"renormalizable_Phi_only_warning":"does not supply four independent charged/Dirac Yukawa matrices"},"excluded_propagating":["H_15=(15,2,2)","Sigma=(15,1,1)","u_trace","24 coset scalars","8 Wilson-line moduli","separate nu/chi scalar","sigma_z and sigma_ss","Phi_gen and s_inv","fundamental (6,1,1) Majorana mediator","vectorlike 45"],"exit":"S","field_convention":"all fermions are left Weyl: L=(4,2,1), R^c=(bar4,1,2)","gate":742,"gauge_group":"[SU(4)xSU(2)_LxSU(2)_R]/Z2","light_higgs":{"heavy_orthogonal_doublet":true,"identity":"one normalized combination of the two Phi doublets only","mixing_parameters_are_inputs":["theta_H","delta_H"],"observed_state":"125 GeV Higgs"},"majorana":{"coefficient_equality_imposed":false,"family_tensor":"symmetric with independent tau-mu and e-e entries","mediator":"complex scalar X_R=(10,1,3), not the Gate-342 vector X_mu","selected_channel":"(3_R,10) from Sym^2(2_R,4)","tree_coefficient":"C5_ij=-yX_ij*mu_X/M_X^2 in the displayed convention","vertices":["(1/2)yX_ij R^c_i R^c_j X_R+h.c.","mu_X X_R^dagger (Delta_0 Delta_0)_(10,3)+h.c."]},"operator_scope":{"above_X":"all independent local gauge-and-deck-invariant operators of engineering dimension <=4 for the frozen fields","basis_count_in_gate742":null,"counterterm_claim":"no numerical scalar RG or complete one-loop threshold is licensed until Gate 743 explicitly enumerates the invariant basis","mandatory_scalar_terms":["M_X^2 X_R^dagger X_R","mu_X X_R^dagger (Delta_0 Delta_0)_(10,3)+h.c.","Gate-342 rank-one Delta seed inside the full invariant potential"],"tree_below_X":"RR Delta_0 Delta_0 dimension-five operator; full dimension-five mixing basis required for Pati-Salam running below X"},"representation_orientation":{"Delta_0":"(4,1,2)","R_c":"(bar4,1,2)","X_R":"(10,1,3)","naive_R_equals_4_with_same_two_vertices":false,"selected_two_vertices_gauge_invariant":true},"scheme":{"canonical_fields":true,"matching":"at actual mass eigenvalue thresholds; no common threshold assumed","renormalisation":"dimensional regularisation and MSbar for conditional perturbative calculations"},"successor_conditions":["enumerate the independent renormalizable scalar invariant basis rather than hiding it in V_ct","prove a nonempty stable vacuum region with neutral Delta_0 and induced neutral X_R alignment","derive the complete scalar spectrum and actual threshold order","test perturbativity and vacuum stability","enumerate any dimension-five Pati-Salam mixing basis used below X","establish baryon/proton protection or exclude the model"]}
```

The sealed certificate prints the payload hash and common identifier. No
canon, global ledger, STATUS, workplan or prediction file is edited here.
