# Scalar/Majorana phase RG and matching gate (v94)

**Gate:** 744  
**Date:** 2026-08-28  
**Verification:** `scripts/744_scalar_majorana_phase_rg_matching.py`  
**Dependencies:** Gates 736, 740--743

## 0. Executive verdict

**EXIT O -- THE MAJORANA ROUTE CLOSES STRUCTURALLY, BUT THE FULL PHASE RG DOES
NOT.**

The proposed minimal-plus-mediator completion contains an honest
renormalisable origin for the dimension-five Majorana carrier.  With

\[
 R^c_i\sim(\bar4,1,2),\quad \Delta_0\sim(4,1,2),\quad
 X_R\sim(10,1,3),
\]

the two vertices (R^cR^cX_R) and
(X_R^\dagger\Delta_0\Delta_0) are Pati--Salam singlets.  Tree-level
elimination of (X_R) gives, in the convention of Section 3,

\[
 \frac{(k^R)_{ij}}{\Lambda_*}
   =-\frac{(y_R)_{ij}\mu_X}{M_X^2},
 \qquad
 {\cal O}^{(5)}_{R,ij}=(R^c_iR^c_j)_{(\bar{10},3)}
 (\Delta_0\Delta_0)_{(10,3)} .
\tag{0.1}
\]

The selected (Delta_0) VEV line has total diagonal deck charge zero, so it
does not break the exact deck symmetry.  The Majorana coefficient matrix has
exactly the two independent entries (alpha\propto(y_R)_{\tau\mu}) and
(\beta\propto(y_R)_{ee}); all four forbidden entries remain absent under
deck-covariant running and matching.  A common mediator does **not** imply
(alpha=\beta).

That result does not close a numerical or coefficient-complete RG trajectory.
Coefficient-complete phase evolution would require all of the following:

1. a complete independent scalar invariant basis and its normalisations;
2. the complete deck-neutral higher-dimensional operator basis and anomalous-
   dimension mixing after (X_R) is removed;
3. the (Delta)-projector Yukawa basis needed for the programme's independent
   quark/lepton matching, which extends through dimension eight;
4. a derived vacuum, scalar rotations, all heavy masses and a threshold order;
5. finite canonical matching conditions and numerical boundary values; and
6. a complete deck-filtered audit of potentially baryon-violating operators,
   accidental symmetries and proton safety for the coloured components of
   (X_R) and (Delta_0).

Gates 742--743 do not supply this whole package.  In particular, a
renormalisable (Phi(1,2,2))-only Yukawa sector is a declared truncation, not
the four-species projector completion used by the programme.  Conversely,
restoring the projector operators requires their full EFT mixing problem.
Therefore the ultraviolet Pati--Salam beta system and the intervals between
(M_X), (M_3), scalar thresholds and the heavy-neutrino thresholds are not
licensed as a complete flow.  What survives is a rigorous conditional phase
skeleton, exact mask closure, tree-level matching support and the already-licensed
one-Higgs SM+(3N) descendant equations below a declared (M_3) boundary.

## 1. Preregistered exits

The exits were fixed before evaluating the Gate-742/743 dependency payloads.
Precedence is (X>O>S>R).

### EXIT R -- coefficient-resolved trajectory

All active renormalisable and retained higher-dimensional operators are
enumerated in every phase; their beta functions and finite matching maps are
explicit; the vacuum, canonical spectrum and threshold order are fixed; and
enough boundary data exist to integrate a reproducible trajectory.

### EXIT S -- symbolic phase closure

The same phase-by-phase action, operator bases, beta functions and matching
maps are complete, but numerical boundary values are absent.  Exact masks and
relation-tangency tests are still decidable.

### EXIT O -- input/closure obstruction

At least one active phase lacks a complete invariant/operator basis, an
anomalous-dimension system, a canonical matching map, a derived spectrum or a
threshold order.  Conditional sub-results may be retained, but no full flow
is licensed.

### EXIT X -- integrity failure

A dependency hash/payload, representation contraction, deck charge,
algebraic identity or written certificate assertion fails.

The present result is (O), not (X): the mediator mechanism and all
certified algebraic sub-results are consistent; the missing items are model
and boundary inputs.

## 2. Frozen and assumed completion card

Gate 744 reads Gates 742--743 as declared-model dependencies, not as a
derivation from metric-bundle kinematics.  The tested card is

| object | continuous representation | diagonal deck charge | role |
|---|---|---:|---|
| (L_i) | ((4,2,1)) | ((0,1,2)) | three left Weyl families |
| (R^c_i) | ((\bar4,1,2)) | ((1,2,0)) | three right-conjugate Weyl families |
| (Phi) | ((1,2,2)) | (0) | bidoublet; one declared light-Higgs direction |
| (Delta_0) | ((4,1,2)) | (q_W+q_{\rm fam}=2+1=0) | neutral Pati--Salam-breaking VEV line |
| (X_R) | ((10,1,3)) | (0) | heavy Majorana mediator |

The connected gauge group is
([SU(4)\times SU(2)_L\times SU(2)_R]/\mathbb Z_2).  The excluded loop fields
are (H_{15}), (Sigma), the trace, coset and Wilson moduli, a separate
(chi/\nu) scalar, and the optional singlet/boundary branches.  They may not
be silently restored in a beta function.

The Weyl Yukawa (L_iR^c_j\Phi) is deck neutral when
(q(L_i)+q(R^c_j)=0).  With the displayed charges it has the Gate-736 support

\[
Y_\Phi=\begin{pmatrix}0&0&y_a\\0&y_b&0\\y_c&0&0\end{pmatrix}.
\tag{2.1}
\]

The three entries are independent; one bidoublet and deck symmetry do not
fix their ratios.  This statement concerns family support only.  A single
renormalisable Pati--Salam Yukawa tensor still relates quark/lepton component
channels.  The programme's independent four-species matching instead uses

\[
 1,\quad R_\Delta/\Lambda_*^2,\quad C_\Delta/\Lambda_*^2,
 \quad R_\Delta C_\Delta/\Lambda_*^4,
\tag{2.2}
\]

and four independent generation matrices.  Equation (2.2) is an EFT through
dimension eight, not part of a purely renormalisable (Phi+Delta_0+X_R)
action.

### 2.1 Closure audit of the assumed card

For a complete one-loop ultraviolet calculation it is insufficient to write
"the general scalar potential."  Every independent quadratic, cubic and
quartic invariant and tensor normalisation must be enumerated, including all
(Phi)-, (Delta_0)- and (X_R)-portal contractions and any allowed
complex-conjugate invariant.  The Machacek--Vaughn general formulae act on
those explicit tensors; they cannot reconstruct omitted invariants.

Likewise, once (X_R) is removed, ({\cal O}^{(5)}_R) must be embedded in the
complete symmetry-allowed operator basis at the retained EFT order.  Its
one-loop equation has only the honest abstract form

\[
 D C^{(5)}_A=\gamma^{(5)}_{AB}C^{(5)}_B,
\tag{2.3}
\]

until the index (A), evanescent/operator conventions and subtraction scheme
are fixed.  Keeping (2.2) additionally requires the dimension-six and
dimension-eight anomalous-dimension problem and the matching of all
operators generated at the same retained order.

### 2.2 What Gate 743 does rescue

Gate 743 removes one important worry: this field content is not vacuous or
necessarily tachyonic.  It constructs the positive-square tree witness

\[
V_{\Delta X}=\lambda_\Delta(r-w^2)^2+\kappa_\Delta q
+\left\|M_XX+k{\cal P}_{(10,3)}(\Delta\Delta)\right\|^2,
\tag{2.4}
\]

with a global rank-one orbit and, for nonzero (k), an induced neutral mediator VEV

\[
X_0=-\frac{k}{M_X}{\cal P}_{(10,3)}(\Delta_0\Delta_0),
\qquad M_R=\frac{y_Rkw^2}{M_X}
\tag{2.5}
\]

up to the frozen sign/Clebsch convention.  It counts 67 positive physical
(Delta+X) directions after nine Pati--Salam Goldstones, and a descended
aligned bidoublet witness yields 72 physical scalars after electroweak
breaking: one intended light Higgs and 71 intended heavy modes.

This is a genuine existence result.  It is not the general parent-potential
classification requested in Section 2.1.  The positive-square coefficient
locus is not symmetry-protected, the light Higgs requires severe boundary
tuning, and the displayed masses give only an illustrative ordering.  Hence
the witness prevents a vacuum no-go but does not upgrade Gate 744 from EXIT O.

## 3. Ultraviolet renormalisable mediator phase

Choose canonical kinetic terms and the following sign convention for the
terms relevant to tree matching:

\[
\begin{aligned}
{\cal L}_{\rm UV}\supset{}&-M_X^2X_R^\dagger X_R\\
&-\left[\frac12(y_R)_{ij}
 (R^c_iR^c_j)_{(\bar{10},3)}X_R
 +\mu_X X_R^\dagger(\Delta_0\Delta_0)_{(10,3)}
 +\mathrm{h.c.}\right].
\end{aligned}
\tag{3.1}
\]

The group-theory checks are elementary but decisive:

- (\bar4\otimes\bar4) contains the symmetric (\bar{10}), while
  (2\otimes2) contains the symmetric triplet, so (R^cR^cX_R) is a
  singlet;
- (4\otimes4) contains the symmetric (10), so
  (X_R^\dagger\Delta_0\Delta_0) is a singlet in the same triplet channel;
- the operator dimensions are respectively four, three with
  ([\mu_X]=1), and five after elimination of (X_R).

For (q(R^c)=(1,2,0)) and (q(X_R)=0), the Yukawa mask is

\[
y_R=\begin{pmatrix}0&y_\alpha&0\\y_\alpha&0&0\\0&0&y_\beta\end{pmatrix}.
\tag{3.2}
\]

All scalar vertices in (3.1) are neutral.  A deck-covariant regulator and
subtraction scheme therefore leave the complementary entries zero to all
orders.  The beta functions (\beta_{y_\alpha}) and
(\beta_{y_\beta}) are independent neutral functions; equality is not a Ward
identity.

The complete explicit one-loop (\beta_{y_R},\beta_{\mu_X},\beta_{M_X^2})
and scalar-quartic equations are not printed because the dependency action
does not close all active scalar and higher-dimensional tensors required by
the programme.  Importing a beta function from an (H_{15}), transferred
spectral-potential or two-sector branch would change the model.

### 3.1 Closed one-loop gauge sub-block

One useful ultraviolet sub-block is fixed without knowing the scalar
couplings.  Use

\[
 16\pi^2Dg_a=-b_a g_a^3,
 \qquad
 b_a=\frac{11}{3}C_2(G_a)-\frac23\sum_{\rm Weyl}T_a(F)
     -\frac13\sum_{\rm complex}T_a(S).
\tag{3.3}
\]

For three (L+R^c) families and complex (\Phi,\Delta_0,X_R), the Dynkin-index
sums in the ultraviolet are

\[
\begin{array}{c|ccc}
 &SU(4)&SU(2)_L&SU(2)_R\\ \hline
 \sum_FT(F)&6&6&6\\
 \sum_ST(S)&10&1&23
\end{array},
\tag{3.4}
\]

where T(4)=1/2, T(10)=3 and T(3 of SU(2))=2.  Therefore

\[
16\pi^2(Dg_4,Dg_L,Dg_R)
=\left(-\frac{22}{3}g_4^3,-3g_L^3,+\frac{13}{3}g_R^3\right)
\quad (X_R\text{ active}).
\tag{3.5}
\]

In the conditional Pati--Salam dimension-five interval after the whole
X_R multiplet is removed, the renormalisable one-loop sub-block becomes

\[
16\pi^2(Dg_4,Dg_L,Dg_R)
=\left(-\frac{31}{3}g_4^3,-3g_L^3,-\frac73g_R^3\right)
\quad (X_R\text{ absent}).
\tag{3.6}
\]

Thus X_R reverses the one-loop SU(2)_R sign while active.  This is not by
itself a Landau-pole prediction: the interval, initial coupling and threshold
are not fixed.  Equations (3.5)--(3.6) also assume the stated complex-scalar
counting and a mass-independent scheme; a reality constraint would change the
scalar contribution and must be declared before reuse.

## 4. Matching at the (X_R) threshold

Assume first that (M_X>M_3).  Solving the algebraic (X_R) equation of
motion from (3.1) and substituting it back gives

\[
C_R^{(5)}(M_X^-)=-\frac{y_R(M_X^+)\mu_X(M_X^+)}{M_X^2(M_X^+)}
+\Delta C_R^{(5)}.
\tag{4.1}
\]

Here (Delta C_R^{(5)}=0) at tree level and denotes the finite loop matching
in a declared common canonical scheme.  We define the coefficient as in Gate
742, with (L_PS5) containing (-C_R O_R^(5)/2); completing the square in
(3.1) then gives the displayed minus sign.  The sign or complex conjugation
changes if both Lagrangian/operator conventions are changed consistently; the
physical statement is the single ((10,3)) contraction and common mediator
factor.

The same elimination also changes the renormalisable scalar action.  If
(lambda_(10,3)) multiplies the canonically normalised
(|P_(10,3)(Delta Delta)|^2) contraction, then

\[
\lambda_{(10,3)}^-=lambda_{(10,3)}^+
-\frac{|\mu_X|^2}{M_X^2}+\Delta\lambda_{(10,3)}.
\tag{4.1a}
\]

Gate 743's positive square contains the compensating ultraviolet quartic
(|k|^2|P(Delta Delta)|^2) with (mu_X=kM_X); its cancellation after solving
for X is why that witness is consistent.  Eliminating X also produces
four-fermion terms of order (y_R y_R^dagger/M_X^2) at dimension six.  They do
not alter the dimension-five equation at leading EFT order, but a claimed
full threshold action may not omit them.

At tree level,

\[
\frac{C_\alpha}{C_\beta}=\frac{y_\alpha}{y_\beta}.
\tag{4.2}
\]

This map transports a chosen ratio; it does not create one.  Beyond tree
level the surface (C_\alpha=rC_\beta) is preserved at the threshold iff

\[
 \left.\bigl(\Delta C_\alpha-r\Delta C_\beta\bigr)
 \right|_{y_\alpha=ry_\beta}=0
\tag{4.3}
\]

after both sides are expressed in the same canonical basis.

For noncanonical fields the incidence factors are

\[
\begin{aligned}
y_{R,ij}^{\rm can}&=\widehat y_{R,ij}
 Z_{R_i}^{-1/2}Z_{R_j}^{-1/2}Z_X^{-1/2},\\
\mu_X^{\rm can}&=\widehat\mu_X Z_X^{-1/2}Z_\Delta^{-1},\\
C_{R,ij}^{\rm can}&=\widehat C_{R,ij}
 Z_{R_i}^{-1/2}Z_{R_j}^{-1/2}Z_\Delta^{-1}.
\end{aligned}
\tag{4.4}
\]

Thus the (X_R) wave-function factor cancels in (4.1), as it must, but the
family-dependent (R^c) factors remain part of the canonical coefficient.
No equality may be tested before this recanonicalisation.

If (M_X\le M_3), (4.1) is not the next matching step: the Pati--Salam
multiplet splits in the broken theory and its components require a different
phase and threshold map.  Because Gate 743 does not derive the ordering, the
five-phase sequence below is conditional rather than unique.
It is only the declared (M_X>M_3) phase skeleton; it is neither unique nor a
complete numerical threshold graph.

## 5. Dimension-five Pati--Salam EFT

In the interval (M_3<\mu<M_X), when it exists, the active Majorana carrier is

\[
{\cal L}_{\rm PS5}\supset
-\frac12(C_R)_{ij}{\cal O}^{(5)}_{R,ij}+\mathrm{h.c.}
\tag{5.1}
\]

and (C_R) has the same neutral mask as (3.2).  Deck covariance implies

\[
 \left.\beta_{C_{ij}}\right|_{C_{q\ne0}=0}=0
 \quad\text{for every forbidden entry}.
\tag{5.2}
\]

This all-orders selection statement is stronger than any guessed one-loop
coefficient.  Within the neutral two-dimensional space the most general
linear-in-(C^{(5)}) one-loop form is

\[
16\pi^2D\binom{C_\alpha}{C_\beta}
=\begin{pmatrix}\gamma_{\alpha\alpha}&\gamma_{\alpha\beta}\\
                 \gamma_{\beta\alpha}&\gamma_{\beta\beta}
  \end{pmatrix}
 \binom{C_\alpha}{C_\beta},
\tag{5.3}
\]

possibly enlarged by other neutral dimension-five operators.  Deck symmetry
does not diagonalise this neutral block and does not make its rows equal.
The entries of (gamma) are not licensed until the complete operator and
scalar invariant bases are fixed.

## 6. Pati--Salam breaking and matching to SM+(3N)

Let the canonically normalised neutral line be
(langle\Delta_0\rangle=v_\Delta n_\Delta/\sqrt2), with its projector and
Clebsch normalisation fixed by Gate 742.  At tree level,

\[
 M_R(M_3^-)=c_\Delta v_\Delta^2 C_R(M_3^+)
 +\Delta M_R,
\tag{6.1}
\]

where (c_\Delta) is convention-dependent but common to the two family
entries for the single contraction.  Consequently the support is

\[
M_R=\begin{pmatrix}0&\alpha&0\\\alpha&0&0\\0&0&\beta\end{pmatrix}.
\tag{6.2}
\]

Because (q(\langle\Delta_0\rangle)=0), this matching map is equivariant and
preserves the forbidden mask.  Equality of the allowed entries is preserved
only if the canonical finite corrections obey
(Delta M_\alpha=\Delta M_\beta) on the equality surface.

With conventional generator normalisation,

\[
Y=T_R^3+\frac{B-L}{2},\qquad
g_3=g_4,\qquad
\frac1{g_Y^2}=\frac1{g_R^2}+\frac{2}{3g_4^2}
\tag{6.3}
\]

at tree level.  Heavy-vector and scalar finite thresholds correct these
relations.  They require the spectrum rather than just the symmetry-breaking
direction.

Writing the declared light doublet as
(H=U_{H A}\Phi_A), the descendant neutrino Yukawa matrix is schematically

\[
Y_\nu(M_3^-)=Z_L^{-1/2}
 \left(\sum_A U_{HA}Y_{\Phi,A}+\text{projector-operator terms}\right)
 Z_R^{-1/2}Z_H^{-1/2}+\Delta Y_\nu .
\tag{6.4}
\]

Neither (U_H), the heavy scalar masses nor the projector Wilson coefficients
are derived numerically by Gates 742--743.  Equation (6.4) is therefore a
boundary map, not a numerical prediction.  The safe recovery route is to
declare (Y_\nu(M_3^-)), (alpha(M_3^-)) and (\beta(M_3^-)) as canonical
matching data.

## 7. Conditional SM+(3N) interval

Below (M_3), above every active singlet-neutrino threshold and after all
extra scalars have been removed, assume the one-Higgs Standard Model in
(\overline{\rm MS}), with

\[
Y_\nu=\begin{pmatrix}0&0&y_a\\0&y_b&0\\y_c&0&0\end{pmatrix},
\qquad
Y_e=\operatorname{diag}(y_\tau,y_\mu,y_e).
\tag{7.1}
\]

The standard one-loop equations then give

\[
\begin{aligned}
16\pi^2D y_a&=\left[\frac32(|y_a|^2-|y_\tau|^2)+T-G_\nu\right]y_a,\\
16\pi^2D y_b&=\left[\frac32(|y_b|^2-|y_\mu|^2)+T-G_\nu\right]y_b,\\
16\pi^2D y_c&=\left[\frac32(|y_c|^2-|y_e|^2)+T-G_\nu\right]y_c,\\
16\pi^2D\alpha&=(|y_b|^2+|y_c|^2)\alpha,\\
16\pi^2D\beta&=2|y_a|^2\beta.
\end{aligned}
\tag{7.2}
\]

Here (T=\operatorname{tr}(3H_u+3H_d+H_\nu+H_e)) and
(G_\nu=9g_1^2/20+9g_2^2/4), in the stated convention.  In particular,

\[
16\pi^2D\log\frac\beta\alpha
=2|y_a|^2-|y_b|^2-|y_c|^2.
\tag{7.3}
\]

These equations are licensed only if there is a genuine interval after the
Pati--Salam and extra-scalar thresholds and before the first (N) threshold.
They must not be evolved upward through an unbroken Pati--Salam phase.

## 8. Heavy-neutrino thresholds

The exact singular-value spectrum of (6.2) is

\[
\operatorname{sing}(M_R)=(|\alpha|,|\alpha|,|\beta|).
\tag{8.1}
\]

The \(\tau\)--\(\mu\) sector is an exact two-dimensional deck block.  Its two
Takagi vectors must be integrated out jointly.  The (e) singleton may be
above or below that pair; if (|\alpha|=|\beta|), both maps occur at the same
scale but remain distinct deck subspaces.

Use the Antusch-et-al. Weinberg-operator convention in which tree matching of
an active heavy block (B) is

\[
 \kappa^- =\kappa^+ +2Y_{\nu B}M_B^{-1}Y_{\nu B}^{T}.
\tag{8.2}
\]

The singleton and pair contributions have support

\[
\Delta\kappa_{\rm singleton}
=2\begin{pmatrix}y_a^2/\beta&0&0\\0&0&0\\0&0&0\end{pmatrix},
\qquad
\Delta\kappa_{\rm pair}
=2\begin{pmatrix}0&0&0\\0&0&y_by_c/\alpha\\0&y_by_c/\alpha&0\end{pmatrix}.
\tag{8.3}
\]

If the masses differ, the interval between them is a hybrid EFT containing
one active (N) block and part of (kappa).  Its beta system is not either
the all-(N) system (7.2) or the below-all-(N) system.  The ordering and the
hybrid boundary values are not fixed by the current data.

An equality relation is not automatically carried through seesaw matching.
For example, equality of the two displayed nonzero Weinberg entries requires

\[
 \frac{y_a^2}{\beta}=\frac{y_by_c}{\alpha},
\tag{8.4}
\]

not merely (alpha=\beta).

## 9. Below all heavy neutrinos

After the pair and singleton are both removed, the conditional one-Higgs
equation is

\[
16\pi^2D\kappa
=-\frac32(H_e\kappa+\kappa H_e^T)
 +(2T_\kappa-3g_2^2+\lambda)\kappa.
\tag{9.1}
\]

For the two nonzero structures in (8.3),

\[
16\pi^2D\log\frac{\kappa_{\tau\tau}}{\kappa_{\mu e}}
=-\frac32\left(2|y_\tau|^2-|y_\mu|^2-|y_e|^2\right).
\tag{9.2}
\]

The flavour-common term cancels.  The deck-forbidden entries remain zero in
the symmetry-preserving EFT; the allowed entries still run independently.

## 10. RG and matching tangency ledger

For a relation (F(C)=0), piecewise evolution preserves the relation iff

\[
 \beta^{(k)}\!\cdot\nabla F_k=0\quad\text{on }F_k=0
\tag{10.1}
\]

in every phase and every canonical matching map obeys
(mathcal M_k(F_k=0)\subseteq(F_{k-1}=0)).  Applied here:

| claim | within-phase condition | threshold condition | verdict |
|---|---|---|---|
| forbidden deck entries remain zero | exact deck equivariance | match complete deck blocks with neutral VEVs | **protected** |
| (y_\alpha=r y_\beta) in UV | (\beta_{y_\alpha}=r\beta_{y_\beta}) on surface | (4.3) | not automatic |
| (C_\alpha=rC_\beta) in PS5 | corresponding row condition in (5.3) | finite PS matching tangent | not automatic |
| (alpha=r\beta) in SM+(3N) | use (7.2); for (r=1), ( |y_b|^2+|y_c|^2=2|y_a|^2) | no common coordinate after an (N) block is removed | conditional |
| equality of low Weinberg entries | use (9.2) | requires (8.4) at matching | not automatic |

## 11. Numerical-trajectory audit and change of course

No reproducible numerical trajectory follows from the current repository
because the completion does not provide a common set of values for

- (M_X,mu_X,v_\Delta) and the two independent entries of (y_R);
- all active scalar masses, quartics, portals and mixing matrices;
- the retained projector Wilson coefficients and their anomalous-dimension
  basis, or an explicit decision to abandon that component matching;
- canonical (Y_\nu,Y_e,Y_u,Y_d) boundary matrices in the same scheme;
- the ordering of (M_X,M_3), the heavy scalar thresholds,
  (|\alpha|) and (|\beta|);
- finite threshold corrections and a matching-scale uncertainty rule; and
- a deck-filtered census of potentially baryon-violating operators involving
  the coloured (X_R) and (Delta_0) components, together with any accidental
  baryon symmetry and the resulting proton-safety conditions.

Gate 742 records colour-sextet and colour-triplet components inside (X_R).
Their presence and the (X_R)-(Delta_0) interactions do not by themselves
prove proton decay, but neither is proton safety established.  That requires
the explicit operator/accidental-symmetry audit before the completion can be
used for a proton-lifetime claim.

The valid near-term route is therefore narrower than a full UV run:

1. retain the mediator completion as a consistent explanation of the
   (RR\Delta\Delta) carrier;
2. treat canonical (M_R(M_3^-)) and (Y_\nu(M_3^-)) as independent boundary
   data;
3. run downward with (7.2), use the joint-pair/singleton maps (8.2)--(8.3),
   and then use (9.1);
4. postpone the (M_X\to M_3) numerical evolution until the scalar and
   higher-dimensional operator bases are closed.

This is a controlled matched EFT, not a derivation of the allowed
coefficients from metric-bundle kinematics.  It is a neutrino-sector recovery
route only: it makes no proton-safety claim, and unproved safety is not an
assertion of proton decay.

## 12. Primary technical sources and local dependencies

Only primary sources are used for technical beta and seesaw-matching formulae:

1. M. E. Machacek and M. T. Vaughn, “Two-loop renormalization group
   equations in a general quantum field theory. I. Wave function
   renormalization,” *Nucl. Phys. B* **222** (1983) 83--103,
   [doi:10.1016/0550-3213(83)90610-7](https://doi.org/10.1016/0550-3213(83)90610-7).
2. M. E. Machacek and M. T. Vaughn, “Two-loop renormalization group
   equations in a general quantum field theory. II. Yukawa couplings,”
   *Nucl. Phys. B* **236** (1984) 221--232,
   [doi:10.1016/0550-3213(84)90533-9](https://doi.org/10.1016/0550-3213(84)90533-9).
3. M. E. Machacek and M. T. Vaughn, “Two-loop renormalization group
   equations in a general quantum field theory. III. Scalar quartic
   couplings,” *Nucl. Phys. B* **249** (1985) 70--92,
   [doi:10.1016/0550-3213(85)90040-9](https://doi.org/10.1016/0550-3213(85)90040-9).
4. M. Luo, H. Wang and Y. Xiao, “Two-loop Renormalization Group Equations in
   General Gauge Field Theories,” *Phys. Rev. D* **67** (2003) 065019,
   [arXiv:hep-ph/0211440](https://arxiv.org/abs/hep-ph/0211440), for general
   dimensionful-parameter beta functions.
5. S. Antusch, J. Kersten, M. Lindner, M. Ratz and M. A. Schmidt, “Running
   Neutrino Mass Parameters in See-Saw Scenarios,” *JHEP* **03** (2005) 024,
   [arXiv:hep-ph/0501272](https://arxiv.org/abs/hep-ph/0501272), for
   SM+(N), Weinberg-operator running and sequential tree matching.

Local dependencies:

- Gate 736 fixes the exact deck masks and independent neutral coefficients;
- Gate 740 proves the earlier scalar/spurion input obstruction and the
  dimension-five carrier;
- Gate 741 fixes canonical-normalisation, tangency and conditional descendant
  RG conventions;
- Gate 742 declares the minimal-plus-mediator model card and records proton
  safety as unproved pending a coloured-sector audit;
- Gate 743 tests its vacuum, spectrum and threshold sufficiency.

## 13. Evaluation record

The standard-library certificate checks the two ultraviolet contractions by
centre and (SU(2)) channel arithmetic, operator dimensions, the neutral VEV
stabilizer, the Majorana and Dirac masks, tree mediator elimination and its
ratio map, canonical field incidences, conventional gauge matching, the
Takagi block spectrum, seesaw matching support, low-energy ratio equations,
the conditional branch skeleton, dependency payloads and every written scope
warning, including the unresolved proton-safety audit.
It does not calculate a Feynman diagram or invent a missing invariant.

### 13.1 Verdict

**EXIT O -- THE MAJORANA ROUTE CLOSES STRUCTURALLY, BUT THE FULL PHASE RG DOES
NOT.**

### 13.2 Canonical payload

~~~json
{"canonical_normalization_required":true,"deck":{"dirac_mask":["001","010","100"],"majorana_mask":["010","100","001"],"neutral_delta_vev_preserves_Z3":true,"selection_masks_closed_under_running_and_matching":true},"exit":"O","full_numeric_trajectory_licensed":false,"full_phase_symbolic_beta_system_licensed":false,"gate":744,"gauge_one_loop":{"PS5_without_X_16pi2_beta":["-(31/3)*g4^3","-3*gL^3","-(7/3)*gR^3"],"UV_with_X_16pi2_beta":["-(22/3)*g4^3","-3*gL^3","+(13/3)*gR^3"],"scalar_counting":"Phi, Delta and X are complex multiplets"},"majorana_completion":{"common_mediator_does_not_imply_alpha_equals_beta":true,"effective_operator":"(Rc Rc)_(bar10,3) (Delta Delta)_(10,3)","first_matching":"C_R=-y_R*mu_X/M_X^2 in the frozen sign convention","uv_vertices":["Rc Rc X_R","X_R^dagger Delta Delta"]},"obstructions":["the complete active scalar invariant/tensor basis is not available as a coefficient-resolved RGE input","the post-X complete deck-neutral higher-dimensional operator basis and anomalous-dimension mixing are not closed","independent four-species Dirac/charged matching requires Delta-projector operators through dimension eight or must be abandoned explicitly","the vacuum spectrum, scalar rotations and threshold order are not derived as a unique numerical package","finite canonical matching maps and common-scheme numerical boundary data are absent","proton safety is unproved pending a complete deck-filtered audit of potentially baryon-violating colored X_R/Delta operators and accidental baryon symmetries"],"phase_skeleton":{"alternate_branch":"M_X<=M_3 requires a different broken-phase X-component graph","branch":"M_X>M_3","complete_numerical_threshold_graph":false,"phases":["UV_PS_with_X","PS_dimension5_after_X","SM_plus_3N_after_PS_breaking","hybrid_active_N_plus_Weinberg_if_thresholds_split","SM_Weinberg_below_all_N"],"unique":false},"proton_safety":{"established":false,"proton_decay_asserted":false,"required_audit":"complete deck-filtered potentially baryon-violating operator and accidental-symmetry audit for colored X_R and Delta interactions"},"safe_recovery_route":"treat canonical M_R(M3-) and Y_nu(M3-) as matching data and run only downward with blockwise thresholds","sm_plus_3N":{"beta_alpha_16pi2":"(|y_b|^2+|y_c|^2)*alpha","beta_beta_16pi2":"2*|y_a|^2*beta","dlog_beta_over_alpha_16pi2":"2*|y_a|^2-|y_b|^2-|y_c|^2","domain":"below PS and extra-scalar thresholds, above all active-N thresholds"},"thresholds":{"below_all_N_dlog_kappa_tautau_over_mue_16pi2":"-(3/2)*(2*|y_tau|^2-|y_mu|^2-|y_e|^2)","pair_and_singleton_equal_scale_condition":"|alpha|=|beta|","takagi_spectrum":["|alpha|","|alpha|","|beta|"],"tau_mu_pair":"integrate jointly","tree_weinberg_support":"kappa_tautau=2*y_a^2/beta; kappa_mue=kappa_emu=2*y_b*y_c/alpha"},"vacuum_witness":{"exists":true,"numerical_threshold_order_programme_derived":false,"physical_Delta_plus_X":67,"physical_total_after_EW":72,"positive_square_locus_rg_protected":false}}
~~~

### 13.3 Certificate record

- Gate-736 SHA-256:
  `2c0fbbdf132747eb07d1e42cd8256161eff6503a3fa31b7e4ed01250092b55c9`;
- Gate-740 SHA-256:
  `0be5f1ccd71c7aae804aeb989ba15bacb11a95c505f092a776ca7ca1c214e1f5`;
- Gate-741 SHA-256:
  `5759a76bd948cf98a2edd2cae2e3b0acf4aa6ed83792699cd2fc54bc70b69c85`;
- Gate-742 path/SHA-256:
  `gates/700-799/DECK_PRESERVING_SCALAR_MAJORANA_COMPLETION_GATE_v94.md`,
  `41dd0e006eafde4c34d8539da8e4110406affcc74eb29b4fd12ad0485ceaf612`
  (`sc742-dbc965c69c7254ec74f8`);
- Gate-743 path/SHA-256:
  `gates/700-799/SCALAR_COMPLETION_VACUUM_SPECTRUM_GATE_v94.md`,
  `364bcf4f2de91fe838acdfd9f4a9a824f4146f96c8da66e964b35a3472e8432a`
  (`sc743-270d852a60b4abb23ce2`);
- script SHA-256:
  `36f5ec1994574448f92b0572d22353f16d925fec8c5b788c4c26867db951937a`;
- payload SHA-256:
  `189ca55ddde487f49dc130f911cb4c2c2469922f5a40ada56d267cadc6646716`;
- common semantic ID: `sc744-189ca55ddde487f49dc1`;
- certificate totals: **22/22 computed/static + 16/16 sourced/written
  assertions**;
- final registered verdict: **EXIT O -- THE MAJORANA ROUTE CLOSES
  STRUCTURALLY, BUT THE FULL PHASE RG DOES NOT**.
