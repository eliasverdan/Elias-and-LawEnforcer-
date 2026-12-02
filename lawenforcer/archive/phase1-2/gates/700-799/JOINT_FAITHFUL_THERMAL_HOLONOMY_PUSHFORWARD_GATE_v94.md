# Gate 704: joint faithful endpoint thermal-holonomy BV pushforward (v94)

**Date:** 2026-08-22  
**Status:** FROZEN TARGET / EVALUATION PENDING  
**Planned certificate:**
`scripts/704_joint_faithful_thermal_holonomy_pushforward.py`  
**Scope:** the compact Euclidean one-loop benchmark on
\(M_\beta=S^1_\beta\times S^3_R/T^*\), at the exact Wilson and sphaleron
endpoints, with every compact residual stabilizer holonomy, the faithful
diagonal quotient, the Gate-692 normalization \(\mathfrak N_0\), and the
Gate-695 paired retained-\(B\) prescription.  This is not a Lorentzian trace,
a noncompact Fock determinant, an interacting path integral, or an
irreversible rate.

## 1. Question left by Gate 703

Gate 703 exponentiated the Wilson \(\mathfrak{su}(2)_L\) Polyakov coordinate
and derived its Haar shape and stable determinant.  It also proved that one
Weyl \(\mathbf{16}\) is not a function of the isolated quotient
\(H_W/H_\sharp\simeq SO(3)_L\) when the common spectator holonomies are frozen.

Gate 704 asks the minimal faithful successor question:

> Do the complete one-dimensional residual BV complexes over \(H_W\) and
> \(H_\sharp\), including the common \(C_4\times T_R\) holonomies and the
> diagonal-center identification, produce finite nonzero endpoint integrals
> and hence a compact one-loop holonomy correction to the Gate-694--702
> fixed-holonomy ratio?

The result must distinguish a complete compact scalar in the declared
probability-Haar/\(\mathfrak N_0\) benchmark from a normalization-independent
physical continuum scalar.

## 2. Frozen faithful groups, tori, lattices, and Weyl groups

Put \(C_4=S(U(3)\times U(1))\simeq U(3)\), \(T_R\simeq U(1)\), and

\[
 H_W={C_4\times SU(2)_L\times T_R\over\Delta},\qquad
 H_\sharp={C_4\times Z(SU(2)_L)\times T_R\over\Delta},\qquad
 \Delta=\langle(-I_4,-I_L,-I_R)\rangle .
\]

Choose torus coordinates

\[
 g_4=\operatorname{diag}(e^{ix_1},e^{ix_2},e^{ix_3},e^{ix_4}),
 \quad x_4=-A,\quad A=x_1+x_2+x_3,
\]

\[
 g_L=\operatorname{diag}(e^{i\ell},e^{-i\ell}),\qquad
 g_R=\operatorname{diag}(e^{ir},e^{-ir}).
\]

The Wilson torus lattice and Weyl group are

\[
 \Lambda_W=2\pi\mathbb Z^5+
 \pi(1,1,1,1,1)\mathbb Z,
 \qquad W_W=S_3\times\mathbb Z_2,
\]

where the half-lattice generator shifts \((x_1,x_2,x_3,\ell,r)\) together.
Its dual characters are integer five-vectors of even total parity.

Using the representative with \(g_L=I\),

\[
 H_\sharp\simeq C_4\times T_R,\qquad
 \Lambda_\sharp=2\pi\mathbb Z^4,\qquad W_\sharp=S_3.
\]

The pure active central point \([1,-I_L,1]\) is represented on this chart by
\((x_1,x_2,x_3,r)=(\pi,\pi,\pi,\pi)\).  The certificate must derive these
lattices and may not replace the faithful quotient by a direct product.

## 3. Frozen normalized class measures

Write

\[
 \Delta_3(x)^2=\prod_{1\leq i<j\leq3}
 |e^{ix_i}-e^{ix_j}|^2.
\]

The probability-Haar class measures are

\[
 d\mu_{C_4}^{\rm cl}={\Delta_3(x)^2\over3!(2\pi)^3}
 dx_1dx_2dx_3,
\qquad d\mu_R={dr\over2\pi},
\]

\[
 d\mu_L^{\rm cl}={2\over\pi}\sin^2\ell\,d\ell,
 \qquad 0\leq\ell\leq\pi.
\]

The product-cover probability measures push to the quotient probability
measures whenever the integrand is \(\Delta\)-invariant:

\[
 d\mu_W=d\mu_{C_4}^{\rm cl}d\mu_L^{\rm cl}d\mu_R,
 \qquad d\mu_\sharp=d\mu_{C_4}^{\rm cl}d\mu_R.
\]

The Vandermonde and \(\sin^2\ell\) factors are the one-dimensional BV/FP
Jacobians and must not be multiplied a second time.  Probability normalization
is the same explicit compact-group convention used in Gates 694, 695, and
703; its identification with the continuum physical BV measure is a separate
question.

## 4. Frozen deck projectors and thermal blocks

For \(q\in\mathbb Z_3\), retain Gate 703's exact projector

\[
 m_q(j)={1\over24}\sum_{g\in T^*}\overline{\chi_q(g)}
 \chi_{\operatorname{Sym}^j\mathbb C^2}(g),\qquad j\geq0,
\]

and set \(m_q(j)=0\) for \(j<0\).  In particular
\(m_1=m_2\), \(m_0(0)=1\), and \(m_{1,2}(0)=0\).

For a temporal weight \(\alpha\), define the convergent complex AP factor,
the zero-mode factor, and the periodic real root-pair factor

\[
 t(E,\alpha)={1+e^{-\beta E+i\alpha}\over1+e^{-\beta E}},
 \qquad z(\alpha)={1+e^{i\alpha}\over2},
\]

\[
 \rho_B(E,\alpha)={\cosh(\beta E)-\cos\alpha
 \over\cosh(\beta E)-1}.
\]

For the flat signed Weyl spectrum put

\[
 E_k={k+3/2\over R},\quad
 d^+_{kq}=(k+2)m_q(k),\quad
 d^-_{kq}=(k+1)m_q(k+1),
\]

and define its excitation determinant

\[
 T_{W,q}(\alpha)=\prod_{k=0}^\infty
 t(E_k,\alpha)^{d^+_{kq}}
 t(E_k,-\alpha)^{d^-_{kq}}.
\]

For one complex gauge root pair put

\[
 B_{nq}=(n+1)m_q(n-2)+(n-1)m_q(n),
\]

\[
 G_q(\alpha)=\prod_{n=2}^\infty
 \rho_B(n/R,\alpha)^{-B_{nq}}.
\]

The products are normalized to one at trivial temporal holonomy.

## 5. Frozen sphaleron Weyl block and shifted-regulator eta test

For \(j\geq1\), the signed sphaleron spectrum in deck sector \(q\) is

\[
 {j+2\over R}\ [(j+3)m_q(j)],\qquad
 -{j\over R}\ [(j-1)m_q(j)],
\]

\[
 \pm{\sqrt{j(j+2)}\over R}\ [(j+1)m_q(j)].
\]

At \(j=0\), sector \(q=0\) has one zero mode and three modes at \(2/R\).
Thus

\[
 \begin{split}
 T_{\sharp,q}(\alpha)={}&z(\alpha)^{\delta_{q0}}
 t(2/R,\alpha)^{3\delta_{q0}}\\
 &\times\prod_{j=1}^\infty
 t((j+2)/R,\alpha)^{(j+3)m_q(j)}
 t(j/R,-\alpha)^{(j-1)m_q(j)}\\
 &\times\{t(\sqrt{j(j+2)}/R,\alpha)
 t(\sqrt{j(j+2)}/R,-\alpha)\}^{(j+1)m_q(j)}.
 \end{split}
\]

The eta continuation must respect the different positive and negative spectral
shifts.  The exact targets are

\[
 \eta^W_q(0)=\left({167\over144},-{25\over144},-{25\over144}\right),
 \qquad h^W_q=0,
\]

\[
 \eta^\sharp_q(0)=\left({49\over36},-{11\over36},-{11\over36}\right),
 \qquad h^\sharp_q=(1,0,0),
\]

so

\[
 \bar\eta^W_q={\eta^W_q+h^W_q\over2}
 =\left({167\over288},-{25\over288},-{25\over288}\right),
\]

\[
 \bar\eta^\sharp_q={\eta^\sharp_q+h^\sharp_q\over2}
 =\left({85\over72},-{11\over72},-{11\over72}\right).
\]

Replacing the two shifted Hurwitz continuations by a single assigned sum is a
hard failure; it gives the wrong sharp fractions and loses the kernel divisor.

## 6. Frozen gauge/ghost class functions

Let \(w=(1,1,1,0)\in\mathbb Z_3^4\).  The positive-root census is:

- \(x_i-x_j\), \(1\leq i<j\leq3\), in deck sector zero;
- \(x_i-x_4\), \(1\leq i\leq3\), in deck sector one;
- \(2\ell\) in deck sector zero;
- the ordered \(SU(2)_R\) roots \((+2r,q=2)\) and \((-2r,q=1)\).

The last real root plane is written as \(G_1(2r)\) below only because
\(m_1=m_2\) and \(\rho_B\) is even; its ordered deck labels must still be
reconstructed correctly.

Therefore

\[
 \mathcal G_W(x,\ell,r)=
 \prod_{i<j\leq3}G_0(x_i-x_j)
 \prod_{i=1}^3G_1(x_i-x_4)\,G_0(2\ell)G_1(2r),
\]

\[
 \mathcal G_\sharp(x,r)=
 \prod_{i<j\leq3}G_0(x_i-x_j)
 \prod_{i=1}^3G_1(x_i-x_4)\,G_1(2r).
\]

The sphaleron \(SU(2)_L\) block is neutral under \(H_\sharp\), including its
single outgoing radial mode, and hence contributes no holonomy ratio here.
The Haar root modes and spatially constant scalar modes remain excluded from
\(G_q\); no FP factor may be counted twice.

## 7. Frozen one-\(\mathbf{16}\) weights and faithful determinant

For each \(a=1,\ldots,4\), define

\[
 q_a=w_a,\qquad q_a^+=1-w_a\pmod3,
 \qquad q_a^-=-1-w_a\pmod3.
\]

The Wilson temporal weights and deck labels are

\[
 (x_a\pm\ell,q_a),\qquad
 (-x_a+r,q_a^+),\qquad(-x_a-r,q_a^-).
\]

The \(\mathfrak N_0\) filled-sea character is the same at both endpoints:

\[
 \boxed{\chi_{\rm vac}(x,r)=e^{2i(A-r)}.}
\]

It must be derived from the reduced eta values above, including the sharp
kernel, rather than assigned.  With the convention for \(t(E,\alpha)\) in
Section 4, the full normalized fermion functions are

\[
 \begin{split}
 \mathcal F_W(x,\ell,r)=\chi_{\rm vac}
 \prod_{a=1}^4& T_{W,q_a}(x_a+\ell)T_{W,q_a}(x_a-\ell)\\
 &\times T_{W,q_a^+}(-x_a+r)T_{W,q_a^-}(-x_a-r),
 \end{split}
\]

\[
 \begin{split}
 \mathcal F_\sharp(x,r)=\chi_{\rm vac}
 \prod_{a=1}^4& T_{\sharp,q_a}(x_a)\\
 &\times T_{W,q_a^+}(-x_a+r)T_{W,q_a^-}(-x_a-r).
 \end{split}
\]

The Bismut--Freed line over each joint holonomy torus must also be shown flat
and equivariantly trivial: the universal one-\(\mathbf{16}\) anomaly six-form
vanishes, the faithful mapping-torus/global character is trivial, and
\(\mathfrak N_0\) extends the identity frame to one global section.  If only
local Quillen moduli or chartwise phases are constructed, the verdict is
EXIT M even when the displayed character arithmetic is correct.

These functions, not the individual fractional-eta weight factors, are
single-valued on the faithful quotient.  They must be invariant under the
Weyl groups and the simultaneous \(\Delta\) shift.  On the Gate-703 active
slice \(x=r=0\), \(\mathcal F_W\) reduces exactly to its positive paired
doublet product.  At the sharp endpoint it has the exact kernel divisor

\[
 x_4=\pi\pmod{2\pi}\quad\Longleftrightarrow\quad A=\pi\pmod{2\pi},
\]

which includes the pure active central point.

## 8. Frozen joint endpoint integrals

Define

\[
 \boxed{I_W(\beta/R)=\int_{H_W}
 d\mu_W\,\mathcal G_W\mathcal F_W,}
\]

\[
 \boxed{I_\sharp(\beta/R)=\int_{H_\sharp}
 d\mu_\sharp\,\mathcal G_\sharp\mathcal F_\sharp.}
\]

Every product must converge absolutely and uniformly on its compact torus for
every \(\beta/R>0\).  Inversion of all torus angles must give complex
conjugation, so both integrals are real.

The stronger target is

\[
 0<I_W(\beta/R)<\infty,
 \qquad0<I_\sharp(\beta/R)<\infty.
\]

The proof must use the Fock-character interpretation, not positivity of the
pointwise complex integrand.  Haar averaging projects onto stabilizer
invariants.  One explicit invariant cancels
\(\chi_{\rm vac}=(\det U_3)^2e^{-2ir}\): occupy two distinct color-four left
fermion modes, yielding \((\det U_3)^{-2}\), and one positive
\(SU(2)_R\) root oscillator \((+2r,q=2)\), yielding \(e^{2ir}\).  At Wilson the two left
weights may be wedged to an \(SU(2)_L\) singlet; at the sphaleron the required
distinct color-four modes are present in the zero/\(2R^{-1}\) block.

The exact compact holonomy correction is

\[
 \boxed{C_{\rm hol}(\beta/R)={I_\sharp(\beta/R)\over I_W(\beta/R)}>0.}
\]

## 9. Frozen relation to the one-loop endpoint ratio

Let \(\mathcal R_{1}\) denote the Gate-694--702 fixed-trivial-holonomy
one-loop Wilson-to-sphaleron ratio in the shared \(\mathfrak N_0\), paired
retained-\(B\), probability-Haar, and outgoing-half-thimble conventions.  The
joint compact completion is

\[
 \boxed{\mathcal R_{\rm joint}=\mathcal R_1\,C_{\rm hol}.}
\]

The endpoint integrals and \(C_{\rm hol}\) exist for every \(\beta/R>0\).
The displayed saddle-ratio multiplication and the statement that the contour
phase remains the single Gate-694 outgoing \(-i/2\) are restricted to the
Morse-one window

\[
 0<\beta/R<\sqrt2\,\pi .
\]

Outside that window extra thermal copies of the radial negative mode cross
zero and require a new contour/pole analysis.  Inside it, \(C_{\rm hol}\) is
real positive and neither removes nor changes the outgoing phase.  It is not
to be multiplied by the Gate-701 FP factor again, and it is not a new local
\(a_4\) counterterm.

## 10. Frozen normalization and physical-scope firewall

The result is conditional on two already explicit choices:

1. compact stabilizer Haar probability is used endpointwise;
2. Gate 692's \(\mathfrak N_0\) reference/counterterm scheme is retained,
   including the trivial residual invertible-counterterm character.

The one-dimensional BV calculation derives the Haar/Vandermonde *shape* and
the faithful determinant class functions.  It does not prove that endpointwise
probability Haar is the measure induced by the full continuum metric-bundle
BV pushforward across a rank-changing orbit stratum.  Nor does it make
\(\mathfrak N_0\) metric-derived.  Multiplication by another admissible
faithful character
\(\chi_{a,b}=(\det U_3)^a e^{ibr}\), with \(3a+b\) even, changes the singlet
projection and must be reported as a different scheme, not hidden.

Thus Gate 704 may close the compact residual scalar inside the declared
benchmark without closing `S18-RESLINE` at the normalization-independent
physical level.

## 11. Frozen exits

- **EXIT A -- PHYSICAL CONTINUUM SCALAR:** the joint integrals, the continuum
  \(L^2\)-to-Haar/orbit identification, and scheme independence are all proved;
  the complete physical endpoint scalar follows without a new declaration.
- **EXIT H -- JOINT COMPACT HOLONOMY SCALAR / PHYSICAL NORMALIZATION
  CONDITIONAL:** the exact faithful integrals and \(C_{\rm hol}\) are proved in
  probability Haar and \(\mathfrak N_0\), but the continuum physical
  normalization remains an explicit input.
- **EXIT M -- MODULUS ONLY:** the positive Quillen modulus integrates, but the
  complex first-order phase, kernel divisor, or faithful class function is not
  constructed.
- **EXIT O -- JOINT PUSHFORWARD OBSTRUCTED:** a lattice, descent, anomaly,
  zero-mode, convergence, or vanishing-integral obstruction defeats the
  compact scalar.
- **EXIT X -- SOURCE, ARITHMETIC, OR CERTIFICATE FAILURE.**

The expected honest exit is H, not A.

## 12. Hard kills

- **K1:** replace \(H_W\) or \(H_\sharp\) by an unfaithful direct product.
- **K2:** omit the half-lattice/\(\Delta\) invariance or use the wrong Weyl
  group.
- **K3:** multiply the Haar Vandermonde/FP factors twice.
- **K4:** divide cover degeneracies by 24 instead of using the character
  projector.
- **K5:** use only the active \(SO(3)\) coordinate or freeze the spectator
  holonomies while claiming faithful descent.
- **K6:** double the fermion weight multiplicities already represented by the
  full weight list.
- **K7:** replace the shifted sharp eta continuation by an assigned sum, omit
  \(h_0=1\), or miss the divisor \(A=\pi\).
- **K8:** use a modulus-only product while claiming the first-order
  determinant, leave the Bismut--Freed line nontrivialized over the torus, or
  report \(\chi_{\rm vac}\) as the full finite-temperature phase.
- **K9:** infer positivity from the pointwise complex integrand rather than
  the invariant Fock expansion.
- **K10:** count the Gate-701 orbit Jacobian, Gate-695 retained-\(B\) factor, or
  Haar root determinant twice.
- **K11:** call probability Haar or \(\mathfrak N_0\) metric-derived or
  normalization-independent.
- **K12:** call \(\mathcal R_{\rm joint}\) an irreversible transition rate,
  extend its one-negative-mode contour formula beyond
  \(\beta/R<\sqrt2\pi\), or call it a Lorentzian trace, a noncompact Fock
  determinant, or an interacting QME.
- **K13:** let a forbidden continuum claim fall to a merely conditional exit;
  it is EXIT X.

## 13. Certificate obligations

The executable certificate must, without hard-coded expected-exit evidence:

1. prove collision freedom and pin all dependency note/script hashes;
2. reconstruct \(T^*\), its deck labels, and the exact \(m_q(j)\) table;
3. derive both torus lattices, dual parity, Weyl groups, and faithful center
   maps;
4. verify exact Haar normalization and the quotient pushforward;
5. reconstruct the adjoint root/deck census and the complete \(\mathbf{16}\)
   weight/deck census;
6. verify Weyl and \(\Delta\) invariance and recover Gate 703 on the active
   slice;
7. derive the flat and sharp eta fractions by exact residue-class Hurwitz
   continuation, with a negative control for the illegal shifted-sum shortcut;
8. derive the common vacuum character and the sharp kernel divisor, and prove
   flat, globally equivariant Bismut--Freed trivialization in \(\mathfrak N_0\);
9. verify the finite thermal products against direct Matsubara cutoffs and
   prove uniform convergence bounds;
10. verify conjugation under torus inversion and construct an explicit
    invariant Fock monomial at both endpoints;
11. evaluate stable finite truncations/cubatures as numerical witnesses, while
    keeping analytic finiteness and positivity logically independent;
12. show that an allowed extra character changes the declared scheme, that no
    local \(a_4\) term changes, and that the endpoint-ratio contour claim is
    restricted to the exact Morse-one window;
13. derive every exit from independent theorem/scope booleans and make all
    exits reachable under coherent synthetic evidence states;
14. protect the registration prefix, evaluation proof, canonical JSON,
    dependency hashes, common semantic ID, script hash, and exact EOF tail.

## 14. Dependencies and source boundary

Frozen repository dependencies are Gates 330, 593, 604, 691--695, and
700--703.  Gate 604 fixes the faithful group, Wilson matrices, and one
\(\mathbf{16}\).  Gates 691--692 fix the compact AP determinant convention,
Dai--Freed transport, and \(\mathfrak N_0\).  Gates 693--694 fix the endpoint
operators, sharp spectrum, zero mode, and outgoing contour.  Gates 695 and
700--703 fix the paired retained-\(B\) normalization, residual line, exact
stabilizers, endpoint split, and active-holonomy theorem.

Primary sourced inputs are the Weyl integration/one-dimensional torsion
identities used in Gate 703 and the Dai--Freed/Bismut--Freed determinant-line
theorems used in Gate 692.  The torus, weight, eta, convergence, and finite
integral arithmetic are certificate calculations, not imported numerical
claims.

## 15. Canon propagation contract

On EXIT H, add one restricted row `S22-HOLJNT [COND]`: the full compact
faithful endpoint holonomy correction exists and is positive in probability
Haar and \(\mathfrak N_0\).  Keep `S18-RESLINE` open at the
normalization-independent physical scalar level and leave `S3-LOR` and the
full `S5-BVOPEN` unchanged.  No rate row is permitted.

The next physical-scalar target would be a continuum equivariant BV
pushforward proving the inherited orbit/Haar normalization across the
rank-changing strata.  Only after that could a separately derived real-time
bath/damping model support an irreversible rate.

## 16. Registration lock

This target, formula set, exit ladder, dependency set, hard-kill list, and
propagation contract are frozen before Script 704 is created or run.
Computed/static checks and sourced/written assertions must be counted
separately.  A phrase needle, assigned zero, duplicate algebraic identity, or
hard-coded expected exit does not count as computed evidence.

## 17. Evaluation record

### 17.1 Faithful tori and residual Haar pushforward

**[FULL COMPACT GROUP]** The certificate reconstructs the two residual groups
from the Gate 604 faithful quotient, rather than replacing them by direct
products.  In the Wilson chart it obtains

\[
 \Lambda_W=2\pi\mathbb Z^5+\pi(1,1,1,1,1)\mathbb Z,
 \qquad \Lambda_W^*=\{p\in\mathbb Z^5:\textstyle\sum_i p_i\in2\mathbb Z\},
\]

with Weyl group (S_3\times\mathbb Z_2).  In the sharp chart it obtains
(H_\sharp\simeq U(3)\times U(1)), lattice (2\pi\mathbb Z^4), and Weyl
group (S_3).  The active central point maps to
((x_1,x_2,x_3,r)=(\pi,\pi,\pi,\pi)), exactly as required by the diagonal
center.

Exact constant-term calculations give

\[
 \operatorname{CT}|\Delta_3|^2=3!=6,
 \qquad \int_0^\pi {2\over\pi}\sin^2\ell\,d\ell=1.
\]

Thus the product-cover probability Haar measures push to the faithful
quotients for the class functions below.  The one-dimensional
Vandermonde/Faddeev--Popov factors occur once: inserting a second
(4\sin^2\ell) changes the normalized left integral from (1) to (3).
This derives the Haar shape and fixes its compact probability convention; it
does not derive the continuum physical orbit measure.

### 17.2 Exact deck projectors, roots, and one Weyl (mathbf{16})

**[FINITE GROUP ARITHMETIC]** Exact quaternion multiplication reconstructs
all 24 elements of (T^*), its three (Q_8) cosets, and the character
projectors (m_q(j)).  In the integer levels used by the sharp spectrum,

\[
 M_0(\ell)=(1,0,0,1,1,0),\qquad
 M_{1,2}(\ell)=(0,0,1,0,1,1),\qquad 0\leq\ell<6,
\]

and (M_q(\ell+6)=M_q(\ell)+1).  The full adjoint deck census is
((13,4,4)); the complete one-(mathbf{16}) weight census is
((5,10,1)).  Every root and weight lies in the even-parity dual lattice.
The ordered right roots are
((+2r,q=2)) and ((-2r,q=1)); writing their real plane as (G_1(2r)) is
valid because (m_1=m_2) and the periodic block is even.

Gate 604 supplies the faithful group, Wilson data, and one Weyl
(mathbf{16}).  Gate 703 supplies the antecedent Haar/product theorem and
the isolated-(SO(3)) descent obstruction.  Here the common spectator
holonomies are retained, so the full determinant is a genuine faithful class
function rather than a center-sensitive active slice.

### 17.3 Thermal products, shifted eta, and the sharp divisor

The complex antiperiodic first-order block and periodic root block satisfy

\[
 |t(E,\alpha)|^2={\cosh\beta E+\cos\alpha\over\cosh\beta E+1},
 \qquad
 \rho_B(E,\alpha)={\cosh\beta E-\cos\alpha\over\cosh\beta E-1}.
\]

Gate 691 fixes this antiperiodic first-order convention.  The scalar,
temporal, ghost, and longitudinal branches cancel to the exact coexact
exponent (B_{nq}); Gate 695 supplies the unchanged paired retained-(B)
prescription.  No Gate-695 correction is introduced.

The exact quasi-polynomial/Hurwitz continuation reproduces the flat values

\[
 \eta^W=(167/144,-25/144,-25/144)
\]

and, keeping the positive and negative sharp spectral shifts distinct,

\[
 \eta^\sharp=(49/36,-11/36,-11/36),\qquad h^\sharp=(1,0,0).
\]

The forbidden common-regulator collapse instead produces
((25/18,-5/18,-5/18)).  The difference is not cosmetic: including the
sharp zero mode gives the factor (z(x_4)) and the exact divisor

\[
 x_4=\pi\pmod{2\pi}.
\]

Gate 694 supplies the sharp spectrum, this zero mode, the outgoing contour,
and the Morse-one window.  Gate 693 fixes the endpoint operators and the
unchanged local (a_4) scheme; flat temporal holonomy changes winding terms,
not the local (a_4F^2) coefficient.

### 17.4 Global first-order phase and Bismut--Freed line

Weighting the temporal characters by the reduced eta values gives, at both
endpoints,

\[
 \sum \bar\eta_q\alpha_q=2(r-A),
 \qquad
 \chi_{\rm vac}=\exp\{2i(A-r)\}.
\]

This is the filled-sea character, not the full finite-temperature phase; the
remaining (t)- and (z)-factors are generally complex.  The local anomaly
six-form vanishes: the (SU(4)^3) indices cancel between the two chiral
summands, the semisimple linear traces vanish, and both (SU(2)) factors
have four doublets.  Gate 593 supplies the trivial faithful mapping-torus
global character.  Gate 692 supplies the Dai--Freed transport and the
(\mathfrak N_0) reference.  Together these facts make the Bismut--Freed
line flat and give one global equivariant section on each full holonomy
torus.  The relative Dai--Freed vacuum phase remains (+1).

### 17.5 Convergence, reality, and strict positivity

The exact bounds (m_q(j)\leq j+1), (B_{nq}=O(n^2)), and the exponential
thermal tails prove absolute uniform convergence on both compact tori for
every (\(\beta/R>0\)).  Simultaneous inversion of all torus angles conjugates
the complete integrand, so (I_W) and (I_\sharp) are real.

Strict positivity does not follow from pointwise positivity—the integrands
are complex.  Instead, each factor is a positive-coefficient Fock character,
and Haar averaging projects onto invariant states.  The vacuum weight
((2,2,2,0,-2)) is cancelled by two color-four left excitations
((-2,-2,-2,0,0)) and one positive right-root oscillator
((0,0,0,0,2)).  At Wilson the two left excitations contain three wedge
singlets; at sharp the zero/(2R) block supplies three distinct choices.
The right root has multiplicity (B_{4,1}=3).  Consequently

\[
 0<I_W\leq1,\qquad 0<I_\sharp\leq1,\qquad
 C_{\rm hol}=I_\sharp/I_W>0.
\]

The analytic invariant yields the explicit lower bounds
(I_W\geq9K_We^{-7\beta/R}) and
(I_\sharp\geq9K_\sharp e^{-6\beta/R}).  Non-proof-bearing converged
cubature witnesses are

\[
\begin{array}{c|ccc}
 \beta/R&I_W&I_\sharp&C_{\rm hol}\\ \hline
 3&1.15040501\,10^{-8}&6.72991639\,10^{-8}&5.850040
\end{array}
\]

from independently refined shifted tensor-product trapezoidal rules.  The
orders (8\to10) agree to relative errors below (2\,10^{-4}) and
(2\,10^{-5}), respectively; these witnesses are not used to prove
nonvanishing.

### 17.6 Endpoint ratio, scheme, and residual-line firewall

In the common probability-Haar and (mathfrak N_0) conventions,

\[
 \boxed{\mathcal R_{\rm joint}=\mathcal R_1\,{I_\sharp\over I_W}.}
\]

The factor (C_{\rm hol}) is real positive and therefore does not alter the
single outgoing (-i/2) phase in the exact Morse-one interval
(0<\beta/R<\sqrt2\pi).  It is not multiplied by the Gate 701 homogeneous
orbit factor again.  Gate 702 supplies the endpoint split and identifies the
Polyakov residual target that is being compactly integrated here.

Gate 700's residual line and physical normalization obstruction nevertheless
remain at the continuum level.  Probability Haar is an endpoint convention,
not a derived (L^2)-to-Haar theorem across the orbit-rank jump.  Moreover
the allowed faithful characters
\((\det U_3)^a e^{ibr}\), \(3a+b\) even, change the singlet projection if a
different residual invertible counterterm scheme is chosen.  Thus the result
is a complete scalar for the declared compact benchmark, not a
normalization-independent physical scalar.

### 17.7 Firewalls and verdict

This gate makes no Lorentzian trace, no noncompact Fock determinant, no
interacting QME, no continuum physical orbit measure, no bath, and no
irreversible rate.  It selects no vacuum.  `S18-RESLINE` therefore remains
open at its physical normalization-independent level; `S3-LOR` and the full
`S5-BVOPEN` remain open.

\[
 \boxed{\text{EXIT H -- JOINT COMPACT HOLONOMY SCALAR / PHYSICAL
 NORMALIZATION CONDITIONAL}.}
\]

### 17.8 Canonical payload and interpretation

```json
{"S18_RESLINE_scalar_closed":false,"S22_HOLJNT_compact_scalar":true,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"bath_or_rate":false,"bf_determinant_line":"flat and equivariantly trivial in N0","compact_holonomy_correction":"C_hol=I_sharp/I_W>0","compact_integrals":"0<I_W,I_sharp<=1 for beta/R>0","continuum_physical_normalization_derived":false,"counterterm":"no new local a4 term; Gate-692 N0 retained","dai_freed_relative_vacuum_phase":"+1","exit":"H","fermion_functions":"complex first-order faithful class functions","full_endpoint_scalar":true,"gate":704,"gate695_correction":false,"haar_probability_normalization":"declared endpointwise compact convention","joint_holonomy_pushforward_constructed":true,"morse_one_ratio_window":"0<beta/R<sqrt(2)*pi","new_row":"S22-HOLJNT [COND]","one16_vacuum_character":"exp(2i*(x1+x2+x3-r))","physical_orbit_measure_derived":false,"products_scope":"uniformly absolutely convergent for beta/R>0","reference_normalization":"Gate-692 N0","scope":"compact Euclidean joint faithful endpoint holonomy pushforward","sharp_eta":["49/36","-11/36","-11/36"],"sharp_kernel_divisor":"x4=pi mod 2pi","vacuum_selected":false}
```

Gate 704 closes the finite compact residual integration that Gate 703 showed
could not be performed on the isolated active quotient.  The next theorem
needed for a physical scalar is not another spectral product: it is a
continuum equivariant BV pushforward proving that the field-space (L^2)
measure induces the chosen endpoint Haar/orbit measures across both
stabilizer strata.  A real-time transition rate would still require a
separate bath, damping, and recrossing construction after that.

### 17.9 Certificate record

- registration-prefix SHA-256:
  `81469504f4ec404d8f05203d4deda5029e11b74edf1b998042a2bf2766f03d97`;
- evaluation-proof SHA-256: `1817e5c7b1dc17ec4536267639a139447c59bc90d1ed4d97073284b637be7174`;
- script SHA-256: `8f05530788903a47311fcd1f6d6623fdf72c1a770b65e90b12ae4cb481995c68`;
- payload SHA-256:
  `3f02efc772d5d6a541b38ac600076889de45d37d9d951b95b23a048ff969518b`;
- common semantic ID: `sc704-3f02efc772d5d6a541b3`;
- certificate totals: **36/36 computed/static + 12/12 sourced/written assertions**;
- final registered verdict:
  **EXIT H -- JOINT COMPACT HOLONOMY SCALAR / PHYSICAL NORMALIZATION CONDITIONAL**.
