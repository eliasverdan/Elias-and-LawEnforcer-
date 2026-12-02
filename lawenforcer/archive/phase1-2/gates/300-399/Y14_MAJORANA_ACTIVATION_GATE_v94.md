# Majorana activation gate for the canonical \(Y^{14}\) orbit

## 1. Question and answer

The canonical-algebra theorem now leaves one binary datum:

\[
 m_R=0\qquad\hbox{or}\qquad m_R\ne0.
\]

Could an index, an intrinsic APS boundary condition, or a standard
nondegeneracy property of the \(Y^{14}\) Dirac operator exclude the first
possibility?

The answer for the structures presently derived is **no**.  This is not only
an absence of a construction.  Under the natural fixed-carrier and
Pati--Salam-equivariance hypotheses, there are direct obstructions:

1. ordinary index theory is insensitive to the bounded zero-order Majorana
   coefficient;
2. a bare Pati--Salam-equivariant boundary operator is forbidden from carrying
   the required particle--antiparticle mixing;
3. the standard finite spectral-triple axioms become weaker, not stronger, at
   \(m_R=0\);
4. invertibility of the full neutrino block is controlled by the Dirac
   neutrino coupling and does not require \(m_R\);
5. Hodge/Morita nondegeneracy is blind to the reduced Majorana block because
   that block commutes with the Standard Model algebra.

SC302 constructs the actual thirteen-dimensional tangential operator and
closes the exact-APS proposal negatively for the current bare geometry.  The
operator has a strict gap at \(m_R=0\), the noncompact fibre produces
continuous bands rather than an isolated packet, and the canonical real
crossing form has zero signature.

## 2. Fixed-carrier activation theorem

Let

\[
 D_F(m)=D_F(0)+mM+\bar m M^*,
\]

where \(M\) is the rank-one operator between a decomposable line
\(L\subset(\bar4,1,2)\) and \(JL\).  Suppose:

- the Hilbert carrier, grading and real structure are fixed;
- \(mM+\bar mM^*\) is a bounded zero-order term in the product Dirac
  operator;
- a boundary realization is either fixed, transported by a spectral section,
  or is the exact APS realization of an explicitly stated tangential family;
- before choosing a breaking datum, an intrinsic boundary operator respects
  the full compact Pati--Salam action.

Then the following statements hold.

### Theorem 2.1

**(a) Ordinary index.** The Fredholm index of the bulk chiral Dirac operator is
independent of \(m\).  On the one-family finite carrier,

\[
 \operatorname{ind}D_F^+
 =\dim\mathcal H_F^+-\dim\mathcal H_F^-=16-16=0
\]

for every matrix entry, including \(m=0\).  Thus no ordinary integer index can
activate the Majorana channel.

**(b) Intrinsic boundary equivariance.** Let

\[
 \mathcal R=(\bar4,1,2),\qquad J\mathcal R=(4,1,2).
\]

For the central element \(z=iI_4\in SU(4)\), \(z\) acts as \(-i\) on
\(\mathcal R\) and \(+i\) on \(J\mathcal R\).  If a complex-linear boundary
block \(T:\mathcal R\to J\mathcal R\) is Pati--Salam equivariant, then

\[
 iT=T(-i),
\]

so \(T=0\).  Equivalently,

\[
 \operatorname{Hom}_{K_{\rm PS}}(\mathcal R,J\mathcal R)=0.
\]

Therefore a bare symmetry-preserving tangential operator cannot itself contain
the Majorana activation.  Once an SM stabilizer has been selected,
\(\nu_R\) and \(J\nu_R\) are singlets and the block is allowed, but symmetry
then permits every \(m\in\mathbb C\), including zero.

**(c) Finite invertibility.** In the basis
\((\nu_L,\nu_R,J\nu_L,J\nu_R)\), the self-adjoint neutrino block is

\[
 D_\nu(y,m)=
 \begin{pmatrix}
 0&\bar y&0&0\\
 y&0&0&m\\
 0&0&0&y\\
 0&\bar m&\bar y&0
 \end{pmatrix},
\qquad
 \det D_\nu=|y|^4.
\]

Hence \(y_\nu\ne0\) makes the block invertible even at \(m_R=0\).  Conversely,
\(y_\nu=0\) and \(m_R\ne0\) leaves a two-dimensional kernel.  Full-Dirac
invertibility cannot single out a nonzero Majorana coefficient.

**(d) Standard axioms.** Self-adjointness, the KO-6 reality signs, grading,
order zero and first order all admit \(m=0\).  In fact the Majorana
first-order defect found in SC300 is

\[
 m\,[\chi_\ell(a)-\chi_R(a)]
   [\chi_R(b)-\chi_\ell(b)],
\]

which vanishes identically when \(m=0\).  The finite compact-resolvent and
bounded-commutator conditions are automatic.  Ordinary orientability and the
finite Poincare pairing depend on the representation, \(J\), and \(\gamma\),
not on whether this coefficient vanishes.

**(e) Hodge/Morita nondegeneracy.** On the reduced algebra,

\[
 [M,a]=0\qquad(a\in\mathcal A_{\rm SM}).
\]

Consequently

\[
 \operatorname{Cl}_{D_F(m)}(\mathcal A_{\rm SM})
 =\langle\mathcal A_{\rm SM},[D_F(m),\mathcal A_{\rm SM}]\rangle
 =\operatorname{Cl}_{D_F(0)}(\mathcal A_{\rm SM}).
\]

Any Hodge condition formulated through this generated Clifford algebra is
exactly independent of \(m_R\).  The published Standard Model Hodge analysis
indeed treats Dirac neutrinos and requires the Dirac neutrino mass matrices to
be invertible; it does not decide whether neutrinos are Dirac or Majorana.

Together, (a)--(e) prove the fixed-carrier no-go.

## 3. Why exact APS is different, and what the full test finds

For a tangential family \(B_s\), the exact APS projector

\[
 P_s=1_{[0,\infty)}(B_s)
\]

jumps when an eigenvalue crosses zero.  The APS index variation is the
spectral flow of \(B_s\).  Thus an exact boundary problem can distinguish two
specified endpoints if an actual crossing is present.  It does not follow
that a coefficient in the endpoint Dirac operator must be nonzero.

There are three distinct cases:

1. **Gapped family.** No crossing occurs, so the APS index is locally constant.
2. **Transported spectral section.** The crossing packet is assigned
   continuously and differs from exact APS by finite rank; the underlying
   bulk symbol still does not activate \(m_R\).
3. **Protected exact crossing.** A nonzero spectral flow is possible, but it
   must be computed from a specified \(B_s\), its topology, and its crossing
   form.  Calling the varying eigenvalue a Majorana mode is an additional
   identification that must be proved.

SC302 now fixes the actual current product realization, fibre-spin
multiplicity and thirteen-dimensional operator.  It falls into case 1:
\(B_0^2\ge11/4\) at \(m_R=0\), so no kernel or crossing form exists there.
The noncompact fibre supplies continuous bands rather than an isolated
packet.  Independently, the spectral-section obstruction on an interval
vanishes since \(K^1([0,1])=0\), and an artificially isolated
charge-conjugate packet has cancelling spectral flow.  These results close
the APS route under the present hypotheses.

## 4. Other apparent nondegeneracy routes

### 4.1 Spectral action

Already at quadratic order,

\[
 \operatorname{Tr}D_\nu(y,m)^2=4|y|^2+2|m|^2.
\]

It is even in \(m\), so \(m=0\) is automatically stationary.  A spectral
potential may make the origin unstable only through additional coefficients
and fields; that is dynamics, not intrinsic Dirac nondegeneracy.  The
transferred Pati--Salam potential audit did not provide the required global
minimum on the reachable branch.

### 4.2 Pfaffian or determinant nonvanishing

Demanding a nonzero Majorana Pfaffian would simply restate \(m_R\ne0\).  The
full neutrino determinant does not help because it equals \(|y_\nu|^4\).
A zero fermion determinant makes that background's partition function vanish;
it is not by itself a mathematical inconsistency.  Moreover, the retained
Pati--Salam fermion representation has already been shown to have trivial
local and global anomaly character, so anomaly cancellation supplies no
missing Majorana term.

### 4.3 Callias, domain-wall or mod-two index

Such indices can classify *already gapped* mass phases or force a zero crossing
between asymptotic masses.  Their Fredholm hypotheses normally require an
invertible mass at infinity.  They could therefore constrain the sign or
homotopy class of a nonzero Majorana mass, but cannot derive its nonvanishing
without a new asymptotic or boundary condition.  In the actual neutrino block,
the nonzero Dirac mass already supplies a gap.

## 5. The full tangential gate has now been tested

SC302 performs the proposed decisive test on

\[
 \Sigma^3_{\rm GUT}\times SL(4,\mathbb R)/SO(4)\times I_{\rm conf}.
\]

The result is negative under the current hypotheses:

1. the explicit Clifford-product operator obeys
   \(B_0^2=D_\Sigma^2+D_{F_0}^2+D_{\rm conf}^2\);
2. the most favourable conformal parity still gives the normalized lower
   bound \(B_0^2\ge11/4\), so \(\ker B_0=0\);
3. the unquotiented traceless fibre gives continuous Plancherel bands and no
   canonically isolated eigenpacket;
4. a small bounded Majorana perturbation cannot cross zero, while a
   Clifford-odd mass opens the gap;
5. on an artificially aligned \(L\oplus JL\) packet the quaternionic crossing
   form has signature zero by charge-conjugate cancellation;
6. the zero-Majorana endpoint is already invertible and its sign projection
   is unambiguous.

The existing MacDowell--Mansouri instanton also does not evade the result: its
Pauli block contributes \(+M^\dagger M\) to the square and therefore opens a
gap.  The complete theorem and its precise scope are recorded in
`Y14_FULL_TANGENTIAL_MAJORANA_CROSSING_GATE_v94.md`.

A crossing can still be engineered by adding a compact quotient, localising
defect, or symmetry-breaking boundary field.  Those are new data, not a
consequence of the bare homogeneous operator.

## 6. Consequence for the algebra-emergence claim

The strongest established statement remains conditional but substantive:

> The ordered \(Y^{14}\) geometry canonically determines the Pati--Salam
> algebra, the unique decomposable closed Majorana orbit, and, for any nonzero
> activation on that orbit, the unique largest first-order equalizer
> \(\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C)\).

SC301 shows that the word "nonzero" cannot be removed by a generic index,
invertibility or standard finite-triple regularity axiom.  SC302 closes the
remaining full-boundary spectral-flow route for the current geometry.  The
conditional statement is therefore the strongest result presently justified.

## 7. Verification and primary references

Run

```powershell
python scripts/301_majorana_activation_no_go.py
python scripts/302_full_tangential_majorana_crossing_gate.py
```

The audits return \(32+55\) passes and no failures.  SC301 checks finite-index
insensitivity, exact-APS rank jumps versus gapped families, the
Pati--Salam-centre intertwiner obstruction, the neutrino determinant, the
even spectral invariant, and the homogeneous first-order limit.  SC302
constructs the thirteen Clifford generators and product operator, proves the
vacuum gap and continuous-band obstruction, computes the real crossing form,
checks endpoint admissibility, and closes the existing MM-instanton loophole.

Primary references:

- D. van den Dungen and L. Ronge,
  [The APS-index and the spectral flow](https://arxiv.org/abs/2004.01085).
- S. Goette and U. Semmelmann,
  [The point spectrum of the Dirac operator on noncompact symmetric spaces](https://arxiv.org/abs/math/9903177).
- A. L. Carey, D. Potapov and F. A. Sukochev,
  [Spectral flow is the integral of one forms on the Banach manifold of self adjoint Fredholm operators](https://arxiv.org/abs/0807.2129).
- L. Dabrowski and A. Sitarz,
  [Fermion masses, mass-mixing and the almost commutative geometry of the Standard Model](https://arxiv.org/abs/1806.07282).
- L. Dabrowski, F. D'Andrea and A. Sitarz,
  [The Standard Model in noncommutative geometry: fundamental fermions as internal forms](https://arxiv.org/abs/1703.05279).
