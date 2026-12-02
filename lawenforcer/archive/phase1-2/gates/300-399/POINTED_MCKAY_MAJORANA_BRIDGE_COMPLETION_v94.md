# Pointed-McKay completion of the Majorana bridge direction

## Executive result

The positive-completion programme closes the direction and support gates, but
does not yet close the coefficient or physical-PMNS gates.

The earlier \(A_4\) no-go remains correct for the homogeneous orientation
operator \(C(n)=(n\cdot\sigma)U\): its square has no \(3_s\) component, and a
full \(A_4\) orbit average kills a triplet source.

However, the generation labels are not three interchangeable unpointed arms.
They are the three one-dimensional objects of the pointed fusion ring of
\(T^*\), and \(q=0\) is the tensor unit. Every unital fusion automorphism fixes
\(q=0\). The only possibilities are

\[
 (0,1,2)\longmapsto(0,1,2),
 \qquad
 (0,1,2)\longmapsto(0,2,1).
\]

Thus the actual pointed symmetry on the generation tips is Galois
\(\mathbb Z_2\), not full arm triality. The vector

\[
 v_{\rm nt}=(0,1,1)
\]

is canonical: it is the sum of the two nontrivial characters. Under the
unique \(A_4\)-equivariant tensor map

\[
 F(v)=v_0(E_{12}+E_{21})
      +v_1(E_{02}+E_{20})
      +v_2(E_{01}+E_{10}),
\]

it gives

\[
 F(v_{\rm nt})=C_{0L}.
\]

The bridge direction therefore survives the correct pointed/Galois symmetry
without choosing a continuous orientation.

The exact \(T^*\) four-point calculation also closes the nonzero-support gate:
the two charged \(\rho_3\) maps are rank one, nonzero, have equal norm, and
have identical complete profile quadratic forms:

\[
 \|O_0\|=2\sqrt3,
 \qquad
 \|O_1\|=\|O_2\|=2\sqrt6,
 \qquad
 A_1=A_2=2A_0.
\]

What remains unproved is the conversion of these normalized harmonic
intertwiners into a zero-order Majorana mass coefficient and its normalization
relative to the diagonal Majorana gap. The affine-\(E_6\) Green tensor gives a
canonical tri-bimaximal shape, but it is a Kähler/kinetic tensor. Canonical
normalization either acts universally and cancels from relative mixing or, if
applied only to \(\nu_R\), cancels exactly from the type-I seesaw.

Accordingly,

\[
 \boxed{
 \begin{array}{c}
 \text{bridge direction and paired nonzero support: derived},\\
 \text{bridge/gap coefficient and full PMNS matrix: not derived}.
 \end{array}}
\]

The exact audit is
scripts/306_pointed_mckay_majorana_bridge_completion.py (41/41 PASS).

## 1. Why the tensor unit changes the quotient problem

The three one-dimensional representations form the character ring of
\(\mathbb Z_3\). A unital ring automorphism must fix \(\chi_0\) and preserve
character multiplication. Hence

\[
 q\longmapsto aq,
 \qquad a\in\mathbb Z_3^\times=\{1,2\}.
\]

The cyclic arm permutation

\[
 \chi_0\mapsto\chi_1\mapsto\chi_2\mapsto\chi_0
\]

is an automorphism of the unpointed affine-\(E_6\) graph, but not a unital
automorphism of its fusion category because it moves the tensor unit.

This distinction supplies a route independent of the Clifford square.
Averaging \(C_{0L}\) over the actual pointed group gives

\[
 \frac12\left(C_{0L}+P_\sigma C_{0L}P_\sigma\right)=C_{0L}.
\]

The orientation-space no-go is unchanged; the bridge is instead constructed
from the pointed representation category and its charged support.

## 2. Exact charged-map theorem

With the common \(\rho_3\) profile, the exact projected sectors are

\[
 \begin{aligned}
 O_0&=(2,3)\otimes(0,1_0)\otimes(1,2_0)\otimes(1,2_0),\\
 O_1&=(2,3)\otimes(4,1_1)\otimes(3,2_2)\otimes(1,2_0),\\
 O_2&=(2,3)\otimes(4,1_2)\otimes(3,2_1)\otimes(1,2_0).
 \end{aligned}
\]

The exact Haar projectors give

\[
 \operatorname{rank}O_0
 =\operatorname{rank}O_1
 =\operatorname{rank}O_2=1
\]

and

\[
 \|O_0\|_F=2\sqrt3,
 \qquad
 \|O_1\|_F=\|O_2\|_F=2\sqrt6.
\]

The stronger identities \(A_1=A_2=2A_0\) hold on the entire
nine-dimensional profile family, before choosing a profile vector.

These facts prove that both Galois-paired charged supports are available and
nonzero. They do not yet prove

\[
 M_R^{\rm eff}\supset zC_{0L}.
\]

That step requires a Pati--Salam-breaking expectation value, its coupling to
the coefficient module, and a common normalization with the diagonal
Majorana entries. Multiplying the allowed bridge by any real coefficient
preserves all pointed and Galois selection rules.

## 3. The affine-\(E_6\) Green tensor

Restrict the Moore--Penrose inverse of the affine Cartan matrix to its three
one-dimensional tip nodes. The exact matrix is

\[
 G_{\rm tip}
 =
 \frac{167}{288}I_3
 -\frac{25}{288}(C_{0L}+S_{12}),
 \qquad
 S_{12}=E_{12}+E_{21}.
\]

Writing \(D=167/288\) and \(O=-25/288\), its \(0,+,-\) form is

\[
 G_{\rm tip}
 =
 \begin{pmatrix}
 D&\sqrt2O&0\\
 \sqrt2O&D+O&0\\
 0&0&D-O
 \end{pmatrix}.
\]

Therefore

\[
 \frac{z}{y-x}=\frac{O}{O}=1,
 \qquad
 \sin^2\theta=\frac13.
\]

Its Fourier/deck form is

\[
 \operatorname{diag}\left(\frac{13}{32},\frac23,\frac23\right).
\]

The tensor canonically supplies the tri-bimaximal direction, but retains a
twofold eigenvalue and does not supply the corrected solar value.

## 4. Kähler-normalization cancellation theorem

Let \(K=G_{\rm tip}>0\) be used as a generation kinetic metric.

If the same \(K\) acts on left and right leptons and the unnormalized Dirac
and Majorana matrices are scalar, canonical normalization gives

\[
 Y_e\propto K^{-1},\qquad
 m_D\propto K^{-1},\qquad
 M_R\propto K^{-1}.
\]

Consequently

\[
 m_\nu=-m_DM_R^{-1}m_D^T\propto K^{-1},
\]

so the charged-lepton and neutrino Hermitian operators commute.

If \(K\) acts only on \(\nu_R\), then

\[
 m_D\propto K^{-1/2},
 \qquad
 M_R\propto K^{-1},
\]

and

\[
 m_\nu\propto K^{-1/2}K K^{-1/2}=I_3.
\]

Thus the Kähler tensor cannot be transferred into PMNS mixing by canonical
normalization alone.

## 5. General pointed Majorana tensor

The most general real symmetric matrix invariant under pointed Galois exchange
is

\[
 M_R=
 \begin{pmatrix}
 a&b&b\\
 b&c&d\\
 b&d&c
 \end{pmatrix}.
\]

In the \(0,+,-\) basis,

\[
 M_R=
 \begin{pmatrix}
 a&\sqrt2b&0\\
 \sqrt2b&c+d&0\\
 0&0&c-d
 \end{pmatrix}.
\]

Hence

\[
 z=b,\qquad y-x=c+d-a,
\]

and the direct-neutrino solar gate is

\[
 \boxed{
 \frac{b}{c+d-a}=0.843318637444\ldots
 }.
\]

Pointing and Galois reality derive equality of the two bridge entries. They do
not relate \(b\) to \(a,c,d\).

Starting from the affine-\(E_6\) seed and adding the allowed paired cell,

\[
 M_R=G_{\rm tip}+\delta D_{12},
\]

gives

\[
 \frac{z}{y-x}=\frac{O}{O+\delta}.
\]

The ledger angle would require

\[
 \frac{\delta}{O}=0.185791414537\ldots.
\]

This is a sharp target, not a derivation. Neither the exact \(T^*\) map norms
nor the Green tensor currently supplies it.

There is a tempting numerical near miss:

\[
 e^{1/6}-1=0.181360\ldots,\qquad
 \frac{z}{y-x}=e^{-1/6}=0.846482\ldots,
\]

which would give

\[
 \sin^2\theta
 =\frac12\left(1-\frac1{\sqrt{1+8e^{-1/3}}}\right)
 =0.307296\ldots.
\]

But \(1/12\) is a logarithmic determinant-cell weight, not a first-order
Majorana amplitude. Assigning two such cells to \(\delta/O\) without an
operator derivation would be numerology.

## 6. Full seesaw and charged-lepton dependence

Even a direct postulate \(M_R\propto G_{\rm tip}\) does not determine the
neutrino diagonalization. For

\[
 m_D=\operatorname{diag}(1,p,p),
\]

the seesaw matrix \(-m_DG_{\rm tip}^{-1}m_D^T\) gives

\[
 \begin{array}{c|ccc}
 p&0.7&1&1.3\\ \hline
 \theta_{0+}&19.7208^\circ&35.2644^\circ&16.6229^\circ.
 \end{array}
\]

The Dirac-neutrino coefficients must therefore be derived in the same
calculation.

For diagnosis, combine the tri-bimaximal neutrino candidate with the existing
charged-lepton rotation

\[
 \theta_d=12.105469968^\circ.
\]

It gives the reactor value

\[
 |U_{e3}|^2=\frac12\sin^2\theta_d=0.021989542574
\]

independently of phase, but the solar result is

\[
 \begin{array}{c|c}
 \text{charged-lepton phase}&\sin^2\theta_{12}\\ \hline
 \arccos(1/3)&0.294237119140\\
 2\pi/3&0.410714283331\\
 75.859501642^\circ&0.306681471543.
 \end{array}
\]

The phase required by the ledger value is neither the tetrahedral phase nor
the \(\mathbb Z_3\) Fourier phase.

## 7. Why the transferred spectral action does not finish the proof

The recovered parent Pati--Salam geometry contains the full Majorana
fluctuation multiplet, so a field capable of carrying this support exists in
the transferred generalized calculus.

But the transfer theorem explicitly leaves the finite Dirac parameters and
cutoff moments as inputs. The full-field scalar-potential audit also finds
that the aligned Majorana configuration is not selected as the global minimum
on the tested branch. On the reduced Standard Model algebra the Majorana block
commutes with the algebra and produces no singlet inner fluctuation.

Thus the transferred spectral action supplies neither a dynamically selected
coefficient multiplying \(C_{0L}\) nor an identity relating it to the diagonal
gap, \(m_D\), and the charged-lepton phase.

## 8. Strongest positive theorem now justified

### Pointed-McKay bridge theorem

Assume the regular \(T^*/Q_8\) coefficient module. Then:

1. the tensor unit canonically distinguishes \(q=0\);
2. unital fusion symmetry reduces to Galois \(1\leftrightarrow2\);
3. the unique minimal real symmetric charged tensor joining the unit sector
   to the sum of nontrivial sectors is \(C_{0L}\);
4. the exact \(T^*\) \(\rho_3\) maps on both charged supports are nonzero,
   rank one, and Galois-equal;
5. therefore the bridge direction and its paired support are intrinsic to the
   pointed boundary data.

The theorem does not fix the reduced coefficient multiplying that support.

## 9. Remaining positive-completion theorem

A full completion now requires one concrete operator statement:

> Starting from the full pre-equalizer Pati--Salam fluctuation on the pointed
> \(T^*\) coefficient module, derive a nonzero stationary charged profile and
> compute, with one common normalization, the four pointed Majorana
> coefficients \(a,b,c,d\), the Galois-even Dirac-neutrino coefficients, and
> the charged-lepton diagonalizer. Compute the physical PMNS matrix without
> fitting a reduced coefficient or phase.

The existing transferred potential cannot prove this because its relevant
coefficients are inputs and its aligned Majorana branch is not the global
minimum. A successful result therefore requires a new matched relative-EFT
term, boundary functional, or independently derived constraint.

## 10. Adjudication

- **Closed:** canonical \(C_{0L}\) direction from pointed fusion data.
- **Closed:** survival under the correct Galois symmetry.
- **Closed:** nonzero, equal charged \(T^*\) supports.
- **Open:** conversion of harmonic overlap into a Majorana mass coefficient.
- **Open:** bridge/gap normalization.
- **Open:** common \(M_R,m_D,M_e\) calculation and full PMNS diagonalization.

The solar prediction remains conditional, but the remaining gap is now
dynamical and scalar: it is no longer selection of an arbitrary direction
inside \(3_s\).

## 11. Matched boundary/ALE functional follow-up

SC307 tests the strongest simultaneous construction using the already
available collar DtN operator, affine-\(E_6\) Green kernel, and bilinear
deck-charge projectors.

The conjugate relative DtN defect vanishes exactly under the complete collar
antiunitary. The Green kernel does project to all three required texture
supports:

\[
 G_{\rm tip}=G_0+G_1+G_2,
\]

and \(G_1+G_2\) contains \(O C_{0L}\). However, each \(G_s\) has singular
values \(\{|D|,|O|,|O|\}\), so the common-kernel \(M_e\) and \(m_D\) are
exactly twofold degenerate. The full common Majorana kernel has bridge ratio
one. The target would require a new charged/neutral vertex weight

\[
 \frac{\beta}{\alpha}=0.976379819303\ldots.
\]

The functional therefore does not close with existing data. The irreducible
missing structure is a canonically normalized cubic boundary vertex and a
nonzero stationary charged profile. See
MATCHED_BOUNDARY_ALE_ZERO_ORDER_FUNCTIONAL_GATE_v94.md and
scripts/307_matched_boundary_ale_zero_order_functional.py (49/49 PASS).
