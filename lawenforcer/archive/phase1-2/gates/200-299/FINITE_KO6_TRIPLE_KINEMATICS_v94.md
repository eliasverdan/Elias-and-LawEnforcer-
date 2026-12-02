# Finite KO-6 spectral-triple kinematics from the \(Y^{14}\) spin module

## Outcome

After the pointed Majorana reduction to

\[
 \mathcal A_{\rm SM}=\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C),
\]

the inherited \(32\)-dimensional particle/CPT module carries the standard
finite KO-dimension-six kinematics:

\[
 J_F^2=1,\qquad J_FD_F=D_FJ_F,\qquad
 J_F\gamma_F=-\gamma_FJ_F.
\]

The representation obeys order zero, the general one-family
Dirac-plus-rank-one-Majorana block obeys first order, and the grading relations
hold exactly.  These structures restrict from the \(Y^{14}\) Cartan--spin
representation; they are not appended after identifying the algebra.

The result does not determine Yukawa magnitudes or supply a dynamical
principle for the full finite Dirac operator. The subsequent SC289 audit now
shows that strong zero-cycle orientability and the ordinary finite \(K_0\)
Poincare pairing fail for this module; SC290 shows that its reduced inner
fluctuations contain the Standard Model Higgs doublet but no Majorana singlet.

## 1. Finite Hilbert space and representation

Use the block order

\[
 \mathcal H_F=\mathcal H_{PL}\oplus\mathcal H_{PR}
 \oplus\mathcal H_{AL}\oplus\mathcal H_{AR},
 \qquad \dim_{\mathbb C}\mathcal H_{\bullet}=8.
\]

For \(a=(\lambda,q,m)\in\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C)\), put

\[
 \lambda_R=\operatorname{diag}(\lambda,\bar\lambda),\qquad
 m_4=\operatorname{diag}(m,\lambda).
\]

The inherited representation is

\[
 \pi_F(a)=\operatorname{diag}\left(
 q\otimes1_4,\;
 \lambda_R\otimes1_4,\;
 1_2\otimes m_4,\;
 1_2\otimes m_4
 \right).
\]

It is faithful and unital.  The separate weak and colour left supports are
joined on physical multiplets by the commuting opposite action.

## 2. Grading and real structure

Define

\[
 \gamma_F=\operatorname{diag}(1_8,-1_8,-1_8,1_8).
\]

Let \(U_J\) exchange \(PL\leftrightarrow AL\) and
\(PR\leftrightarrow AR\), preserving the internal basis, and set
\(J_F=U_JK\), where \(K\) is componentwise complex conjugation.  Directly,

\[
 J_F^2=1,\qquad J_F\gamma_FJ_F^{-1}=-\gamma_F.
\]

Moreover,

\[
 [\gamma_F,\pi_F(a)]=0,\qquad
 [\pi_F(a),J_F\pi_F(b)^*J_F^{-1}]=0.
\]

The second identity is order zero.  These signs also follow from total
Majorana--Weyl factorization: total \(Y^{14}\) charge conjugation preserves
total chirality, while four-dimensional CPT exchanges spacetime Weyl
chirality, so the internal factor exchanges finite chirality.

## 3. General one-family finite Dirac block

Order the eight particle species as

\[
 (u_r,u_g,u_b,\nu,d_r,d_g,d_b,e).
\]

The most general colour-preserving one-family Dirac matrix is

\[
 Y=\operatorname{diag}
 (y_u,y_u,y_u,y_\nu,y_d,y_d,y_d,y_e).
\]

Place \(Y\) between \(PL\) and \(PR\), \(\bar Y\) between the CPT blocks, and
add a rank-one Majorana block between \(L_N\subset PR\) and
\(J_FL_N\subset AR\).  Then

\[
 D_F^*=D_F,\qquad
 J_FD_FJ_F^{-1}=D_F,\qquad
 D_F\gamma_F+\gamma_FD_F=0.
\]

The finite first-order condition

\[
 [[D_F,\pi_F(a)],J_F\pi_F(b)^*J_F^{-1}]=0
\]

holds for arbitrary \(y_u,y_d,y_\nu,y_e\) and a Majorana coefficient.  It
enforces equality among the three colour copies of each quark Yukawa.  The
Majorana part is the equalizer calculation identifying the two complex
actions.

Thus geometry fixes the allowed block pattern, not the five mass parameters.
With several generations, the four Dirac numbers become generation matrices
and the Majorana number becomes a symmetric generation matrix.

## 4. KO dimension and exact scope

The directly verified sign triple is

\[
 (\epsilon,\epsilon',\epsilon'')=(+1,+1,-1),
\]

or

\[
 J_F^2=+1,\qquad J_FD_F=+D_FJ_F,\qquad
 J_F\gamma_F=-\gamma_FJ_F.
\]

This is the standard real-even KO-dimension \(6\) sign table.

Gate 4 establishes the finite Hilbert space, faithful representation,
grading, real structure, KO signs, order zero, and the one-family
first-order-compatible Dirac/Majorana pattern. Subsequent results settle two
items that were open in the first version of this note:

- The ordinary finite intersection form is antisymmetric of rank two and
  strong zero-cycle orientability fails on the right-lepton/CPT support
  (SC289).
- The reduced self-adjoint finite calculus has four real scalar directions,
  one complex Higgs doublet, while the commuting Majorana block does not
  fluctuate (SC290).

Still open are:

- a geometric selection of the Yukawa and Majorana magnitudes;
- a justified repair or weakening of orientability and Poincare duality;
- a dynamical generalized-spectral treatment of the pre-equalizer Majorana
  singlet;
- equivalence of the spectral action to the complete
  Chamseddine--Connes Standard Model action.

The correct status is therefore

\[
 \boxed{\text{basic finite KO-6 triple recovered; strong manifold axioms and dynamics open}.}
\]

The exact matrix audit, scripts/287_finite_ko6_triple_kinematics.py, returns
\(22\) passes with no failures.

## 5. Majorana activation audit

SC301 tests whether a standard nondegeneracy condition can strengthen the
allowed Majorana block to a forced nonzero block.  It cannot.  On the neutrino
and CPT subspace,

\[
 \det D_\nu(y_\nu,m_R)=|y_\nu|^4,
\]

so the full block is invertible at \(m_R=0\) whenever \(y_\nu\ne0\), while a
Majorana mass alone leaves two zero modes.  The first-order obstruction is
proportional to \(m_R\) and hence disappears at the origin.  Moreover, after
reduction the Majorana block commutes with \(\mathcal A_{\rm SM}\), so the
Hodge/Morita algebra generated by \(\mathcal A_{\rm SM}\) and
\([D_F,\mathcal A_{\rm SM}]\) is exactly independent of \(m_R\).

The detailed index, boundary-equivariance and APS qualification is recorded
in `Y14_MAJORANA_ACTIVATION_GATE_v94.md`; its audit script returns \(32\)
passes with no failures.
