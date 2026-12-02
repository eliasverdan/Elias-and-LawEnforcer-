# Regular-generation coefficient triple and gauge-cost gate

## Executive result

There is one mixing-compatible, gauge-safe way to adjoin the canonical
three-character structure to the recovered finite Standard Model triple: a
**coefficient extension**, rather than an enlargement of the fluctuated local
observable algebra.

Let

\[
 B_{\rm gen}=C^*(\mathbb Z_3)\simeq\mathbb C^3,
 \qquad K_{\rm reg}=\mathbb C[\mathbb Z_3]
 =\chi_0\oplus\chi_1\oplus\chi_2.
\]

If every chiral $16$-atom is required to carry the minimal faithful
$B_{\rm gen}$-module, then its generation multiplicity is uniquely
$(1,1,1)$.  The finite Hilbert space is

\[
 \mathcal H_F^{\rm reg}=\mathcal H_F^{(1)}\otimes K_{\rm reg}.
\]

If $B_{\rm gen}$ is kept outside the fluctuated gauge algebra, this adds no
gauge boson and no scalar.  The Standard Model gauge group and one-Higgs
one-form calculus are unchanged.

If instead $B_{\rm gen}$ is promoted through the natural untwisted tensor
product to a local observable factor, the real structure which exchanges
$\chi_1$ and $\chi_2$ produces one additional continuous family gauge factor
with charges

\[
 X=(0,+1,-1).
\]

It survives unimodularity.  Ordinary first order then forces all neutral
Dirac generation matrices to be diagonal in the character basis.  Thus the
untwisted local-algebra branch has both an extra $U(1)_X$ gauge field and a
CKM no-go unless one adds symmetry-breaking link fields or abandons ordinary
first order.  An antiparticle-twisted local representation can put
$B_{\rm gen}$ in the real centre and remove the extra gauge field, but
ordinary first order still makes its neutral Yukawa matrices diagonal.

On the gauge-safe coefficient branch the complete spectral classification is

\[
 M_u,M_d,M_\nu,M_e\in M_3(\mathbb C),
 \qquad M_R\in\operatorname{Sym}_3(\mathbb C).
\]

The spectral axioms alone therefore allow, but do not predict, flavour.
Exact $\mathbb Z_3$ or $A_4$ equivariance is too strong: it makes CKM
mixing trivial and produces degeneracies.  Realistic flavour requires a
small set of geometrically selected symmetry-breaking coefficient tensors.

The exact symbolic audit is
`scripts/303_regular_generation_coefficient_triple.py` (`44/44 PASS`).

## 1. Input from the $Y^{14}$ programme

The existing construction supplies three distinct pieces which must remain
separate.

1. The recovered one-family KO-six finite datum

   \[
   (\mathcal A_{\rm SM},\mathcal H_F^{(1)},D_F,J_F,\gamma_F),
   \qquad
   \mathcal A_{\rm SM}=\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C).
   \]

2. The canonical boundary cover

   \[
   p:S^3/Q_8\longrightarrow S^3/T^*,
   \qquad \operatorname{Deck}(p)=\mathbb Z_3,
   \]

   and its three character lines $\ell_0,\ell_1,\ell_2$.

3. The obstruction already proved in
   `REGULAR_PUSHFORWARD_RESEARCH_v94.md`: the existence of the cover and of
   three APS problems does not identify their direct sum with the physical
   fermion bundle.

Consequently the following construction is a precise closure of the named
premise $A_{\rm alg}^{16}$, not a derivation of that premise from bare
metric-bundle geometry.

## 2. The coefficient-extended real datum

Write the minimal central idempotents of $B_{\rm gen}$ as $e_q$,
$q\in\mathbb Z_3$, and choose the character basis

\[
 K_{\rm reg}=\operatorname{span}\{|0\rangle,|1\rangle,|2\rangle\},
 \qquad
 \pi_B(e_q)=|q\rangle\langle q|.
\]

The deck generator is

\[
 U=\operatorname{diag}(1,\omega,\omega^2),
 \qquad \omega=e^{2\pi i/3}.
\]

Character conjugation is implemented by

\[
 J_K\!\left(\sum_qz_q|q\rangle\right)
 =\sum_q\overline{z_q}|-q\rangle,
 \qquad J_K^2=1,
\]

so $J_Ke_qJ_K^{-1}=e_{-q}$.

Define

\[
 \begin{aligned}
 \mathcal H_F^{\rm reg}&=\mathcal H_F^{(1)}\otimes K_{\rm reg},\\
 \pi_{\rm reg}(a)&=\pi_F(a)\otimes1_3,\\
 \gamma_{\rm reg}&=\gamma_F\otimes1_3.
 \end{aligned}
\]

The antiparticle character labels can be ordered so that the total real
structure is $J_F\otimes J_K$.  In that ordering the CPT blocks of every
Dirac generation matrix are the corresponding $J_K$-conjugates, while the
physical right-neutrino bilinear is represented by a symmetric matrix
$M_R=M_R^T$.

### Definition: non-gauged coefficient datum

The pair $(B_{\rm gen},K_{\rm reg})$ is called a coefficient datum when

- $B_{\rm gen}$ is represented in the commutant of the observable
  Standard Model algebra;
- $B_{\rm gen}$ is not included in the algebra used to define local
  unitaries or represented one-forms;
- commutators $[D_F,B_{\rm gen}]$ are fixed flavour-breaking coefficients,
  not fluctuated bosonic fields.

This is not an ordinary extra summand of an almost-commutative spectral
algebra.  It is a finite coefficient/module structure attached to the
boundary problem.

## 3. Conditional regular-generation theorem

### Theorem 1

Assume:

1. the physical boundary coefficient algebra contains
   $B_{\rm gen}=C^*(\mathbb Z_3)$;
2. each chiral $16$-atom is a faithful $B_{\rm gen}$-module;
3. its coefficient multiplicity is minimal among faithful modules.

Then each $16$-atom has coefficient module $K_{\rm reg}$, uniquely up to
unitary equivalence, and hence contains exactly one copy of each character:

\[
 E_{16}=16\otimes(\ell_0\oplus\ell_1\oplus\ell_2).
\]

#### Proof

A finite-dimensional representation of
$B_{\rm gen}=\mathbb Ce_0\oplus\mathbb Ce_1\oplus\mathbb Ce_2$ has a
multiplicity vector $(n_0,n_1,n_2)$.  It is faithful exactly when every
$e_q$ has nonzero support, so $n_q\geq1$.  Minimal total dimension
therefore gives

\[
 (n_0,n_1,n_2)=(1,1,1).
\]

This is the regular representation of $\mathbb Z_3$.  Finite-dimensional
representations of the commutative semisimple algebra are classified by
these multiplicities, proving uniqueness. $\square$

The theorem closes $A_{\rm reg}$ exactly once assumptions 1--3 are made.
The substantive new input is assumption 2: **minimal faithfulness is required
separately on every chiral $16$, not merely on the total Hilbert space**.

## 4. Gauge-cost theorem for the untwisted local-algebra branch

Consider first the natural tensor-product local observable enlargement

\[
 C^\infty(X)\otimes
 \bigl(\mathcal A_{\rm SM}\otimes B_{\rm gen}\bigr).
\]

In this branch $B_{\rm gen}$ acts by the same diagonal matrix on the particle
and CPT blocks, while $J_K$ exchanges character labels.

For a unitary

\[
 u=\operatorname{diag}(u_0,u_1,u_2)\in U(B_{\rm gen}),
\]

the real gauge action on $K_{\rm reg}$ is

\[
 uJ_KuJ_K^{-1}
 =\operatorname{diag}
 \bigl(1,u_1\overline{u_2},u_2\overline{u_1}\bigr).
\]

### Theorem 2

The image of $U(B_{\rm gen})$ in the real gauge group is one-dimensional.
Its generator has family charges

\[
 X=\operatorname{diag}(0,1,-1).
\]

It is not removed by unimodularity on three $16$-plets.

#### Proof

Writing $u_q=e^{i\theta_q}$, the induced phases are

\[
 (0,\theta_1-\theta_2,\theta_2-\theta_1).
\]

This linear map has rank one.  Moreover

\[
 \operatorname{Tr}_{3\times16}X
 =16(0+1-1)=0,
\]

so the generator already satisfies unimodularity. $\square$

The extra factor is anomaly-free across the three complete $16$-plets:

\[
 \sum_qX_q=0,
 \qquad \sum_qX_q^3=0.
\]

The same first sum cancels the mixed $G^2U(1)_X$ anomalies for each common
Pati--Salam or Standard Model representation.  Anomaly freedom therefore
does not remove the new gauge boson.

### Theorem 3: first-order flavour obstruction

With $B_{\rm gen}$ in the local algebra and ordinary first order, a neutral
Dirac generation matrix $M$ is diagonal in the character basis.

#### Proof

For $b,b'\in B_{\rm gen}$, the opposite action is

\[
 b'{}^o=J_Kb'^*J_K^{-1},
 \qquad (b'{}^o)_q=b'_{-q}.
\]

The generation part of first order is

\[
 [[M,b],b'{}^o]_{ij}
 =M_{ij}(b_j-b_i)(b'_{-j}-b'_{-i}).
\]

For every $i\neq j$, projectors $b,b'$ can be chosen so that both
differences are nonzero.  Hence $M_{ij}=0$. $\square$

Thus the untwisted local $\mathbb C^3$ factor does not give a cost-free
derivation of three generations.  It gives a gauged family symmetry and
removes neutral inter-generation Yukawa mixing.  Off-diagonal link terms
would require charged scalar fluctuations and, in the present setup,
relaxation of ordinary first order.

### Real-central twisted local branch

There is a second local representation which must be distinguished from the
untwisted tensor product.  Let $B_{\rm gen}$ act by $b$ on particle blocks and
by

\[
 \alpha(b)=P_{\rm inv}bP_{\rm inv},
 \qquad
 P_{\rm inv}|q\rangle=|-q\rangle,
\]

on antiparticle blocks.  With the same character-inverting real structure,

\[
 J\pi_B(b)^*J^{-1}=\pi_B(b).
\]

Thus this represented copy of $B_{\rm gen}$ lies in the real centre
$\mathcal A_J$ and

\[
 \pi_B(u)J\pi_B(u)J^{-1}=1
\]

for every unitary $u$.  It has no additional gauge field.  However its
opposite action on the particle blocks is again the same diagonal
$\mathbb C^3$ action, so the proof of Theorem 3 still forces every neutral
Dirac generation matrix to be diagonal.

The two local branches therefore give a precise alternative:

- untwisted local action: one anomaly-free $U(1)_X$ and diagonal Yukawas;
- real-central twisted action: no extra gauge boson, but still diagonal
  Yukawas.

Neither local branch accommodates observed mixing under ordinary first order.

## 5. Gauge-safe branch

Keep $\mathcal A_{\rm SM}$, rather than
$\mathcal A_{\rm SM}\otimes B_{\rm gen}$, as the algebra of observables.
Then every represented algebra element has the form

\[
 \pi_F(a)\otimes1_3.
\]

Consequently:

- the gauge Lie algebra is exactly the one-family Standard Model gauge Lie
  algebra;
- triplication multiplies the unimodularity trace but does not change its
  kernel;
- the represented one-form calculus remains the single complex Higgs
  doublet found in the one-family and three-family audits;
- $[D_F,B_{\rm gen}]$ creates neither gauge connections nor scalar inner
  fluctuations because $B_{\rm gen}$ is not in the fluctuated algebra.

This is a genuine zero-gauge-cost construction.  Its price is equally exact:
the coefficient axiom is extra structure, and the spectral first-order
condition places no restriction on generation matrices.

An explicit antiparticle-character reindexing verifies that the
character-inverting real structure is unitarily equivalent to the ordinary
three-copy KO-six ordering.  Arbitrary complex Dirac generation matrices and
a generic symmetric Majorana matrix continue to satisfy self-adjointness and
KO reality.

## 6. Complete Dirac classification

For each fermion species $f=u,d,\nu,e$, the allowed generation operator is

\[
 M_f\in\operatorname{End}_{\mathbb C}(K_{\rm reg})=M_3(\mathbb C).
\]

Define its $\mathbb Z_3$ adjoint-charge components by

\[
 M_f^{[r]}=\frac13\sum_{k=0}^2
 \omega^{-rk}U^kM_fU^{-k},
 \qquad r=0,1,2.
\]

Then

\[
 UM_f^{[r]}U^{-1}=\omega^rM_f^{[r]},
 \qquad M_f=\sum_{r=0}^2M_f^{[r]}.
\]

Explicitly,

\[
 M_f^{[0]}=
 \begin{pmatrix}a_0&0&0\\0&a_1&0\\0&0&a_2\end{pmatrix},
\]

\[
 M_f^{[1]}=
 \begin{pmatrix}0&0&b_0\\b_1&0&0\\0&b_2&0\end{pmatrix},
 \qquad
 M_f^{[2]}=
 \begin{pmatrix}0&c_0&0\\0&0&c_1\\c_2&0&0\end{pmatrix}.
\]

Each charge sector has complex dimension three, and the decomposition is
complete.  Thus the four Dirac matrices contain $4\times9$ complex
coefficients before field-basis identifications.

If exact neutral $\mathbb Z_3$ equivariance is imposed, only
$M_f^{[0]}$ remains.  All four matrices are diagonal in the same character
basis, so

\[
 [M_uM_u^*,M_dM_d^*]=0
\]

and CKM mixing is trivial.  Exact $\mathbb Z_3$ is therefore not the desired
flavour principle; the $r=1,2$ components must occur as controlled
symmetry-breaking coefficients.

## 7. Complete Majorana classification

KO-six reality requires the right-neutrino generation bilinear to be
symmetric:

\[
 M_R=M_R^T,
 \qquad \dim_{\mathbb C}\operatorname{Sym}_3(\mathbb C)=6.
\]

Decompose by bilinear deck charge:

\[
 M_R^{[s]}=\frac13\sum_{k=0}^2
 \omega^{-sk}(U^k)^TM_RU^k,
 \qquad s=0,1,2.
\]

The three two-dimensional sectors are

\[
 M_R^{[0]}=
 \begin{pmatrix}A_0&0&0\\0&0&B_0\\0&B_0&0\end{pmatrix},
\]

\[
 M_R^{[1]}=
 \begin{pmatrix}0&B_1&0\\B_1&0&0\\0&0&A_1\end{pmatrix},
 \qquad
 M_R^{[2]}=
 \begin{pmatrix}0&0&B_2\\0&A_2&0\\B_2&0&0\end{pmatrix}.
\]

Exact $\mathbb Z_3$ Majorana invariance keeps only $M_R^{[0]}$.  Its
singular values contain a degenerate charged pair,

\[
 \{|A_0|,|B_0|,|B_0|\}.
\]

The $s=1,2$ coefficient tensors are therefore necessary to split that pair
and obtain a generic seesaw texture.

## 8. $A_4$ enhancement and exact-symmetry no-go

The regular $\mathbb Z_3$ module is the restriction of the real triplet of
$A_4$:

\[
 3\big|_{\mathbb Z_3}=1\oplus\chi_1\oplus\chi_2.
\]

The representation products are

\[
 \operatorname{End}(3)
 \simeq1\oplus1'\oplus1''\oplus3_s\oplus3_a,
\]

\[
 \operatorname{Sym}^2(3)
 \simeq1\oplus1'\oplus1''\oplus3_s.
\]

If the existing Higgs doublet is an $A_4$-trivial singlet and no additional
coefficient tensor is present, Schur's lemma gives

\[
 M_f=y_f1_3,
 \qquad M_R=m_R1_3
\]

in a real triplet basis.  This is more restrictive than exact $\mathbb Z_3$
and is phenomenologically degenerate.

Hence $A_4$ is useful as a **classification symmetry**, not as an unbroken
flavour symmetry.  The geometry must select coefficients in some of
$1',1'',3_s,3_a$.

## 9. Equal-orbit-weight no-go

In the sheet basis, imposing one common coefficient on every member of a
cyclic orbit gives a circulant matrix

\[
 M_f=a_f1+b_fS+c_fS^2,
 \qquad S^3=1.
\]

All circulant matrices commute and are simultaneously diagonalized by the
discrete Fourier transform.  Therefore

\[
 [M_uM_u^*,M_dM_d^*]=0.
\]

This proves that a universal primitive-cell weight, by itself, cannot produce
CKM mixing.  At least two species-dependent noncommuting coefficient tensors
are required.  The same statement prevents a completely universal orbit
kernel from generating PMNS structure.

## 10. What has and has not been achieved

### Achieved

1. A precise conditional theorem turns minimal faithful
   $C^*(\mathbb Z_3)$-coefficients on each $16$ into exactly three physical
   generations.
2. The untwisted local-algebra implementation creates $U(1)_X$ and suppresses
   neutral mixing.
3. The real-central twisted local implementation removes $U(1)_X$ but still
   suppresses neutral mixing.
4. The non-gauged coefficient implementation has exactly zero gauge and
   scalar cost while allowing mixing.
5. All compatible Dirac and Majorana generation operators have been
   classified under the spectral axioms, $\mathbb Z_3$ grading, and $A_4$
   enhancement.
6. Exact $\mathbb Z_3$, exact $A_4$, and universal circulant orbit weights
   have each been shown insufficient for realistic mixing.

### Not achieved

1. Bare $Y^{14}$ geometry has not yet been shown to impose the
   per-$16$ minimal-faithfulness axiom.
2. No geometric theorem yet selects the nontrivial charge components
   $M_f^{[1,2]}$ or $M_R^{[1,2]}$.
3. The numerical eigenvalues, CKM matrix, PMNS matrix, and Majorana scale are
   not fixed by this construction.

The honest status is therefore

\[
 \boxed{
 \begin{gathered}
 \text{regular three-generation coefficient triple: conditional and gauge-safe},\\
 \text{general Yukawa/Majorana operator space: completely classified},\\
 \text{flavour selector: still open but reduced to explicit spurion sectors}.
 \end{gathered}}
\]

## 11. The next sharply posed gate

The next problem is no longer to guess complete Yukawa matrices.  It is:

> Construct from the $Y^{14}$ boundary/ALE relative operator a canonical,
> species-dependent set of coefficient tensors in the nontrivial
> $\mathbb Z_3$ charge sectors, prove that at least the up/down Hermitian
> pairs do not commute, and determine their $A_4$ representation content.

Concretely, one should seek a geometric map

\[
 \mathfrak G_f
 \longmapsto
 \bigl(M_f^{[0]},M_f^{[1]},M_f^{[2]}\bigr)
\]

with fewer independent geometric amplitudes than a generic $3\times3$
matrix.  For the neutrino sector the analogous target is

\[
 \mathfrak G_R
 \longmapsto
 \bigl(M_R^{[0]},M_R^{[1]},M_R^{[2]}\bigr),
\]

where the nonzero charged sectors split the exact-$\mathbb Z_3$ Majorana
pair.  Success at this gate would turn the coefficient construction from a
consistent generation framework into a predictive flavour mechanism.
