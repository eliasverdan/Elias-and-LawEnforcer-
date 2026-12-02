# Gate 759 fermion-domain audit: Branch-B long-edge-family negative control

**Date:** 2026-08-31  
**Parent:** Gate 758, `TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md`  
**Scope:** a deliberately economical alternative card, not the preregistered
Gate-759 card; boundary domains; zero and KK spectra; the proposed order-three
Majorana twist; Yukawa communication; unwanted exotics; self-adjointness;
high-scale poles  
**Verdict:** **EXIT R / 759-FERMION-BRIDGE -- THE MINIMAL CARD IS A
COHERENT EXTERNAL GAUGE-HIGGS EFT, BUT THE NONZERO MAJORANA TWIST, A
HIGH-SCALE MAJORANA RESPONSE AND A REALISTIC YUKAWA BRIDGE ARE NOT DERIVED**

## 0. Scope correction and relation to the registered card

This audit is **Branch B, a negative control**.  It puts the three chiral
families directly on the long Spin(5) edge and adds short-edge sterile
singlets.  It was frozen independently to answer the useful structural
question: can one use the smallest Spin(5) spinors both as the observed
families and as the Wilson-Higgs bridge, while receiving Majorana breaking
from the other edge?

It is not the card preregistered in
`workplans/FERMION_DOMAIN_AND_FORCED_SCALE_GATES759_760_WORKPLAN.md`.  The
registered **Branch A** is

\[
\begin{array}{c|c|c}
I_w&3[(4,2,1)+(4,1,2)]_{\rm 5D\ Dirac}&
   \text{the three physical chiral families}\\
I_H&3[(3,4)_{1/6}+(1,4)_{-1/2}]_{\rm 5D\ Dirac}&
   \text{zero-mode-free Wilson-Higgs mediators}.
\end{array}
\]

Branch A is analysed canonically for projectors and anomalies in
`audits/GATE759_COMPENSATED_TRIALITY_ANOMALY_AUDIT.md`.  The short comparison
below is included so the two uses of the long-edge projector cannot be
confused.

### 0.1 Registered Branch-A spectra

On the high edge, use the same four-dimensional chirality at both endpoints:

\[
\begin{array}{c|cc}
&-\ell_w&J\\ \hline
\Psi_L^i\sim(4,2,1)&L&L\\
\Psi_R^i\sim(4,1,2)&R&R.
\end{array}
\]

This leaves
\((4,2,1)_L+(\bar4,1,2)_L\) in all-left notation, exactly three
Pati--Salam families and hence three Standard-Model families including
\(N^c\).  The nonzero high towers begin at \(\pi/\ell_w=2w\) when their bulk
masses vanish.

On the long edge, use the Branch-B projector at the junction and reverse it
at \(y=L\).  Every component then has mixed endpoint conditions,

\[
 m_{H,n}=\frac{(n+\tfrac12)\pi}{L},\qquad n=0,1,\ldots,
\]

before bulk masses and the Wilson background.  There is no long-edge chiral
zero mode.  At the junction the *boundary character* is that of a complete
SM+\(N^c\) family; at the far endpoint it is the conjugate character.  This
is consistent precisely because these are massive mediators and the
physical families already live on \(I_w\).

Thus the statement proved later in this file remains correct but has a
branch qualifier: opposite long-edge projectors cannot give long-edge chiral
zero modes.  Branch A does not ask them to do so.

### 0.2 Registered Branch-A Yukawa and Majorana ledgers

At the junction, the physical high-edge boundary values can mix with the
equal Standard-Model components of the long mediators.  The minimal local
ledger contains independent family matrices

\[
 \lambda_q,\lambda_u,\lambda_d,
 \lambda_\ell,\lambda_e,\lambda_N.
\]

After propagation through a long mediator and one Wilson-Higgs insertion,
the effective matrices have only the schematic factorisation

\[
\begin{aligned}
Y_u&=\lambda_q\,F_Q(M_Q L,Z_Q,\ldots)\,\lambda_u^\dagger,&
Y_d&=\lambda_q\,F_Q(M_Q L,Z_Q,\ldots)\,\lambda_d^\dagger,\\
Y_\nu&=\lambda_\ell\,F_L(M_L L,Z_L,\ldots)\,\lambda_N^\dagger,&
Y_e&=\lambda_\ell\,F_L(M_L L,Z_L,\ldots)\,\lambda_e^\dagger.
\end{aligned}
\]

The Spin(5) gauge vertex supplies the Higgs insertion, but neither the six
junction matrices nor the bulk mass/kinetic matrices are selected.  Branch A
therefore avoids Branch B's rigid equalities \(Y_u=Y_d\) and
\(Y_\nu=Y_e\), at the cost of a fully independent flavour ledger.  Exact
diagonalisation of the coupled boundary problem is also required before the
Gate-758 no-light-pole premise can be promoted from conditional to proved.

Because the physical \(N_R\) zero mode is on the short edge, a dimensionless
junction coefficient \(\mu_{ij}N_{R,i}N_{R,j}\) has canonical scale

\[
 (M_R)_{ij}\sim\frac{\mu_{ij}}{\ell_w}=\frac{2w}{\pi}\mu_{ij}
\]

for a flat high zero mode.  So Branch A can *house* an order-\(w\) Majorana
mass without a scalar.  It does not derive it: compensated \(g_B\) makes
\(N_R\) neutral and therefore permits the full complex-symmetric family
matrix while selecting neither \(\mu\ne0\) nor any entry, rank or phase.  If
the separate family deck is imposed, it restricts the allowed entries but
still supplies no activation or coefficient.  A bulk charge-conjugating
condition on the complex Pati--Salam multiplet additionally requires a Real
doubling or compatible outer gauge automorphism absent from Gate 758.

Therefore the registered Branch A and the Branch-B negative control reach
the same programme-level outcome by different mechanisms:

\[
 \boxed{\text{coherent external EFT, but EXIT R because Majorana and flavour
 are not forced}.}
\]

## 1. Executive answer for Branch B

There is an especially economical alternative way to put ordinary fermions on the
long Gate-758 edge.  For each family use one colour-triplet and one
colour-singlet five-dimensional Dirac spinor,

\[
 Q_i\sim({\bf3},{\bf4})_{1/6},\qquad
 L_i\sim({\bf1},{\bf4})_{-1/2},\qquad i=1,2,3,
\]

under
\(SU(3)_c\times\operatorname{Spin}(5)\times U(1)_X\).  The spinor obeys

\[
 {\bf4}\downarrow_{\operatorname{Spin}(4)}
 =({\bf2},{\bf1})\oplus({\bf1},{\bf2}).
\]

The same chiral projector at both ends retains the left-handed first summand
and the right-handed second summand.  It gives, per family,

\[
 q_L,u_R,d_R,\ell_L,\nu_R,e_R,
\]

and nothing else massless.  Thus the six long-edge Dirac fields give exactly
three complete Standard-Model families including three right-handed
neutrinos.  Their massive towers are vectorlike.  This is a genuine
kinematic success.

It is not yet a working no-fit fermion theory.  Four obstructions are
decisive.

1.  The Gate-758 graph is a tree, not a circle.  A Scherk--Schwarz phase is
    therefore extra covering-space/boundary-domain data.  The existing
    regular family action is
    \(\chi_0\oplus\chi_1\oplus\chi_2\), so identifying it with a translation
    gives
    \(\alpha=(0,1/3,2/3)\), not three copies of \(1/3\).  The invariant
    channel has a zero mode and destroys the required uniform high-domain
    gap.
2.  The compensated operation \(g_B=PA\,h_B\) makes \(N^c\) neutral.  If it
    is used as the translation, it gives \(\alpha=0\), not \(1/3\).  It
    allows every entry of a local complex-symmetric Majorana matrix, but
    forces neither a nonzero matrix nor its scale or texture.  An additional
    exact family deck can restrict that matrix, but it is a separate premise
    and still does not generate a coefficient.
3.  A local junction contact between a long-edge five-dimensional zero mode
    and a gapped short-edge five-dimensional tower does not transmit a mass
    of order \(w\).  With canonical wave functions it gives a mass of order
    \(L^{-1}\); the factors of the short length cancel in the tower sum.
    Obtaining order \(w\) requires a genuinely four-dimensional junction
    neutrino or a coupling which grows with \(wL\), either of which enlarges
    the card and reopens the firewall audit.
4.  The minimal \({\bf4}\) gauge vertex is too restrictive:
    \(Y_u=Y_d\) and \(Y_\nu=Y_e\) up to fixed conventions, with no CKM or
    PMNS mixing.  Standard gauge-Higgs remedies use extra bulk
    representations and independent brane mixings.  Those are coherent EFT
    coefficients, not consequences of Gate 758.

There is also a sharp projector result.  Equal endpoint projectors give the
three chiral families, and each endpoint carries one half of the *same*
four-dimensional chiral anomaly distribution.  Opposite endpoint projectors
give conjugate/opposite endpoint insertions, but then every component has
mixed boundary conditions and there are **no fermion zero modes**.  The
minimal card cannot simultaneously mean “three families at the junction”
and “their conjugates at the far endpoint.”

Consequently Gate 759 does not earn a derived/closed pass.  One may construct
a phenomenological successor by choosing a nontrivial twist and adding
boundary fermions and mixings, but that is an external partial-compositeness
model.  Under the stated conditional sequence, Gate 760 is not licensed by
this card.

## 2. Frozen minimal field card

Write the high coordinate as \(t\in[0,\ell_w]\), with the Standard-Model
junction at \(t=0\), and the long coordinate as \(y\in[0,L]\), with the same
junction at \(y=0\).

| support | field | representation | multiplicity | purpose |
|---|---|---:|---:|---|
| long edge | \(Q_i\) | \((\mathbf3,\mathbf4)_{1/6}\) | 3 five-dimensional Dirac | all quark zero modes and Wilson-Higgs gauge vertex |
| long edge | \(L_i\) | \((\mathbf1,\mathbf4)_{-1/2}\) | 3 five-dimensional Dirac | all lepton zero modes, including \(\nu_R\) |
| short edge | \(S_a\) | \((\mathbf1,\mathbf1,\mathbf1)\) of Pati--Salam | 3 five-dimensional Dirac | strongest minimal charge-conjugating Majorana test |
| junction | no elementary chiral field | -- | 0 | avoids duplicating the long-edge zero modes |

The short-edge Pati--Salam gauge theory has no charged fermion in this
strict card.  This is deliberate.  A would-be right multiplet
\((\mathbf4,\mathbf1,\mathbf2)\) is complex.  Charge conjugation maps it to
\((\bar{\mathbf4},\mathbf1,\mathbf2)\), so a charge-conjugating boundary
condition requires a doubled representation or a simultaneous outer action
on the Pati--Salam gauge field.  The former adds coloured and charged towers;
the latter changes the frozen Gate-758 bosonic boundary domain.  Gauge
singlets are the only minimal test which does neither.

This economy has a price: the high Pati--Salam edge does not unify the matter
fields or determine their couplings.  Its broken vectors vanish at the
junction, and the singlets know nothing about \(SU(4)\) or \(B-L\).  The
short edge is therefore a high boundary-response sector, not yet a derived
Pati--Salam matter completion.

The boundary-condition-only quadratic fermion action frozen for this
negative-control test is

\[
\begin{split}
 S_f={}&\sum_i\int_{I_H}d^5x\,
 \left[\bar Q_i(i\!\not\!D_5-M_{Q_i})Q_i
       +\bar L_i(i\!\not\!D_5-M_{L_i})L_i\right]\\
 &+\sum_a\int_{I_w}d^5x\,\bar S_a i\!\not\!\partial_5 S_a
 +\int_Jd^4x\,[\lambda_{ia}N_i^c S_a+\text{h.c.}].
\end{split}
\]

The displayed diagonal real bulk masses are merely a convenient basis if the
family characters forbid mixing.  Without that exact family action,
\(M_Q\) and \(M_L\) are independent Hermitian family matrices.  Setting them
to zero is not a consequence of the two-edge gauge symmetry.

A short-edge singlet term
\(\bar S_a(M_S)_{ab}S_b\) is also symmetry allowed, and the P1--R2
charge-conjugating domain permits it.  It is set to zero here solely to test
whether boundary conditions alone force the requested gap.  This zero is not
an RG-closed consequence of the frozen symmetries.  In a commuting
eigenbasis a nonzero term changes the high spectrum to

\[
 m_{n,a}^2=|M_{S,a}|^2+\frac{(n+\alpha_a)^2}{R_B^2}.
\]

It can lift the invariant channel, but only by supplying a new relevant
family matrix; order three fixes none of its eigenvalues.  For
\(M_SR_B=O(1)\), the induced long-zero boundary response remains
\(O(L^{-1})\), so it does not defeat the short-length cancellation derived
below.

## 3. Long-edge self-adjoint domain

Let

\[
 \Omega_4=+1\quad\hbox{on }({\bf2},{\bf1}),\qquad
 \Omega_4=-1\quad\hbox{on }({\bf1},{\bf2}),
\]

and use \(\gamma^5\Psi_L=-\Psi_L\),
\(\gamma^5\Psi_R=+\Psi_R\).  At both \(y=0\) and \(y=L\), impose

\[
 \boxed{(1+\Omega_4\gamma^5)\Psi=0,\qquad
        \Psi\in\{Q_i,L_i\}.}
\]

This kills the right chirality of \((2,1)\) and the left chirality of
\((1,2)\).  The first-order Dirac equation supplies the complementary Robin
condition.  The projector commutes with the junction Standard-Model group
and with the far \(\operatorname{Spin}(4)\) group.  Its allowed boundary
subspace is maximal isotropic for

\[
 \mathcal B(\Psi,\Phi)=\bar\Psi\Gamma^5\Phi,
\]

because the same-internal-component surviving spinors have a single
four-dimensional chirality and the two \(\Omega_4\) sectors are orthogonal.
The separated Dirac operator is therefore self-adjoint at the classical
quadratic level.

This is a supplied domain, not a consequence of a Gate-758 involution.  At
the junction it uses exactly the same external rank-reducing subgroup data as
the bosonic projector.

### 3.1 Exact zero-mode decomposition

Using \(Y=T_R^3+X\),

\[
\begin{aligned}
({\bf3},{\bf4})_{1/6}&\longrightarrow
 ({\bf3},{\bf2})_{1/6,L}
 \oplus({\bf3},{\bf1})_{2/3,R}
 \oplus({\bf3},{\bf1})_{-1/3,R},\\
({\bf1},{\bf4})_{-1/2}&\longrightarrow
 ({\bf1},{\bf2})_{-1/2,L}
 \oplus({\bf1},{\bf1})_{0,R}
 \oplus({\bf1},{\bf1})_{-1,R}.
\end{aligned}
\]

The Weyl count per family is

\[
6+3+3+2+1+1=16.
\]

Thus the card contains 48 chiral Weyl zero modes for three families,
including three \(\nu_R\), and no coloured or fractionally charged zero-mode
exotic.

For a diagonal bulk mass \(M\), the zero profiles are

\[
 f_L(y)=N_Le^{-My},\qquad f_R(y)=N_Re^{My},
\]

and the nonzero tower is

\[
 m_n^2=M^2+\frac{n^2\pi^2}{L^2},\qquad n=1,2,\ldots .
\]

At \(M=0\) the zero profiles are constant and every first massive fermion is
at \(\pi/L\).

### 3.2 Same versus opposite endpoint projectors

For each component let \(s_J,s_L=\pm1\) denote the allowed chirality at the
two endpoints.  A zero mode exists only for \(s_J=s_L\).  Therefore

| domain | zero modes | endpoint anomaly insertions |
|---|---:|---|
| same projector, \(\Omega_J=\Omega_L\) | 3 complete SM+\(\nu_R\) families | same sign; one half of the same 4D chiral spectrum at each end |
| opposite projector, \(\Omega_J=-\Omega_L\) | 0 | opposite signs / conjugate local insertions |

The phrase “junction families and far-end conjugates” cannot describe the
zero modes of this single interval.  It requires explicit boundary matter,
a domain-wall construction, or additional bulk copies.

## 4. The strongest charge-conjugating short-edge test

To give the proposal its best chance, double the short interval to a circle
of circumference \(2\ell_w=2\pi R_B\), so

\[
 R_B=\frac{\ell_w}{\pi},\qquad
 w=\frac{\pi}{2\ell_w}=\frac1{2R_B}.
\]

At the two reflected endpoints impose Majorana-type conditions

\[
 S(-t)=\gamma^5S^c(t),\qquad
 S(2\ell_w-t)=U\gamma^5S^c(t).
\]

Each reflection is an involution, and their product is the ordinary
translation

\[
 S(t+2\ell_w)=U S(t).
\]

For an eigenvalue \(U=e^{2\pi i\alpha}\), the four-dimensional Majorana
tower has

\[
 \boxed{M_n=\frac{n+\alpha}{R_B}=2w(n+\alpha),\qquad n\in\mathbb Z.}
\]

These boundary conditions are a valid external self-adjoint real domain.
The general consistency conditions for periodicity and charge-conjugating
orbifold reflection are set out by
[Grzadkowski--Wudka](https://arxiv.org/abs/hep-ph/0501238).  Their explicit
one-fermion examples also show the important distinction: a continuous
ordinary periodicity phase can coexist with a charge-conjugating reflection,
whereas a purely charge-conjugating periodicity gives the fixed half-integer
tower.  Charge conjugation alone does not select a third-integer shift.

The cover, the matrix \(U\), and its identification with a pre-existing
geometric action are additions to Gate 758.  The original two-edge graph has
no noncontractible loop whose holonomy could supply \(U\).

## 5. Why the existing order three does not force \(\alpha=1/3\)

### 5.1 The committed regular family action has an invariant channel

On the committed regular-family branch the physical family module is

\[
 \mathbb C[\mathbb Z_3]=\chi_0\oplus\chi_1\oplus\chi_2.
\]

If, maximally favourably, the short-edge translation is simply declared to
be this deck generator, then

\[
 U=\operatorname{diag}(1,\omega,\omega^2),\qquad
 (\alpha_0,\alpha_1,\alpha_2)=(0,1/3,2/3).
\]

The exact gaps are

\[
 \min_n|M_{n,0}|=0,qquad
 \min_n|M_{n,1}|=\min_n|M_{n,2}|=\frac{2w}{3}.
\]

The neutral sterile zero mode is unavoidable in the
*boundary-condition-only* regular representation.
A universal choice \((1/3,1/3,1/3)\) would instead be
\(3\chi_1\), not the regular family action.  Discarding \(\chi_0\) gives at
most a two-sector carrier and does not complete three families.

This is not just an aesthetic objection.  The \(\alpha=0\) propagator has a
zero-momentum pole.  Once coupled at the junction, its residue carries the
short zero-mode normalization \(1/\ell_w\); it violates the uniform-gap
premise of Gate 758.  Adding the allowed bulk singlet mass or a local boundary
mass to lift it is permitted, but that mass matrix is precisely new
independent relevant data.

The relevant internal statements are the regular local system
\(\ell_0\oplus\ell_1\oplus\ell_2\) in the standalone paper, lines
7104--7117, and the factorised module
\(E_{16}^{\rm atom}\otimes\mathbb C[\mathbb Z_3]\), lines 7344--7354.

### 5.2 Compensated baryon triality selects the opposite result

Gate 758 defines

\[
 h_B=\operatorname{diag}
 (e^{2\pi i/9},e^{2\pi i/9},e^{2\pi i/9},\omega^2),
 \qquad g_B=PA\,h_B.
\]

For the all-left \(N^c\in\bar{\bf4}\), the particle phase is \(\omega^2\)
and the anti-fundamental lepton component of \(h_B\) contributes \(\omega\).
Hence

\[
 g_B(N^c)=\omega^2\omega\,N^c=N^c.
\]

Therefore:

- using \(g_B\) as the short translation gives \(\alpha=0\);
- \(N_i^cN_j^c\) is neutral for every \(i,j\);
- under \(g_B\) alone the allowed local coefficient is a completely generic
  complex symmetric \(3\times3\) matrix, with six complex entries;
- symmetry permits both \({\cal M}_N=0\) and \({\cal M}_N\ne0\), so it
  generates neither activation nor magnitude.

If the separate family deck is also imposed as a genuine internal symmetry,
it can reduce this matrix to its deck-neutral entries.  That is an additional
selection rule and still leaves independent complex coefficients; it does
not turn \(g_B\) into a nonzero translation phase.

The two order-three structures therefore do different jobs.  The compensated
one protects baryon number but is trivial on \(N^c\); the regular family one
has nontrivial sectors but necessarily also has an invariant sector.  Neither
derives three uniformly nonzero \(1/3\) shifts.

## 6. Exact junction normalization: the high scale cancels

The often-used sum

\[
 \sum_{n\in\mathbb Z}\frac1{(n+\alpha)/R_B}
 =\pi R_B\cot(\pi\alpha)
\]

is correct in the principal-value prescription.  In the higher-dimensional
seesaw of
[Dienes--Dudas--Gherghetta](https://arxiv.org/abs/hep-ph/9811428), the shift
is the residue of a supplied bulk Majorana mass (or separately supplied
Scherk--Schwarz data), and the brane-to-tower Dirac mass is treated as an
independent four-dimensional coupling.  It does not show that the v94 deck
forces the shift.

For the actual minimal two-edge card, both fields in the junction contact are
five-dimensional.  A normalized high mode has

\[
 f_{S,n}(0)=\frac1{\sqrt{2\ell_w}},
\]

while the long \(N_i^c\) zero mode has boundary value \(f_{N_i}(0)\).  The
mixing with the \(n\)-th high mode is

\[
 (m_n)_{ia}=\lambda_{ia}f_{N_i}(0)\frac1{\sqrt{2\ell_w}}.
\]

For one common nonzero twist, integrating out the complete tower gives

\[
\begin{split}
 M_N^{\rm eff}
 &=-\sum_n m_nM_n^{-1}m_n^T\\
 &=-\frac12\cot(\pi\alpha)\,
 F_N\lambda\lambda^T F_N,
 \qquad F_N=\operatorname{diag}(f_{N_i}(0)).
\end{split}
\]

All \(R_B\) and \(\ell_w\) factors cancel.  For flat long zero modes,
\(f_{N_i}(0)=L^{-1/2}\), so

\[
 \boxed{M_N^{\rm eff}
 =-\frac{\cot(\pi\alpha)}{2L}\lambda\lambda^T.}
\]

Even the manually favourable value gives

\[
 \alpha=\frac13:qquad
 M_N^{\rm eff}=-\frac1{2\sqrt3L}\lambda\lambda^T,
\]

which is a low/compositeness-scale Majorana mass, not a mass of order \(w\).
At \(\alpha=1/2\), \(\cot(\pi/2)=0\) and the symmetric full-tower response
vanishes.  At \(\alpha=0\) the expression diverges because the zero mode may
not be integrated out.

For a long bulk mass \(M_L=c/L\), \(f_N(0)^2\) is still
\(L^{-1}\) times a function of \(c\).  It becomes order \(w\) only if a mass
of order \(w\) is itself placed on the Higgs edge, which is a new high-scale
spurion and exponentially suppresses the same field's Wilson-Higgs overlap.

A genuinely four-dimensional \(N^c\) at the junction changes the dimensional
analysis and can receive an order-\(w\) response.  It then needs an additional
long-edge mediator to couple to the Wilson Higgs.  This is a valid external
partial-compositeness construction, but it is not the minimal card and adds
independent dimension-half mixings and family matrices.

## 7. The Wilson-Higgs Yukawa bridge

The long-edge covariant derivative contains

\[
 g_{H5}\bar\Psi\Gamma^5A_5^{\hat a}T^{\hat a}\Psi,
\]

and the broken Spin(5)/Spin(4) generators connect
\((2,1)\) to \((1,2)\).  Thus the card has a genuine local gauge origin for
the Higgs Yukawa vertex; no primitive bilocal operator is required.

For one real bulk mass \(M\), normalization gives

\[
 N_LN_R=\frac{M}{\sinh(ML)},
\]

so, apart from the fixed Spin(5) generator normalization,

\[
 y(M)=g_4\,F(ML),\qquad F(c)=\frac{c}{\sinh c},\qquad F(0)=1.
\]

The same \(Q_i\) profile enters its up and down components, and the same
\(L_i\) profile enters its neutrino and charged-lepton components.  Before
new junction operators,

\[
 Y_u=Y_d,\qquad Y_\nu=Y_e,
\]

up to fixed conjugations/signs, and the gauge vertex is family diagonal.
There is no independent CKM or PMNS matrix.  A general family bulk mass can
produce three overlap eigenvalues, but it is common to the two members of
each right doublet and therefore does not repair these equalities.

At the Standard-Model junction the following are all symmetry allowed and
independently running:

- separate kinetic matrices for \(q_L,u_R,d_R,\ell_L,e_R,N^c\);
- separate boundary mixings with any added vectorlike multiplet;
- the full \(N^cN^c\) matrix under \(g_B\) alone;
- family-dependent bulk masses and far-boundary kinetic terms.

Because the junction preserves only the Standard Model, equality of these
coefficients is not protected by Spin(5).  They can repair the spectrum only
by enlarging the independent coefficient ledger.  This is the familiar
model-building pressure in explicit \(SO(5)\times U(1)\) gauge-Higgs
constructions: for example,
[Hosotani--Oda--Ohnuma--Sakamura](https://arxiv.org/abs/0806.0480) use
additional brane fermions and brane interactions to lift exotics and split
top from bottom, while the later
[Funatsu et al. model](https://arxiv.org/abs/1902.01603) uses spinor, vector
and singlet bulk representations and a gauge-Higgs seesaw.

## 8. Pole and firewall audit

| channel | result |
|---|---|
| manually chosen \(\alpha=1/3\) singlet tower | gap \(2w/3\); its boundary response is analytic at low momentum and satisfies the Gate-758 no-growing-response logic |
| regular-family \(\chi_1\oplus\chi_2\) sectors | gaps \(2w/3\), but not a complete regular triplet by themselves |
| regular-family \(\chi_0\) sector | exact short-edge zero mode; boundary propagator has a \(1/p\) pole and is not uniformly gapped |
| direct local long-edge boundary Majorana | allowed, but canonical scale is \(O(L^{-1})\); large dimensionless coefficient saturates into a boundary condition |
| nonzero short-edge \(M_S\) | lifts the invariant tower but is an independent relevant family matrix; for \(M_SR_B=O(1)\), the induced long-zero mass remains \(O(L^{-1})\) |
| junction-localized 4D \(N^c\) | can couple at order \(w\), but requires a new long-edge Yukawa mediator and new relevant/mixing coefficients |
| charged PS Majorana carrier | needs \(R\oplus\bar R\) or an outer gauge twist; adds charged towers or changes the bosonic domain |

For the neutral regular mode, the four-dimensional mixing before integrating
anything out scales as

\[
 m_{0}\sim\lambda f_N(0)(2\ell_w)^{-1/2}
 \sim\lambda\sqrt{\frac{w}{L}}.
\]

It either leaves an unwanted massless sterile fermion when the coupling
vanishes or makes a high/low geometric-mean state when the coupling is
present.  In neither case is it the desired uniformly gapped, derived
high-scale Majorana tower.  The exact coupled determinant may still approach
a hard boundary condition at large \(w\), but the Gate-758 proof cannot be
invoked because its uniform-gap hypothesis is false.

## 9. Local anomaly and domain check

For the equal long-edge projectors, each endpoint receives one half of the
same chiral zero-spectrum anomaly.  That spectrum is a complete
SM+\(N^c\) family, so the perturbative anomaly polynomial cancels *before*
the factor of one half:

\[
 A_{SU(3)^3}=2-1-1=0,
\]

\[
 A_{SU(3)^2Y}=2\left(\frac16\right)-\frac23+\frac13=0,
 \qquad
 A_{SU(2)^2Y}=3\left(\frac16\right)-\frac12=0,
\]

and the gravitational--\(Y\) and \(Y^3\) sums vanish as usual.  Three
families contain twelve \(SU(2)_L\) doublets, so the Witten parity is even.
The short-edge \(S_a\) are gauge singlets.  Thus no perturbative localized
gauge anomaly is forced by this card.

The finite \(g_B\) character is also compatible with the complete-family
content: it is the restriction of the anomaly-free compensated operation
already evaluated in Gate 748.  This statement remains conditional on a
regulator implementing the supplied two-edge domain.  The new
charge-conjugating singlet cover has its own eta/gravitational invertible
phase, and that phase has not been computed.  It cannot be inherited from
Gate 751 because the field support and boundary real structure are different.

## 10. Gate tests

| registered test | result | reason |
|---|---|---|
| exactly three chiral SM families | **PASS** | six long-edge Spin(5) spinors give 48 Weyl zero modes including \(N^c\) |
| no unwanted charged zero modes | **PASS** | only the stated Spin(4) components survive |
| classically self-adjoint fermion domain | **PASS, declared** | equal maximal-isotropic projectors; high CBC is consistent on the added cover |
| junction families plus far-end conjugates | **FAIL** | same projectors give families at both anomaly endpoints; opposite projectors give no zero modes |
| local Wilson-Higgs Yukawa bridge | **PASS kinematically** | the Spin(5) gauge vertex connects \((2,1)\) and \((1,2)\) |
| realistic independent Yukawa matrices without new coefficients | **FAIL** | \(Y_u=Y_d\), \(Y_\nu=Y_e\), no mixing |
| nonzero \(\alpha=1/3\) forced by existing order three | **FAIL** | regular deck gives \(0,1/3,2/3\); \(g_B\) gives zero on \(N^c\) |
| uniform high Majorana gap | **FAIL** | the regular invariant sector contains a zero mode |
| high-scale Majorana mass for the long zero mode | **FAIL** | a local 5D--5D junction response is \(O(L^{-1})\), not \(O(w)\) |
| Majorana family tensor derived | **FAIL** | \(g_B\) allows all six complex symmetric entries and forces none |
| no high-sector low pole | **FAIL on the derived regular action** | the \(\chi_0\) tower has a \(1/p\) pole |
| full eta/inflow completion | **OPEN** | new real boundary domain and regulator signs have not been evaluated |

## 11. Verdict and the honest successor

The distinction is:

\[
\boxed{\text{coherent external EFT: yes}}
\qquad\hbox{but}\qquad
\boxed{\text{derived/no-fit Gate-759 pass: no}.}
\]

The minimal long-edge fermion representation is worth retaining.  It proves
that the bosonic shell can host exactly the right chiral census and that the
Wilson Higgs has a local gauge vertex.  What fails is the hoped-for automatic
bridge to high-scale Majorana dynamics and realistic flavour.

A phenomenological repair would require, at minimum:

1. junction-localized elementary \(N^c_i\) (or all elementary chiral
   fermions);
2. long-edge vectorlike mediators and independent partial-compositeness
   mixings;
3. a separately derived nontrivial high real structure or a supplied local
   Majorana matrix;
4. a fresh localized eta/inflow calculation for that enlarged card.

That route may be technically natural, but it is no longer the minimal
two-domain derivation tested here.  Since Gate 759 fails its nonzero-twist,
high-gap and no-free-flavour requirements, the conditional instruction
“perform Gate 760 and the Hosotani computations if Gate 759 passes” stops at
this gate.  A Gate-760 scale census can still be run as an explicitly
independent research audit, but it cannot be advertised as the consequence
of a passed fermion completion.

## 12. Source discipline

- Gate 758, sections 2 and 6, supplies the two-edge graph, the compensated
  operation and the candidate cotangent tower.
- The v94 standalone paper, lines 7104--7117 and 7344--7354, supplies the
  committed regular representation \(\chi_0\oplus\chi_1\oplus\chi_2\).
- [Grzadkowski--Wudka, arXiv:hep-ph/0501238](https://arxiv.org/abs/hep-ph/0501238)
  is the primary source for consistent particle/antiparticle periodicity and
  orbifold boundary conditions.  Its one-fermion equations distinguish the
  continuous P1 phase from the fixed half-integer P2 tower.
- [Dienes--Dudas--Gherghetta, arXiv:hep-ph/9811428](https://arxiv.org/abs/hep-ph/9811428)
  is the primary source for the higher-dimensional seesaw and the cotangent
  resummation with a supplied bulk Majorana shift.
- [Hosotani--Oda--Ohnuma--Sakamura, arXiv:0806.0480](https://arxiv.org/abs/0806.0480)
  and [Funatsu et al., arXiv:1902.01603](https://arxiv.org/abs/1902.01603)
  are primary examples showing the extra bulk/brane fermion structure used
  in realistic \(SO(5)\times U(1)\) gauge-Higgs models.
