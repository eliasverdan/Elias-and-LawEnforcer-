# Gate 709: faithful hard-sector census, thermal holonomy saddle and deck-projected Debye/conductivity data (v94)

## 0. Registered question and expected verdict

Gate 708 matched a *declared* hot, pure-\(SU(2)_L\), trivial-hard-holonomy
plasma to the compact sphaleron and recorded two omissions explicitly: the
faithful matter content of the Gate-604 benchmark was not included in the
Debye coefficient, and the trivial hard thermal holonomy was declared rather
than derived.  Its Section 15 lists "full matter-dependent Debye/conductivity
data" and "Wilson/deck projection" as the first two items of the faithful
compact matching.

Gate 709 asks three deliberately separate questions on the Gate-604 benchmark
\(S^1_\beta\times S^3_R/T^*\), with the full \(K_\Delta\) connection and one
propagating Weyl \(\mathbf{16}\), in the Gate-708 window \(TR\to\infty\).

1. What is the exact leading hard one-loop thermal-holonomy potential on the
   Gate-704 residual torus, and is the trivial holonomy its unique minimum?
2. What is the exact leading-order Debye matrix of the faithful content at
   that saddle, and is its \(SU(2)_L\) block scalar and decoupled from the
   \(SU(4)\) and \(SU(2)_R\) blocks?
3. How do the \(T^*\) deck and the Wilson line \(W_{604}\) enter the hard
   local matching, and what survives of Gate 708's declaration?

The preregistered expected verdict is

> **EXIT F -- FAITHFUL HARD DATA DERIVED; TRIVIAL HARD HOLONOMY SADDLE; SCALAR SU(2)_L CONDUCTIVITY; INFLUENCE FUNCTIONAL, DETERMINANT AND RATE OPEN.**

This exit is positive only at leading local order in the declared hot
weakly-coupled regime.  It derives the hard census, the saddle, the Debye
matrix, the faithful \(SU(2)_L\) conductivity and growth rate, and the
deck/Wilson projection of the hard sector.  It does **not** derive a
next-to-leading-log coefficient, the compact Schwinger--Keldysh/BV influence
functional, the matched static determinant, thermal counterterms, a
one-coordinate closure, a recrossing plateau or a physical rate.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 604, 690, 700, 704, 707 and 708.  The
load-bearing roles are:

- Gate 604: the benchmark \(K_\Delta\), the one Weyl \(\mathbf{16}\), the
  absence of scalar fields, and the Wilson line
  \(W_{604}=(\operatorname{diag}(\omega,\omega,\omega,1),I_2,
  \operatorname{diag}(\omega,\omega^2))\);
- Gate 690: the free-quotient image formula for \(S^3/T^*\) heat functionals;
- Gate 700: the stabilizer dimensions \(13\) at \(A_W\) and \(10\) at
  \(A_\sharp\);
- Gate 704: the torus coordinates \((x_1,x_2,x_3,\ell,r)\), the faithful
  lattice \(\Lambda_W\) and the vacuum character of the \(\mathbf{16}\);
- Gate 707: the exact \(T^*\)-projected census \(m_0\);
- Gate 708: the pure-\(SU(2)\) coefficients, the window, the witness and the
  open-rate denials.

Exactly one Gate-709 note and one `709_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream scripts.
No `canon/faithful_hard_influence_witness.json` may be present; its appearance
makes this certificate EXIT X and requires a separately preregistered
successor.  No witness may auto-upgrade this gate.

## 2. Frozen benchmark hard content and torus census

Write \(q=(q_1,q_2,q_3,q_\ell,q_r):=(x_1,x_2,x_3,\ell,r)/2\pi\) in the
Gate-704 coordinates, with \(x_4=-(x_1+x_2+x_3)\), so that
\(e_4=-(e_1+e_2+e_3)\) as a functional of \((q_1,q_2,q_3)\).  The faithful
lattice is

\[
 \Lambda_W/2\pi=\mathbb Z^5+\tfrac12(1,1,1,1,1)\mathbb Z .
\]

The hard content is the Gate-604 benchmark and nothing else:

- the \(K_\Delta\) adjoint, \(21=16+5\): the twelve \(SU(4)\) roots
  \(e_i-e_j\), the \(SU(2)_L\) roots \(\pm2q_\ell\), the \(SU(2)_R\) roots
  \(\pm2q_r\), and five neutral Cartan directions;
- one left-handed Weyl \(V_{16}=(\mathbf4,\mathbf2,\mathbf1)\oplus
  (\bar{\mathbf4},\mathbf1,\mathbf2)\), with the sixteen weights
  \(e_i\pm q_\ell\) and \(-e_i\pm q_r\), \(i=1,\dots,4\);
- no scalar field.

With \(H_a\) the coordinate generators
(\(H_1=\operatorname{diag}(1,0,0,-1)\), etc., \(H_\ell=H_r=
\operatorname{diag}(1,-1)\)), define the trace forms
\(K^{(4)}_{ab}=2\operatorname{tr}_{\mathbf4}(H_aH_b)\) and
\(K^{(L)}=K^{(R)}=4\).  The certificate must derive, not assign,

\[
 \sum_{\alpha\in\Delta(SU(N))}\alpha_a\alpha_b=N\,K^{(N)}_{ab},
 \qquad
 \sum_{w\in(\mathbf4,\mathbf2,\mathbf1)}w_aw_b\Big|_{SU(4)}=K^{(4)}_{ab},
 \qquad
 \sum_{w\in(\mathbf4,\mathbf2,\mathbf1)}w_\ell w_\ell=8 .
\]

Faithfulness is exact lattice arithmetic: every root and weight is integral on
\(\Lambda_W\); the joint kernel of all sixteen weights is exactly
\(\Lambda_W/2\pi\); the joint kernel of the roots alone is the index-eight
superlattice, the centre \(Z(K_\Delta)\).  The product cover
\(2\pi\mathbb Z^5\) is the index-two sublattice.

The Wilson line is the torus point \(q_W=(\tfrac13,\tfrac13,\tfrac13,0,
\tfrac13)\).  Under \(W_{604}\) the adjoint components carry deck characters
\(1,\omega,\omega^2\); exactly the character-one components admit constant
modes on \(S^3/T^*\), and their number must be \(13=\dim H_W\), with the
\(SU(2)_L\) triple reducing it to \(10=\dim H_\sharp\).

## 3. Hard thermal-holonomy potential and the saddle theorem

In the window \(TR\to\infty\) the hard one-loop free-energy density at a
constant thermal holonomy \(\exp(2\pi i\,q\cdot H)\) is, at leading order, the
local flat density.  For one complex bosonic pair with twist
\(\theta\),

\[
 f_B(\theta)=-{2T^4\over\pi^2}\sum_{n\ge1}{\cos2\pi n\theta\over n^4}
 =-{\pi^2T^4\over45}+{2\pi^2T^4\over3}\{\theta\}^2(1-\{\theta\})^2 ,
\]

by DLMF 24.8.1 with \(B_4(x)=x^4-2x^3+x^2-1/30\).  Each root, both signs
counted, contributes \(f_B(\alpha\cdot q)\); this is the two-polarization
count of one charged vector pair.  Each Weyl weight contributes

\[
 f_F(\theta)=-f_B(\theta+\tfrac12)
 ={\pi^2T^4\over45}-{2\pi^2T^4\over3}\Bigl(\tfrac14-\tilde\theta^2\Bigr)^2,
 \qquad \tilde\theta\in[-\tfrac12,\tfrac12).
\]

The Stefan--Boltzmann controls are \(f_B(0)=-\pi^2T^4/45\) and
\(f_F(0)=-7\pi^2T^4/360=\tfrac78f_B(0)\).  Subtracting \(q=0\),

\[
 \boxed{V(q)={2\pi^2T^4\over3}\Bigl[\sum_{\alpha}\{\alpha\cdot q\}^2
 (1-\{\alpha\cdot q\})^2
 +\sum_{w\in V_{16}}\tilde\theta_w^2\bigl(\tfrac12-\tilde\theta_w^2\bigr)\Bigr]} .
\]

**Saddle theorem.**  Every term is nonnegative and vanishes only when its
phase is an integer: \(\{\theta\}^2(1-\{\theta\})^2\) is a square, and
\(\tfrac1{16}-(\tfrac14-\tilde\theta^2)^2=\tilde\theta^2(\tfrac12-
\tilde\theta^2)\) is positive on \(0<|\tilde\theta|\le\tfrac12\).  Hence
\(V(q)\ge0\), with equality if and only if every root and every
\(\mathbf{16}\) weight is integral on \(q\), i.e. \(q\in\Lambda_W/2\pi\): the
unique hard saddle is the identity of \(K_\Delta\).  The gauge part alone
vanishes on the eight centre points; the faithful \(\mathbf{16}\) lifts that
degeneracy.  The Gate-704 pure active central point
\([1,-I_L,1]\) and the Wilson point \(q_W\) are strictly positive.

The Gross--Pisarski--Yaffe/Weiss \(B_4\) form is a comparator only; the
certificate derives the building block from the momentum integral and the
DLMF identity.  This is a leading-\(T^4\) one-loop statement: curvature
corrections are \(O(T^2R^{-2})\), and it is not the Gate-703/704 compact
residual holonomy integral at \(\beta\sim R\).

## 4. Debye matrix at the saddle

With \(A_0=(2\pi T/g)\sum_aq_aH_a\), the Debye matrix is the Hessian

\[
 m^2_{ab}={g^2\over4\pi^2T^2}\,
 {\partial^2V\over\partial q_a\partial q_b}\Big|_{q=0}
 =g^2T^2\Bigl[\tfrac13\sum_\alpha\alpha_a\alpha_b
 +\tfrac16\sum_{w\in V_{16}}w_aw_b\Bigr].
\]

Both sides must be computed independently: the Hessian from the exact local
polynomials \(2(\alpha\cdot q)^2(1+(\alpha\cdot q)^2)\) per root pair and
\(\tilde\theta^2(\tfrac12-\tilde\theta^2)\) per weight, the bracket from the
census of Section 2.  The expected result is block diagonal and scalar on each
factor,

\[
 \boxed{m^2_{D,4}=\tfrac53g_4^2T^2,\qquad
 m^2_{D,L}=g_L^2T^2,\qquad
 m^2_{D,R}=g_R^2T^2,}
\]

with vanishing \(SU(4)\)--\(SU(2)_L\), \(SU(4)\)--\(SU(2)_R\) and
\(SU(2)_L\)--\(SU(2)_R\) blocks.  These agree with the Arnold--Yaffe
footnote-5 formula \(m^2=\tfrac16(2N+N_s+N_f)g^2T^2\) with
\(N_s=0\): \(N_f=2\) Dirac-equivalent doublets for each \(SU(2)\) and
\(N_f=2\) Dirac-equivalent quartets for \(SU(4)\).  Gate 708's
\(\tfrac23g^2T^2\) is the \(N_f=0\) specialization.  The \(SU(4)\) value is
the hard value: the Wilson-twisted leptoquark vectors have masses of order
\(R^{-1}\ll T\) and are thermally populated.

Negative control: at \(q_W\) and at \([1,-I_L,1]\) the Hessian is not
proportional to the trace forms, so a nontrivial thermal holonomy would
require a matrix conductivity and rematching, exactly as Gate 708 warned.  The
derived saddle is not such a point.

## 5. Faithful \(SU(2)_L\) conductivity and growth

By Arnold--Yaffe Eqs. (6) and (12), the leading-log damping rate
\(\gamma_1=C_A\alpha T\log(1/g)=g_L^2TL/(2\pi)\) carries no matter
dependence; by their Eq. (5) all matter dependence of the leading-log
conductivity enters through \(m^2\).  Therefore

\[
 \boxed{\sigma_L={m^2_{D,L}\over3\gamma_1}={2\pi T\over3L}},
 \qquad
 \boxed{\lambda_B={2\over\sigma_LR^2}={3L\over\pi TR^2}},
\]

exactly \(\tfrac32\) times the Gate-708 pure values \(4\pi T/(9L)\) and
\(9L/(2\pi TR^2)\).  The window \(2\pi/L\ll y\ll1\), \(y=g_L^2TR\), is
unchanged because \(\gamma_1R=yL/2\pi\) is unchanged; on the balanced witness
\(g_N=e^{-N}\), \(y_N=N^{-1/2}\) the hierarchy
\(T\gg m_D\gg\gamma_1\gg\mu_R\gg R^{-1}\gg\lambda_B\) holds with
\(k/m_D=g/y\), \(\lambda_BR=3g^2L/(\pi y)\) and
\(\lambda_B/\gamma_1=6g^2/y^2\).  Soft fermionic modes of the \(\mathbf{16}\)
do not enter Theory 3 at leading order (Arnold--Yaffe, Section III,
Theory 1 discussion).  The next-to-leading-log constant is not computed.

## 6. Deck and Wilson projection of the hard matching

1. **Constant modes.**  A section twisted by a nontrivial deck character has
   no constant mode, so the residual thermal holonomy lives in
   \(\mathfrak h_W\), and the potential of Section 3 is a function on the
   Gate-704 torus.  The constant-mode count must reproduce Gate 700's
   stabilizer dimensions.
2. **Character multiplicities.**  Let \(m_a(k)\), \(a=0,1,2\), be the
   multiplicity of the three linear characters of \(T^*=SL(2,3)\) in the
   spin-\(k/2\) representation, computed from the exact class census of the
   24 unit quaternions.  Then \(m_0\) must reproduce Gate 707's closed formula,
   \(m_1=m_2\), and
   \[
    m_0(k)-m_1(k)=\tfrac12\bigl[\chi_{k}(2\pi/3)+\chi_k(\pi/3)\bigr]
   \]
   is periodic of period six, bounded by one and of mean zero.  All three
   sectors share the Weyl term \((k+1)(1+(-1)^k)/24\).
3. **Power-law smallness.**  By the Gate-690 free-quotient image formula,
   the deck-character dependence of heat-kernel-regulated hard functionals is
   exponentially small in \(TR\).  Bose and Fermi thermal sums are
   Poisson-type transforms of the heat trace whose image terms are power law,
   so the deck/twist dependence of every hard thermal density is suppressed by
   at least \((TR)^{-3}\) relative to the leading \(T^4\) term, and the
   \(T^4\) and curvature \(T^2\) coefficients are twist independent.  The
   certificate verifies exactly that the twist difference of the
   multiplicities is periodic with zero mean, so no relative \((TR)^{-1}\)
   term arises, and regresses the remaining orders: heat-type differences
   exponentially small, Fermi-type differences \(O(eta/R)\) in absolute
   size, Bose-type differences bounded.  These regressed orders are
   determinations, not theorems.
4. **The \(SU(2)_L\) sector.**  \(W_{604}\) commutes with \(SU(2)_L\), so the
   deck projection of the \(SU(2)_L\) adjoint is purely geometric and is
   Gate 707's census.  With the derived scalar \(m^2_{D,L}\), the Gate-708
   declaration items 2--5 (trivial hard holonomy, scalar conductivity, global
   identity kernels, local collision length) become derived statements at
   leading local order for the faithful content; item 1 (asymptotic
   flatness) is what the image formula controls.  Exact finite-\(R\) matching
   is still not claimed.

## 7. What the result does and does not close

Gate 709 positively establishes, at leading local order in the declared
regime:

- the exact faithful root/weight census and lattice faithfulness;
- the unique hard thermal-holonomy saddle at the identity of \(K_\Delta\);
- the exact block-diagonal scalar Debye matrix, with
  \(m^2_{D,L}=g_L^2T^2\);
- the faithful \(SU(2)_L\) conductivity \(2\pi T/(3L)\) and growth
  \(3L/(\pi TR^2)\);
- the deck/Wilson projection of the hard matching.

It does not establish:

- any next-to-leading-log coefficient or matching scale;
- the compact Schwinger--Keldysh/BV influence functional;
- the matched three-dimensional static determinant or thermal counterterms;
- regulator independence, one-coordinate closure, a metastable state, a
  recrossing plateau or a physical rate;
- a selected vacuum, the Gate-705 normalization, `S18-RESLINE`, `S3-LOR`
  or full `S5-BVOPEN`;
- anything in the compact regime \(\beta\sim R\) of Gates 703--704.

## 8. Registered exits

- **EXIT A -- programme-derived influence functional:** the faithful compact
  Schwinger--Keldysh/BV matching is constructed with static and dissipative
  outputs.
- **EXIT F -- faithful hard data derived:** census, saddle, Debye matrix,
  scalar \(SU(2)_L\) conductivity, growth and deck/Wilson projection hold;
  influence functional, determinant and rate remain open.  This is the
  expected exit.
- **EXIT M -- matrix or rematching obstruction:** the derived saddle is not
  the identity, or the \(SU(2)_L\) Debye block is not scalar, or a cross
  block is nonzero, so a matrix conductivity is required.
- **EXIT N -- census only:** the census holds but the saddle theorem or the
  deck projection fails.
- **EXIT X -- integrity or scope failure:** a source, arithmetic, hash,
  payload, witness or hard-firewall check fails.

## 9. Hard kills

- **K1:** assign the pure-\(SU(2)\) Debye coefficient \(\tfrac23\) to the
  faithful content.
- **K2:** drop the Wilson-twisted \(SU(4)/SU(3)\) or \(SU(2)_R\) vectors
  from the hard plasma because they are massive at scale \(R^{-1}\).
- **K3:** minimize only the gauge potential, which is centre-degenerate,
  without the \(\mathbf{16}\).
- **K4:** assign the Debye matrix from Dynkin indices without the independent
  Hessian computation, or vice versa.
- **K5:** use the product-cover lattice \(2\pi\mathbb Z^5\) in place of
  \(\Lambda_W\) for the kernel.
- **K6:** identify the spatial Wilson line \(q_W\) with a thermal holonomy,
  or the hard saddle with the Gate-703/704 residual holonomy integral.
- **K7:** claim exponentially small deck corrections for Bose or Fermi
  thermal sums, which hold only for heat-kernel functionals, or claim exact
  finite-\(R\) matching.
- **K8:** let the leading-log coefficient of \(\gamma_1\) depend on matter.
- **K9:** claim next-to-leading-log accuracy.
- **K10:** claim a matched influence functional, static determinant,
  counterterm scheme, plateau or rate.
- **K11:** add scalar fields absent from the Gate-604 benchmark.
- **K12:** allow a witness JSON to auto-upgrade this frozen gate.

## 10. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers and frozen dependency hashes/payloads,
   including Gate 708's pure coefficients and Gate 700's stabilizer
   dimensions;
2. the exact root/weight census, the trace-form identities and the
   Wilson-line deck characters with the constant-mode count;
3. lattice faithfulness: integrality on \(\Lambda_W\), the weight kernel
   equal to \(\Lambda_W/2\pi\), the root kernel of index eight and the
   product-cover index two;
4. the Bernoulli building block: \(B_4\), its derivative, integral and
   reflection identities, the momentum integral, DLMF 24.8.1 regressed at
   rational twists, and the Stefan--Boltzmann controls;
5. the termwise saddle inequalities as exact polynomial identities and the
   equality set;
6. exact evaluation of \(V\) at the identity, the eight centre points,
   \([1,-I_L,1]\) and \(q_W\), with the gauge-only degeneracy control;
7. the Hessian from the local polynomials and the census bracket
   independently, their equality, block diagonality and scalar blocks;
8. the Arnold--Yaffe footnote-5 cross-check and the Gate-708 \(N_f=0\)
   specialization;
9. the non-scalar Hessian at \(q_W\) as the rematching negative control;
10. \(\sigma_L\), \(\lambda_B\), the \(\tfrac32\) ratios, dimensions, the
    unchanged window and the witness hierarchy with the faithful \(m_D\);
11. the \(T^*\) class census, \(m_a(k)\), the Gate-707 regression, the
    bounded zero-mean periodic difference and the absent twisted constant
    modes;
12. the smallness regressions on heat-type, Fermi-type and Bose-type sums;
13. the absence of the witness and every influence/determinant/rate denial;
14. reachable A/F/M/N/X branches with live F derived from evidence;
15. an evidence-derived canonical payload, semantic mutations, exact hashes,
    tail and EOF.

Hard-coded expected values, prose-only source needles, and payload booleans
copied from the expected exit do not count as computed evidence.

## 11. Primary-source and scope register

- NIST DLMF, Eq. 24.8.1: the Fourier series
  \(B_{2n}(x)=(-1)^{n+1}2(2n)!(2\pi)^{-2n}\sum_{k\ge1}\cos(2\pi kx)/k^{2n}\),
  \(0\le x\le1\); used at \(n=2\) only.
- P. Arnold and L. Yaffe, arXiv:hep-ph/9912305: Eq. (5),
  \(\sigma\approx m^2/(3\gamma)\), with \(m\) carrying the matter dependence;
  Eqs. (6) and (12), the leading-log damping rate \(C_A\alpha T\log\);
  Eqs. (10a,b), Theory 3; footnote 5, \(m^2=\tfrac16(2N+N_s+N_f)g^2T^2\);
  footnote 6, species contributions to \(m^2\) proportional to the quadratic
  Casimir; Section III, soft non-gauge modes absent from Theory 3 at leading
  order.
- D. J. Gross, R. D. Pisarski and L. G. Yaffe, Rev. Mod. Phys. 53, 43
  (1981), DOI 10.1103/RevModPhys.53.43, and N. Weiss, Phys. Rev. D 24, 475
  (1981), DOI 10.1103/PhysRevD.24.475: comparators for the \(B_4\) form of the
  one-loop holonomy potential; no equation is load-bearing.
- Gate 690: the free-quotient image formula for \(S^3/T^*\).
- Gates 604, 700, 704, 707 and 708 as in Section 1.

None of these sources proves a compact Schwinger--Keldysh/BV influence
functional, a static determinant, a rate or a selected vacuum for this
benchmark.

## 12. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, hard_content, torus_coordinates, faithful_lattice,
weight_kernel, root_kernel_index, cover_index, constant_adjoint_modes,
sphaleron_stabilizer, wilson_point, building_block, saddle_theorem,
saddle_point, centre_degeneracy_lifted, V_central_point, V_wilson_point,
debye_matrix_block_diagonal, mD2_SU4, mD2_SU2L, mD2_SU2R, mD2_pure_SU2,
hessian_matches_census, nontrivial_holonomy_matrix, gamma1_LL, sigma_L,
lambda_B, ratio_to_gate708, hierarchy_window, balanced_witness,
deck_multiplicity_structure, twisted_constant_modes, deck_correction_scale,
curvature_correction_scale, su2L_deck_projection, nll_computed,
influence_functional_derived, static_determinant_matched,
counterterms_matched, one_coordinate_closure, recrossing_plateau,
physical_rate_derived, Gate705_normalization_closed, S18_RESLINE_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT F the proposed new row is `S27-HARDFAITH [COND]` and every
influence, determinant, plateau, normalization, vacuum and rate field remains
false/open.  Payload construction must be driven by live predicates and must
reject source-state mutations.

## 13. Canon consequence and next admissible gate

If EXIT F survives evaluation, the restricted canon consequence is:

> For the faithful Gate-604 content the hard one-loop thermal-holonomy
> potential has its unique minimum at the identity of \(K_\Delta\); the
> leading Debye matrix is block diagonal and scalar, with
> \(m^2_{D,L}=g_L^2T^2\), \(m^2_{D,4}=\tfrac53g_4^2T^2\),
> \(m^2_{D,R}=g_R^2T^2\); the faithful leading-log \(SU(2)_L\) conductivity is
> \(2\pi T/(3L)\) and the compact overdamped growth is \(3L/(\pi TR^2)\); the
> deck and Wilson line enter the hard matching only through constant-mode
> selection and image terms of relative order at most \((TR)^{-3}\).  The
> influence functional, static determinant, counterterms, plateau and rate
> remain open.

The next admissible positive gate must construct the matched
three-dimensional static sector: the dimensionally reduced \(T^*\)-projected
fluctuation determinant around the compact sphaleron with the Debye-screened
\(A_0\) sector, its thermal counterterms and its regulator independence, as
the static output of the same influence functional whose dissipative output is
\(\sigma_L\).  Only after that may a gate ask for the Langer/Kramers prefactor,
the plateau and a rate.

Do not propagate canon in Gate 709's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 14. Evaluation record

### 14.1 Frozen input and dependency adjudication

Evaluated 2026-08-23.  The registered prefix has SHA-256
`8daeee6c232ccb3a76f5f486a1d871e7ca4990e0a2d4192d2785819fa221309d`.
The executable reads and hashes upstream scripts but never imports or executes them.
Every declared upstream note and script is byte-pinned; the canonical payloads
of Gates 700, 704, 707 and 708 are re-parsed with duplicate-key rejection and
re-serialized before their hashes are compared, and Gates 604 and 690 are
pinned by bytes only.  The exits L/H/N/C of Gates 700/704/707/708 are read as
payload values.  Gate 700 supplies the stabilizer dimensions
`{A_W: 13, A_sharp: 10}` and the exact sequence
`1->H_sharp->H_W->SO(3)_L->1`; Gate 704 supplies the torus coordinates and
the faithful lattice; Gate 707 supplies the census \(m_0\); Gate 708 supplies
the pure-\(SU(2)\) strings `2*g^2*T^2/3`, `4*pi*T/(9*L)`,
`9*L/(2*pi*T*R^2)`, `g^2*T*L/(2*pi)`, the window `2*pi/L << y << 1` and the
statement that its trivial hard holonomy was declared.  Gate 604 fixes the
hard content: the \(K_\Delta\) adjoint, one Weyl \(\mathbf{16}\) and no
scalar field.

### 14.2 Exact census and lattice faithfulness

In the coordinates \(q=(q_1,q_2,q_3,q_\ell,q_r)\) with
\(e_4=-(e_1+e_2+e_3)\), the script constructs the twelve \(SU(4)\) roots
\(e_i-e_j\), the roots \(\pm2q_\ell\), \(\pm2q_r\), and the sixteen weights
\(e_i\pm q_\ell\), \(-e_i\pm q_r\); with five Cartan directions the adjoint
count is \(21=16+5\).  The trace forms are derived from the generators:
\(K^{(4)}=2\operatorname{tr}_{\mathbf4}(H_aH_b)\) has rows
\((4,2,2),(2,4,2),(2,2,4)\) and \(K^{(L)}=K^{(R)}=4\).  Exact outer sums
give \(\sum_{\Delta(SU(4))}\alpha_a\alpha_b=4K^{(4)}\),
\(\sum_{\Delta(SU(2))}\alpha\alpha=8=2K^{(L)}\),
\(\sum_{(\mathbf4,\mathbf2,\mathbf1)}w_aw_b=K^{(4)}\) on the \(SU(4)\)
block with \(\sum w_\ell w_\ell=8\), the same for
\((\bar{\mathbf4},\mathbf1,\mathbf2)\) with \(r\), and every cross entry
between the \(SU(4)\), \(\ell\) and \(r\) coordinates vanishes.

Every root and weight pairs integrally with the generators of
\(\Lambda_W/2\pi=\mathbb Z^5+\tfrac12(1,1,1,1,1)\mathbb Z\).  An integer
row reduction gives the covolumes of the integer spans: the sixteen weights
span a sublattice of covolume \(2\), so their joint kernel has covolume
\(\tfrac12\) and contains \(\Lambda_W/2\pi\) with index one, i.e. the weight
kernel is exactly \(\Lambda_W/2\pi\); the roots span covolume \(16\), so the
root kernel contains \(\Lambda_W/2\pi\) with index eight, the centre
\(Z(K_\Delta)\); the product cover \(\mathbb Z^5\) sits in
\(\Lambda_W/2\pi\) with index two.  The point \((\tfrac14,\tfrac14,\tfrac14,0,0)\)
is rejected and the half shift accepted by the exact membership test.

### 14.3 Bernoulli building block

The script checks \(B_4(x)=x^4-2x^3+x^2-1/30\) exactly: \(B_4(0)=B_4(1)=
-1/30\), \(B_4(x)=B_4(1-x)\) on a rational grid, \(B_4(x)-B_4(0)=
x^2(1-x)^2\), the coefficient identity \(B_4'=4B_3\) and
\(\int_0^1B_4=0\).  The momentum integral \(\int d^3p\,e^{-n\beta p}/(2\pi)^3
=1/(\pi^2n^3\beta^3)\) uses \(\Gamma(3)=2\).  DLMF 24.8.1 is regressed at
\(\theta\in\{0,\tfrac12,\tfrac13,\tfrac14,\tfrac16,\tfrac25\}\) by partial
sums against \(-(\pi^4/3)B_4(\theta)\) to \(10^{-9}\).  The
Stefan--Boltzmann controls follow: \(f_B(0)=-\pi^2T^4/45\) from
\(\zeta(4)=\pi^4/90\), \(B_4(\tfrac12)=7/240\), hence
\(f_F(0)=-7\pi^2T^4/360=\tfrac78f_B(0)\).  The fermionic term is verified as
\(\tfrac1{16}-(\tfrac14-\tilde\theta^2)^2=\tilde\theta^2(\tfrac12-
\tilde\theta^2)\) on the grid.

### 14.4 Saddle theorem and centre control

On rational grids the bosonic term \(\{\theta\}^2(1-\{\theta\})^2\) is
nonnegative with zeros exactly at \(\theta\in\{0,1\}\), and the fermionic
term is nonnegative on \([-\tfrac12,\tfrac12]\) with its only zero at
\(\tilde\theta=0\); the factorization above is an exact polynomial identity.
Hence \(V(q)=0\) iff every root and weight phase is integral, i.e.
\(q\in\Lambda_W/2\pi\): the unique hard saddle is the identity of \(K_\Delta\).
The eight centre points are generated from \((\tfrac14,\tfrac14,\tfrac14,0,0)\),
\(q_\ell=\tfrac12\) and \(q_r=\tfrac12\) and reduced modulo \(\Lambda_W\);
they are exactly eight classes, the gauge potential vanishes on all of them
and all root phases are integral there, while the full potential takes the
values \(0,\ 7/16\ (\times4),\ 1/2\ (\times2),\ 1\) in units of
\(2\pi^2T^4/3\): only the identity class is zero.  The Gate-704 pure active
central point \([1,-I_L,1]\) is the class of \((\tfrac12,\tfrac12,\tfrac12,0,
\tfrac12)\), has zero gauge potential and \(V=1/2\).  The Wilson point
\(q_W=(\tfrac13,\tfrac13,\tfrac13,0,\tfrac13)\) is not in \(\Lambda_W/2\pi\),
is not central, and has \(V_{\rm gauge}=32/81\), \(V=47/54\); it is a spatial
holonomy and not a thermal holonomy saddle.  \(V\) is invariant under the half
shift, as required by the faithful quotient.

### 14.5 Debye matrix and the independent Hessian

The Hessian of \(V\) at \(q=0\) is computed by an exact one-sided five-point
stencil, \(h=1/40\): each root pair contributes
\(2\theta^2(1-|\theta|)^2\), whose third derivative jumps at
\(\theta=0\) (the \(m_D^3T\) non-analyticity), so only a one-sided ray is a
single quartic polynomial and a symmetric stencil would be biased.  Divided by
six, the stencil Hessian equals the census bracket
\(\tfrac13\sum_\alpha\alpha_a\alpha_b+\tfrac16\sum_ww_aw_b\) entry by
entry, and the raw Hessian equals \(2\sum_\alpha\alpha_a\alpha_b+
\sum_ww_aw_b\).  In units of \(g^2T^2\) the result is block diagonal:
the \(SU(4)\) block is \(\tfrac53K^{(4)}\), the \(\ell\ell\) entry is
\(4=K^{(L)}\) and the \(rr\) entry is \(4=K^{(R)}\), with every cross block
zero.  Therefore

\[
 m^2_{D,4}=\tfrac53g_4^2T^2,\qquad m^2_{D,L}=g_L^2T^2,\qquad
 m^2_{D,R}=g_R^2T^2 .
\]

The Arnold--Yaffe footnote 5 formula \(\tfrac16(2N+N_s+N_f)g^2T^2\) with
\(N_s=0\) reproduces \(\tfrac53\) for \(N=4\), \(N_f=2\), and \(1\) for
\(N=2\), \(N_f=2\); the \(N_f=0\) specialization is Gate 708's
\(\tfrac23\).  The weight census confirms eight \(SU(2)_L\)-charged, eight
\(SU(2)_R\)-charged and sixteen \(SU(4)\)-charged weights.

At \(q_W\) the same stencil, \(h=1/120\), gives a Hessian that is
\(S_3\)-symmetric in the colour coordinates but not proportional to
\(K^{(4)}\) (diagonal \(2/9\), off-diagonal \(-14/9\) in units of
\(g^2T^2\)), with \(\ell\ell\) entry \(8/3\), a negative \(rr\) entry
\(-2/3\) and \(SU(4)\)--\(SU(2)_R\) cross entries \(-2/9\).  A nontrivial
thermal holonomy would therefore require a matrix conductivity and
rematching; the derived saddle is not such a point.

### 14.6 Faithful conductivity, growth and hierarchy

With \(C_A=2\), the exact monomial algebra gives
\(\gamma_1=g_L^2TL/(2\pi)\), matter independent by Arnold--Yaffe
Eqs. (6) and (12), and, by their Eq. (5) with the faithful
\(m^2_{D,L}\),

\[
 \sigma_L={2\pi T\over3L},\qquad \lambda_B={3L\over\pi TR^2},
\]

with \(\sigma_L/\sigma_{708}=\lambda_{708}/\lambda_B=\tfrac32\) exactly, the
Gate-708 strings recovered from the \(N_f=0\) coefficient, mass dimensions
\(2,1,1\) for \(m^2_D,\sigma_L,\lambda_B\), \(\lambda_BR=3g^2L/(\pi y)\) and
\(\lambda_B/\gamma_1=6g^2/y^2\).  On the balanced witness \(g_N=e^{-N}\),
\(y_N=N^{-1/2}\) the asymptotic class proves \(\gamma_1R\to\infty\),
\(y\to0\), \(\beta B\to\infty\), \(k/m_D=g/y\to0\), \(\lambda_BR\to0\),
\(\lambda_B/\gamma_1\to0\), \(\mu_RR\to\infty\), \(\mu_R/\gamma_1\to0\),
\(T/m_D\to\infty\), \(m_D/\gamma_1\to\infty\) and \(m_DR\to\infty\); the
window \(2\pi/L\ll y\ll1\) is unchanged.

### 14.7 Deck and Wilson projection

The deck character of each component is \(\omega^{3\,v\cdot q_W}\).  The
character-one adjoint components are the five Cartan directions, the six
\(SU(3)\) roots and the two \(SU(2)_L\) roots, \(13=\dim H_W\), equal to
Gate 700's \(A_W\) stabilizer; removing the \(SU(2)_L\) triple gives
\(10=\dim H_\sharp\).  The colour--lepton and \(SU(2)_R\) roots and the
\(\mathbf{16}\) components with characters \(\omega,\omega^2\) (ten and one
of the sixteen weights; five are trivial) have no constant mode, so the
residual thermal holonomy lives in \(\mathfrak h_W\) and the potential of
Section 14.4 is a function on the Gate-704 torus.

The 24 unit quaternions of \(T^*\) close under multiplication with inverses
and classes of sizes \(1,1,6,4,4,4,4\); \(Q_8\) is the real-part
\(\{\pm1,0\}\) subgroup and the three cosets are generated by
\((1+i+j+k)/2\).  Characters \(\chi_k\) are evaluated by the Chebyshev
recurrence and its verified periodic closed forms, and the multiplicities are
computed in \(\mathbb Z[\omega]\) with \(\omega^2=-1-\omega\).  The results
are nonnegative integers; \(m_0\) reproduces Gate 707's closed formula for
\(k<600\); \(m_1=m_2\); \(m_0(0)=1\) and \(m_1(0)=m_2(0)=0\); all three
sectors lie within one of the Weyl term \((k+1)(1+(-1)^k)/24\); and
\(m_0(k)-m_1(k)=\tfrac12[\chi_k(2\pi/3)+\chi_k(\pi/3)]\) has period six, bound
one and zero mean.  With the \(W_{604}\) commutation, the \(SU(2)_L\)
adjoint deck projection is purely geometric and is Gate 707's census.

The smallness regressions use the twisted-minus-untwisted sums with weights
\((k+1)(m_1-m_0)(k)\): the heat-kernel sums at \(t=0.04,0.02,0.01\) are
\(-3.7\times10^{-2}\), \(-1.1\times10^{-4}\), \(-3.4\times10^{-10}\),
exponentially small; the Fermi-type sums at \(\beta/R=0.1,0.05,0.025\) are
\(-0.0556\), \(-0.0278\), \(-0.0138\), linear in \(\beta\), hence relative
\(O((TR)^{-4})\) against the leading \(T^4\) term; the Bose-type sums are
\(-0.91\), \(-0.94\), \(-0.96\), bounded, hence relative \(O((TR)^{-3})\).
The deck/twist dependence of the hard thermal densities is therefore
power-law suppressed at relative order at most \((TR)^{-3}\), while the
\(T^4\) and curvature \(T^2\) coefficients are twist independent; only the
heat-kernel functionals of the Gate-690 image formula are exponentially
small.  These orders are regressed determinations.

### 14.8 Source firewall, scope denials and exit

P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, are used for Eq. (5),
\(\sigma\approx m^2/(3\gamma)\) with the matter content carried by \(m^2\),
for Eqs. (6) and (12), the species-independent leading-log damping rate, for
Eqs. (10a,b) and for footnote 5.  DLMF 24.8.1 supplies the Fourier series of
\(B_4\).  Gross--Pisarski--Yaffe, DOI 10.1103/RevModPhys.53.43, and Weiss,
DOI 10.1103/PhysRevD.24.475, are comparator sources for the \(B_4\) form
only.  The forbidden `canon/faithful_hard_influence_witness.json` is absent.
Gate 704's vacuum and normalization fields, Gate 707's rate and vacuum fields
and every Gate-708 rate, determinant, plateau, normalization and vacuum field
are read as false, and Gate 708's `programme_bath_derived` is false.  The
spatial Wilson point is rejected as a thermal holonomy, the NLL accuracy is
not claimed, no scalar field is added, and the leading-log coefficient of
\(\gamma_1\) is \(C_A\)-only.

The compact Schwinger--Keldysh/BV influence functional remains open, as do
the matched three-dimensional static determinant, thermal counterterms and
regulator independence, one-coordinate closure, a recrossing plateau, a
physical rate, a selected vacuum and the Gate-705 normalization;
`S18-RESLINE`, `S3-LOR` and full `S5-BVOPEN` remain open.  The A/F/M/N/X branches are all
reachable from the evidence state machine, the live verdict is derived from
computed science and open-influence evidence, and payload, source-state,
formula and hash mutations each regenerate a different valid payload or are
rejected.  The truthful result is therefore

> **EXIT F -- FAITHFUL HARD DATA DERIVED; TRIVIAL HARD HOLONOMY SADDLE; SCALAR SU(2)_L CONDUCTIVITY; INFLUENCE FUNCTIONAL, DETERMINANT AND RATE OPEN.**

The proposed canon consequence is the new row `S27-HARDFAITH [COND]`; this
evaluation does not propagate it.  A later propagation turn may name that row
in a canon or ledger file only while quoting the common semantic ID recorded
below; the certificate re-scans `canon/` and `ledger/` and fails on any
unattributed occurrence.

### 14.9 Canonical payload

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"V_central_point":"1/2 in units 2pi^2T^4/3","V_wilson_point":"47/54 in units 2pi^2T^4/3","balanced_witness":"g_N=exp(-1*N), L_N=N, y_N=N^-1/2","block_diagonal":true,"building_block":"f_B(theta)=-pi^2T^4/45+(2pi^2T^4/3){theta}^2(1-{theta})^2 via DLMF 24.8.1; f_F(theta)=-f_B(theta+1/2)","census_derived":true,"centre_degeneracy_lifted":true,"conductivity_derived":true,"constant_adjoint_modes":13,"counterterms_matched":false,"cover_index":2,"curvature_correction_scale":"O((TR)^-2), twist independent","debye_matrix_block_diagonal":true,"deck_correction_scale":"heat-type exponentially small; Bose-type relative O((TR)^-3); Fermi-type relative O((TR)^-4); regressed","deck_multiplicity_structure":"m_0 matches Gate 707; m_1=m_2; m_0-m_1 periodic of period 6, bounded by 1, mean zero","deck_projection_valid":true,"derived_facts_sha256":"943fecbe31164f2e76df7a30b09cdf2b795e3f30033ba8f7655eb6f88df7a58a","exit":"F","faithful_lattice":"Z^5+(1/2)(1,1,1,1,1)Z","gamma1_LL":"g^2*T*L/(2*pi)","gate":709,"hard_content":"K_Delta adjoint 21=16+5 and one Weyl 16=(4,2,1)+(4bar,1,2); no scalars","hessian_matches_census":true,"hessian_scalar_blocks":true,"hierarchy_window":"2*pi/L << y << 1","influence_functional_derived":false,"lambda_B":"3*L/(pi*T*R^2)","lattice_faithful":true,"mD2_SU2L":"g^2*T^2","mD2_SU2R":"g^2*T^2","mD2_SU4":"5*g^2*T^2/3","mD2_pure_SU2":"2*g^2*T^2/3","new_row":"S27-HARDFAITH [COND]","nll_computed":false,"nontrivial_holonomy_matrix":"SU(4) Hessian at q_W not proportional to K^(4): none","one_coordinate_closure":"open","physical_rate_derived":false,"rate_scope_denials_live":true,"ratio_to_gate708":"3/2","recrossing_plateau":false,"root_kernel_index":8,"saddle_identity":true,"saddle_point":"identity of K_Delta (q in Lambda_W/2pi)","saddle_theorem":true,"scope":"faithful hard-sector census, hard holonomy saddle, Debye matrix and deck projection at leading local order","selected_vacuum":false,"sigma_L":"2*pi*T/(3*L)","source_denials":true,"sphaleron_stabilizer":10,"static_determinant_matched":false,"su2L_deck_projection":"W_604 commutes with SU(2)_L; purely geometric; Gate-707 census","torus_coordinates":"q=(x1,x2,x3,ell,r)/2pi, x4=-(x1+x2+x3)","twisted_constant_modes":0,"weight_kernel":"Z^5+(1/2)(1,1,1,1,1)Z","wilson_point":"(1/3,1/3,1/3,0,1/3); spatial, not thermal"}
```

### 14.10 Certificate record

- registration-prefix SHA-256: `8daeee6c232ccb3a76f5f486a1d871e7ca4990e0a2d4192d2785819fa221309d`;
- evaluation-proof SHA-256: `ea9c38f8c883f4c80ac86c25c105639a79e8d35cc7e705f862e308479d325c1c`;
- script SHA-256: `9df30e8ab39bea679ebaa0c9d8c2e840899a883a7ebd722eee328994bb1f6ed3`;
- payload SHA-256: `104fc0fdfaa7abc5fecc39525fc774d7d8951ddf1908c4c76334032e8ecbdfad`;
- common semantic ID: `sc709-104fc0fdfaa7abc5fecc`;
- certificate totals: **32/32 computed/static + 13/13 sourced/written assertions**;
- final registered verdict:
  **EXIT F -- FAITHFUL HARD DATA DERIVED; TRIVIAL HARD HOLONOMY SADDLE; SCALAR SU(2)_L CONDUCTIVITY; INFLUENCE FUNCTIONAL, DETERMINANT AND RATE OPEN**.
