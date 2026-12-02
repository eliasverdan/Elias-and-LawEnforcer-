# Gate 712: programme-derived compact bath I -- one-loop KMS response of the reaction coordinate to the Weyl 16 (v94)

## 0. Registered question and expected verdict

Gate 711's rate is conditional on the declared Bödeker bath; its Section 11
names the hard successor: replace the declared bath by the programme's own
compact Schwinger--Keldysh/BV matching.  Gate 707 derived the gauge-tower
force kernel but excluded the fermionic kernel; Gate 708 declared, and did
not derive, the plasma data entering the friction.

Gate 712 makes the first derivation step.  Its objects are KMS expectation
values of local field bilinears -- per-unit-time densities admissible under
Gates 690/696 -- in the state selected by `S8-GMA`, at one loop in the
Gate-604 benchmark.  It asks three deliberately separate questions.

1. What is the exact retarded response kernel of the sphaleron reaction
   coordinate to the one Weyl \(\mathbf{16}\) at fixed \(R\), on the whole
   path \(c\in[0,1]\)?
2. Does its static thermal weight reproduce, in the decompactification
   window, the fermionic plasma frequency
   \(\omega_{\rm pl,f}^2=m_{D,f}^2/3\) built from Gate 709's faithful Debye
   census -- i.e. does the programme's own state derive the reactive numerator
   of the Bödeker friction?
3. What exactly remains declared?  The expected answer: only the hard
   collision rate \(\gamma_1\), through the Drude identity
   \(\sigma_L=\omega_{\rm pl}^2/\gamma_1\).

The preregistered expected verdict is

> **EXIT D -- ONE-LOOP COMPACT FERMIONIC RESPONSE DERIVED: PURE POINT WITH BELOW-GAP SILENCE ON THE WHOLE PATH; STATIC THERMAL WEIGHT EQUALS THE FERMIONIC PLASMA TERM; THE BODEKER FRICTION IS ITS DRUDE BROADENING; THE COLLISION RATE REMAINS THE DECLARED INPUT.**

This exit derives the collisionless fermionic bath structure from the
programme's data.  It does **not** derive the collision rate \(\gamma_1\),
the gauge-sector plasma term (registered as the successor determination), a
next-to-leading-log coefficient, or the full Schwinger--Keldysh influence
functional.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 604, 694, 706, 707, 708, 709 and 711.  The
load-bearing roles are:

- Gate 604: the benchmark and the one Weyl \(\mathbf{16}\);
- Gate 694: the path Hamiltonian
  \(H(c)=R^{-1}(4L\cdot S+4cS\cdot T+3/2)\), the flat and midpoint spectra,
  the Wilson-character doublet counts \((1,3,0)\) and the \(T^*\)
  projector \(m_q\);
- Gate 706: \(h=2c-1\), \(M_h=\pi^2R/(4g_L^2)\) and the reaction-mode
  conventions;
- Gate 707: the gauge-tower kernel with the fermionic kernel explicitly
  outside its scope, and the retarded/symmetrized zero-atom distinction;
- Gate 708: the declared bath, the window and the
  \(m_D^2=3m_{\rm pl}^2\) source convention;
- Gate 709: the faithful Debye census, in particular the four-Weyl-doublet
  fermionic contribution \(m_{D,f}^2=g_L^2T^2/3\);
- Gate 711: the conditional rate whose friction this gate begins to derive.

Exactly one Gate-712 note and one `712_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream scripts.
No `canon/derived_collision_rate_witness.json` may be present; its
appearance makes this certificate EXIT X.

## 2. Frozen state, coupling and admissibility

The state is the `S8-GMA` KMS state of the committed evolution at inverse
temperature \(\beta\), restricted to the free one-\(\mathbf{16}\) sector at
one loop; all objects below are KMS expectations of local bilinears and
their per-unit-time spectral measures.  No absolute Lorentzian trace is used
or claimed; `S3-LOR` and full `S5-BVOPEN` are untouched.

With \(h=2c-1\), the reaction-coordinate coupling to the \(\mathbf{16}\) is

\[
 \partial_hH=\tfrac12\partial_cH={2\over R}\,S\cdot T ,
\]

acting on each left-sector block \(\mathbb C^{2l+1}\otimes\mathbb C^2_S
\otimes\mathbb C^2_T\), with right-factor multiplicity \(m_q(2l)\) per deck
character and the four doublets carrying Wilson counts \((1,3,0)\); only
integer \(l\) survives the \(T^*\) projection.  The retarded force kernel is

\[
 K^R_h(t)=i\theta(t)\bigl\langle[\,F_h(t),F_h(0)\,]\bigr\rangle_\beta,
 \qquad F_h=-\partial_hH\ \hbox{(second quantized)} .
\]

## 3. Frozen block structure, spectra and matrix elements

In each \((l,J)\) sector with \(s=t=\tfrac12\): the \(J=l\pm1\) sectors are
pure \(K=1\) with \(4S\cdot T=+1\), diagonal; the \(J=l\) sector is the
two-dimensional \(K=0,1\) block

\[
 R\,H_l(c)=\begin{pmatrix}3/2-3c&2\sqrt{l(l+1)}\\
 2\sqrt{l(l+1)}&c-1/2\end{pmatrix},
\]

Gate 694's block.  The certificate must derive, not assign:

- at \(c=0\): eigenvalues \(E_+=(2l+3/2)/R\) and \(E_-=-(2l+1/2)/R\) with
  \(K\)-basis eigenvectors
  \(v_+=(\sqrt{l+1},\sqrt l\,)/\sqrt{2l+1}\) and
  \(v_-=(-\sqrt l,\sqrt{l+1})/\sqrt{2l+1}\), and total flat multiplicities
  \(2(2l+2)\) and \(2(2l)\);
- the coupling \(V=4S\cdot T=\operatorname{diag}(-3,1)\) in the \(K\) basis,
  with \(\langle v_+|V|v_-\rangle=4\sqrt{l(l+1)}/(2l+1)\), hence the summed
  pair weight over the \(J=l\) multiplet

\[
 W_l={16\,l(l+1)\over2l+1};
\]

- the diagonal elements \(-(2l+3)/(2l+1)\), \((1-2l)/(2l+1)\) and the
  Hellmann--Feynman identity with \(\partial_cE_\pm\);
- the vanishing force tadpole: \(\operatorname{tr}(V)=0\) on **each** energy
  eigenspace at \(c=0\), i.e.
  \(-(2l+3)+(2l+3)=0\) and \((1-2l)+(2l-1)=0\), so the fermions exert no
  first-order thermal force at the Wilson point;
- the transition frequencies: \(\omega_l=(4l+2)/R\) at \(c=0\);
  \(4\sqrt{l(l+1)}/R\) at \(c=\tfrac12\); and along the whole path

\[
 \omega_l(c)={1\over R}\sqrt{(2-4c)^2+16\,l(l+1)}
 \ \ge\ {4\sqrt2\over R}\quad(l\ge1),
\]

  with equality only at \(c=\tfrac12\), \(l=1\); the \(l=0\) sector carries
  no transition (both levels are \(V\)-eigenstates in different \(J\)),
  including across its \(c=\tfrac12\) level crossing.

**Below-gap silence theorem.**  After the \(T^*\) projection the retarded
fermionic measure is pure point with every nonzero atom at
\(|\omega|\ge4\sqrt2/R\) for every \(c\in[0,1]\) and every \(\beta\):
at fixed \(R\) the one-loop fermionic response provides no dissipation at
the slow frequencies \(\omega\sim\lambda_B\ll1/R\), only a reactive
constant.  Exactly degenerate pairs contribute nothing to the retarded
measure (their population difference vanishes), while the symmetrized
correlator retains the Gate-707-type elastic zero line; the KMS condition
fixes the absorption/emission weights at \(\pm\omega_l\) with ratio
\(e^{-\beta\omega_l}\).

## 4. Frozen static thermal weight and the plasma limit

The below-gap reactive constant at \(c=0\) is

\[
 K^R_h(0)\big|_{\rm thermal}
 ={1\over2R^2}\sum_{l\ge1}M(l)\,W_l\,
 {n_F(\beta E_+)+n_F(\beta|E_-|)\over\omega_l},
 \qquad
 M(l)=m_0(2l)+3\,m_1(2l),
\]

the vacuum part being the separate zeta-renormalized \(T=0\) curvature
already contained in Gate 694's determinant.  The frozen prediction is

\[
 \boxed{K^R_h(0)\big|_{\rm thermal}\;\longrightarrow\;
 M_h\,\omega_{\rm pl,f}^2={\pi^2RT^2\over36}}
 \qquad(TR\to\infty),
\]

with \(\omega_{\rm pl,f}^2=m_{D,f}^2/3=g_L^2T^2/9\) and
\(m_{D,f}^2=g_L^2T^2/3\) the fermionic Debye part of Gate 709 (four Weyl
doublets), the \(g_L^2\) cancelling against \(M_h\).  Equivalently: the
thermal stiffening of the reaction coordinate,
\(K^R_h(0)_{\rm thermal}/M_h\to\omega_{\rm pl,f}^2\), is the transverse
zero-momentum hard-thermal-loop mass, realized on the compact space as a
below-gap constant rather than a Landau-damping continuum.  The certificate
must verify the convergence numerically over a decade of \(TR\) and the
prediction symbolically from the pinned \(M_h\), \(m_{D,f}^2\) and
\(m_D^2=3m_{\rm pl}^2\).

## 5. Frozen Drude structure of the friction

In flat space the transverse response at \(k=0\) is purely reactive,
\(\Pi_T(\omega,0)=\omega_{\rm pl}^2\); a hard-quasiparticle collision rate
\(\gamma_1\) broadens it into the Drude form, whose \(\omega\ll\gamma_1\)
limit is the conductivity

\[
 \boxed{\sigma_L={\omega_{\rm pl}^2\over\gamma_1}
 ={m_D^2\over3\gamma_1}},
\]

Arnold--Yaffe Eq. (5) with \(m_D^2=3m_{\rm pl}^2\).  The compact benchmark
realizes the reactive numerator exactly: the below-gap constant of
Sections 3--4 (fermionic part derived here; the gauge-tower part
\(2g_L^2T^2/9\), from Gate 707's kernel, is the registered successor
determination).  The single remaining declared input of the Gate-711 rate is
therefore the collision rate \(\gamma_1\): the broadening
\(\gamma_1R\gg1\) that turns the pure-point compact spectrum into a
continuum is precisely Gate 708's locality condition.  This gate makes that
split exact; it does not compute \(\gamma_1\).

## 6. What the result does and does not close

Gate 712 positively establishes, at one loop in the `S8-GMA` state:

- the exact fermionic retarded kernel on the whole path, from the
  \(J=l\) block, with all weights and frequencies in closed form;
- the below-gap silence theorem and the zero force tadpole;
- the exact KMS/zero-atom structure, matching Gate 707's distinction;
- the static thermal weight and its plasma-frequency limit
  \(\pi^2RT^2/36\), deriving the fermionic reactive numerator of the
  Bödeker friction from the programme's own state;
- the Drude identification isolating \(\gamma_1\) as the sole declared
  input of the Gate-711 rate.

It does not establish:

- the collision rate \(\gamma_1\) or any resummed hard-mode width;
- the gauge-sector plasma term (successor determination);
- a next-to-leading-log coefficient or the full Schwinger--Keldysh/BV
  influence functional;
- any change to `S18-RESLINE`, `S23-RESMEAS`, `S3-LOR` or full
  `S5-BVOPEN`;
- a physical rate beyond Gate 711's conditional formula.

## 7. Registered exits

- **EXIT A -- collision rate also derived:** the full bath is
  programme-derived.
- **EXIT D -- collisionless fermionic bath derived:** block structure, gap,
  tadpole, KMS, plasma limit and Drude split hold.  This is the expected
  exit.
- **EXIT N -- plasma mismatch:** the structure holds but the static thermal
  weight does not converge to \(\pi^2RT^2/36\).
- **EXIT O -- structural obstruction:** a below-gap atom exists, the
  \(J=l\) block or its matrix elements fail, or the tadpole is nonzero.
- **EXIT X -- integrity or scope failure.**

## 8. Hard kills

- **K1:** treat the symmetrized elastic zero line as dissipation, or put a
  zero atom into the retarded measure.
- **K2:** claim Landau damping or any below-gap dissipation at fixed \(R\)
  at one loop.
- **K3:** use cover degeneracies, half-integer-\(l\) one-dimensional
  characters, or drop the Wilson counts \((1,3,0)\).
- **K4:** identify the reactive plasma term with the Debye mass \(m_D^2\)
  itself rather than \(m_D^2/3\).
- **K5:** claim \(\gamma_1\), the gauge plasma term, an NLL coefficient or
  the influence functional is derived.
- **K6:** use an absolute Lorentzian trace, or present the KMS bilinear
  densities as one.
- **K7:** couple through \(\partial_cH\) where \(\partial_hH\) is required,
  or double the isospin factor.
- **K8:** allow a witness JSON to auto-upgrade this frozen gate.

## 9. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers and frozen dependency hashes/payloads,
   including Gate 709's Debye census and Gate 711's friction structure;
2. the \(T^*\) census \(m_q\) derived from the 24 unit quaternions, its
   Gate-707 regression, and the vanishing of one-dimensional characters at
   half-integer \(l\);
3. the \(J\)-sector decomposition of the explicit
   \(4(2l+1)\)-dimensional matrices against the closed \(2\times2\) block:
   eigenvalues, multiplicities, eigenvectors, \(W_l\), diagonal elements,
   Hellmann--Feynman, and Gate 694's midpoint spectrum;
4. the eigenspace-wise zero tadpole at \(c=0\);
5. the path gap \(\omega_l(c)^2R^2=(2-4c)^2+16l(l+1)\ge32\) with its
   equality case, and the empty \(l=0\) transition sector;
6. the exact retarded/symmetrized zero-atom split and the KMS ratio, in
   exact arithmetic with a rational Boltzmann variable;
7. the static thermal series and its convergence to \(\pi^2RT^2/36\) over
   at least a decade of \(TR\), with the symbolic prediction from
   \(M_h\), \(m_{D,f}^2\) and \(m_D^2=3m_{\rm pl}^2\);
8. the Drude identity \(\sigma_L=\omega_{\rm pl}^2/\gamma_1\) reproducing
   Gate 709's \(\sigma_L\) symbolically, and the split declaring exactly
   \(\gamma_1\);
9. the window consistency: \(\lambda_BR\to0\) below the gap and
   \(\gamma_1R\to\infty\) as the declared broadening;
10. the absence of the witness and every collision/NLL/influence denial;
11. reachable A/D/N/O/X branches with live D derived from evidence;
12. an evidence-derived canonical payload, semantic mutations, exact
    hashes, tail and EOF.

## 10. Primary-source and scope register

- Gate 694, Sections 6 and 15: \(H(c)\), the \(J=l\) block and the
  midpoint spectrum; internal.
- P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eq. (5) and footnote 5:
  \(\sigma\approx m^2/(3\gamma)\); the Drude reading with
  \(m^2=3m_{\rm pl}^2\).
- P. Arnold, D. Son and L. Yaffe, arXiv:hep-ph/9810216: the notation
  \(m_D^2=3m_{\rm pl}^2\), as already pinned by Gate 708.
- Gates 690/696: admissibility of per-unit-time KMS densities without an
  absolute trace; Gate 683 (`S8-GMA`): the KMS state selection.

None of these sources computes the compact kernel; the kernel, gap,
tadpole and plasma limit are derived here.

## 11. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, state_assumption, coupling_operator, block_structure,
flat_eigenvectors, pair_weight, diagonal_elements, force_tadpole,
pair_frequencies_c0, pair_frequencies_midpoint, path_gap, l0_sector,
below_gap_silence, retarded_zero_atom, symmetrized_zero_line, kms_ratio,
static_thermal_series, plasma_prediction, plasma_ratio_far,
mD2_fermionic, omega_pl2_fermionic, drude_identity, sigma_from_drude,
gauge_plasma_expected, collision_rate_derived, landau_damping_at_fixed_R,
influence_functional_derived, nll_computed, bath_derived,
physical_rate_derived, Gate705_normalization_closed, S18_RESLINE_closed,
S23_RESMEAS_closed, S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum,
new_row
```

On EXIT D the proposed new row is `S30-FERMPLASMA [COND]`, and the
collision, gauge-plasma, influence, bath and rate fields remain
false/open.

## 12. Canon consequence and next admissible gate

If EXIT D survives evaluation, the restricted canon consequence is:

> At one loop in the `S8-GMA` KMS state, the compact sphaleron reaction
> coordinate's fermionic response is pure point with no atom below
> \(4\sqrt2/R\) on the whole path, a vanishing thermal tadpole at the
> Wilson point, and a below-gap reactive constant whose thermal part
> converges to \(M_h\omega_{\rm pl,f}^2=\pi^2RT^2/36\) with
> \(\omega_{\rm pl,f}^2=m_{D,f}^2/3\) from the faithful Debye census: the
> programme derives the fermionic reactive numerator of the Bödeker
> friction, and the Gate-711 rate's declared input reduces to the hard
> collision rate \(\gamma_1\) through
> \(\sigma_L=\omega_{\rm pl}^2/\gamma_1\).

The next admissible positive gate must either derive the gauge-tower
plasma term \(2g_L^2T^2/9\) from Gate 707's kernel, or derive the compact
leading-log collision rate \(\gamma_1\) from the one-loop hard self-energy
with the resummed soft tower.

Do not propagate canon in Gate 712's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 13. Evaluation record

### 13.1 Frozen input and dependency adjudication

Evaluated 2026-08-23.  The registered prefix has SHA-256
`e73b0f7b32842081d28a89bcc2f43737bcaeab66eac48348906ff25b05d5e765`.
The executable reads and hashes upstream scripts but never imports or executes them.
Gates 604 and 694 are pinned by bytes; the canonical payloads of Gates 706,
707, 708, 709 and 711 are re-parsed with duplicate-key rejection and
re-serialized before their hashes are compared.  The pinned anchors are Gate
706's `M_h = pi^2*R/(4*g_L^2)`, Gate 707's purely gauge active sector and
`external_bath = false`, Gate 708's pure-\(SU(2)\) content and
\(\gamma_1\) string, Gate 709's `mD2_SU2L = g^2*T^2` and
`sigma_L = 2*pi*T/(3*L)`, and Gate 711's friction structure
`lambda_B=|lambda_-|/sigma_L` with `bath_derived = false`.  The state is the
`S8-GMA` KMS state; every object below is a per-unit-time expectation of
local bilinears, and no absolute Lorentzian trace is used.

### 13.2 Census, block structure and matrix elements

The \(T^*\) census is rederived from the 24 unit quaternions; \(m_0\)
matches Gate 707's closed formula for \(k<1200\), all one-dimensional
characters vanish at half-integer \(l\), and
\(M(l)=m_0(2l)+3m_1(2l)\) implements the Wilson counts \((1,3,0)\), with
\(M(l)=0,3,1,4,3,5,4,7\) for \(l=1..8\).

For \(l=1..5\) the explicit \(4(2l+1)\)-dimensional matrices of
\(H(c)=R^{-1}(4L\cdot S+4cS\cdot T+3/2)\) are diagonalized by a cyclic
Jacobi solver.  At \(c=0\) the spectrum is \(E_+=(2l+3/2)/R\) with
multiplicity \(4l+4\) and \(E_-=-(2l+1/2)/R\) with \(4l\); at \(c=1/2\) it
reproduces Gate 694's midpoint spectrum with its multiplicities.  The
J=l sector is the \(2\times2\) \(K\)-block, and the eigenspace invariants
match the closed forms to \(10^{-6}\): the summed pair weight
\(\operatorname{tr}(P_+VP_-V)=W_l=16\,l(l+1)/(2l+1)\) (values
\(32/3,\ 96/5,\ 192/7,\ 320/9\) for \(l=1..4\)) with
\(V=4S\cdot T\); the intra-eigenspace second moments
\((2l+3)^2/(2l+1)+(2l+3)\) and \((1-2l)^2/(2l+1)+(2l-1)\); and the
Hellmann--Feynman slopes at \(c=0\) equal to the closed diagonal elements
\(-(2l+3)/(2l+1)\), \((1-2l)/(2l+1)\) and \(+1\).  The
\(K\)-basis eigenvector identities for
\(v_+=(\sqrt{l+1},\sqrt l\,)/\sqrt{2l+1}\) and
\(v_-=(-\sqrt l,\sqrt{l+1})/\sqrt{2l+1}\) are verified as exact rational
row identities with the square roots factored, together with the
determinant identity \(E_+E_-=-3/4-4l(l+1)\).

### 13.3 Force tadpole, path gap and below-gap silence

The force tadpole vanishes on each energy eigenspace at \(c=0\):
\(-(2l+3)+(2l+3)=0\) and \((1-2l)+(2l-1)=0\) exactly for \(l\le60\), and
numerically at \(l=0\); the fermions exert no first-order thermal force at
the Wilson point at any temperature.  The path gap
\(\omega_l(c)^2R^2=(2-4c)^2+16\,l(l+1)\ge32\) holds on an exact rational
\(c\)-grid for \(l\le60\), with equality only at \(c=1/2\), \(l=1\); the
\(l=0\) sector has no \(K=0\leftrightarrow K=1\) matrix element, so its
level crossing produces no transition.  This proves below-gap silence: at
fixed \(R\) every nonzero retarded atom lies at \(|\omega|\ge4\sqrt2/R\)
for every \(c\in[0,1]\) and every \(\beta\).  After the \(T^*\)
projection the bound sharpens: \(M(1)=0\), so the least populated atom sits
at \(4\sqrt6/R\) at the midpoint and \(10/R\) at \(c=0\).

### 13.4 Retarded, symmetrized and KMS structure

With the exact rational Boltzmann variable \(q=e^{-\beta/2R}\in
\{1/2,1/3,2/5\}\): the population identity
\(n_F(E_-)-n_F(E_+)=1-n_F(|E_-|)-n_F(E_+)\) holds exactly; exactly
degenerate pairs carry zero weight, so the retarded measure has no zero
atom, while the symmetrized correlator retains the conserved-number
elastic zero line, exactly Gate 707's distinction; and detailed balance
gives the absorption/emission ratio \(e^{-\beta\omega_l}=q^{2(4l+2)}\) as
an exact identity of Fermi factors.

### 13.5 The static thermal weight and the fermionic plasma term

The below-gap reactive constant

\[
 K^R_h(0)\big|_{\rm thermal}
 ={1\over2R^2}\sum_{l\ge2}M(l)\,W_l\,
 {n_F(\beta E_+)+n_F(\beta|E_-|)\over\omega_l}
\]

evaluates, relative to \(\pi^2RT^2/36\), to
\(0.58861,\ 0.90148,\ 0.97029,\ 0.99141,\ 0.99758,\ 0.99933,\ 0.99981\) at
\(TR=2,5,10,20,40,80,160\): monotone over more than a decade of \(TR\),
within \(3\times10^{-4}\) at the far end and still halving.  Symbolically,
with Gate 706's \(M_h=\pi^2R/(4g_L^2)\) and Gate 709's four-Weyl-doublet
census \(m_{D,f}^2=4\cdot\tfrac1{12}g_L^2T^2=g_L^2T^2/3\), the prediction
is \(M_h\,\omega_{\rm pl,f}^2=\pi^2RT^2/36\) with
\(\omega_{\rm pl,f}^2=m_{D,f}^2/3\), the \(g_L^2\) cancelling exactly.  The
programme's own KMS response therefore derives the fermionic reactive
numerator of the Bödeker friction; the transverse zero-momentum
hard-thermal-loop mass appears on the compact space as a below-gap
constant, not a Landau-damping continuum.

### 13.6 Drude split, sources and exit

In flat space the collision rate broadens the reactive plasma pole into the
Drude form whose low-frequency limit is
\(\sigma_L=\omega_{\rm pl}^2/\gamma_1=m_D^2/(3\gamma_1)\): with the faithful
\(m_D^2=g_L^2T^2\) and \(\gamma_1=g_L^2TL/(2\pi)\) this reproduces Gate
709's \(\sigma_L=2\pi T/(3L)\) exactly.  The broadening condition
\(\gamma_1R\gg1\) that turns the pure-point compact spectrum into a
continuum is Gate 708's locality condition; the sole remaining declared
input of the Gate-711 rate is therefore the collision rate \(\gamma_1\).
The gauge-tower plasma term \(2g_L^2T^2/9\), from Gate 707's kernel, is the
registered successor determination and is not claimed here.

Sources: P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eq. (5) and
footnote 5, for \(\sigma\approx m^2/(3\gamma)\); P. Arnold, D. Son and
L. Yaffe, arXiv:hep-ph/9810216, for the notation \(m_D^2=3m_{\rm pl}^2\)
as pinned by Gate 708; Gate 694 for \(H(c)\); Gates 690/696 for the
admissibility of per-unit-time KMS densities with no absolute trace;
Gate 683 for `S8-GMA`.  The forbidden
`canon/derived_collision_rate_witness.json` is absent, and every upstream
bath, influence, NLL and rate field is read as false.

The collision rate, the gauge plasma term, the next-to-leading-log
constant, the Schwinger--Keldysh/BV influence functional, the Gate-705
normalization, `S18-RESLINE`, `S23-RESMEAS`, `S3-LOR` and full
`S5-BVOPEN` remain open.  The A/D/N/O/X branches are reachable, the live
verdict is derived from computed science and open-collision evidence, and
payload, source-state, plasma and hash mutations each regenerate a
different valid payload or are rejected.  The truthful result is therefore

> **EXIT D -- ONE-LOOP COMPACT FERMIONIC RESPONSE DERIVED: PURE POINT WITH BELOW-GAP SILENCE ON THE WHOLE PATH; STATIC THERMAL WEIGHT EQUALS THE FERMIONIC PLASMA TERM; THE BODEKER FRICTION IS ITS DRUDE BROADENING; THE COLLISION RATE REMAINS THE DECLARED INPUT.**

The proposed canon consequence is the new row `S30-FERMPLASMA [COND]`;
this evaluation does not propagate it.  A later propagation turn may name
that row in a canon or ledger file only while quoting the common semantic
ID recorded below.

### 13.7 Canonical payload

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"bath_derived":false,"below_gap_silence":"no retarded atom in (0, 4*sqrt(2)/R) for any c in [0,1] and any beta","block_structure":"J=l sector 2x2 K-block of H(c)=R^-1(4L.S+4cS.T+3/2); J=l+-1 pure K=1 with V=+1","block_valid":true,"census_derived":true,"collision_rate_derived":false,"coupling_operator":"dH/dh = (2/R) S.T; four doublets with Wilson counts (1,3,0)","derived_facts_sha256":"5f573c09c547dd8a250549f87d043ae89fd8552f2b3665abb6633c7632164508","diagonal_elements":"-(2l+3)/(2l+1) and (1-2l)/(2l+1); Hellmann-Feynman checked","drude_identity":"sigma_L = omega_pl^2/gamma_1 = m_D^2/(3 gamma_1) = 2*pi*T/(3*L); gamma_1 is the sole declared input","drude_valid":true,"exit":"D","flat_eigenvectors":"v+=(sqrt(l+1),sqrt(l))/sqrt(2l+1); v-=(-sqrt(l),sqrt(l+1))/sqrt(2l+1)","force_tadpole":"tr(V)=0 on each energy eigenspace at c=0","gap_valid":true,"gate":712,"gauge_plasma_expected":"2*g^2*T^2/9 from the Gate-707 tower; successor determination","influence_functional_derived":false,"kms_ratio":"exact in q=e^(-beta/2R) in (1/2, 1/3, 2/5); ratio e^(-beta omega_l)","kms_valid":true,"l0_sector":"no transition; K-diagonal V; crossing harmless","landau_damping_at_fixed_R":false,"mD2_fermionic":"g^2*T^2/3","new_row":"S30-FERMPLASMA [COND]","nll_computed":false,"omega_pl2_fermionic":"g^2*T^2/9","pair_frequencies_c0":"(4l+2)/R, integer l>=1","pair_frequencies_midpoint":"4*sqrt(l(l+1))/R","pair_weight":"W_l=16l(l+1)/(2l+1): 32/3, 96/5, 192/7, 320/9 ...","path_gap":"min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0","physical_rate_derived":false,"plasma_prediction":"pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling","plasma_ratio_far":"0.99981 at TR=160","plasma_valid":true,"rate_scope_denials_live":true,"retarded_zero_atom":false,"scope":"one-loop KMS fermionic response of the reaction coordinate; collisionless bath structure","selected_vacuum":false,"sigma_from_drude":"2*pi*T/(3*L)","source_denials":true,"state_assumption":"S8-GMA KMS state of the committed evolution; per-unit-time local bilinears only","static_thermal_series":"TR=2: 0.58861; TR=5: 0.90148; TR=10: 0.97029; TR=20: 0.99141; TR=40: 0.99758; TR=80: 0.99933; TR=160: 0.99981","symmetrized_zero_line":"conserved-number elastic line; not dissipation","tadpole_valid":true,"window_valid":true}
```

### 13.8 Certificate record

- registration-prefix SHA-256: `e73b0f7b32842081d28a89bcc2f43737bcaeab66eac48348906ff25b05d5e765`;
- evaluation-proof SHA-256: `1b108b23b36cb7a70836703323268f5dfe03a9ac3f3b5c1d5c0ea75271599c6d`;
- script SHA-256: `a1911ae9edc2477f091edc12144b4ee1ea021232d16b3416050c271ecb50f677`;
- payload SHA-256: `7ea5fce91464fbe0d941d05c9e35837b764714722a281abf34d57c7542b75344`;
- common semantic ID: `sc712-7ea5fce91464fbe0d941`;
- certificate totals: **24/24 computed/static + 11/11 sourced/written assertions**;
- final registered verdict:
  **EXIT D -- ONE-LOOP COMPACT FERMIONIC RESPONSE DERIVED: PURE POINT WITH BELOW-GAP SILENCE ON THE WHOLE PATH; STATIC THERMAL WEIGHT EQUALS THE FERMIONIC PLASMA TERM; THE BODEKER FRICTION IS ITS DRUDE BROADENING; THE COLLISION RATE REMAINS THE DECLARED INPUT**.
