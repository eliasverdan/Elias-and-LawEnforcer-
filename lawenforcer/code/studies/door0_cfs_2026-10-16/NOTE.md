# Door 0: causal fermion systems as the outer theory, under strict K2 (16 October 2026)

*Final, 16 Oct 2026; refereed (§10). Written by a side session at the request of the session that started it. This is
the record's planned door-0 reading (GBM §5 row A1; blueprint NOTE §2.10, §3.2 item 8, §8). Read-only: nothing here
edits a paper, canon/, START_HERE.md or PAPERS.md, and nothing is committed.*

Labels:
- **[R]** record (file and section);
- **[L]** literature, opened and read for this note (source, chapter, section, equation, printed page of the arXiv
  version), marked "verified" where I re-read the passage myself;
- **[I]** inference made here;
- **[C]** computed here (scripts in `working/`).

Aliases as in the blueprint:
- GBM = `../gauge_bundle_mechanisms_2026-10-14/NOTE.md`, and A1 = its `working/A_intrinsic.txt` §A1;
- BS = `../brainstorm_dynamics_2026-09-28/BRAINSTORM.md`;
- BP = `../dynamics_blueprint_2026-10/NOTE.md`;
- SPEC = `../dynamics_blueprint_2026-10/SPEC.md`, as of 16 Oct, with R6 and the 16 Oct items under K1 and K4.

Literature:
- **CL** = Finster, *The Continuum Limit of Causal Fermion Systems*, arXiv:1605.04742v3 (equation numbers as in the
  Springer book);
- **FKT** = Finster–Kindermann–Treude, arXiv:2411.06450;
- **FK** = Finster–Kleiner, arXiv:1502.03587;
- **OCT** = Finster–Gresnigt–Isidro–Marciano–Paganini–Singh, arXiv:2403.00360;
- the 2026 papers FG, FF, FKr and FFPS, listed in §2.

## 0. Short answer

**Verdict: CLOSED (tested) for every vacuum analysed.** The residue is at most MODEL-BUILDING, and by genericity (S4)
at most OPEN-GENERIC. Causal fermion systems are not a viable outer theory for the programme's numbers layer under
strict K2 (§5).

The grade rests on three legs:
- (a) every worked vacuum that gives observed chirality carries a gauge-neutral ν_R, which strict K2 forbids;
- (b) without the asymmetry that produces that ν_R, CFS's own selection rule returns a Pati–Salam algebra that is
  exactly left–right symmetric, so W_R would be as light as W, which data exclude;
- (c) CFS uses nothing specific to the bundle (S4).

That it supplies no numbers beyond N_gen ≥ 3 supports the grade but would not give it alone.

1. **(a) EL equations: computed by no one.**
   - No text analyses the four-identical-block, left–right-symmetric vacuum. FG (Sept 2026) defer the eight-sector case.
   - FFPS call it "a central open question" whether different "finite spectral triples yield minimizers".
   - With equal masses in every sector, the vacuum conditions should hold as they do for CL's charged sectors. With
     physical masses, CL has only the asymmetric neutrino states or an unproved renormalisation step (§3(a)).
2. **(b) Pati–Salam: selected by CL's own (declared) rule, but exactly parity-symmetric.**
   - New against GBM. Remove the neutrino asymmetry and Pati–Salam with a vector U(1) is a maximal admissible algebra.
     This holds in FG's 2026 classification (the Pauli branch at N = 8) and in a reconstruction of CL's block-formation
     proof.
   - [C] Among the maximal branches for N = 8, CL's hypothesis (i), non-abelian purely chiral potentials, holds on the
     PS branch alone. So the rule that yields the SM for CL's vacuum yields PS × U(1)_V here.
   - The rule is declared, not derived (CL p. 356).
   - [I] Observed chirality needs exactly that hypothesis: a purely left-handed su(2). In FG's setting, with no
     asymmetry and CL's maximality, it forces the full branch, mirror su(2)_R included, with g_R = g_L.
3. **(c) Einstein equations: contested.**
   - In CL the curvature reaches the EL equations only through the neutrino sector's right-handed high-energy states
     (κ = δ²K₁₇/(τ_reg K₁₈), Thm. 4.9.3), and one symmetric sector "involves no gravitational field" (CL §3.9.3). So
     the record's closing criterion is met there.
   - Two 2026 preprints derive the Einstein equations with no asymmetry, at an order (κ ~ ε²) that CL's standard
     formalism sets aside. Gravity alone no longer closes the door.
4. **Strict K2.**
   - CFS would carry the spin–PS form natively for a full-16 vacuum: one spin space, and every boson is an operator
     on it.
   - Its only mechanism for observed chirality, a chiral asymmetry of the regularisation, gives the published result:
     "the Standard Model plus sterile right-handed neutrinos" (FFPS). Strict K2 forbids those at any mass.
5. **Numbers, as published.**
   - Couplings, boson masses and mixings depend on regularisation parameters, "currently treated as free empirical
     parameters" (FK).
   - The vacuum kernel, and with it D5, is input. A Majorana orientation cannot be written in the Dirac-sea vacuum
     class (OCT App. A).
   - The one output, N_gen ≥ 3 (three chosen as minimal), is independent of the bundle.
6. **Side observation (§7).** The causal Lagrangian is a DeWitt-type form at its degenerate value λ = −1/N on the
   closed-chain moduli. It makes no further contact with the fibre.

## 1. The question, as the record states it

- **The 14 Oct survey (GBM A1) [R].** Causal fermion systems are the one framework found whose gauge group is the
  output of a non-spectral action. GBM graded them UNCLEAR, leaning CLOSED, with a low prior:
  - the vacuum kernel is input, so the vacuum datum D5 moves there;
  - every worked example uses a lepton-specific chiral regularisation at the Planck scale, which breaks SU(4) and LR
    parity;
  - per FKT, gravity needs that regularisation. A1's limits note says this rested on one passage (FKT p. 343) and
    "should be confirmed in 1605.04742 Ch. 4". CFS's global form was not analysed.
- **The decisive check (GBM §5, row A1) [R].** Take a vacuum with four identical blocks (leptons as the fourth
  colour), an LR-symmetric regularisation and ν_R. Ask:
  - (a) does it satisfy the Euler–Lagrange (EL) equations of the causal action principle?
  - (b) does the continuum limit give chiral SU(4) × SU(2)_L × SU(2)_R rather than the SM groups?
  - (c) does it still yield the Einstein equations?

  GBM's closing criterion: "If gravity or chirality needs the lepton asymmetry, it closes". The brief states it as the
  lepton-specific chiral asymmetry of every worked example.
- **Where it sits [R].** Door 0 is the blueprint's one framework-level door marked UNCLEAR (BP §2.10, §3.1 last row,
  §3.2 item 8). BP §8 lists it under "Still open", with CFS as its concrete candidate (a 2–3 day reading of CL).
- **The standard it must meet [R].** SPEC: keep K1–K4, supply some of J1–J9 as outputs, and pass R1–R6 with Habit A,
  genericity (S4) and S1–S5.
  - Strict K2: every state at every mass obeys (−1)^{2s}·c = +1, c = exp(3πi(B−L)); so no gravitino, superpartner,
    modulino or sterile singlet fermion, massive ones included (SPEC K2).
  - Its status: the commissioning brief reports that the author kept strict K2 on 16 Oct. The record has not caught up.
    SPEC §0 still adopts it "provisionally", noting that on 15 Oct "the author chose to leave the choice open" (BP §8
    likewise). This note applies strict K2, as the brief requires (§9 item 7).
- **What "viable" means here [I].** Door 0 opens only if CFS:
  - (i) hosts the kinematic layer in a vacuum that solves its own field equations;
  - (ii) yields gravity in that vacuum;
  - (iii) supplies at least one J-number that a generic LR–PS model with the same declared inputs would not (S4, R5).

  (i)–(ii) are questions (a)–(c); (iii) is §4.

## 2. Reading summary

**What was opened.** The four sources named in the brief (full text, pdftotext), and four 2026 CFS papers found on
Finster's arXiv listing (16 Oct) that the record has not seen and that bear on (b) and (c).
- Two read-only agents read CL Chs. 3–4 and CL Ch. 5 with FKT, FK and OCT. Their reports are `working/L1_ch3_ch4.txt`
  and `working/L2_ch5_overview.txt`.
- I read CL §1.1, the 2026 papers and the passages that carry the verdict myself.
- An independent referee then checked about 45 quotations and 60 citations (§10).

**2026 sources (not in the record; unrefereed preprints when read).**
- **FG** = Finster–Gresnigt, "Constraints for Physical Gauge Groups Coming from the Causal Action Principle",
  arXiv:2609.24888v1 (21 Sep 2026).
- **FF** = Finster–Fischer, "The Continuum Limit Analysis of Causal Fermion Systems for Curved Spacetimes",
  arXiv:2605.30199v1 (28 May 2026).
- **FKr** = Finster–Krpoun, "A Geometric Derivation of the Einstein Equations from the Causal Action Principle",
  arXiv:2607.13871v1 (15 Jul 2026).
- **FFPS** = Farnsworth–Finster–Paganini–Singh, "Causal Fermion Systems, Non-Commutative Geometry and Generalized
  Trace Dynamics", arXiv:2603.05018v2 (10 Mar 2026).

### 2.1 The framework [L: CL §1.1, verified]

- A causal fermion system is a Hilbert space H, a "spin dimension" n, the set F of self-adjoint finite-rank operators
  with at most n positive and n negative eigenvalues, and a measure ρ on F (CL Def. 1.1.1). Spacetime is supp ρ.
- For x, y ∈ F the operator xy has at most 2n non-trivial eigenvalues λ_i. The Lagrangian and action are (CL (1.1.1),
  (1.1.2), (1.1.9))

      L(x,y) = Σ_i |λ_i|² − (1/2n)(Σ_i |λ_i|)² = (1/4n) Σ_{i,j} (|λ_i| − |λ_j|)²,   S(ρ) = ∫∫ L dρ dρ,

  minimised under volume, trace and boundedness constraints (CL (1.1.3)–(1.1.5)). Points are spacelike separated when
  all |λ_i| are equal, and then L = 0 (CL Def. 1.1.2).
- The local symmetry is U(n,n), the isometries of an indefinite spin space. n = 16 for one SM generation written as
  eight Dirac sectors (L2 Q5.9).
- Continuum limit: the regularised vacuum kernel is prescribed as input, built from Dirac seas in N sectors (FG eq.
  (2.1)). The EL equations then fix which potentials appear and how they couple (FKT p. 340).

### 2.2 The continuum-limit results [L: CL Chs. 3–5, through L1 and L2; "verified" where re-read]

| | vacuum | gauge result | gravity |
|---|---|---|---|
| CL Ch. 3 | one sector, three generations, vector–scalar, no γ⁵ in the vacuum (Assumption 3.3.1, pp. 173–174) | only the axial potential is dynamical, and massive (Thm. 3.8.2); the vector potential drops out (§3.9.3) | "our model involves no gravitational field" (§3.9.3, p. 244, verified) |
| CL Ch. 4 | charged sector plus neutrino sector; massive neutrinos with right-handed high-energy states in the neutrino sector only (eq. (4.2.42), p. 279) | su(2) on left-handed components, massive; no right-handed field on the neutrino sector ((4.6.39), (4.8.2), pp. 329, 339) | linearised Einstein equations, κ = (δ²/τ_reg)K₁₇/K₁₈ (Thm. 4.9.3, p. 344, verified) |
| CL Ch. 5 | seven identical charged sectors with the same naked masses, plus the neutrino sector ((5.2.1)–(5.2.4), pp. 348–349) | U(1) × SU(2)_L × SU(3) under hypotheses (i)–(ii) (Thm. 5.3.2, p. 355, verified) | the same mechanism (Thm. 5.4.4, p. 381: "exactly as in Section 4.9", verified) |

- The neutrino asymmetry is input. FKT: "it is built in that the neutrinos break the chiral symmetry" (p. 340). OCT:
  it is "built in by hand" (p. 13). Both verified.
- OCT §5.2 (p. 22, verified) calls this "not quite satisfying". As an outlook only, it proposes an ansatz "which does
  not break the chiral symmetry ad hoc", including spontaneous parity violation of Senjanović–Mohapatra type. Nothing
  is computed.
- OCT is otherwise a kinematic dictionary: the neutrino sector is the real octonion unit, the seven charged sectors the
  imaginary ones (OCT eq. (4.1), p. 17). It gives no EL result beyond CL and does not consider SU(4) (L2 Q7).
- FK restates CL. "the only free parameters of the theory" are the masses and δ; couplings, boson masses and mixings
  are functions of regularisation parameters "currently treated as free empirical parameters" (FK §6, p. 13; also CL
  §1.5.2, p. 52). FKT p. 339 calls the basic regularisation parameters "empirical parameters describing the unknown
  microscopic structure of spacetime" (verified).

### 2.3 Fermion content and Majorana spinors [L]

- Right-handed neutrinos in CL come in two forms:
  - the right-handed components of the massive Dirac neutrino seas;
  - extra right-handed high-energy states (momenta ≳ ε⁻¹, scale δ) in a fourth auxiliary component (CL eqs.
    (4.2.40)–(4.2.42), p. 279).

  Neither couples to a gauge field (CL Prop. 4.6.8, p. 329; eq. (4.2.48), p. 280).
- The physical right-handed component couples to the Einstein equations "with a relative factor of −3": a negative
  energy density (CL p. 345, verified). The factor is fixed by the parameter τ in the Dirac Lagrangian, τ = −4 in Ch. 4
  (CL (4.7.20), p. 334) and τ = −16 in Ch. 5 (Thm. 5.4.4, p. 381).
- The high-energy states are not matter. They generate the curvature term (4.5.7) through τ_reg/δ² (§3(c)).
- OCT App. A (p. 30, verified): the right-handed components "couple only to the gravitational field", and are
  sometimes called sterile neutrinos.
- Majorana spinors fit CFS's spin space as real solutions, but "it is impossible to build up Dirac sea
  configurations" from them. Whether their regularised distributions give minimisers "is an open problem" (OCT App. A,
  pp. 30–31, verified). Neither "Majorana" nor "seesaw" occurs in CL (L1 Q7).

### 2.4 The 2026 papers

**Gauge groups (FG) [L, verified].** FG recast the core of CL's "degeneracy analysis" for general vacua (FG §1).
- Vacuum ansatz: P_vac = Σ_a X_a P_{m_a} over N sectors (FG eq. (2.1)). Each X_a is I (no asymmetry) or a left- or
  right-handed chiral asymmetry put in by the regularisation. FG use one generation and chiral potentials
  (A_L, A_R) ∈ u(N) ⊕ u(N) (FG §2.0.2).
- Constraints (FG §3), taken from CL:
  - **(3.1):** the gauge transformations act as the identity on non-trivially regularised sectors, so the potentials
    vanish there. This packages CL's "regularity compatibility" (App. F.3, removing mixing) with CL's trace condition
    (Prop. 5.3.8, removing the diagonal part).
  - **The bilinear logarithmic terms** (FG Lemma 3.1, from CL Lemma 4.6.3). If the mass matrix Y is invertible and
    commutes with the potentials, they reduce to the "Clifford compatibility condition" (A_L − A_R)² = c·I (FG Lemma
    3.2; (4.1)–(4.2)).
  - **The field-tensor terms** give Tr(A_L + A_R) = 0 when the chiral symmetry is broken (FG Lemma 3.3). CL adds the
    converse: without the asymmetry's T_[R,0] terms this condition is not derived (CL §4.6.2, pp. 328–329).
- Classification (FG Thm. 4.2(a), dimension of A odd): a maximal algebra is
  {(a + b + C, −a + b + C)}, with a in a Clifford space A of Hermitian matrices, b in its bivectors and C in its
  commutant. Even-dimensional A carries a twist term (Thm. 4.2(b)). FG's wording of the parity cases differs between
  §1, §4.2 and §5.1; the cases used here are odd, with no twist.
- Examples (FG §5), for even N = 2r:
  - the scalar extension SU(N)_V × U(1)_L × U(1)_R;
  - the Pauli extension U(N/2)_V × SU(2)_L × SU(2)_R (§5.3.2);
  - for N = 4 also an irreducible Cl(5) branch with an su(4) "not purely vectorial", and U(3) × U(1)_V × U(1)_A
    (§5.4).

  FG leave N = 8 to a forthcoming paper. Physical examples "make it necessary to choose N = 8 and include a mixing of
  the generations" (§5.1).

**Gravity (FF, FKr) [L, verified].**
- FF build the CFS of one Dirac field from a quasi-free Hadamard state on a globally hyperbolic spacetime, with a
  chart-independent iε-regularisation. There is no neutrino sector and no chiral asymmetry.
  - Every globally hyperbolic spacetime is critical at leading degree (end of §4.3).
  - At next-to-leading degree the restricted EL equations hold iff R^(TF)_μν = 0 (Thm. 5.2), and with one fermionic
    particle iff R^(TF) = κ T^(TF) (Thm. 5.4).
  - The Bianchi identity then gives Einstein's equations, with Λ an undetermined integration constant (Cors. 5.3,
    5.5).
  - κ is "determined entirely by the regularization scheme" (p. 33). It is of order ε² because of the T⁽⁰⁾ term (App.
    A, p. 37).
  - The derivation uses the regularisation's temporal field t, keeps only the vectorial part of the matter
    perturbation, and omits gauge-field perturbations (App. A, pp. 36–37).
- FKr derive the Einstein equations geometrically for any minimiser whose support is a smooth manifold, using
  "osculating vacua" built on the regularised Dirac sea vacuum (§3.2, p. 9).
  - Riemannian Einstein equations hold for general causal variational principles (Thm. 6.1).
  - Lorentzian ones hold for CFS in four dimensions (Thm. 6.8). There the Lorentzian metric is the flip of the
    Riemannian one along the timelike "regularizing vector field" (Def. 6.2, Lemma 6.3, Def. 6.4).
  - The coupling is the square of the Lagrangian's range δ (FKr abstract, p. 4). The energy–momentum tensor is the
    O(δ²) side, "which we define to be the energy-momentum tensor" (p. 4), and includes the cosmological term (p. 33).
  - Neither FF nor FKr uses sector structure or a chiral asymmetry (both texts searched).

**NCG and CFS (FFPS) [L, verified].**
- FFPS §3.7.1: eight sectors are the input. With the chiral symmetry broken in the neutrino sector, CFS gives "the
  Standard Model plus sterile right-handed neutrinos" (p. 39).
- FFPS §3.7.4: CFS and GTD both "arrive at three generations"; for CFS the reason is well-posedness (p. 40).
- FFPS p. 41: "a central open question" is whether internal geometries from different "finite spectral triples yield
  minimizers". For the Pati–Salam triple, that is question (a).

## 3. The decisive questions (a)–(c)

The vacuum under test:
- one PS generation as eight Dirac sectors, C⁸ = C²(isospin) ⊗ C⁴(three colours, lepton as the fourth);
- three generations per sector;
- the same regularisation in every sector and both chiralities;
- ν_R present and coupled like u_R.

CL's Ch. 5 vacuum differs from it in two ways:
- the neutrino sector carries the right-handed high-energy states, X = (1 ⊕ τ_reg χ_R) ⊕ 7 × 1 (CL eq. (4.2.42),
  p. 279; p. 349);
- its neutrino masses differ from the others, while its seven charged sectors carry the same three naked masses.

The physical hierarchy enters only through a renormalisation argument the book calls non-rigorous (CL (5.2.2)–(5.2.3),
p. 348; Prop. 5.4.3, p. 376) [L; L2 Q1, Q3].

### (a) Does it satisfy the EL equations? Computed by no one; plausible only with degenerate masses.

- No CFS text analyses it.
  - CL Chs. 3–5 have no left–right-symmetric vacuum of several sectors (L1 Q2.6).
  - FG defer N = 8 with mixing (FG §5.1).
  - FFPS call the general version a central open question (p. 41) [L].
- **Vacuum level [L + I].**
  - CL's seven identical charged sectors satisfy the vacuum conditions among themselves.
  - The neutrino sector's δ-terms (general-surface and shear states) are meant to "make up for" the unequal charged and
    neutrino masses at degree four (CL §4.4.2, (4.4.17)–(4.4.19), p. 297, verified).
  - [I] So eight identical sectors with equal masses per generation should satisfy the vacuum conditions as CL's
    charged sectors do.
  - With physical, sector-dependent masses, CL's only compensations are the asymmetric neutrino states or the
    unproved renormalisation step.
- **The stability objection does not apply.**
  - CL §4.2.2's instability concerns a purely left-handed neutrino regularisation (Lemma 4.2.1).
  - The chiral neutrino ansatz is ruled out by logarithmic poles that need a massive neutrino (§4.2.4, pp. 275–276).
  - A massive ν with ν_R has neither problem (L1 Q1.2, Q1.4).
  - CL has not analysed the stability of even its own two-sector vacuum (Remark 4.2.2(4), p. 275).

### (b) Does the continuum limit give chiral SU(4) × SU(2)_L × SU(2)_R? Yes, selected by CL's declared rule; but exactly parity-symmetric.

**Pati–Salam appears once the neutrino asymmetry is dropped.**
- **In CL's proof (a reconstruction, L2 Q2.4–2.5 [I]).**
  - In CL Thm. 5.3.2 the four blocks come from 8 = 4 × 2 and the Clifford property of su(2) potentials (Lemma 5.3.12,
    p. 364, verified), not from any lepton/quark input.
  - The commutant acting on the four blocks is u(4) (Lemma 5.3.14, p. 365).
  - Every step that removes su(2)_R and cuts u(4) to u(3) ⊕ u(1) rests on A_R = 0 on the neutrino sector (Lemmas 5.3.9,
    5.3.15–5.3.18, pp. 363–368). That in turn rests on the neutrino's right-handed high-energy states (Prop. 5.3.8,
    p. 362, verified; CL §4.6.2). The sector split itself also rests on CL's generation-independent ansatz
    ((5.2.15)–(5.2.17), pp. 351–352).
  - Without the asymmetry the chain gives su(2)_L ⊕ su(2)_R and a free u(4) on four blocks. CL's proof is written for
    one chirality, so this is a reconstruction, not a theorem.
- **In FG's classification [I + C].** At N = 8 the Pauli branch is U(4)_V × SU(2)_L × SU(2)_R. It is maximal:
  span{σ_i ⊗ I_4} has no anticommuting Hermitian enlargement, since σ₁σ₂σ₃ ⊗ I is central. So by FG Thm. 4.2(a) no
  larger admissible algebra has that axial span.

**[C] The N = 8 branches** (`working/fg_n8_branches.py`, output `fg_n8_branches_output.txt`, ALL PASS).
- The script builds each odd-dimensional Clifford subspace of Herm(C⁸), with k and l copies of the two inequivalent
  irreducible modules, and FG's algebra on each. It checks closure, the Clifford condition and L ↔ R invariance.
- Branches on non-enlargeable subspaces (k ≠ l):
  - dimension 65: the scalar branch, SU(8)_V × U(1)_L × U(1)_R;
  - dimensions 51, 41 and 35: U(k) × U(8−k) × U(1)_A;
  - **dimension 22: Pauli (4,0), exactly su(2)_L ⊕ su(2)_R ⊕ I₂ ⊗ u(4)**;
  - dimension 16: Pauli with one block's chirality flipped;
  - dimension 19: Cl(5) ⊗ I₂;
  - dimension 29: irreducible Cl(7).
- After the referee, two more maximal algebras sit on enlargeable subspaces (k = l): (U(4) × U(4))_V × U(1)_A
  (dimension 33) and Pauli (2,2) (dimension 14). Any extension's axial span would exceed 7 dimensions. Cl(5) (1,1) lies
  inside the Cl(7) branch. FG's §5.1 and §5.4.2 treat Clifford-subspace maximality as Lie-algebra maximality, which these
  cases show is not the same (referee m3). The list may still be incomplete.
- Every branch found is mirror-symmetric.

**Selection: CL's own rule picks Pati–Salam [L + C].**
- CL chooses the dynamical gauge group among the admissible ones by two declared hypotheses:
  - (i) the admissible potentials involve "non-abelian left- or right-handed gauge potentials";
  - (ii) the mixing matrices are "chosen such that the dimension of the free gauge group is maximal" (Thm. 5.3.2,
    p. 355, verified).
- G is always taken maximal (p. 354, verified).
- CL p. 356 explains (i): it rules out algebras whose non-abelian potentials all mix the two chiralities, including
  CL's own counter-example, whose chiral potentials are all abelian (verified).
- [C] Of all the N = 8 branches above, (i) holds on the Pauli (4,0) branch only: it is the one with a non-abelian purely
  left-handed part (dimension 3). Every other branch has a purely left-handed part of dimension 0 or 1.
- So the rule that yields the SM for CL's vacuum yields PS × U(1)_V for the symmetric one. This is a stronger positive
  than GBM, or this note's draft, stated.
- The choice remains declared. CL concedes that its procedure can be criticised as "not deriving the structure of the
  physical interactions purely from the causal action principle" (p. 356, verified).

**Exactly parity-symmetric, and necessarily so [I, referee M1].**
- Observed weak interactions need what (i) asks for: a purely left-handed non-abelian potential.
- In FG's setting, purely left-handed potentials satisfy A_L² ∝ 1, so they form su(2) acting as σ_i ⊗ I_4 (CL Lemmas
  5.3.10, 5.3.12). The axial span then contains span{σ_i ⊗ I_4}, which cannot be enlarged, so the algebra lies in the
  Pauli branch (FG Thm. 4.2(a)).
- CL's maximality makes it the whole branch, mirror su(2)_R included. Since the algebra is invariant under L ↔ R
  (a → −a), g_R = g_L, and W_R's mass comes from the same regularisation-dependent terms as W's.
- **So without a regularisation asymmetry, CFS cannot give the observed chirality: the left-handed su(2) brings its
  mirror.**
- FG's twisted (even-dimensional) algebras can be chiral (FG Ex. 4.12), but the example is abelian. By the argument
  above, no algebra with a purely chiral non-abelian part is twisted.

**Further costs of the branch [I].**
- *SU(4) and U(1)_V are free only for identical blocks.* Free potentials are "necessarily massless" (CL Def. 5.3.1 and
  p. 355, verified). For u(4) to be free, the lepton and quark masses must be equal sector by sector and the mixing
  matrices equal in all four blocks, U_MNS = U_CKM (L2 2.5(e)).
  - That conflicts with the physical masses and mixings. At the naked level, though, CL itself assumes more degeneracy:
    seven identical charged sectors, and Û_MNS = Û_CKM after sectorial projection (CL (5.3.5); referee S7).
  - The real cost is elsewhere: SU(4) breaking would come only from the same unproved renormalisation step, so
    nothing puts it at m_R. CFS has scalar degrees of freedom whose dynamics "have not yet been worked out" (FKT
    p. 341; CL §5.5, p. 383).
- *The vector U(1).* With degenerate masses the extra U(1)_V is free and massless: a long-range field coupled to fermion
  number, excluded by fifth-force and equivalence-principle tests. It is also anomalous with SU(2)_L² and SU(2)_R²,
  unless Tr(A_L + A_R) = 0 survives without the asymmetry, which is open (referee m5; L2 2.5(b)).

**Observed chirality therefore needs an asymmetry of the regularisation [L + I].**
- In CFS's vacuum class the only left–right-asymmetric datum is a chiral-asymmetry matrix X_a (FG eq. (2.1); CL eq.
  (4.2.42)). Dirac masses are parity-symmetric.
- What removes which potentials:
  - CL App. F.3 (p. 426, verified): a potential B may describe "an interaction of Dirac seas only if they are
    regularized in the same way". This removes potentials that *mix* differently regularised seas; diagonal charges
    survive it.
  - A trace condition removes the diagonal part. CL derives Tr(I₁A_R) = 0 only for the neutrino sector (Prop. 5.3.8).
    A per-sector generalisation is an [I].
  - FG's (3.1) removes both, as a simplification.
- The placements:
  - **ν_R alone** (every worked example): App. F.3 removes SU(2)_R and leptoquark mixing into ν_R, and Prop. 5.3.8
    removes ν_R's phase. The result is U(1) × SU(2)_L × SU(3) with Y(ν_R) = 0 (CL Thm. 5.3.2; p. 375, verified):
    "the Standard Model plus sterile right-handed neutrinos" (FFPS §3.7.1).
  - **The right-handed lepton doublet, or the right-handed up-type quartet:** App. F.3 removes leptoquark or SU(2)_R
    mixing. A per-sector trace condition, or FG (3.1), also removes the diagonal charges (e_R's, or T_3R), and QED fails.
  - **The same asymmetry on every right-handed component:** App. F.3 removes nothing, since no PS generator connects L
    with R.
    - A per-sector trace condition, or FG (3.1), would remove the right-handed charges of e_R, u_R and d_R (each
      sector's charge has trace 3q ≠ 0), and QED fails.
    - Only a single overall right-handed trace condition spares QED: Tr_R(Q) = 0 per generation. That case is
      unanalysed (§6 item 2).
    - CL's gravity mechanism would not help here either: (4.5.7) carries the isospin projector diag(1,0), so a
      chirality difference common to all sectors gives no curvature term [I, referee 3(e)].
- The CFS authors' own route out of the by-hand breaking is the open question. OCT §5.2 proposes, as outlook only, a
  chirally symmetric ansatz with spontaneous parity violation. With no Higgs potential, CFS would have to produce it
  from the causal action, and the argument above shows the symmetric branch cannot.

### (c) Does it still yield the Einstein equations? In CL's framework, no; in the 2026 preprints, yes. Contested.

**CL (2016), the only analysis with gauge fields [L, verified at CL §3.9.3 and §4.9; L1 Q3].**
- The gravitational channel (4.7.13) vanishes identically at leading order: "If we used the form of Q in Corollary
  4.4.2, we would get zero" (p. 342).
- Curvature reaches the EL equations only through (4.5.7), with coefficient τ_reg/δ². It is generated by the
  right-handed high-energy general-surface states of the neutrino sector. The common-factor term "(4.5.6) drops out
  everywhere" (Lemma 4.5.2, pp. 313–314; p. 344).
- The matter side and the curvature side both carry the factor (1 − L/T), the difference between the neutrino-sector
  and charged-sector regularisations (Lemmas 4.9.1–4.9.2, pp. 343–344). CL Remark 4.2.2(3) states that the EL equations
  involve only that difference (p. 274).
- κ = (δ²/τ_reg)K₁₇/K₁₈ (eq. (4.9.4), Thm. 4.9.3). "The Planck length is to be identified with the length scale δ"
  (p. 345). Ch. 1 calls δ "the length scale on which the chiral symmetry is broken" (§1.5.2, p. 52). Ch. 5 repeats
  the mechanism (Thm. 5.4.4).
- FKT p. 343, the record's original source, is confirmed: the δ-scale effects are "needed in order to obtain the
  correct form of the curvature term".
- The book's general reason, from its one-sector chapter (§3.9.3, pp. 243–244, verified):
  - the Lagrangian sees only differences of eigenvalue moduli;
  - parity-even curvature terms therefore "drop out of the EL equations", so the model "involves no gravitational
    field";
  - with several sectors, even-parity potentials survive only "provided that they are not the same in all sectors".

  The metric is the same in every sector and both chiralities (CL §4.5.2, p. 312), so the sector dependence must come
  from the regularisation.
- [I] With every sector and both chiralities regularised alike, (1 − L/T) = 0 and (4.5.7) is absent, so degree four
  gives no Einstein equation (L1 Q3.5).
- [I] Reviving it needs a regularisation difference between sectors, and App. F.3 then removes the PS potentials
  between the sectors it separates. Pati–Salam connects all eight sectors of a generation in each chirality. So a
  PS-symmetric vacuum has no admissible place for the difference: the record's closing criterion, met in CL's
  framework.

**2026 (FF, FKr) [L].**
- For one Dirac sea with an iε-regularisation, FF obtain the trace-free Einstein equations at next-to-leading degree,
  then the full equations with Λ undetermined. FKr obtain them geometrically for any smooth minimiser, with κ the
  square of the regularisation length. Neither uses a chiral asymmetry (§2.4).
- Limits:
  - neither discusses the neutrino sector or CL's τ_reg/δ² mechanism, and FKr present FF as the extension of CL Ch. 4
    to curved spacetime (FKr p. 3);
  - FF use restricted EL equations, the vectorial part of matter only, and no gauge perturbations;
  - FKr's energy–momentum tensor is defined as the O(δ²) remainder, so its Einstein equations do not by themselves
    identify T with matter;
  - both rest on the regularisation's preferred time direction (FF's temporal field t; FKr's vector field u);
  - both are unrefereed.
- **In tension with CL §3.9.3, but not a direct contradiction.** CL's one-sector statement is made inside the standard
  formalism. FKT p. 339 says that for the Einstein equations "one must go beyond error terms" (21.18)–(21.19), because
  κ scales like ε² (verified). FF's κ is exactly such a term, of order ε² from the T⁽⁰⁾ part (FF App. A, p. 37). So the
  two claims sit at different orders. Whether FF's term and CL's τ_reg/δ² term are the same effect is not addressed in
  either text.
- **Answer.** (c) fails in CL's framework, the one in which (a) and (b) can be posed, and holds in the 2026 gravity-only
  frameworks. Gravity therefore does not close the door robustly: if FF/FKr extend to a vacuum with sectors and gauge
  potentials, that leg falls away.

### The closing criterion

GBM §5: "If gravity or chirality needs the lepton asymmetry, it closes".
- **Chirality: met, for every placement analysed.**
  - In FG's setting, observed chirality needs a regularisation asymmetry: a purely left-handed su(2) forces the
    mirror-symmetric Pauli branch.
  - The worked placement (ν_R) is lepton-specific.
  - The other placements analysed break QED under a per-sector trace condition. One placement, a common right-handed
    asymmetry with only an overall trace condition, is open (§6 item 2).
- **Gravity: met in CL, contested by FF/FKr.**
- **Strict K2 (§4.1) is met by none of the worked vacua.** The ν_R placement leaves a gauge-neutral fermion.

## 4. Screen against the specification

### 4.1 Strict K2 and the fermion content

**What CFS gets right, natively [I; referee 3(d): sound].**
- Every CFS field acts on one spin space S_x = (Dirac spinor) ⊗ (sectors): Lorentz on the first factor, the chiral
  potentials on the second (CL §1.1; FG §2.0.2).
- For a vacuum built from full 16s, c = exp(3πi(B−L)) = −1 on every sector. So (−1, c) ∈ Spin(1,3) × G_PS acts as +1
  on S_x, and the group acting faithfully is G_F. This is the mechanism of `prop:spinps` [R], forced here by the single
  spin space.
- Bosonic fields are potentials in the Dirac equation, operators on S_x (FKT eq. (21.27)), so they have c = +1. CL
  calls bosonic fields auxiliary descriptions of fermionic states (p. 330; referee 3(d)).
- There is no gravitino or superpartner.
- So a PS vacuum with no extra states would carry strict K2 with nothing added.

**Where the worked vacua fail it [L].**
- The ν_R of CL Ch. 5 has hypercharge 0 and no gauge field (CL p. 375; Prop. 5.3.8): "the Standard Model plus sterile
  right-handed neutrinos" (FFPS §3.7.1). It is an ordinary physical state, gauge-neutral, so strict K2 forbids it at
  any mass. In CL it also gravitates with negative energy density (relative factor −3, p. 345).
- CL's own escape from its neutrino-mass bound is heavy sterile neutrinos (Remark 4.4.9, p. 308). Strict K2 forbids
  that too.
- CL's curvature term rests on right-handed high-energy regularisation states, which are gauge-neutral as well.
  Whether regularisation states count as states "at any mass" is interpretive, and the K2 conclusion does not need
  them.
- By §3(b), observed chirality needs such an asymmetry, and the worked placement produces exactly this sterile state.

### 4.2 K1–K4 (SPEC as of 16 Oct)

| item | CFS | grade |
|---|---|---|
| K1 PS type, LR parity, elementary connection | PS × U(1)_V is the branch CL's declared rule selects for the symmetric vacuum (§3(b)). It is exactly LR-symmetric, and its connection is not elementary: its kinetic coefficients come from the causal action through regularisation parameters (CL Thm. 5.4.1, p. 371) | hosted; selected by CL's declared rule |
| K1 (16 Oct): sign of the fourth negative direction | open. CFS's derived gravity fixes the trace-free part, with Λ an integration constant (FF Cor. 5.3; CL p. 345: Ricci determined only up to multiples of the metric), and its measure need not be the Lorentzian volume (FKr §7(d)). Those are unimodular-type equations. If CFS's gravity is TDiff in SPEC's sense, then an outer theory of that kind "must declare the sign" λ < −¼ (SPEC K1, 16 Oct). The texts do not settle Diff against TDiff | open |
| K2 strict | native for full-16 vacua [I]; violated by every worked vacuum (§4.1) | fails as published |
| K3 one 16, menu, KO-6 | the 16 is input (eight Dirac sectors). No counterpart of the finite algebra or KO dimension. The Dirac menu would be scalar potentials whose dynamics "have not yet been worked out" (FKT p. 341). No Majorana term exists in the Dirac-sea class (OCT App. A) | input only |
| K4 λ = −½ | "neither a separate job for the outer theory nor a kill condition" (SPEC K4, 16 Oct). Automatic if CFS's low-energy gravity is GR quantised in the minimal gauge. CFS derives GR's equations (CL; FF; FKr); whether its quantisation is of that kind is not addressed in the texts read. See also §7 | not a job; automatic only in that case |

### 4.3 What CFS supplies of J1–J9

| job | CFS output | status |
|---|---|---|
| J1 couplings | The kinetic coefficients and masses "depend on the regularization" (CL Thm. 5.4.1, p. 371). "For a given regularization, they are computable" (CL p. 52), but the parameters are "currently treated as free empirical parameters" (FK §6, p. 13; CL p. 52). One structural relation: the strong and electromagnetic kinetic terms share c₁ at a "naked" scale (CL p. 373). That is a unification-type boundary relation (L2's evaluation gives α_em/α_s = 3/8, normalisation-dependent [I]), so it is generic | input as published |
| J2 PS phase down to m_R | none. (i) No Higgs dynamics: Ch. 3's scalar mode drops out and must vanish (CL §3.8.5, pp. 238–240), and the several-sector analysis is deferred (CL §5.5, p. 383). (ii) In the symmetric branch, W_R gets its mass from the same terms as W (§3(b)). (iii) Asymmetries remove PS generators rather than giving them mass (App. F.3). Magnitudes are not computed in Chs. 4–5: "It is planned to work out the masses and coupling constants" (CL p. 342). The one worked example gives "The bosonic mass has the same order of magnitude as the fermion masses" (CL §3.8.6, p. 241). No text exhibits a scale like m_R ≈ 4.5 × 10¹³ GeV | fails |
| J3 D5 and a light up doublet | the vacuum kernel is "the main input" (FKT p. 340), and the method assumes the vacuum and checks it (CL §3.3, "Assuming a Vacuum Minimizer"). D5 orients a Majorana condensate, and Majorana spinors admit no Dirac sea (OCT App. A, §2.3). So D5 moves into the input and cannot yet be posed. The causal action is non-additive (H13 dropped), but no CFS work compares vacuum orientations | input; not posable |
| J4 magnitudes | G = (a regularisation length)²: δ² in CL (the asymmetry scale, p. 345), ε² in FF, the Lagrangian's range δ² in FKr. Λ is undetermined (CL p. 345; FF Cor. 5.3). Masses are naked inputs, degenerate in CL's charged vacuum, with the hierarchy from a non-rigorous step (CL Prop. 5.4.3, p. 376) | input |
| J5 flavour, family number | **N_gen ≥ 3 is proved; three is chosen.** Compensating the logarithmic poles fails for one or two generations (CL Prop. 3.7.7, pp. 215–217). Three is taken as the smallest admissible number; more is expected, not shown, to be underdetermined (CL p. 217; L1 Q4.6). FKT p. 340 says "equals three". FFPS p. 40 says CFS and GTD "arrive at three generations". This is CFS's one J-number, and it is independent of the bundle. Mixing matrices are regularisation-dependent (FK §6). The identical-block PS branch needs U_MNS = U_CKM (§3(b)) | one generic bound |
| J6–J9 | none in the texts read | — |

### 4.4 R1–R6 and the companion screens

- **R1 (Trap 1).** Passed, but trivially.
  - The (n,n) spin form is the fermions' inner product, never a kinetic form. The gauge kinetic coefficients are
    regularisation parameters.
  - CFS also has a built-in majorant structure. FKr build the Lorentzian metric as the flip of a Riemannian metric
    along the timelike "regularizing vector field" (Def. 6.4), which is the record's majorant relation (a choice of
    time direction, BS §2.1) run backwards. FF's derivation likewise uses a temporal field from the regularisation.
  - Its effects on the Einstein equations "remain to be analyzed" (FKr §7(c)). In the blueprint's terms it is a
    Planck-scale form of door H0b's "Lorentz-violating ultraviolet". Noted, not pursued.
  - The fibre's (6,4) form never enters CFS.
- **R2 (Trap 2).** It cannot be asked of CFS as published. The action is not a single trace: CL eq. (1.1.9) is the
  variance of the closed-chain moduli. But no worked example selects a vacuum by it. The vacuum is assumed and checked,
  and the choice among admissible gauge groups is declared (CL p. 356).
- **R3 (Trap 3), the relations it implies:**
  - α_em/α_s at the naked scale: generic;
  - in the symmetric PS branch, exact parity (M_{W_R} = M_W, g_R = g_L), excluded by data;
  - a free SU(4) with U_MNS = U_CKM and equal naked lepton and quark masses: in conflict with physical values; CL makes
    stronger naked assumptions for its own vacuum;
  - in CL's lepton block, a largest naked neutrino mass of order m_μ (Remark 4.4.9, p. 308) and Σm² = Σm̃² in the
    extended regime (p. 345). The book itself presents these as statements about naked masses.
- **R4 (calibration).** The same rule applied to the SM vacuum returns the SM with a sterile ν_R (CL Thm. 5.3.2).
  Applied to the symmetric vacuum it returns PS × U(1)_V. So CFS reproduces the group its vacuum and its declared
  rule permit.
- **R5 (input count).**
  - Inputs: the sector content; naked masses and mixings; the regularisation functions with their asymmetries and
    scales (ε, δ, τ_reg, p_reg); the declared selection rule.
  - Outputs: the structure of the couplings, the Einstein equations (in CL only with the asymmetry), N_gen ≥ 3.
  - The programme's input count does not fall. Nothing is predicted that a generic LR–PS model with the same declared
    vacuum would not give.
- **R6 (the closure in the ultraviolet; added to SPEC on 16 Oct).** Undetermined.
  - CL's degree-four results "exclude corrections to the Einstein-Hilbert action of higher order in the curvature
    tensor" (p. 345, verified).
  - FKT (21.20) carries O(δ⁴Riem²) corrections (p. 341), and FKr §7 says corrections can be derived.
  - No source gives their tensor structure (Gauss–Bonnet, G_μνR^μν or one form factor).
  - The spectral action's Weyl² + Gauss–Bonnet result (SPEC R6) does not transfer, since the causal action is not a
    spectral action.
- **Habit A.** Each key step rests on a truncation or an unproved step:
  - CL's block-formation proof treats only Case (i), with a strengthened eigenspace condition (pp. 357–358);
  - CL's hierarchy uses a non-rigorous renormalisation (p. 376);
  - FG's classification is for one generation with commuting masses;
  - FF use restricted EL equations, vectorial matter only and no gauge fields.
- **S1 (graviton neutrality).** Passes: the metric is the same for all isospin components and both chiralities (CL
  §4.5.2, p. 312).
- **S4 (genericity).** Fails. CFS uses none of the bundle-specific structure (λ = −½, the (6,4) form, KO-6, the Cl(7,7)
  origin of the gluing). Fed a PS vacuum, it tests CFS, not the metric bundle (A1 S4 [R], confirmed).
- **Name the door (BP §5).**
  - Tg: drops H3 through the sub-door "non-local rules" (BP §2.1 lists CFS there); the connection is built from the
    fermion configuration by a non-local action.
  - Tv: drops H13 (non-additive), but the vacuum is input.
  - Tm: drops H23, but the magnitudes are regularisation parameters.

  Each target is passed only by declaring what it was meant to supply.

## 5. Verdict

**Causal fermion systems as the outer theory for the numbers layer, under strict K2: CLOSED (tested)** for every vacuum
analysed, by reading and by the algebra and [C] checks of §3(b). The residue is at most MODEL-BUILDING, and by S4 at
most OPEN-GENERIC (the pattern of BP's split rows, e.g. H8).

The grade rests on:
1. **Strict K2.** Every worked vacuum that gives observed chirality carries a gauge-neutral ν_R (§4.1).
2. **Exact parity of the alternative.**
   - Without the asymmetry, CFS's own declared rule selects PS × U(1)_V. A purely left-handed su(2) forces the full
     mirror-symmetric branch, so W_R would be as light as the W, which data exclude.
   - Its SU(4) and U(1)_V are free only for identical blocks, and CFS has no dynamics that ends a PS phase at m_R (§3(b),
     J2).
   - The analysed asymmetry placements either remove PS generators or break QED. The one open placement would be
     MODEL-BUILDING (§6).
3. **Genericity (S4).** CFS uses nothing specific to the bundle; a PS vacuum tests CFS, not the bundle.

Supporting, as published:
- no J-number beyond N_gen ≥ 3, which is generic;
- couplings, boson masses and mixings set by regularisation parameters treated as free;
- the vacuum, and with it D5, input; and D5 not even expressible in the Dirac-sea class.

**Gravity.** In CL the record's criterion is met: curvature enters only through a sector difference that App. F.3
makes incompatible with PS. The 2026 preprints remove the need for the asymmetry, so gravity is no longer a reason on
its own.

**Against GBM.** "UNCLEAR, leaning CLOSED" resolves to CLOSED, with three corrections:
- the gravity reason is right for CL but not robust after 2026;
- Pati–Salam is selected by CFS's own rule, which GBM did not expect;
- the decisive reasons are K2, exact parity and S4.

## 6. Reopening condition (no protocol frozen)

The door is closed, so no protocol is frozen. Three developments would change this note. None is a cheap computation.
1. **FG's announced N = 8 classification with generation mixing (FG §5.1).**
   - Re-read it for two things: a chiral selection rule that differs from CL's (i), or an asymmetry-free mechanism
     that gives W_R a mass at a separate scale.
   - §3(b)'s argument shows that, with one generation and commuting masses, any algebra with a purely left-handed su(2)
     contains the mirror su(2)_R. Mixing matrices conjugate the Pauli span (CL Lemma 5.3.12) without, on the face of
     it, changing this [I].
2. **A right-handed asymmetry common to all sectors, with an overall trace condition only.**
   - This is the one placement left open in §3(b). It needs:
     - a CFS derivation that the trace condition is overall rather than per sector;
     - gravity from FF/FKr, since CL's mechanism gives none here;
     - W_R and leptoquark masses at m_R.
   - Every scale in it would be a regularisation parameter. So it would be MODEL-BUILDING, not a numbers layer.
3. **A CFS theory of Majorana configurations.**
   - This is the only route by which D5 could be put to the causal action, a non-additive functional outside Trap 2's
     lock, and the one result of real bundle interest.
   - Its first step is open in the CFS literature: Majorana spinors admit no Dirac sea, and whether their regularised
     distributions give minimisers "is an open problem" (OCT App. A, p. 31).
   - Months of work, with only that remark to start from. Not recommended, unless the author wants Trap 2 tested on a
     non-trace action for its own sake.

## 7. Side observation: the causal Lagrangian as a DeWitt-type form

With a = (|λ₁|, …, |λ_{2n}|), CL's Lagrangian is L = |a|² − (1/2n)(1·a)² = 2n·Var(a). That is the DeWitt-type form
|a|² + λ(1·a)² on R^N, N = 2n, at exactly the critical value λ = −1/N. There the trace direction ("all moduli equal",
CFS's spacelike case) is null and the form is positive semi-definite. [C] `working/side_lagrangian_dewitt.py` checks
the identity exactly for n = 1…16 and the inertia across −1/N for N = 4 and 32. It also reproduces the fibre's inertias
(7,3), (6,3,1) and (6,4) at λ = 0, −¼ and −½.

The shape is forced by CFS's own requirements: any permutation-symmetric quadratic form that vanishes on equal moduli
is a multiple of the variance. So it is not inherited from gravity's configuration space. The fibre sits strictly
beyond the critical value (λ = −½, conformal direction timelike), on metric perturbations rather than on a cone of
moduli. The only numerical contact is that −1/N equals the fibre's threshold −1/d at N = d = 4, which is one Dirac
sector (n = 2), not the SM vacuum (N = 32). No inference is drawn; the λ line is closed.

## 8. Limits

- **Reading depth.**
  - CL was read through L1 (Chs. 3–4 and App. F, formulas re-read from page renders) and L2 (Ch. 5, and Ch. 4 where Ch. 5
    leans on it).
  - I re-read the passages that carry the verdict: CL §1.1, §1.5.2 (p. 52), §3.8.6 (pp. 240–242), §3.9.3
    (pp. 243–244), §4.4.2 (p. 297), §4.9 (pp. 342–345), Def. 5.3.1, Thm. 5.3.2 with pp. 354–356, Prop. 5.3.8,
    Lemma 5.3.12, p. 375, Thm. 5.4.4, and App. F.3 (p. 426).
  - FKT §21.2–21.3 (pp. 339–344) and OCT pp. 13, 22 and 30–31 were read by me; FK by L2 only.
  - CL Apps. A–E, the rest of FKT and every work cited inside the sources were not read.
- **The 2026 papers** (all unrefereed preprints).
  - FG: §1–§3, §5 and Thm. 4.2; not the proofs of §4.4–§4.8.
  - FF: §1, the end of §4.3, §5, §6 and App. A (pp. 35–37).
  - FKr: abstract, §1, §3.2, §6.2–§6.3 and §7; not the derivation.
  - FFPS: §1 and §3.7.
- **Inferences of this note [I]**, checked by the referee (§10):
  - the N = 8 Pauli maximality;
  - CL's rule selecting PS ([C]);
  - the mirror-symmetry argument;
  - the placement analysis, which needs a per-sector trace condition;
  - the native-K2 argument.

  L2's reconstruction of CL's block formation without the asymmetry is an inference about a proof written for one
  chirality. The decisive gravity inference holds within CL's degree-four formalism only.
- **Unresolved.** Whether FF's order-ε² curvature term and CL's τ_reg/δ² term are the same effect (§3(c)).
- **Misprints the agents flagged** (not corrected):
  - CL p. 297 (δ scaling);
  - CL p. 353 (1/8 against 1/32);
  - CL pp. 378–379 ("c₁ = c₃" for c₃ = c₄);
  - CL Thm. 5.4.2 (g_weak);
  - FK p. 12 (κ ~ δ⁻² against δ²).
- **Not examined.** The CFS baryogenesis and dark-matter papers on Finster's arXiv listing (titles only) were not
  opened, so J6–J9 are "not supplied by the texts read", not "excluded".
- Nothing was pre-registered. This is a reading, and the verdict is a recorded argument in the sense of BP §3.1's
  "CLOSED (tested)".

## 9. Proposed record updates (not applied)

No paper, canon file or record note was edited. Proposed:
1. **GBM.**
   - §1 row A1 and §5 row A1: CLOSED-NEW in GBM's vocabulary, which A1 prescribed for this outcome. Reason: strict K2,
     exact parity of the asymmetry-free branch, and S4. Cite this note.
   - §0 item 2 ("left UNCLEAR with a low prior") and §6 ("read only through the 2024 introduction") are superseded.
   - Add one line: CFS's own selection rule, without the neutrino asymmetry, returns exactly the PS group with a
     vector U(1) (§3(b)).
2. **BP §2.10 and the §3.1 door-0 row.**
   - CFS → CLOSED (tested). Door 0's other named candidates are IKKT (OPEN-GENERIC), fourteen directions (BLOCKED),
     generalised geometry (CLOSED-NEW) and deconstruction/fuzzy (OPEN-GENERIC).
   - Suggest door 0 → **OPEN-GENERIC** for its named candidates, with frameworks not yet named untested. The §3.1
     counts become UNCLEAR 0 and OPEN-GENERIC 3.
   - Or keep the row UNCLEAR as a catch-all: the author's choice.
3. **BP §0 item 3.** The counts "14, 8 + 2 and 6" (with the 15 Oct notes) become "14, 8 + 3 and 5" if door 0 becomes
   OPEN-GENERIC.
4. **BP §3.2 item 8 ("Door 0.").** Move it out of "untested or unclear", or annotate it with this note.
5. **BP §2.1 (H3, non-local rules) and §2.6 (H13, "Non-additive actions").**
   - Replace "UNCLEAR, leaning CLOSED (GBM A1)", and in §2.6 the clause "because every worked example breaks SU(4) and
     LR parity at the Planck scale", by: CLOSED (tested) (door-0 CFS note, 16 Oct).
   - Reason: CFS's chirality comes from a regularisation asymmetry that leaves a sterile ν_R. Without it, its own rule
     gives a mirror-symmetric PS. The causal action drops H13, but the vacuum is input and the choice of group is
     declared (CL p. 356).
6. **BP §8 "Still open".** Remove "door 0 (UNCLEAR), which includes causal fermion systems".
7. **The strict-K2 decision.** If the author confirmed on 16 Oct that strict K2 is kept, as the commissioning brief
   reports, record it in SPEC §0 (replacing "provisionally" and the 15 Oct sentence) and in BP §8 ("The global form").
8. **SPEC K2, optional remark.** CFS realises G_F natively for full-16 vacua, yet its worked chirality rests on a
   gauge-neutral ν_R: an example of strict K2 doing real filtering.
9. **Optional literature remarks for the restatement or Reading A** (the author decides; another session edits the
   restatement):
   - CFS's own selection rule, without the neutrino regularisation asymmetry, returns exactly the Pati–Salam group with
     a vector U(1) (CL Thm. 5.3.2 with FG §5.3.2);
   - the SM of CFS is that Pati–Salam branch broken by a lepton-specific regularisation.

## 10. Referee and dispositions

One independent referee (a fresh subagent) read the note, the record files and all eight sources, and wrote
`working/referee.txt`: 1 MUST-FIX, 9 SHOULD-FIX and 15 MINOR findings. It verified about 45 quotations and 60
citations, re-ran both scripts (identical output), and recommended "stands with changes". Before applying any finding
I checked the cited passages:
- CL pp. 342, 354, 356 and 345;
- SPEC §0 and the 16 Oct items under K1 and K4;
- FKT p. 339;
- FF App. A;
- FKr Def. 6.4 and §7(c)–(d).

All held.

| # | finding | disposition |
|---|---|---|
| M1 | "PS not selected" is wrong by CL's own rule: hypothesis (i) needs purely chiral non-abelian potentials, which only the Pauli branch has | Accepted, and computed. `fg_n8_branches.py` now checks (i) on every branch: it holds on Pauli (4,0) only. §0, §3(b), the K1 grade, §5 and §9 rewritten. The general argument (a purely left su(2) forces the full mirror-symmetric branch) also strengthens the parity leg and closes the twisted loophole for algebras that satisfy (i) |
| S1 | the relative factor −3 belongs to the physical ν_R (τ = −4; −16 in Ch. 5), not to the high-energy states | Accepted (§2.3, §4.1); checked at CL p. 345 |
| S2 | placement elimination inconsistent; App. F.3 removes mixing only; per-sector traces would kill the escape too | Accepted. Each placement now names the rule doing the work. The escape survives only with an overall trace condition; "met, robustly" replaced (§3(b), closing criterion, §6) |
| S3 | "contradicts directly" overstates; FKT p. 339 puts the Einstein equations beyond the standard error terms; FF's κ ~ ε² is such a term | Accepted. "In tension", with FKT p. 339 and FF App. A (read for this revision); both 2026 derivations rest on a preferred time direction (§3(c), §4.4 R1) |
| S4 | K4 "absent" contradicts SPEC K4 (16 Oct); K1 (16 Oct) not screened | Accepted. K4 row per SPEC; new K1 (16 Oct) row: CFS's derived gravity is unimodular-type, so the sign may have to be declared; Diff against TDiff open (§4.2) |
| S5 | the 16 Oct strict-K2 decision is not in the record | Accepted. §1 cites the brief and SPEC §0's provisional status; §9 item 7 added |
| S6 | "no numbers" alone gives MODEL-BUILDING/OPEN-GENERIC; CLOSED rests on K2, exact parity and S4 | Accepted. §0 and §5 restated in that order; grade "CLOSED (tested) for every vacuum analysed; residue MODEL-BUILDING, at most OPEN-GENERIC" |
| S7 | "excluded by data" applies to physical, not naked, values; CL assumes more naked degeneracy itself | Accepted (§3(b), §4.4 R3); the real cost named: nothing puts SU(4) breaking at m_R |
| S8 | the 10¹³ GeV "no carrier" claim overreaches; boson masses are not computed in Chs. 4–5 | Accepted. J2 now rests on no Higgs dynamics, mirror symmetry and removal by asymmetries; "no text exhibits such a scale" (CL p. 342 quoted) |
| S9 | §9 incomplete | Accepted: BP §0 item 3, §3.2 item 8, the §2.6 reason clause, GBM §0 item 2, GBM's CLOSED-NEW, the revised literature remark, and the K2 decision added |
| m1–m2 | pages (Remark 4.4.9 is p. 308; "computable" is p. 52) and attributions ("treated as free" is FK/CL; "equals three" is FKT; FFPS says "arrive at three generations") | Accepted |
| m3 | the branch list is incomplete: k = l subspaces carry maximal algebras, (U(4)×U(4))_V × U(1)_A among them | Accepted, and computed: (4,4) and Pauli (2,2) are Lie-maximal; Cl(5) (1,1) lies in Cl(7). All fail (i) and are mirror-symmetric |
| m4 | twisted algebras can be chiral (FG Ex. 4.12); "makes this unlikely" unsupported | Accepted; superseded by M1's argument: no algebra satisfying (i) is twisted (§3(b), §6 item 1) |
| m5 | the extra U(1)_V is free, massless, coupled to fermion number, and possibly anomalous | Accepted (§3(b)) |
| m6, m11 | FG (3.1) wording; the "only if" in FG Lemma 3.3 is CL's | Accepted (§2.4) |
| m7, m8 | §0 against "reconstruction"; the Ch. 5 vacuum differs in two ways | Accepted |
| m9, m10 | sector separation also rests on generation-independent potentials; cite CL Remark 4.2.2(3) | Accepted (§3(b), §3(c)) |
| m12, m13 | FKr §7(c): effects "remain to be analyzed"; the flip metric is a majorant structure; cite FKr p. 4 for T; harmonise κ notation | Accepted (§2.4, §4.3 J4, §4.4 R1) |
| m14 | side observation longer than one paragraph | Accepted: two short paragraphs, the N = 4 contact stated as "no inference" |
| m15 | name the H3 sub-door | Accepted: non-local rules (§4.4) |

## Sources

Opened and read for this note (arXiv versions downloaded 16 Oct 2026 to the session scratchpad; text by pdftotext):
- Finster, *The Continuum Limit of Causal Fermion Systems*, arXiv:1605.04742v3 (11 Oct 2018 revision; equation
  numbers as Springer FTP 186, 2016). Chs. 1 (§1.1, §1.5.2), 3, 4, 5, App. F.
- Finster, Kindermann, Treude, *Causal Fermion Systems: An Introduction to Fundamental Structures, Methods and
  Applications*, arXiv:2411.06450. §21.1–§21.3 (pp. 335–344), §5.6–§5.9.
- Finster, Kleiner, *Causal Fermion Systems as a Candidate for a Unified Physical Theory*, arXiv:1502.03587 (full,
  through L2).
- Finster, Gresnigt, Isidro, Marciano, Paganini, Singh, *Causal Fermion Systems and Octonions*, arXiv:2403.00360 (main
  text and App. A, through L2; pp. 13, 22 and 30–31 by me).
- Finster, Gresnigt, *Constraints for Physical Gauge Groups Coming from the Causal Action Principle*,
  arXiv:2609.24888v1 (21 Sep 2026).
- Finster, Fischer, *The Continuum Limit Analysis of Causal Fermion Systems for Curved Spacetimes*, arXiv:2605.30199v1
  (28 May 2026).
- Finster, Krpoun, *A Geometric Derivation of the Einstein Equations from the Causal Action Principle*,
  arXiv:2607.13871v1 (15 Jul 2026).
- Farnsworth, Finster, Paganini, Singh, *Causal Fermion Systems, Non-Commutative Geometry and Generalized Trace
  Dynamics*, arXiv:2603.05018v2 (10 Mar 2026). §1, §3.7.

Found through Finster's arXiv author listing (arxiv.org/a/finster_f_1, read 16 Oct 2026). Titles on it that were not
opened are not cited.

Working files (`working/`):
- `L1_ch3_ch4.txt` and `L2_ch5_overview.txt`: the literature-agent reports, plain text;
- `referee.txt`: §10;
- `side_lagrangian_dewitt.py` with `side_lagrangian_dewitt_output.txt`, and `fg_n8_branches.py` with
  `fg_n8_branches_output.txt`: both ALL PASS, Codex CPython 3.12.14 with numpy, run with `-I`.
