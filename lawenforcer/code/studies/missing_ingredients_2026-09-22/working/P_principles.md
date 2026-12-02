# P: principles lens. Can D5 be derived from a physical requirement? (BRIEF4, 2026-09-23)

**Status: COMPLETE.** All scripts were run. Each output sits next to its script as `*_output.txt`.

- Scripts: `scratchpad\missing\stage4\` (`p_common.py`, `s1`-`s7`, `s8_onebody`, `s9_superselection_ew`, `s9b_survival`,
  `s9c_protection`, `s9d_protection_full`, `s10_generic_criticality`, `s10b_gauge_dressing`).
- Machinery: copied from `stage3\referee\r4_order_one.py` (the CCvS PS finite triple) and `stage3\o1_orbits.py` (the PS
  generators on C^8 = C^4 (x) C^2_R).
- Interpreter: Codex Python 3.12 with `SR\scripts\_deps`.
- Nothing was written to the repository.

**Labels:**

| label | meaning |
|---|---|
| [E] | established in the corpus, or in a reference actually seen via WebSearch/WebFetch |
| [C] | computed here |
| [I] | inference |
| [S] | speculation |

**Verdicts:**

| verdict | meaning |
|---|---|
| DERIVES | forces D5 from a premise that is not itself equivalent to the observed SM vacuum |
| EQUIVALENT | a restatement of D5 |
| CIRCULAR | presupposes an unbroken U(1)_em or SU(3) |
| INSUFFICIENT | needs extra input |
| DEAD | works only in the excluded identified reading |

**Arenas:**

| arena | definition | notes |
|---|---|---|
| line | H = z z^T, z in (4,1,2) = C^4 (x) C^2_R, Z its 4x2 matrix | the KO-6 paper's arena. It is *assumed* there by hyp:activation-global (`spectral_algebra_paper\y14_cartan_spin_finite_algebra.tex` l.1150-1155: "the rank-one block D_{z,m}") |
| linear | H in Sym^2(C^8) = (10,1,3) + (6,1,1) | |
| cone | H(X)_(Ia,Jb) = X_(Ja) X_(Ib) | |

## 0. Reproduction first [C, s1]

- **KO-6 equalizer.** On the line arena, dim E_Z is:
  - 24 for all three product lines tested (nu_R, d_R-type, random c x r);
  - 13 for all three Schmidt-rank-two lines (generic, equal, random).

  This is exactly thm:variational (y14 l.1205-1225) and the referee's commutant of 24 at the nu_R vacuum.
- **Lie stabilisers in PS:** 12 for a product, 7 for a generic Schmidt-two line, 9 for the maximally entangled line.
- **Caveat.** The "order-one defect" printed in s1 is trivially zero, because [D_Maj, a] = 0 on E_Z. The non-trivial order-one test, with a nonzero compatible bidoublet, is s5.

---

## 1. Headline

1. **D5 is not an independent axiom once the paper's own rank-one hypothesis is made radiatively stable** [C, s10, s10b, s9b-d; high].
   - The KO-6 paper assumes a rank-one Majorana block (hyp:activation-global) and then imposes D5 separately. The rank-one block means exactly one heavy Weyl state per family.
   - Technical naturalness picks out the D5 line uniquely among all lines, by three equivalent tests.
   - **(a) One-loop gauge dressing.** The dressing C(M) = Sum_a T_a M T_a^T is diagonal on (10,1,3) and (6,1,1) with different eigenvalues:
     - su(4): +3/8 vs -5/8;
     - su(2)_R: +1/4 vs -3/4.

     So a line stays rank one if and only if its (6,1,1) part vanishes, which is the D5 condition. Entangled lines go to rank 4 at one loop.
   - **(b) Genericity.** The D5 line is critical for every PS-invariant potential on Sym^2(C^8). Every entangled line is non-critical for generic PS-invariant (U(8)-breaking) potentials. Its descent direction raises the rank to 4 (s10: |g_perp|/|grad V| between 0.01 and 0.8 at entangled lines, exactly 0 at D5).
   - **(c) Protection counting.**

     | vacuum | right-handed states protected by the unbroken symmetry (of 8) |
     |---|---|
     | D5 line | 7 |
     | every entangled line | 0 (gauge symmetry alone); 4 (adding the accidental fermion number) |

   - So "one heavy state per family, stable under renormalisation" DERIVES D5. It is the natural completion of the rank-one activation, not a new principle.
2. **What stays underived is the rank-one activation itself (single-state Majorana mass)** [I + E, high].
   - On the linear arena, rank one versus spread is the sign of the Schur/Li single-trace term, i.e. the wall. On the cone, rank-one H is D5 itself.
   - The lock theorem (P4_referee R1-12) says fermion-induced dynamics prefers the opposite.
   - So after this stage the vacuum datum is one sign, not "one sign plus a maximality axiom".
3. **P1, charge superselection (Strocchi-Wightman 1974; Swieca 1976): INSUFFICIENT; CIRCULAR if sharpened** [C, s2, s9].
   - Every line leaves a massless gauge field.
   - With a generic bidoublet the picture is:

     | line | what survives with a generic bidoublet |
     |---|---|
     | entangled | a massless colour-type u(1) or su(2) |
     | D5 | only SU(3); its u(1) needs an aligned bidoublet |

   - So "some massless U(1)" does not favour D5 at all.
   - Only "a colour-blind, T3-carrying massless u(1)" does. That presupposes the photon's embedding type, so it is CIRCULAR.
4. **P2, Fock/Bogoliubov: blind in second quantisation; EQUIVALENT in first quantisation** [C, s3].
   - The BdG vacuum of the Majorana-coupled fields is quasi-free and pure for every H. On the line arena every Fock quantity is identical, by U(8) covariance: log-fidelity, the Shale-Stinespring HS norm and the ODLRO norm (-90.30 / 76.36 / 55.32 for all lines).
   - "The line is a Fock vacuum (pure spinor) of the fibre Clifford algebra Cl(V)" is D5 exactly: dim L_z = 5 versus 1, the Cl(6) marginal is pure, and the internal state is Gaussian (Dubois-Violette hep-th/9210108: pure spinors are the Fock vacua, "pure free states").
   - No physical requirement forces internal quasi-freeness, except a one-body internal Hamiltonian (item 6).
5. **P3, coherent states / classical order parameter: EQUIVALENT (coherence), INSUFFICIENT (classicality)** [C, s4, s8].
   - The product maximises |mu|^2: 5/8 versus 1/8 when maximally entangled, and Delta C is 2.0 versus 2.5.
   - But the collective order parameter of N condensed pairs is classical for every z: relative fluctuation ~ sqrt(Delta C / N)/|mu| -> 0.
   - Large-N/Yaffe classicality selects U(8) coherence, which is automatic, not PS coherence. Yang's ODLRO holds for every nonzero H.
6. **One-body alignment lemma [C, s8].** Extremal eigenvectors of any one-body internal Hamiltonian A (x) 1 + 1 (x) B are product lines.
   - Entangled extremal states need B = 0 together with a degenerate top of A. Excited levels can be entangled, e.g. Q_J = +1/2.
   - The pair-channel top mode is z0 z0^T in 100 of 100 random cases, both a line and a product.
   - The derivation dies for want of a source:
     - the PS commutant on C^8 is C 1 (Schur);
     - gauge-charge chemical potentials are fixed by neutrality;
     - Wilson lines need topology;
     - the only geometric one-body operator is the vertical Lorentz rotation of the identified reading (framed observer), which is DEAD.
   - Holding the product against a lock-sign shape term kappa ~ -1e-3..-1e-2 needs a splitting of 0.1-1% of v^2. A physical asymmetry is of order 1e-9 T.
7. **P4, NCG axioms: INSUFFICIENT (axioms), EQUIVALENT (maximality)** [C, s5].
   - Order one (with a compatible bidoublet) holds for the vacuum's own algebra on every line.
   - CCM's two-class Poincare duality holds at rank one and at rank two.
   - Orientability fails for all nonzero-Majorana equalizers.
   - CCvS 1304.8050 state that "It is thus essential to understand the physical significance of such a requirement" (order one).
8. **P5, Michel: maximal isotropy anti-selects; isolation alone is non-unique; isolation plus the line gives D5** [C, s6, s10; E: Burzlaff-Murphy-O'Raifeartaigh PLB 154 (1985) 159].
   - The largest Lie stabiliser on the linear arena is the colour-breaking real sextet (16).
   - Several maximal little groups of dimension 12 exist, including the charge-breaking nu_R e_R orbit.
   - Four isolated orbit types are critical for all potentials.
   - The Michel-Radicati conjecture is false in general.
   - Among rank-one vacua, D5 is the unique isolated orbit (the same content as item 1).
   - Thermal cubic terms favour the product transiently (Sum m^3: 6.78 vs 4.35). Gauge CW prefers entangled (Sum m^4: 8.25 vs 3.75). Both are sign data.
9. **P6, complex structure (Ashtekar-Magnon 1975): blind; EQUIVALENT; DEAD** [C, s7].
   - J_D = i sign(D_F) exists for every vacuum once a bidoublet is on.
   - At the Majorana stage every one-particle structure is U(8)-covariant, so it is blind to D5.
   - "The condensate defines a complex structure on V" is D5 restated.
   - Only the identified reading supplies J geometrically (DEAD).
10. **Verdict (P7)** [I, high].
    - The only principle found that forces D5 without presupposing the SM vacuum is technical naturalness (radiative stability / genericity) applied to the paper's own rank-one activation.
    - The least-input statement of the whole Majorana vacuum datum: **"each family has exactly one superheavy Weyl state, and this is stable under renormalisation"**. Its SM-free kinematic equivalent is "the heavy state is a pure spinor (Fock vacuum) of Cl(V)".
    - The one underived bit is the rank-one (single-state) activation. It is the wall sign and is disfavoured by fermion-induced dynamics.

---

## 2. Findings

### F1. Naturalness: D5 is the radiatively stable form of the rank-one activation [C + I; DERIVES, conditional; high]

**Statement.** On the line arena (hyp:activation-global: a rank-one Majorana block D_{z,m}), the following are equivalent:
- (i) D5 (Z has rank one; equalizer 24);
- (ii) the Majorana matrix stays rank one under the one-loop PS gauge dressing;
- (iii) zz^T is a critical point of every PS-invariant potential on the linear arena Sym^2(C^8) (Michel-isolated);
- (iv) the unbroken group forbids Majorana masses for the other 7 right-handed states.

Every entangled line fails (ii)-(iv).

**Evidence.**
- **s10b (gauge dressing).** C(M) = Sum_a T_a M T_a^T is PS-equivariant (residual about 1e-15) and diagonal on the two components:

  | generators | on (10,1,3) | on (6,1,1) |
  |---|---|---|
  | su(4) | +0.375 | -0.625 |
  | su(2)_R | +0.250 | -0.750 |
  | total | +5/8 | -11/8 |

  These are the Casimir values (C2(Sym^2) - 2 C2(fund))/2 and (C2(Lambda^2) - 2 C2(fund))/2.
  - The (10,1,3) and (6,1,1) components therefore renormalise differently, with a difference of 2 in units of g^2/16pi^2 per log.
  - Singular values of M + 0.01 C(M):

    | line | singular values | rank |
    |---|---|---|
    | D5 | [1.0063] | 1 |
    | t = 0.1 | [1.006, 9.9e-4, 9.9e-4, 2.0e-4] | 4 |
    | maximally entangled | [1.001, 5e-3, 5e-3, 5e-3] | 4 |

  - The (6,1,1) part of a line is the Cartan vector bilinear. It is also the 2x2 minors of Z (stage-3 o4, E3). So the obstruction to purity is exactly the component that renormalises differently.
- **s10 (genericity).** Nine PS-invariant functions (I1-I9: the decuplet and sextet norms, the U(8) single and double traces, the su(4) and su(2)_R moment-map squares, and projected quartics) are invariant to 5e-16. For six random potentials:

  | line | ratio of tangential to total gradient | rank after descent |
  |---|---|---|
  | D5 | 0 in all six | 1 |
  | Schmidt t = 0.15 | 0.04-0.28 | 4 |
  | Schmidt t = 0.4 | 0.10-0.81 | 4 |
  | maximally entangled | 0.01-0.57 | 4 |

  - With U(8)-invariant terms only, every line is critical (ratio about 1e-11), because U(8) is transitive on lines.
  - So it is the U(8)-breaking PS terms (gauge loops, the sextet-decuplet split) that destabilise entangled lines.
  - With the sextet-decuplet split alone, 85% of the descent at t = 0.4 leaves the line arena.
- **s9b/s9c/s9d (protection).** At phi = 0:

  | vacuum | invariant Majorana directions (complex dim) | protected right-handed states (gauge only) | protected with the accidental U(1)_F | protected left-handed |
  |---|---|---|---|---|
  | D5 | 1 | 7 (q x 6, e_R) | 7 | 8 of 8 |
  | entangled lines | 3-5 | 0 | 4 (q2, q3 only) | 0 (two invariant (6,1,1) diquark directions) |

  Linear-arena competitors protect at most 6 (the nu_R e_R-type and P2 x null vacua). So D5 uniquely maximises protection, and among lines it is the only vacuum with any gauge protection.

**Why it matters.**
- The KO-6 paper lists D5 as independent of hyp:activation-global (y14 l.83-84, l.1221-1222).
- Under technical naturalness it is not independent. The missing datum shrinks from "rank one AND maximality" to "rank one". On the linear arena, rank one is the Li/Schur sign; on the cone it is D5 itself.
- So D5 is either implied by naturalness plus the rank-one hypothesis, or identical to the wall sign. It is never a separate input.

**Limits (adversarial).**
- (1) The premise "exactly one heavy Weyl state per family" is not derived. It is the wall datum, disfavoured by the lock theorem.
- (2) The premise must be exact. In a nearly U(8)-symmetric regime, degenerate perturbation theory restricts the U(8)-breaking potential to the line manifold at first order. There the maximally entangled line is also a first-order candidate (critical along the Schmidt family). It is displaced to rank 4 only at order delta. So the choice between D5 and maximally-entangled-plus-small-rank-4 is again the sign of the first-order shape function (the sextet-decuplet split sign).
- (3) Naturalness is a principle, not a theorem. Here it concerns fermion masses protected by gauge symmetry, the uncontroversial kind.
- (4) Observational support [I, order of magnitude]: the one-loop masses induced for the partner states are ~ (g^2 ln(Lambda/m_R)/16pi^2) t m_R ~ 0.014 t m_R (g^2 = 0.31, ln = 7). Lightness of e_R/u_R then needs |t| < ~1e-14. The observed vacuum is D5 to about 14 digits, and naturalness makes that exact.

**Cheap confirmation.**
- Repeat s10 with the actual spectral U(8)-breaking terms (the P2_qft gauge-loop potential on the linear field) instead of random coefficients.
- Check novelty: that a rank-one Majorana matrix is radiatively stable iff it is the square of a pure spinor. This is elementary representation theory. I did not find it in CCM/CCvS (UNVERIFIED against the wider literature).

### F2. P1: charge superselection [C + E; INSUFFICIENT; CIRCULAR when sharpened; high]

**References** [E]:
- Strocchi & Wightman, J. Math. Phys. 15 (1974) 2198, doi:10.1063/1.1666601. The superselection of charge follows from the local Gauss law.
- Swieca, Phys. Rev. D 13 (1976) 312. Charge sectors exist iff the abelian gauge field is massless (d > 2); otherwise the charge is screened.

**Computation** [C, s2, s9]:
- At the Majorana stage, every line leaves SU(2)_L plus more (unbroken dims 12 / 7 / 9).
- s9 (two phi conventions, identical results): unbroken dimension and centre dimension (a centre of dimension 1 means a massless u(1)).

  | vacuum | aligned bidoublet diag(1, 0.4) | generic bidoublet |
  |---|---|---|
  | D5 | 9, centre 1 (SU(3) x U(1)_em) | 8, centre 0 (charge-breaking) |
  | Schmidt-two generic | 4, centre 1 | 3 (su(2)_{q2q3}) |
  | maximally entangled | 4, centre 1 | 4, centre 1 |

- A colour-blind, T3-carrying massless u(1) exists only for D5 with an aligned bidoublet (defect 0 versus 0.35 or 10).
- The CCM C_F test "for some embedding" (s2(d)) gives a residual of 2.4e-15 for D5 against 0.88 / 1.41 for the entangled lines.

**Reading.**
- Superselection needs only some massless gauge field. Every line provides one, and entangled lines even keep a massless u(1) against a misaligned bidoublet.
- The requirement becomes selective only once the massless U(1) is required to be colour-blind with T3 and B-L content, i.e. of the photon's type (CCM Remark 2.19: "to ensure that the photon will remain massless", `stage3\referee\lit\ccm_0610241.txt` l.569). That is CIRCULAR.
- It also needs the bidoublet alignment, which is a second datum (M1b).

### F3. P2: Fock / quasi-free vacuum [C + E; blind (second quantisation), EQUIVALENT (first quantisation); high]

- **(a) Second quantisation** [C, s3 A]. The BdG vacuum Omega_H of the Majorana-coupled Weyl fields is pure and quasi-free for every H. It is U(8)-covariant, so every quantity depends only on the singular values of H.
  - All lines have Takagi rank one, and all three lines give identical values:

    | vacuum | log-fidelity | Shale-Stinespring HS^2 | ODLRO |F|^2 | zero modes |
    |---|---|---|---|---|
    | every line | -90.30 | 76.36 | 55.32 | 7 |
    | rank 4 | -203.6 | 175.3 | 132.5 | 4 |
    | rank 8 | -298.2 | 258.1 | 197.3 | 0 |

  - So "Fock", "unitarily implementable" (Shale & Stinespring, J. Math. Mech. 14 (1965) 315 [E]) and "pure vacuum" are blind to D5. Off the line arena they rank vacua by concentration (fidelity/HS favour rank one; ODLRO and the absence of zero modes favour spread). That is the wall again.
- **(b) First quantisation** [C, s3 B; E]. The line as a state of the fibre Clifford algebra Cl(10), i.e. of the five internal fermionic modes:

  | line | dim L_z | Cl(6)-marginal purity |
  |---|---|---|
  | product | 5 | 1 |
  | random entangled | 1 | 0.64 |
  | maximally entangled | 1 | 0.50 |

  - Pure spinor = Fock vacuum = pure quasi-free (Gaussian) state: Dubois-Violette, arXiv:hep-th/9210108 [E, abstract seen].
  - Pure fermionic Gaussian states are Perelomov coherent states of Spin(2d): Oszmaniec thesis arXiv:1412.4657 [E, search-snippet level only].
  - D5 is therefore "the heavy state is Gaussian in the internal modes", i.e. no colour-weak Clifford entanglement.
- **(c) When a state must be Gaussian** [C, s3 C]. Ground states of quadratic internal Hamiltonians are Gaussian:
  - a spin(10) element on the 16 gave a pure ground state in 300/300 cases;
  - so(6)+so(4) gave a product in 300/300;
  - generic two-body gave Schmidt rank two in 300/300.

  A PS-invariant internal Hamiltonian is a multiple of 1 (Schur; s8 C: commutant dim 1), so it selects nothing.
- **Verdict.** The Fock requirement at the physical (second-quantised) level is blind. At the internal (Cl(V)) level it is D5 restated. The only physical route to internal Gaussianity is F5's one-body alignment, which has no source.

### F4. P3: coherent states, classical order parameter, ODLRO [C + E; EQUIVALENT / INSUFFICIENT; high]

**References** [E]:
- Perelomov, CMP 26 (1972) 222;
- Yaffe, RMP 54 (1982) 407 (large-N classical limits via generalised coherent states);
- Yang, RMP 34 (1962) 694 (ODLRO).

**Computation** [C, s4] along the Schmidt family:

| quantity | product | maximally entangled |
|---|---|---|
| |mu|^2 | 0.625 (maximal) | 0.125 (random range [0.125, 0.613]) |
| Delta C = C2 - |mu|^2 | 2.0 | 2.5 (C2 = 2.625 reproduced) |
| Casimir/Peskin-Preskill E_Cas | 6.5 | 5.5 (the stage-2 13/2 vs 11/2 reproduced) |
| massive vectors | 9 | 12 (14 at generic t) |
| Sum m^2 | 6.50 | 5.50 |
| Sum m^3 | 6.78 | 4.35 |
| Sum m^4 | 8.25 | 3.75 |

**Reading.**
- (i) Coherence (maximal moment map, minimal invariant uncertainty) is D5 restated. Used energetically it is the Schur function of the wall (E3-2 in E_equivalences.md). Its sign is the D-term sign: a positive D-term prefers the D-flat, entangled end.
- (ii) The classical limit does not force coherence under the gauge group. For N pairs in internal state z the collective charges J_a = Sum T_a have <J_a> = N mu_a and variance N Delta C. The relative fluctuation is sqrt(Delta C/N)/|mu|, which goes to 0 for product and entangled alike [C by formula; I].
  - Yaffe's construction needs a coherence group containing the Hamiltonian's one-body algebra. That group is U(8), whose coherent states are all z^(x N).
  - The irrep (4bar, 2) is fixed and small, so the internal orientation has no hbar_eff -> 0 limit [I].
- (iii) Yang's ODLRO (one macroscopic pair eigenvalue, eigenfunction = the pair amplitude) holds for every nonzero H, so it is blind.

### F5. One-body alignment lemma and the missing source [C + I; derives D5 only with an external one-body field that the separated reading lacks; high]

**Lemma** [C, s8 A]. For h = A (x) 1 + 1 (x) B on C^4 (x) C^2:
- the extremal eigenspaces are tensor products of extremal eigenspaces;
- an entangled extremal vector therefore requires B = 0 and a degenerate top of A.

| test | top eigenspace dim | max s2/s1 |
|---|---|---|
| 200 random h | - | below 1e-15 |
| B = 0, degenerate top of A | 4 | 0.944 |
| B = 0.3 s3 | 2 | 0 |
| B = 1e-3 s1 | 2 | 0 |
| a middle-level degeneracy | - | 1.0 |

Q_J (the framed-observer charge): top +5/2 (dim 1, pure), bottom -3/2 (dim 3, all products), middle +1/2 (dim 4, contains entangled lines).

**Pair channel** [C, s8 B]. The induced splitting h H + H h^T on Sym^2(C^8) has top mode z0 z0^T in 100/100 cases. A one-body splitting thus selects both a line and a product (both halves of the D5 datum).

**No source.**
- [C, s8 C] The PS commutant on C^8 has complex dimension 1, so PS-invariant one-body terms are multiples of 1.
- [I] Chemical potentials for gauge charges are fixed by Gauss-law neutrality. The accidental fermion number acts as 1 and cannot split.
- [I] A Wilson line/holonomy needs compact topology (this is the Hosotani rebuild, outside the construction).
- [E] The fibre couples to the finite space through Lorentz holonomy only (stage H, E7).
- [C, s7 C; E] The only geometric one-body operator is the vertical Lorentz rotation. That exists only if PS acts on V (the identified reading), where the extremal state of the rotation about u (spin 3/2 (x) 1/2, m = 2) is the pure product. This is the framed-observer derivation, and it is DEAD (charged graviton; GW170817, per BRIEF2 item 5).

**Onset selection is transient** [C, s8 D; I].
- With a lock-sign shape term kappa v^4 sin^2(2t)/4 (kappa < 0), the product is a local maximum along the Schmidt direction; these are the six tachyonic directions of R3.
- Holding the product requires delta Delta_h > |kappa| v^2. That is 0.1-1% of v^2 for kappa = -1e-3..-1e-2.
- For a bosonic chemical potential this means mu ~ 0.03-0.1 m_R, against physical asymmetries of 1e-9 T. It fails by about 7-8 orders.

### F6. P4: the vacuum as a genuine spectral triple [C + E; INSUFFICIENT (axioms), EQUIVALENT (maximality); high]

[C, s5] For each line, E_Z is the unique largest first-order algebra (y14 lem:arrow-equalizer).

| test | D5 (E_Z = A_SM) | Schmidt-two |
|---|---|---|
| order-one-compatible colour-diagonal bidoublet space (real dim) | 16 | 24 |
| order-one defect with it | about 1e-15 | about 1e-15 |
| CCM two-class Poincare duality (column rank 3) | holds | holds |
| orientability residual | 0.354 | 0.50 |

- Orientability fails for every nonzero-Majorana equalizer. It holds for A_PS with D = 0.
- Single-class KO-6 intersection forms are antisymmetric and degenerate in all cases.

**Physical content of order one** [E]:
- Without it, inner fluctuations acquire a quadratic piece (CCvS 1304.8050 abstract; 1304.7583).
- With the order-one initial D, the extra Higgs fields are composite (CCvS 1304.8050 section III, text in `stage4\lit\ccvs_1304.8050.txt` l.290-300).
- CCvS: "It is thus essential to understand the physical significance of such a requirement" (l.30-31).

**Reading.**
- Linearity of fluctuations, Higgs-as-connection and composite-Higgs structure hold relative to E_Z for EVERY line. They differ only in the size of the algebra.
- "Order one restored in the vacuum" is automatic. "The restored algebra is maximal" is D5 (CCM Prop. 2.11, l.380-382: a unique subalgebra of maximal dimension admitting off-diagonal D).
- Reconstruction-type axioms do not discriminate: orientability fails for both.

### F7. P5: Michel theory and maximal isotropy [C + E; mixed; med-high]

**References** [E]:
- Michel's critical-orbit theorem: orbits isolated in their stratum are critical for every invariant function (Michel 1971, CR Acad. Sci.; as stated in Michel-Zhilinskii, Phys. Rep. 341 (2001) and Gaeta-Morando, Ann. Phys. 260 (1997) 149).
- Michel-Radicati conjecture (minima have maximal little groups): false in general. Burzlaff, Murphy and O'Raifeartaigh, PLB 154 (1985) 159, give an SU(3) (2,2) counterexample with non-maximal, disconnected stability groups.
- Li, PRD 9 (1974) 1723: symmetry-breaking patterns up to second-rank tensors.

**Computation** [C, s6] on the linear arena:
- The maximum Lie stabiliser is the real (6,1,1) sextet, SO(5) x SU(2)_L x SU(2)_R (16), which breaks colour. Maximal isotropy therefore anti-selects D5.
- Stabiliser 12 is shared by nu_R nu_R (commutant 24) and lep x 1_2 (the nu_R e_R-type charge-breaking orbit, commutant 23). So "maximal little group" is non-unique.
- Isolated orbits: nu_R nu_R, lep x real 1_2, P2 x null, P3q x null. Michel criticality alone is non-unique.
- [C, s10] Among rank-one H, only D5 is isolated, and entangled lines are non-critical for generic potentials (F1). Michel plus the line gives D5.

**Thermal / radiative** [C, s4; I]:
- Near T_c the -E T Sum m^3 term favours the product (6.78 vs 4.35).
- At T = 0 the gauge CW term (Sum m^4: 8.25 vs 3.75, with the sign set by the renormalisation point) and the lock-theorem sign favour the entangled end.
- The Schmidt-direction curvature at the product is 2 kappa v^4, so the T = 0 fate is again the sign of kappa.
- No theorem was found that radiative or thermal effects drive vacua to maximal little groups. The Peskin vacuum-alignment paper exists (NPB 175 (1980) 197 [E, bibliographic]), but its content ("gauge interactions do not break gauge symmetry") is UNVERIFIED here.
- In this system, fewer broken generators (9) goes with a larger Sum m^2 (6.5 vs 5.5), so any Sum_broken m^2-type alignment energy prefers the entangled end, consistent with the lock theorem.

### F8. P6: the complex structure and the framed observer [C + E; blind / EQUIVALENT / DEAD; high]

**Reference** [E]: Ashtekar & Magnon, Proc. R. Soc. A 346 (1975) 375. The vacuum is a choice of complex structure on the real solution space.

**Computation** [C, s7]:
- (A) J_D = i sign(D_F) needs ker D_F = 0.

  | vacuum | Majorana only (kernel dim) | with a generic bidoublet |
  |---|---|---|
  | lines | 30 | 0 |
  | cone max-spread | 24 | 0 |
  | 1_8 | 16 | 0 |

  So a positive-frequency structure exists for every vacuum. At the Majorana stage the massive-mode structure is U(8)-covariant (as in F3a), so it is blind. J_D commutes with the commutant for every vacuum.
- (B) The framed-observer charge Q_J: only its extremal levels are pure (F5).
- (C) Identified reading: no Majorana line is rotation-invariant (3/2 (x) 1/2 = 2 + 1). The rotation-invariant Majorana matrices are spread (rank 8).

**Reading.**
- "The condensate defines a G-compatible complex structure on V (a Kahler polarisation of the internal fibre)" is D5, via Cartan: dim L = 5 iff z determines J. It is kinematic and not required by any QFT structure on H_F or on the solution space.
- The only geometric supplier of J is the framed observer in the identified reading (DEAD).
- In the separated reading, J on V is a gauge-orbit label.

### F9. Survival hypothesis / light chiral spectrum [C + I; EQUIVALENT to an observation, and the naturalness form of F1; med]

- "The unbroken group protects the light right-handed spectrum" gives 7 protected states for D5 against 0 (or 4) for entangled lines, and at most 6 for linear-arena competitors (s9d).
- As an observational statement ("u_R, d_R, e_R are light") this does not presuppose U(1)_em or SU(3), but it is still an observation about the SM vacuum.
- Combined with technical naturalness it becomes F1.

---

## 3. P7: ranking and verdict

**Ranking** (from the most to the least input-economical route to D5):

| rank | principle | verdict | residual input |
|---|---|---|---|
| 1 | Technical naturalness / genericity / radiative stability of the rank-one activation (F1, F7-iii) | DERIVES D5, given one heavy Weyl state per family | the rank-one activation (= the wall sign on the linear arena; = D5 itself on the cone) |
| 2 | Pure spinor / Fock vacuum / Gaussian internal state / compatible complex structure on V (F3b, F8) | EQUIVALENT (SM-free kinematic restatement) | a reason for internal quasi-freeness; only a one-body internal field gives one (F5), and none exists in the separated reading |
| 3 | NCG maximal first-order algebra (CCM Prop. 2.11) (F6) | EQUIVALENT (axiom; CCvS say its physical meaning is open) | the axiom |
| 4 | Coherent state / maximal moment map / minimal uncertainty (F4) | EQUIVALENT; its energetic use is the wall | the sign |
| 5 | Survival / light chiral spectrum (F9) | EQUIVALENT to an observation (not the U(1)_em/SU(3) kind) | observation |
| 6 | Unbroken colour / massless photon / C_F (F2; E_equivalences E1, E2) | CIRCULAR | the photon's embedding type, plus the bidoublet alignment |
| 7 | Charge superselection with "some" massless U(1) (F2) | INSUFFICIENT (does not favour D5) | everything |
| 8 | Michel isolation alone; maximal little group (F7) | INSUFFICIENT; maximal isotropy anti-selects | a sign or a uniqueness datum |
| 9 | Thermal / onset / one-body alignment by chemical potentials or Wilson lines (F5, F7) | INSUFFICIENT (transient or no source); DEAD via the framed observer | an O(1%) explicit splitting |
| 10 | Positive-frequency complex structure on H_F (F8) | blind | - |

**Plain answer to "is there no way to derive D5 as a physical requirement?"**
- **Partly yes.** D5 is not an independent principle once the paper's own rank-one Majorana activation is required to be technically natural (stable under renormalisation, or equivalently generic).
  - The D5 line is the only rank-one Majorana vacuum that survives one-loop gauge dressing as rank one.
  - It is the only one that is stationary for every PS-invariant potential.
  - It is the only one whose unbroken symmetry protects any other fermion.
  - None of this presupposes U(1)_em or SU(3).
- **No, for the remaining bit.** That rank-one activation ("one superheavy Weyl state per family") is not derived by any principle tested.
  - On the linear arena it is the Schur/Li wall sign. On the cone it coincides with D5.
  - Fermion-induced (spectral) dynamics prefers its opposite (lock theorem).
- **Least-input formulation:** "each family has exactly one superheavy Weyl state, stable under renormalisation". Its kinematic equivalent is "the heavy state is a pure spinor (Fock vacuum) of the fibre Clifford algebra".

---

## 4. Asked but not done

- **Peskin/Preskill content** (vacuum alignment by gauge interactions): only the bibliographic record was verified; the claimed theorem content is UNVERIFIED.
- **Strocchi-Wightman / Swieca:** abstracts only (via the search results), not full texts.
- **Michel 1971:** the CR note itself was not read; the theorem statement comes from secondary sources (Michel-Zhilinskii Phys. Rep. 341; the Gaeta-Morando abstract).
- **F1 on the spectral model's own terms:** it uses random PS-invariant potentials and the one-loop gauge Casimir. The corpus spectral gauge-loop potential on the linear field (P2_qft) was not re-run with s10's criticality test. It should be, cheaply.
- **Three families:** only the one-family finite space was tested. Family mixing of the Majorana line (per-family D5 with different c, r per family) was not tested.
- **CFL analogy:** "BCS energetics prefers maximal inter-species pairing" is the physical picture of the wall. Alford-Rajagopal-Wilczek, NPB 537 (1999) 443, hep-ph/9804403 exists [E], but its energetic claim is UNVERIFIED here.
