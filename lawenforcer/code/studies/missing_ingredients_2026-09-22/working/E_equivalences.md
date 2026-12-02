# E: what D5 is equivalent to (BRIEF4, equivalence lens), 2026-09-23

**Status: COMPLETE.** All scripts were run, and each output sits next to its script.

**Scripts** (in `scratchpad\missing\stage4\`, each with `_output.txt`):
- `e_common.py`: the CCvS PS finite triple, copied from `stage3\referee\r4_order_one.py`. Generalised here to a colour-dependent Dirac block Phi in M4(C) (x) M2(C), with the o1 Lie actions.
- `e1_colour.py`
- `e2_photon.py`
- `e3_purity.py`: the Jordan-Wigner construction of `stage3\o4_pure_spinor.py`, extended to the (6,4) real structure and to compact so(10).
- `e4_seed.py`
- `e4b_extra.py`
- `lit\ccvs_1304.8050.txt`: CCvS text, extracted to check one sentence.

Nothing was written to the repository. Interpreter: Codex Python 3.12 with `SR\scripts\_deps`.

**Labels:**

| label | meaning |
|---|---|
| [E] | established in the corpus, or a reference I actually saw |
| [C] | computed here (the script is named) |
| [P] | proved here (a short proof is given; checked numerically where stated) |
| [I] | inference |
| [S] | speculation |

**Verdicts, as BRIEF4 defines them:**

| verdict | meaning |
|---|---|
| DERIVES | P implies D5, and P is not itself equivalent to the observed vacuum |
| EQUIVALENT | a restatement of D5 |
| CIRCULAR | presupposes an unbroken U(1)_em or SU(3) |
| INSUFFICIENT | needs extra input |
| DEAD | derives D5 only in an excluded reading |

**Arenas:**

| arena | definition | notes |
|---|---|---|
| line | H = z z^T, with z in C^8 = (4,1,2) and Z its 4x2 reshaping | the KO-6 paper's arena |
| cone | H(X)_(Ia,Jb) = X_(Ja) X_(Ib) (crossed indices) | the special-seed image |
| linear | H in Sym^2(C^8) = (10,1,3) + (6,1,1) | |
| full seed | H plus the Dirac block Phi | Phi contains (1,2,2) and (15,2,2) |

D5 means "the Majorana vacuum maximises the first-order equalizer / commutant". On the line and the cone this is rank one; on the linear arena it is H = (c x r)(c x r)^T.

**Known numbers reproduced before any new number was trusted** [C, e1, e4]:

| quantity | here | source |
|---|---|---|
| KO-6 equalizer, rank one / Schmidt rank two (unequal and equal Schmidt values) | 24 / 13 / 13 | thm:variational, `spectral_algebra_paper\y14_cartan_spin_finite_algebra.tex` l.1205-1225 |
| r4 commutants: cone rank one / generic / max spread | 24 / 14 / 16 | r4 |
| r4 order-one + C_F solution space | 6 real (colour-universal Dirac) | r4 |
| A_PS fluctuation image of the Dirac block / Majorana block | 24 / 16 | `SR\VACUUM_PRIORITIES_2026-09-21.md` l.73, "Dirac differential rank 24 and Majorana rank 16" |
| prop:pure: dim L_psi for rank one / rank two | 5 / 1 | prop:pure |

---

## 0. Headline

1. **Unbroken colour and D5 are equivalent on the line and the cone, but not on the linear arena** [P + C, high].
   - Line and cone: "some SU(3) subgroup of SU(4) (any embedding) leaves the Majorana vacuum invariant" holds if and only if the vacuum has rank one (D5). Both directions are proved in E1.
   - Linear arena: SU(3) invariance means exactly H = c c^T (x) S, with S in Sym^2(C^2_R). S of rank two (for example nu_R e_R, or nu_R nu_R + e_R e_R) keeps SU(3) x SU(2)_L unbroken, but it breaks hypercharge and charge. Its commutant is 23, not 24.
   - So on the linear arena colour is INSUFFICIENT.
   - SU(2)_L is automatically unbroken on every Majorana arena: it acts trivially on the right-chiral carrier.
2. **"U(1)_em with the observed charges is unbroken" is equivalent to D5 on all three Majorana arenas** [P + C, high].
   - The observed charge Q restricted to (4,1,2) equals Y = T3R + (B-L)/2.
   - Its kernel is one-dimensional on C^8 (only nu_R) and one-dimensional on Sym^2(C^8) (only nu_R nu_R). So "some conjugate of Q annihilates H" holds exactly on the PS orbit of the nu_R nu_R line.
   - The observed spectrum {2/3 x3, -1/3 x3, 0, -1} fixes the generator up to conjugacy (unique Cartan solution).
   - The weakest charge-type statement that still works:
     - on the line and cone, "some unbroken U(1) under which exactly one right-handed state is neutral";
     - on the linear arena, "some unbroken U(1) whose only neutral right-handed Majorana bilinear is the square of one state". This is physically the statement that only nu_R can carry a charge-conserving Majorana mass.
   - "Some U(1) survives" is INSUFFICIENT: rank-two vacua keep u(1)s, each with two or four neutral states.
3. **CCM's photon condition [D, C_F] = 0 alone, without order one, is already equivalent to D5 on the Majorana block** [C, e2]. For some conjugate of C_F, it leaves only nu_R nu_R among all 72 real Majorana unknowns.
   - Order one w.r.t. A_SM alone admits 16 real Majorana directions (r4).
   - So the photon condition, not order one, is what carries D5 on the linear arena.
4. **Purity is the one SM-free restatement** [C + E, high]. On the carrier, the following are all equivalent:

   | characterisation | detail |
   |---|---|
   | pure spinor | dim L = 5; Cartan's vector bilinear = the 6 minors of Z vanish |
   | compatible complex structure | real, G-compatible, commutes with R, and necessarily of type (3,2) (prop:32) |
   | Fock vacuum | extremal eigenline of rho(J), eigenvalue 5i/2, multiplicity 1 |
   | SU(5)-singlet | compact so(10) stabiliser = 24 = su(5), versus 15 at rank two |
   | generalised coherent state | Sum_a <T_a>^2 = 5/8 - 2 delta is maximal |
   | rank one = D5 | |

   - "An eigenline of SOME compatible J" is INSUFFICIENT: the 4-dim eigenvalue-(i/2) space contains rank-two vectors.
   - The coherent-state functional is exactly the Schur function 1 - 2 delta of the wall. Any ENERGETIC use of it is the lock theorem again.
5. **Full seed** [C, e4, e4b].
   - Order one w.r.t. the D5 equalizer A_SM fixes the Dirac colour structure to diag(alpha 1_3, beta), i.e. (1,2,2) + the B-L line of (15,2,2), with no octet and no leptoquark. The weak 2x2 structure stays arbitrary (32 real, 16 Majorana + 16 Dirac).
   - Adding C_F gives exactly CCM's Def. 2.20 classification (10 real: nu_R nu_R, k_u, k_d, k_nu, k_e).
   - The D5 principle extended to the whole D_F (maximal commutant, given nonzero Majorana AND Dirac blocks) gives 20 = C + M3(C). It is attained exactly on CCM's form, up to SU(2)_L. So maximal commutant = order one + C_F, up to gauge.
   - Order one is blind to charge misalignment (defect 0, commutant 19). The commutant and C_F are not.
6. **What D5 (+ order one + C_F) does NOT supply** [C + I]:
   - any Yukawa value or ratio (k_u : k_d : k_nu : k_e; tan-beta-like data; CKM/PMNS);
   - which PS doublet is light;
   - the light mass itself;
   - all scales and N_gen.

   Fluctuations taken w.r.t. the equalizer A_SM contain exactly ONE doublet: Dirac-block rank 4, with Majorana rank 0 versus 24/16 for A_PS. The doublet-splitting problem then disappears by truncation. That is CCM's one-doublet structure: the light doublet is the Yukawa-weighted direction of D_F itself. But its mass still carries CCM's Majorana-Higgs term 8e|1+H|^2, with e = Tr(Y_R^* Y_R Y_nu^* Y_nu) (CCM hep-th/0610241 eq. 3.15-3.16), so its lightness is a tuning.
7. **Answer to "is the identification new?"** [E + I].
   - The mathematics is not new:
     - CCM 2006 Prop. 2.11 (a unique maximal subalgebra admitting off-diagonal D) and Def. 2.20 with Remark 2.19 (C_F = massless photon).
     - CCvS 2013 (JHEP 1311 (2013) 132) say order one is what restricts H_R+H_L+M4(C) to C+H+M3(C), and they state its physical significance must be understood.
     - The Reading-A paper (sec7_spectral.tex l.198-205) and the KO-6 thm:variational already make the identification with the order-one vacuum and with purity.
   - New to the programme, and as far as I have verified not stated in these sources:
     - that after the lock theorem D5 is the whole of the missing Majorana vacuum datum;
     - the exact arena-by-arena equivalences above: colour works on the line/cone but not the linear arena; C_F alone suffices on the Majorana block; maximal commutant on the full seed equals CCM Def. 2.20 up to gauge; the associative (*-algebra) commutant succeeds where Michel's Lie maximal isotropy fails.
   - Novelty against the wider literature is UNVERIFIED beyond the sources named.
8. **Answer to "is there no way to derive D5 as a physical requirement?" through this lens** [I, high].
   - D5 IS a physical requirement in the empirical sense. On every Majorana arena it is exactly "the Majorana mass conserves electric charge (observed charges)", i.e. "only nu_R gets a Majorana mass". On the line and cone it is also exactly "colour is unbroken".
   - None of these DERIVES it: each presupposes U(1)_em or SU(3) (CIRCULAR).
   - The only SM-free equivalent is purity / Fock vacuum / compatible complex structure. It is a kinematic restatement, not a derivation. Its one derivation in the corpus (the framed observer's J) lives in the identified reading, which is excluded (DEAD).
   - So a derivation must come from a principle that forces the condensate to be a pure spinor (a Fock vacuum of the fibre Clifford algebra) for a reason that is not "we observe U(1)_em". Nothing in the equivalence analysis supplies one.

---

## E1. Unbroken colour

### E1-1. Line and cone: unbroken SU(3) (some embedding) if and only if D5 [P + C, high]

**Statement.** Let H be a nonzero Majorana vacuum on the line (H = z z^T) or on the cone (H = H(X)). The following are equivalent:
- (a) there is a subgroup K ≅ SU(3) of SU(4) x SU(2)_R x SU(2)_L fixing H, or equivalently fixing the line [H];
- (b) rank Z = 1 (respectively rank X = 1);
- (c) D5, i.e. the commutant is 24.

**Proof.**
1. **K lies in SU(4).** A homomorphism su(3) -> su(2) is zero, since su(3) is simple of dimension 8 > 3. So K lies in SU(4) x {1} x {1}. SU(2)_L acts trivially anyway.
2. **K is the standard SU(3).** The faithful 4-dimensional representations of su(3) are 3+1 and 3bar+1, and they give the same subgroup. So K is conjugate to the standard SU(3) fixing a line C c in C^4.
3. **The fixed spaces.** The SU(3)-fixed subspace of C^8 = C^4 (x) C^2 is c (x) C^2. The fixed subspace of Sym^2(C^8) is c c^T (x) Sym^2(C^2). The first has real dimension 4 and the second 6 [C, e1 E1.1, support = lepton-lepton entries only].
4. **Line and projective line.** SU(3) has no nontrivial characters. So fixing the line [H] is the same as fixing H.
5. **Colour support.** Write the colour support w of H as the dimension of the smallest W with range(H) ⊂ W (x) C^2.
   - For H = z z^T, w = rank Z.
   - For H(X) = Sum_ab (x_b (x) f_a)(x_a (x) f_b)^T, w = rank X, with x_a the columns of X.
   - SU(3) invariance forces w = 1, hence rank one.
6. **Converse.** If Z = c r^T, then SU(3) = Stab(c) fixes H.
7. **Rank one is D5.** Rank one is equivalent to D5 by KO-6 thm:variational on the line, and by r4 plus E1.4 below on the cone.

Numerically [C, e1 E1.2], the stabiliser contains an su(3) ideal (derived algebra of dimension 8) only at rank one:

| vacuum | stabiliser dimension in su(4)+su(2)_R |
|---|---|
| rank one | 9 |
| line rank two (unequal / equal Schmidt values) | 4 / 6 |
| cone rank two (generic / max spread) | 4 / 6 |

**Surviving u(1)s at rank one** [C + E]:
- The vector stabiliser is su(3) + su(2)_L + u(1)_Y (12). The central generator on C^8 is proportional to Y: eigenvalues 0.775 x (2/3, -1/3, 0, -1), e1 E1.3.
- The line stabiliser adds u(1)_J with rho(J_l) = 2T3R - 3T_BL (paper thm:sm(ii)), giving 13 = u(3) + u(2).
- At the algebra level the equalizer M3(C) + H_L + C has unitary group U(3) x SU(2) x U(1). Its unimodular part is the SM.

**Surviving u(1)s at Schmidt rank two** [C, e1 E1.5]:
- The stabiliser keeps su(2) on the colour complement plus Cartan u(1)s.
- Every surviving Cartan u(1) has 2 (unequal Schmidt values) or 2 or 4 (equal values) neutral right-handed states, never one.

### E1-2. Linear arena: colour is INSUFFICIENT [C, e1 E1.3]

SU(3)-invariant vacua are exactly H = e4 e4^T (x) S:

| S | commutant | PS Lie stabiliser | Y (or a conjugate) unbroken? | unbroken abelian factor |
|---|---|---|---|---|
| f1 f1^T (nu_R nu_R) | **24** | 12 | yes | Y |
| f2 f2^T (e_R e_R) | **24** | 12 | a conjugate | SU(2)_R-Weyl image of Y |
| f1 f2^T + f2 f1^T (nu_R e_R) | 23 | 12 | **no** | u(1)_T3R (eigenvalues ±1/2) |
| 1_2 (nu_R nu_R + e_R e_R) | 23 | 12 | **no** | a conjugate of u(1)_T3R |
| generic complex symmetric | 23 | 11 | no | none |

- The rank-two S vacua have the SAME Lie-stabiliser dimension (12) as the SM, and they keep SU(3) x SU(2)_L.
- But the unbroken abelian factor is T3R, not Y. After electroweak breaking the photon would be T3L + T3R, and quark charges would be ±1/2 or 0 (not observed).
- On the linear arena, D5 therefore equals unbroken colour PLUS rank S = 1. The rank-S condition is exactly unbroken hypercharge (E2).

### E1-3. The linear-arena commutant theorem [P + C, high]

**Statement.** For nonzero H in Sym^2(C^8), dim_R {a in A_PS : [D_H, a] = 0} ≤ 24, with equality if and only if H = lambda (c (x) r)(c (x) r)^T.

**Proof.** The commutant is H_L (4) plus B(H), where
B(H) = {(qR, m) : H(m (x) 1) = (1 (x) qR) H and H(m^† (x) 1) = (1 (x) qR^†) H}.
1. A nonzero quaternion is invertible, so the projection B -> M4(C) is injective.
2. The kernel of B -> H is K = {m : m^T|_W = 0 = m-bar|_W}, which is isomorphic to M_(4-w)(C). So dim B ≤ 2(4-w)^2 + 4, and for w ≥ 2 the commutant is at most 8 + 2(4-w)^2 ≤ 16.
3. For w = 1, H = c c^T (x) S. The conditions force c-bar to be an eigenvector of m (eigenvalue mu, with c^T m = mu c^T), so m lies in C + M3(C). They also force q S = mu S.
   - S rank one, S = r r^T: q r = mu r, so q lies in C and is locked to mu. B = M3(C) + C (20), commutant 24.
   - S rank two: q = mu 1 with mu real. B = M3(C) + R (19), commutant 23.

**Numerical checks** [C, e1 E1.4]:
- All 666 single- and two-entry H: maximum 24, attained only on the 8 diagonal squares e_i e_i, all PS-conjugate to nu_R nu_R.
- Histogram: {6:48, 7:144, 8:144, 13:162, 14:144, 23:16, 24:8}.
- 400 random H by colour support: w = 1 gives 23 (generic S); w = 2, 3, 4 give 13, 7, 5. All are below the bound.
- So KO-6's classification extends verbatim from the line to the whole linear field space.

**Why the NCG commutant beats the Lie stabiliser here** [C + I]:
- Michel's maximal little group on the linear arena picks the real sextet (PS stabiliser 16 > 12; o1), and it ties at 12 with the null sextet and with the rank-two lepton triplet.
- The commutant must be an associative *-subalgebra. The real sextet's stabiliser sp(4) generates all of M4(C) associatively, so its commutant is only 5.
- The commutant also separates complex from real scalars (C versus R: 24 versus 23), which is exactly the hypercharge-versus-T3R distinction.
- "Maximal unbroken *-algebra" is D5. "Maximal unbroken Lie group" is not.

---

## E2. Massless photon

### E2-1. Observed charges if and only if D5, on all Majorana arenas [P + C, high]

- On (4,1,2), SU(2)_L acts trivially, so Q = T3L + T3R + (B-L)/2 restricts to Y. Its eigenvalues are u_R 2/3 (x3), d_R -1/3 (x3), nu_R 0, e_R -1.
- ker Q on C^8 is {nu_R}. ker Q on Sym^2(C^8) is {nu_R nu_R}, because no two right-handed charges add to zero except 0 + 0 [C, e2 E2.a].
- Hence Ad_g Q annihilates H if and only if H lies in C g.(nu_R nu_R). That is the PS orbit of the Segre square, i.e. D5 on the line, cone and linear arenas.
- **Uniqueness of the charge assignment** [C, e2]. A generator A (x) 1 + 1 (x) B of su(4) + su(2)_R with spectrum {2/3 x3, -1/3 x3, 0, -1} on (4,1,2) has the unique Cartan solution a = (-1/2, 1/6, 1/6, 1/6), b = 1/2 (up to order). So "an unbroken U(1) with the observed charge spectrum" means "some conjugate of Y is unbroken".
- **Verdict:** EQUIVALENT, and CIRCULAR as a derivation, since it presupposes U(1)_em with its observed charges.

### E2-2. The weakest charge-type requirement [C, e2 E2.b]

Scan: all 10282 Cartan generators with charges in (1/6)Z, |.| ≤ 1:

| class of generator | count |
|---|---|
| has a neutral right-handed state | 4556 |
| has exactly one neutral right-handed state | 2968 |
| ... of which the neutral bilinear space is one-dimensional (a square) | 1816 |
| ... of which there are extra neutral bilinears e_i e_j (opposite charges) | 1152 |

- **Line and cone.** X kills z z^T if and only if X z = 0. So "some unbroken U(1) with exactly one neutral right-handed state" forces a product z, i.e. D5. This is the weakest statement found there. Physically: ν_R is the only neutral right-handed fermion.
- **Linear arena.** The same condition is INSUFFICIENT. Example: charges (-2/3, -4/3, 1/6, -1/2, 2/3, 0, 7/6, 1/2) admit the neutral bilinear q1_up q3_up, with commutant 14. The linear-arena version is "the only neutral right-handed Majorana bilinear is the square of one state", i.e. only one fermion can have a charge-conserving Majorana mass. The observed Q has this property.
- **"Some U(1) survives"** is INSUFFICIENT on every arena (E1-1: rank-two vacua keep u(1)s).

### E2-3. CCM's C_F alone [C, e2 E2.c]

Solve [D, C_F] = 0 over 72 real Majorana plus 128 real general Dirac unknowns, with no order one imposed. The solution space has real dimension 42:
- Majorana: ONLY nu_R nu_R.
- Dirac: 20 complex entries:
  - 18 quark-quark entries (up->up_L and down->down_L for every colour pair), including 12 colour-off-diagonal (octet) entries;
  - 2 lepton entries (nu_R->nu_L, e_R->e_L);
  - no leptoquark entries.

So:
- On the Majorana block, "[D, C_F'] = 0 for some conjugate C_F'" is EQUIVALENT to D5 on all arenas, without order one.
- r4's result (order one alone gives 16; with C_F, 2) is consistent: C_F does the work.
- CCM Remark 2.19 says this condition keeps the photon massless (seen: `stage3\referee\lit\ccm_0610241.txt` l.567-569).

### E2-4. Photon versus colour: independent in general [C, e2 E2.d, e4b]

| Dirac vev (with nu_R nu_R Majorana) | [D, C_F] = 0 | su(3) commutes | commutant | order-one defect wrt A_SM |
|---|---|---|---|---|
| CCM form (k_u, k_d, k_nu, k_e) | yes | yes | 20 | 0 |
| colour-octet, neutral (u_R^1 <-> u_L^2) | yes | no | 8 | 576 |
| quark Yukawas differ between colours | yes | no | 12 | 76 |

- Photon implies colour on the Majorana block (through D5), but NOT on the Dirac block: neutral colour-octet components of (15,2,2) conserve charge and break SU(3).
- Colour implies photon on the line and cone only (E1). It fails on the linear arena (S of rank two) and on the Dirac block (charge-misaligned bidoublet, E4).
- So the two requirements are logically independent in general. They coincide only on the line and cone Majorana arenas.

---

## E3. Purity

### E3-1. The equivalence chain on the right-chiral carrier [C, e3 E3.a; E: prop:pure, thm:sm; o4]

| statement | rank one | rank two |
|---|---|---|
| dim L_psi in V_C (signature (6,4)) | 5 (pure) | 1 |
| dim(L ∩ L-bar) | 0 | n/a |
| J_L (+i on L, -i on L-bar) | real, G-compatible, J^2 = -1, commutes with R, type (3,2) | none |
| Cartan vector bilinear psi^T C Gamma^A psi | 0 | nonzero (SO(4) part identically 0; SO(6) part = the 6 minors of Z, invertible map; o4) |
| stabiliser of the vector in compact so(10) | 24 = su(5) | 15 |
| stabiliser in PS (vector / line) | 12 / 13 | 7 / 8 |
| rho(J_l) eigenvalue on the vacuum line | +5i/2, multiplicity 1 (Fock vacuum) | - |
| Sum_a <T_a>^2, su(4)+su(2)_R, normalised | 5/8 (maximum) | 5/8 - 2 delta |
| commutant (D5) | 24 | 13 |

Hence, on the line and cone:
pure spinor ⟺ maximal isotropic annihilator ⟺ defines a G-compatible complex structure (necessarily of type (3,2), prop:32) ⟺ Fock vacuum of that J ⟺ SU(5)-singlet for some SU(5) ⊂ Spin(10) ⟺ generalised coherent state ⟺ rank one ⟺ D5 [C + E].

On the linear arena the chain holds for H = psi psi^T, i.e. D5 ⟺ "H is the square of a pure spinor". Neither rank one alone (rank-one entangled: 13) nor P_6 H = 0 alone (H = 1_8: 5) suffices [C, r4 + e1].

**Two insufficient weakenings:**
- **"The vacuum line is an eigenline of SOME compatible J (commuting with R)."** [C, e3 E3.b] rho(J_l) on the 8-dim block has eigenvalues (+5/2, +1/2, -3/2) i with multiplicities (1, 4, 3). The +i/2 eigenspace contains Schmidt-rank-two vectors. Only the extremal (Fock-vacuum) eigenline forces purity.
- **"An unbroken U(1) acting on V as a complex structure."** This preserves some rank-two lines. It is INSUFFICIENT unless the vacuum is the extremal-weight line.

**The (3,2) type** [E, prop:32]:
- Every G-compatible J on (V, G) of inertia (6,4) has type (3,2), with stabiliser U(3,2) and compact part U(3) x U(2).
- So "the vacuum defines a compatible complex structure" already fixes the SM TYPE with no further input.
- The pure-spinor VECTOR then cuts U(3) x U(2) down to the SM, by fixing the phase (thm:sm(iii)).
- Caveat [I]: a pure spinor of the full 16 mixing (4,2,1) and (4bar,1,2) need not have L ∩ L-bar = 0 in signature (6,4), since real isotropic subspaces of dimension up to 4 exist. The statement is clean on the Majorana carrier, where L splits as L+ + L- in definite spaces.

**The minimal geometric statement of D5** [I, high]:
> The Majorana condensate is the square of a pure spinor of the fibre Clifford algebra Cl(V, G). Equivalently, its annihilator in V_C is maximal isotropic, i.e. it is the Fock vacuum of a G-compatible complex structure on the fibre tangent space.

- On the carrier this is the 6 quadrics "2x2 minors of Z = 0".
- On the linear field, it is "H lies on the highest-weight (closed) orbit of the (10,1,3) and has no (6,1,1) part".

### E3-2. The coherent-state reading is the wall itself [C + E + I, high]

- Sum_a <T_a>^2 = 5/8 - 2 delta exactly (e3 E3.c: 6 random points, formula matches to 1e-6). The functional (1 - 2 delta) is the one on which the wall acts: the Schur function of BRIEF2 item 1 and O's orbit interval.
- Generalised unentanglement relative to the PS Lie algebra is the same as the coherent state (Barnum-Knill-Ortiz-Somma-Viola, PRL 92 (2004) 107902, seen via APS/search). Coherent states are the same as minimal invariant dispersion (Delbourgo-Fox, J. Phys. A 10 (1977) L233, seen). Both are verified references for the identification.
- So "the condensate is maximally classical / unentangled" is EQUIVALENT to D5.
- Any potential that implements it with a negative coefficient on Sum_a <T_a>^2 is the Li-sign quartic of BRIEF2 item 2. The lock theorem (P4 R1-12) forbids that sign in fermion-induced dynamics.
- The equivalence lens therefore confirms the orchestrator's point (iii): whatever supplies purity must act on the configuration space, not on the energy.

---

## E4. The general seed with the Dirac block

### E4-1. Order one w.r.t. the D5 equalizer A_SM [C, e4 E4.a]

Solve over 72 Majorana + 128 real general Dirac unknowns (Phi in M4(C) (x) M2(C), both (1,2,2) and (15,2,2)). The solution space has real dimension **32**:
- 16 Majorana: r4's nu_R nu_R, nu_R e_R, u_R nu_R, u_R e_R.
- 16 Dirac. The weight on colour-off-diagonal entries is 6e-31, and quark colour-universality is violated at 1e-31. So the Dirac block is diag(alpha 1_3, beta) in colour (the (1,2,2) plus the B-L line of the (15,2,2)), with no octet and no leptoquark, and ARBITRARY 2x2 weak structure in each of the quark and lepton blocks.

**Adding C_F** leaves **10** real dimensions:
- nu_R nu_R (2);
- the diagonal weak entries: quark up (colour-universal), quark down, nu_R->nu_L, e_R->e_L (8).

This is exactly CCM Def. 2.20 and its classification (CCM hep-th/0610241 §2.6; l.564-574 of the local text): Yukawas k_u, k_d, k_nu, k_e plus a Majorana mass, one family. It also matches the seed B0 of `SR\VACUUM_PRIORITIES_2026-09-21.md` §1 (I4 (x) [Pu Yu + Pd Yd] + P_lepton (x) [...]) [E + C].

**So:**
- D5 plus order one w.r.t. its own equalizer fixes the colour structure of the Dirac vev. This fixes the Hermitian colour coordinate S of the 40-coordinate image to the P_lepton direction, up to Yukawa redefinition.
- It does NOT fix the bidoublet orientation.
- C_F (photon) fixes the orientation: the bidoublet is diagonal, i.e. the vev is neutral.

### E4-2. D5 extended to the whole D_F [C, e4 E4.b, e4b]

Fix the D5 Majorana vacuum and require a nonzero Dirac block. The commutant is ≤ 20 = C + M3(C).

| Dirac block | commutant | order-one defect | [D, C_F] |
|---|---|---|---|
| Phi = 0 | 24 | - | - |
| generic CCM form | **20** | 0 | 0 |
| CCM form with k_d = k_e = 0 | 20 | - | - |
| CCM form with k_u = k_nu = 0 | 20 | - | - |
| lepton Dirac only | 20 | - | - |
| CCM rotated by SU(2)_L | 20 | - | - |
| quark block SU(2)_L-rotated against the leptons (charge-misaligned) | **19** | **0** | 10 |
| CCM + charged non-diagonalisable entry | **19** | **0** | 0.85 |
| CCM + leptoquark entry | 10 | 17 | 0.42 |
| quark Yukawas colour-dependent | 12 | 76 | 0 |
| CCM + octet entry | 6 | 26 | 0 |
| general random Phi | 1 | - | - |

- **Proof sketch** [I, checked numerically]. The Majorana block restricts to C + M3(C), with lambda = m_44 = (qR)_11.
  - The antiparticle Dirac block forces the colour structure to commute with M3(C) + C.
  - The particle block cuts H_L down to the u(1) locked to lambda, and that u(1) survives only if one SU(2)_L frame diagonalises every colour block (charge alignment).
  - So the total is ≤ 18 + 2, with equality if and only if the Dirac block has CCM form up to SU(2)_L.
- **Result:** maximal commutant with both blocks active = CCM's (order one + C_F), up to gauge.
- Order one is blind to charge misalignment (defect 0). That is why CCM need C_F as a separate axiom. The commutant sees it (19 < 20).

### E4-3. The doublet question [C, e4 E4.c; E: CCM eq. 3.15-3.16]

Inner-fluctuation image at a generic CCM point, one family:

| algebra | Dirac-block rank | Majorana-block rank |
|---|---|---|
| A_SM (the D5 equalizer) | **4** (exactly one complex doublet) | **0** |
| A_PS | **24** | **16** |

The A_PS values reproduce VACUUM_PRIORITIES Prop. 1's certificate: Dirac differential rank 24 (F: 8, S: 16) and Majorana rank 16.

- **With A_SM fluctuations** (CCM's triple) there is one Higgs doublet. Its coupling to up-type fermions is k_u, and to down-type (via H-tilde) k_d. The light doublet IS the Yukawa-weighted direction of D_F: mostly up-type when k_t >> k_b.
  - So the programme's M1(b) question "which doublet is light" is absent in the reduced triple.
  - It is replaced by the truncation A_PS -> A_SM itself, which is what D5 selects, applied to the fluctuations and not only to the vacuum.
  - [I, med] This is a truncation, not a solution. The second PS doublet (row 2 of F) is simply not a fluctuation of the reduced triple. Whether it decouples consistently is a PS dynamics question, and the spectral potential gets it the wrong way (critic's 2x2 lemma, BRIEF2 item 4).
  - The single doublet still carries CCM's Majorana-Higgs term. Tr(D^4) contains 8e|1+H|^2 with e = Tr(Y_R^* Y_R Y_(up,1)^* Y_(up,1)) (CCM eq. 3.15-3.16, seen in the local text l.1543-1560), i.e. the +4 g_U^2 w^2 portal. So its lightness is a tuning (M2 hierarchy datum), not supplied.
- **With A_PS fluctuations** (the programme's 40-coordinate image) both doublets are present. D5 + C_F + order one on the VACUUM say nothing about their mass ordering.

### E4-4. Precisely what D5 does not supply [C + I, high]

Even with order one w.r.t. its equalizer and C_F, D5 does not supply:
1. Any Yukawa values or ratios (k_u, k_d, k_nu, k_e, Y_R; tan-beta-like vev ratios, which are absorbed in Yukawas in the CCM class).
2. The mass ordering of the two PS doublets. In the A_SM truncation this becomes "the second doublet is absent".
3. The light doublet's mass (the CCM e-term tuning).
4. The Majorana scale, v, and m_R/Lambda.
5. N_gen.
6. The dynamical stability of the selected vacuum. The lock theorem says fermion-induced dynamics disfavours it. D5 is a constraint, and must be imposed hard (R3 R1-5: a soft penalty ~y^4 cannot beat the -8y^2 tachyon).

It DOES supply, as consequences:
- colour-universality of the quark Dirac vev and the absence of octet and leptoquark vevs (order one w.r.t. A_SM);
- a neutral bidoublet (C_F);
- one-doublet fluctuations (if the equalizer is the algebra of fluctuations);
- Majorana mass for nu_R only.

---

## E5. Summary table

Arenas: L = line, C = cone, Lin = linear, S = full seed (Dirac block).

| # | physical statement | D5 ⟹ P | P ⟹ D5 | arena | verdict |
|---|---|---|---|---|---|
| 1 | some SU(3) ⊂ SU(4) unbroken | yes | L, C yes; Lin no (S rank two, 23); S n/a | all | EQUIVALENT on L, C (CIRCULAR); INSUFFICIENT on Lin |
| 2 | SU(2)_L unbroken | yes (trivially) | no | Majorana | vacuous |
| 3 | some U(1) unbroken | yes | no (rank two keeps u(1)s) | all | INSUFFICIENT |
| 4 | a U(1) with the observed spectrum {2/3, -1/3, 0, -1} unbroken (= some conjugate of Q) | yes | yes | L, C, Lin | EQUIVALENT; CIRCULAR |
| 5 | some unbroken U(1) with exactly one neutral RH state | yes | L, C yes; Lin no (e2 example, 14) | | EQUIVALENT on L, C (weakest charge form); INSUFFICIENT on Lin |
| 6 | only one RH fermion can carry a charge-conserving Majorana mass (neutral bilinear = one square) | yes | yes | all Majorana | EQUIVALENT; CIRCULAR (needs the charge) |
| 7 | [D, C_F'] = 0 for some conjugate C_F' (CCM photon), no order one | yes | yes (Majorana block) | L, C, Lin | EQUIVALENT; CIRCULAR |
| 8 | order one w.r.t. some conjugate of A_SM | yes | L, C yes; Lin no (nu_R e_R) | | EQUIVALENT on L, C; INSUFFICIENT on Lin; presupposes A_SM ⊃ M3(C) + C |
| 9 | order one + C_F (CCM Def. 2.20) | yes | yes; on S gives the CCM class | all + S | EQUIVALENT; CIRCULAR |
| 10 | maximal commutant = maximal unbroken *-algebra (D5 itself) | - | - | L, C, Lin (proved); S: 20 ⟺ CCM up to SU(2)_L | definition / EQUIVALENT |
| 11 | maximal Lie stabiliser (Michel maximal little group) | yes on L, C | L, C yes; Lin no (real sextet 16 > 12; ties) | | EQUIVALENT on L, C; INSUFFICIENT on Lin |
| 12 | pure spinor (dim L = 5; minors = 0) | yes | yes | L, C; Lin as psi psi^T | EQUIVALENT (SM-free restatement) |
| 13 | Fock vacuum = extremal eigenline of a compatible J | yes | yes | | EQUIVALENT |
| 14 | eigenline of some compatible J / a U(1) acting as a complex structure | yes | no | | INSUFFICIENT |
| 15 | SU(5)-singlet for some SU(5) ⊂ Spin(10) | yes | yes | carrier | EQUIVALENT (presupposes an unobserved SU(5)) |
| 16 | generalised coherent / unentangled; maximal Sum<T_a>^2; minimal dispersion | yes | yes | L, C (Lin: highest-weight orbit of (10,1,3)) | EQUIVALENT; energetic use = the locked Li sign |
| 17 | vacuum = Fock vacuum of the framed observer's J | yes | - | identified reading | DERIVES only there, so DEAD |
| 18 | charge superselection | - | presupposes unbroken em | | CIRCULAR (reference UNVERIFIED) |

**The single cleanest physical statement of D5** [I, high]:
> The Majorana mass term conserves electric charge: some PS-conjugate of Q = T3L + T3R + (B-L)/2 annihilates the Majorana vacuum.
> Equivalently: only the (unique) neutral right-handed fermion, nu_R, acquires a Majorana mass.
> In NCG language: D_F commutes with CCM's C_F (Remark 2.19, "the photon will remain massless").

- It is equivalent to D5 on every Majorana arena.
- It is weaker than, and implies, unbroken colour there.
- Extended to the full D_F (with order one w.r.t. the equalizer), it reproduces CCM's classification.
- Its SM-free geometric twin: "the condensate is the square of a pure spinor of Cl(V, G)", i.e. the Fock vacuum of a G-compatible complex structure, automatically of type (3,2).

**Why this does not answer "derive"** [I]:
- The empirical form presupposes U(1)_em. In the SM, an unbroken U(1)_em is automatic for a single doublet (SU(2) x U(1) is transitive on its sphere). For the (10,1,3) it is not: the charge-breaking orbits are genuine, and the programme's dynamics prefers them.
- So D5 is the PS analogue of an observed vacuum-alignment fact, not an extra unobserved assumption.
- A derivation would need a principle that forces purity (the Fock-vacuum property) of the condensate on the configuration space. Candidates, all kinematic: a quasi-free/Fock vacuum requirement for the fibre CAR algebra; the framed observer (dead); an NCG axiom on the vacuum. None is supplied by the structures examined here.

---

## Findings (dense list)

- **F1** Colour ⟺ D5 on the line and cone [P + C; high]. EQUIVALENT (CIRCULAR as a derivation).
- **F2** Linear arena: colour does not imply D5; SU(3)-invariant rank-two S has commutant 23 and breaks Y [C; high]. INSUFFICIENT.
- **F3** Linear-arena commutant theorem: ≤ 24, with equality exactly on squares of Segre vectors [P + C; high]. Extends KO-6 thm:variational from the line to the linear field space.
- **F4** Observed-charge U(1) unbroken ⟺ D5 on all Majorana arenas; the observed spectrum fixes the generator up to conjugacy [P + C; high]. EQUIVALENT / CIRCULAR.
- **F5** Weakest charge statements: a unique neutral RH state (line, cone); a unique neutral Majorana bilinear that is a square (linear) [C; high]. "Some U(1) survives": INSUFFICIENT.
- **F6** C_F alone (no order one) gives nu_R nu_R only on the Majorana block. Photon implies colour on the Majorana block but not on the Dirac block (neutral octet vevs) [C; high].
- **F7** Purity chain (pure, complex structure (3,2), Fock vacuum, SU(5)-singlet, coherent state, rank one, D5) [C + E; high]. EQUIVALENT, SM-free. "Eigenline of some J": INSUFFICIENT.
- **F8** The coherent-state functional is 5/8 - 2 delta, the same Schur function as the wall. An energetic implementation is the locked Li sign [C + I; high].
- **F9** Full seed: order one w.r.t. A_SM gives 32 (Dirac colour structure fixed, weak structure free); + C_F gives 10 = CCM Def. 2.20 [C; high].
- **F10** Maximal commutant with both blocks active = 20 ⟺ CCM form up to SU(2)_L. Order one is blind to charge misalignment [C + I; med-high].
- **F11** A_SM fluctuations give one doublet (rank 4, Majorana rank 0); A_PS gives 24/16, reproducing VACUUM_PRIORITIES. The doublet splitting is replaced by truncation, and the light mass is still a tuning (CCM e-term) [C + E + I; med].
- **F12** Novelty: the mathematics is CCM 2006 / CCvS 2013 / KO-6 / Reading A. The arena-by-arena equivalences and the C_F-alone result are new here, as far as verified [E + I; med].
- **F13** The Michel maximal little group fails on the linear arena, while the *-algebra commutant succeeds. The associative requirement is what distinguishes hypercharge from T3R [C + I; med-high].

## 3. Asked but not done

- **The 40-coordinate seed at the level of the exact image.** I used the ambient Dirac block M4(C) (x) M2(C), which contains the seed's F (x) Yu + S (x) (...) structure, and reproduced its ranks (24/16). I did not re-derive Prop. 1's exceptional strata.
- **The three-family version of E4.** The Yukawas become matrices. The commutant and C_F statements are family-blind in structure; I did not check this numerically.
- **Pure spinors of the full 16 with components in both (4,2,1) and (4bar,1,2)** (real index > 0 in signature (6,4)). Not computed; the Majorana carrier suffices for D5.
- **Literature novelty beyond CCM, CCvS 1304.8050 / 1304.7583, BKOSV, Delbourgo-Fox.** No systematic search (e.g. Boyle-Farnsworth, Besnard on the unbroken algebra). Novelty claims beyond these are UNVERIFIED.
- **Strocchi-Wightman superselection and Cartan/Chevalley classics.** Not fetched. The Cartan-quadric statement is verified computationally on the carrier (o4, e3) only. Berkovits' hep-th/0001035 abstract was checked, and it does not state the constraint.
