# Brief 4: can the maximality principle D5 be derived as a physical requirement? (2026-09-23)

Read BRIEF.md (rules) first. Background: BRIEF2.md, BRIEF3.md; stage-3 reports K_krein_graph.md,
B_boundary.md, O_otherside.md, R3_referee.md (this folder; scripts in stage3\). The consolidated notes are in
`<repo>\spectral_route_2026-09\notes\missing_ingredients_2026-09-22\`
(SYNTHESIS.md, ADDENDUM_2026-09-23_other_side.md).

## What D5 is, and what is already known (verified by the orchestrator)
- KO-6 paper, `ROOT\spectral_algebra_paper\y14_cartan_spin_finite_algebra.tex`, thm:variational (l.1205-1225)
  and thm:equalizer (l.1311-1335). For a nonzero Majorana line z in the right-chiral carrier (4,1,2), the
  first-order equalizer E_Z = {a in A_PS : [D_{z,m}, pi(a)] = 0} is M3(C)+H_L+C (real dim 24) at rank one
  (Segre orbit, z = c x r) and M2(C)+H_L+R (13) at Schmidt rank two. D5 = "the Majorana line maximises the
  equalizer". The paper says (l.83-84, l.1221-1222) that D5 "remains an independent selection principle" and "a
  physical reason to impose the maximization principle is not supplied".
- This is the Pati-Salam version of Chamseddine-Connes-Marcolli, hep-th/0610241, Prop. 2.11: up to automorphism
  there is a unique subalgebra of maximal dimension of A_LR admitting off-diagonal (Majorana) Dirac operators,
  C + H + M3(C). CCM Def. 2.20 also requires D to commute with C_F = {(lam, lam, 0)}; CCM Remark 2.19: "the
  physical meaning ... is to ensure that the photon will remain massless". (Text:
  `...\missing_ingredients_2026-09-22\working\stage3\referee\lit\ccm_0610241.txt` l.356-400, 560-585.)
- The Reading-A paper already identifies the nu_R vacuum with the order-one-restoring vacuum (citing CCvS 2013)
  and with the purity of the pure spinor l (`SR\paper_reading_A\sec7_spectral.tex` l.198-205).
- Stage-3 referee (R3_referee.md R1-5): order one w.r.t. A_SM ALONE admits a 16-real-dim Majorana space
  (nu_R nu_R, nu_R e_R, u_R nu_R, u_R e_R), which contains the six tachyonic d_R-type directions at linear
  order; adding [D, C_F] = 0 leaves only nu_R nu_R. A soft order-one penalty (~ y^4) cannot beat the -8y^2
  tachyon; a hard constraint works (Michel-critical, tachyon-free). Commutant {a : [D_F, a] = 0}: SM nu_R vacuum
  24, cone maximally spread 16, cone generic 14, rank-one entangled 13, others 5.
- Lock theorem (P4_referee.md R1-12): within fermion-induced (spectral) dynamics, preferring the rank-one (D5)
  vacuum at the Majorana scale forces a negative gauge form factor below ~2 m_R. So unitarity of the induced
  gauge sector implies the NEGATION of D5 energetically.
- Programme facts: the SM is the stabiliser of the pure spinor l of a G-compatible complex structure J of type
  (3,2) on V (type forced by the (6,4) inertia, `SR\paper_reading_A\sec5_sm.tex` prop:32, thm:sm); the framed
  observer supplies such a J (framed-observer results); pure spinors <-> maximal isotropic subspaces <-> complex
  structures (Cartan) <-> Fock vacua of the Clifford algebra (Chevalley).

## The author's question
"Is there no way to derive D5 as a physical requirement?"

## Orchestrator's working view (test it; do not assume it)
(i) D5 is EQUIVALENT to observational requirements (unbroken SU(3)_c for some embedding; with the photon
condition, a massless photon), so it is "physical" in the empirical sense. (ii) It cannot be derived
energetically inside fermion-induced dynamics (lock theorem). (iii) A genuine derivation would therefore have to
be kinematic: a principle restricting the configuration space or the admissible vacuum states, not the energy.
Candidates: charge superselection (Strocchi-Wightman); the vacuum as a Fock / quasi-free pure state of the fibre
Clifford algebra (pure spinor = Fock vacuum); the condensate as a coherent state (classical order parameter);
the vacuum as a genuine spectral triple satisfying all axioms (order one + C_F); the (6,4)-forced complex
structure; Michel-type maximal-isotropy theorems.
