# Source, cross-reference and citation check: restatement.tex

*Independent review by a subagent, 23 September 2026. The agent could not write files, so the orchestrator saved its
report here verbatim. Its three recomputation scripts are copied beside this file as `src_signcheck.py`,
`src_xstar.py` and `src_takagi.py`. The orchestrator's disposition of each fix is in `DISPOSITION.md`.*

Checked against:
- Reading A (`paper_reading_A/main.aux` and sec*.tex; the aux postdates the last source edit, and there are no undefined references);
- Finite (`y14_cartan_spin_finite_algebra.tex` and its aux);
- the Notes and TwoRegion;
- the external literature (Crossref, arXiv, INSPIRE, publisher pages).

The restatement's compile log has no undefined references. All 33 bibitems are cited and all 33 cited keys are defined.

## 1. Cross-references to ReadingA

**Numbering.** All 22 locators resolve to the intended item, so every number is OK:
- 2.1 Observer Euclideanisation; Rem. 2.2; Sec. 2.3 The Clifford module; 2.5 The sixteen; 2.6 The two real structures;
- 3.1 order zero; 3.2 spans; 3.4 correlated image; 3.5 truncated stationary points; 3.6 no tree vacuum;
- 5.1; 5.2; 5.3; 5.6 Framed observers;
- Sec. 7.6 Vacuum selection; 7.8 RG; 7.9 Twisted/Krein; 7.10 fibre curvature; Rem. 7.4 sector weights; Prop. 7.5 unit outsides; 7.12 Boundaries;
- Thm 10.2 global vacuum; App. A.1 Casimirs/sixteen, A.2 real structures.

**Content, item by item**
- **Rem 2.4 and §3 [Prop 2.1]: OK.** The source proves the result "among λ<−1/4". At λ=0, R_n is also an involution, with stabiliser so(7)⊕so(3), so keep the words "with Pati–Salam stabiliser".
- **Prop 3.2(ii) and Prop 3.3 [Sec 2.3, Prop 2.5]: OK.** That the half-spin modules are complex also follows from Prop 2.6; citing it there is optional.
- **Remark after Prop 3.4 [Rem 2.2]: OK.**
- **Prop 4.1 [Prop 2.6]: OK.**
- **Prop 4.3 [5.1], Prop 4.4 [5.2], Thm 4.5 [5.3]: OK.** Your analytic rank-two argument, which Reading A only checks numerically (A.5), is correct.
- **Thm 4.2 [Prop 3.1]: FIX** (see §2). Prop 3.1 compares three displayed assignments "rather than classifying all possible representations" (Reading A §3.6), so "which the order-zero condition forces" is stronger than the source.
- **§5, a6 sentence [Sec 7.10]: FIX.** Reading A treats the identification as "a premise here, not a result". Its content is equal coefficients on the decuplet and sextet. Replace "and cannot split the states of a Pati–Salam multiplet \cite[Sec.~7.10]{ReadingA}" with:
  > "so, were the finite Hilbert space identified with the fibre's spinor bundle (the reading Corollary~5.2 excludes), it would give the same coefficient on the decuplet and on the sextet of the Majorana field \cite[Sec.~7.10]{ReadingA}."
- **Rem 5.5 [Prop 5.6]: FIX.** The axis fixes J_u only up to two signs; exactly one of the four choices gives ν_R. Corrected text:
  > "and a spatial axis, with one of the four orientation choices of \cite[Prop.~5.6(iii)]{ReadingA}, supplies a compatible complex structure whose pure spinor lies in the \(\nu_R\) sector"
- **§6.1 [Props 3.4 and 3.2]: OK.** Optionally write "the colour-universal Dirac seed with the ν_R Majorana line", since general seeds have larger images (Reading A §3.8).
- **Prop 6.2 [3.6]: OK.** Your strictness condition is more precise than the source's.
- **§6.2, g²=π²/(2f₀): FIX.** Reading A eq. (15) says "C=12 for three families", but §6 of the restatement is one family. Add "(normalised for three families)".
- **Rem 6.6 [Rem 7.4; Secs 7.8–7.9]: OK.** The numbers are handled in §3.
- **Prop 6.7 paragraph [Thm 10.2]: OK.** Eq. (30) has −κq+(λ_H+κ)t², i.e. c₁=κ and c₂=λ_H+κ>c₁. Reading A §7.11 calls it "a declared instance".
- **Prop 6.8 and the doublet paragraph [Sec 7.6]: OK.**
- **Rem 7.3, soft-penalty clause [Sec 7.6]: OK** (y⁴ against −8y²).
- **After Ass. 7.6 [Prop 3.5]: OK.** There are six shape directions with (−2c₂)^[6]; the other four negative directions are Higgs directions, so "in shape" is correct.
- **Prop 8.2 paragraph [Sec 7.12], Prop 8.5 [Prop 7.5], A2 [A.1–A.2]: OK.**

**Claims compared with Reading A's own statements**
- **C1, abstract: FIX.** Reading A always attaches the setting. Corrected text:
  > "for constant fields in flat space and every cutoff of the class considered, preferring it would require a ghost in the gauge sector."
- **C2, Main Thm D ("For any cutoff function whatever") and Thm 6.5 ("of this class"): FIX.** Lemma 6.4 proves that π_f is the gauge form factor only for f=∫e^{−τu}dν. Corrected text:
  > "For every cutoff of either sign of the form in Lemma~6.4, with finite moments, the action can prefer …"

  In Thm 6.5 the fix is to insert "If moreover f is of the form in Lemma~6.4," before "A spectral action…". (Reading A Thm 7.3 asserts the general-f version without proving the form factor for it.)
- **C3, Main Thm F, first sentence ("reverses the bulk preference"): FIX.** Reading A §7.12 and the Notes (other-side §2) say the bag term "does not select a vacuum", matters only for Vol/Area<0.89/Λ, and that bulk plus boundary still has its minimum on the spread ray. Corrected text:
  > "With a chiral bag boundary condition, the boundary part of the spectral action is the Schur-concave mirror of the bulk and favours rank one; but it is area-suppressed, bulk and boundary together still prefer the spread configuration, and the condition exists only on a doubled Hilbert space."

  Also add after Prop 8.2:
  > "It matters only for \(\mathrm{Vol}/\mathrm{Area}\lesssim0.9/\Lambda\), and a single trace over bulk and boundary together still has its minimum on the spread ray \cite[Sec.~7.12]{ReadingA}\cite{Notes}."
- **C4, Main Thm F, second sentence: FIX.** It is stated as a theorem, but the sources label it an inference ("General reading [I]"; your own Remark 8.8 calls it "heuristic"). Thm 8.7 covers four outsides only. Corrected text:
  > "For the outside phases tested (the unit Majorana mass, its unitary rotations, the bidoublet unit and their sum), a physical outside phase either imposes …"
- **C5, Conclusion ("for every cutoff whose gauge sector has no ghost"): FIX.** Add "for constant fields in flat space".
- **C6, Remark 8.8 ("wall gauge kinetic weight is positive but not monotone, so … negative wall weight"): FIX.** As written it contradicts itself (the wording is copied from Reading A). The source (xcheck report, §T3) means the kernel Ψ_f. Corrected text:
  > "For smooth cutoffs the kernel \(\Psi_f\) that weights the wall gauge kinetic term is positive but not monotone, so even the chiral bag has a negative wall weight, \(\Psi_f(0)-\Psi_f(t\lambda^2)<0\), for \(t\lambda^2\lesssim1.2\)."
- **C7, conclusion inputs (i)–(vii): OK** against Reading A §13.2 items 1–8 (items 6 and 7 merged).
  - In (v), "the same coefficient also fixes Newton's constant" is not in Reading A's list, but the Notes support it (other-side §1.2: m_R/Λ, v/Λ and M_Pl² share f₂Λ², CCM eqs. 3.46 and 3.50). Optionally cite [Notes].
  - Optional precision for (iv): "with a Pati–Salam-universal mass term" (P4_referee R2-Q9).
- **C8, "finite geometry" wording: FIX** (follows from §2).
  - Abstract: "the finite geometry of the noncommutative Pati–Salam model" → "the finite algebra of …".
  - Conclusion: "give the finite geometry of the spectral Pati–Salam model" → "give its finite algebra".
  - Last sentence: "select the Pati–Salam type and the finite geometry of the Standard Model" → "select the Pati–Salam type and finite algebra". The Standard Model algebra needs D5, which the same sentence says is declared.
- **C9, Rem 7.3 ("Two refinements are" [new]): FIX.** Addendum b says: "new to the programme; novelty against the wider literature is unverified". Corrected text:
  > "Two refinements are new to this programme; their novelty against the wider literature has not been checked \cite{Notes}."
- **C10, §7 opening ("it is the first-order equalizer of [Finite]"): FIX.** Reading A Prop 3.3 claims only that the dimensions agree, and Finite's equalizer lives on its own carrier. Corrected text:
  > "on rank-one blocks its dimensions (24 on product lines, 13 on Schmidt-rank-two lines) are those of the first-order equalizer of \cite[Thm.~6.3]{Finite}"

  In Rem 7.3 form (a), add "extended from lines to all of \(\Sym^2(\C^8)\)", because D5 in Finite is stated over lines.
- **C11, Rem 7.7 lead sentence: FIX.** The Michel row, "selects against it", fits none of the listed categories. Corrected text:
  > "…insufficient, selected against it, or available only in the identified reading…"
- **C12: OK.** These agree with Reading A §7.6, §7.11–7.12 and Addendum b: Thm E, Cor 7.2, Prop 7.4, Cor 7.5; Ass. 7.6 (identical to Reading A Ass. 7.1); open problem (a); the Thm 8.7 decision.

## 2. Companion paper "Finite"
- **Premises, all OK:**
  - D1 is Finite l.150: a four-dimensional Lorentzian vector space with orientation and time orientation. "Base" is acceptable; "tangent space" would be more exact.
  - D2 (KO-six), D3 (oriented Cartan splitting = oriented polarisation) and D4 (real unital star envelope of the compact bivectors with carrier nondegeneracy) match.
  - D5 (maximise the first-order equalizer over nonzero lines L⊂𝓡) and D6 (a nonzero Majorana coefficient m) are described correctly. So is "the step to ℂ⊕ℍ⊕M₃(ℂ)" (Thm 9.1(iii)).
- **"Prop 4.1 … as in the main theorem of [Finite]": OK** (Thm 9.1(i), Thm 2.3).
- **Main result as stated in Thm 4.2: FIX.**
  - What Finite proves: Thm 9.1(ii) and Thm 4.6 say that carrier nondegeneracy selects A_PS, up to real conjugation, on the "Cartan carrier" (Lemma 4.8, eq. 10). On W₊⊕W₋⊕W̄₊⊕W̄₋ it acts as π(a)=(m⊗1)⊕(m̄⊗1)⊕(1⊗q̄_L)⊕(1⊗q̄_R).
  - Why this is not the CC bimodule: Finite's Thm 7.6 (dressing obstruction) proves there is no unitary intertwiner between this carrier and the standard Chamseddine–Connes module. Prop 7.7 adds that the Cartan carrier admits no first-order Yukawa block, and that the standard module "is an additional module choice".
  - Where the CC bimodule actually comes from: Reading A's Prop 3.1, which uses a different support split (the colour-chirality halves χ₊=±1) and compares only three candidates.
  - Corrected theorem text:
    > "Assume the premises D1--D4 of \cite{Finite}: [unchanged list]. Then, among the order-zero assignments of the compact spin ideals to the two real-conjugate supports, carrier nondegeneracy selects, up to real conjugation, the finite algebra \(\A_{\PS}=M_4(\C)\oplus\HH_L\oplus\HH_R\) of the spectral Pati--Salam model \cite{CCvS2013}. On the module \(S\) of Proposition~3.3, with the colour-chirality halves as supports, order zero holds for the Chamseddine--Connes bimodule and its conjugate and fails for the left--right assignment."
  - Corrected proof opening:
    > "The first statement is \cite[Thm.~9.1(ii)]{Finite} (Thm.~4.6 there); the second is \cite[Prop.~3.1]{ReadingA}, which compares these three assignments only. The carrier of \cite{Finite} is not unitarily equivalent to the standard Chamseddine--Connes module \cite[Thm.~7.6, Prop.~7.7]{Finite}."
  - Also: "This is the main theorem of [Finite]" → "part (ii) of the main theorem".
- **Austermann priority: FIX (minor).** Finite says the (6,4)/Pati–Salam/16 identification was "announced at summary level" in the PLB article. Replace "is shared with Austermann" with:
  > "was published, at summary level, by Austermann \cite{Austermann}; \cite{Finite} and this paper give proofs."

## 3. Numbers taken from the Notes and TwoRegion
- **Fifteen cutoffs at M=3×10⁻⁴: OK.** `r6_formfactor_output.txt` has 15 rows. All have dV<0 and π<0 at some q≤4M, including three with f₂,f₄>0. Row 14 has f(0)<0, so π(0)<0 there.
- **Sixteen of forty: FIX.** `orch_lock_check.py` uses **M=0.3**, not 3×10⁻⁴. Six of its forty cutoffs are positive (the osc family with A<1; 34 change sign, recomputed with the script's seed). Corrected text:
  > "and an independent check at \(M=0.3\) found sixteen of forty random cutoffs (thirty-four of them sign-changing) preferring rank one against some cone spread, all sixteen with \(\pi_f<0\) on \((0,4M]\), and no counterexample (A6)."
- **Aether coefficients: FIX.** A4_critic V5 gives c₁=6f²/M² with c₃=0, and 1.8×10⁻⁹ to 5.8×10⁻⁶ for scales 4.2×10¹³ to 2.4×10¹⁵ GeV. Three problems:
  - The numbers need M=2.435×10¹⁸ GeV, the reduced Planck mass. With the non-reduced mass the range would be about 6×10⁻¹¹ to 2×10⁻⁷.
  - The coefficients are those of the programme's own observer field, not of "a dynamical unit timelike field" in general.
  - V5 adds two caveats: f~w holds only if the observer field and the condensate orientation are one field, and the conclusion fails if a symmetry enforces c₃=−c₁.

  Corrected text:
  > "The observer's polarisation, made a dynamical unit timelike field of decay constant \(f\) with its induced kinetic term, is an Einstein--aether field with \(c_1=6f^2/M_{\rm Pl}^2\), \(c_3=0\), \(M_{\rm Pl}=2.4\times10^{18}\) GeV the reduced Planck mass; if it orients the Majorana condensate … (A4), unless a symmetry enforces \(c_3=-c_1\)."
- **Other numbers, all OK:**
  - GW170817 bound 10⁻¹⁵.
  - Vol/Area≲0.5/Λ (ℓ*=0.53/Λ at t=1, bidoublet outside).
  - tλ²≲1.2 (wording fixed in §1 C6).
  - x*≈3.807 (A1 output gives 3.8068; I recomputed 3.806808; φ is subadditive in a spot check).
  - Commutant 23/24 (`e1_colour_output`: w=1 with rank-two S gives 23, breaks hypercharge and contains su(3); rank one gives 24).
  - The Rem 7.7 verdicts match the Addendum b §2 table row by row.
  - The (15,2,2) leptoquark statement matches Reading A §13.2 item 4 and P4_referee R2-Q9.
  - M=3, 10, 30 and M→∞.
  - "Heat kernel and two smooth cutoffs" matches the Scope line (Q(4,4x) and Fermi steps), though the frozen protocol §2 names one smooth step.
  - The FAIL decision: T2 fails for every outside, T1 for P_a, P_a(U) and P_c, T3 for every outside under the both-cutoffs rule.
  - The 1/M rate; the Josephson and Andreev statements; the Prop 8.6 formula.
- **Generic full-rank outside: OK.** Optionally say it comes from an orchestrator check outside the frozen protocol (three trials at M=30, unconverged Powell search).

## 4. Appendix A paths
All 21 named files exist, and `spectral_route_2026-09/scripts/two_region_*.py` has 33 scripts.
- **A1: OK.** The script output contains all five listed checks.
- **A2, A3, A4, A6, A7, A9, A10: OK.** Each file contains the stated check.
  - A6 (optional): the `orch_lock_check` output is at `spectral_route_2026-09/results/missing_ingredients_orch_lock_check_run1_output.txt`, not beside the script.
- **A5: FIX (minor).** The three scripts fit the cone shapes (1,−4,4), (1,0,0) and (1,−2,0), but none computes Takagi values. The claim x², y², xy, xy is correct; I verified it on 200 random X to 1.1×10⁻¹⁵. Add a check to A1, or cite Reading A §7.11.
- **A8: note.** `b1_J_compat.py` checks J-compatibility. The Γ-even outside statement is `R3_referee.md` item (iv), labelled [I, med-high]: an argument, not a numerical check.

## 5. External references
1. DeWitt, Phys. Rev. 160 (1967) 1113: OK.
2. GHP, NPB 138 (1978) 141: OK.
3. Austermann: OK. Sloan Austermann, PLB 877 (June 2026) 140447 (Crossref, doi.org, INSPIRE record 3153143). No arXiv version.
4. Connes, JMP 36 (1995) 6194: OK.
5. Connes, JHEP 11 (2006) 081: OK (optional: add hep-th/0608226).
6. Barrett 2007: **FIX.** The journal title is: J. W. Barrett, *Lorentzian version of the noncommutative geometry of the standard model of particle physics*, J. Math. Phys. 48 (2007) 012303, arXiv:hep-th/0608221.
7. CCM, ATMP 11 (2007) 991, hep-th/0610241: OK as a bibitem. **FIX its use** for "the classification of \cite{CC2007,CCWhy}". The classification papers, as Finite cites them, are CCWhy and a new entry (Crossref and arXiv verified):
   > A. H. Chamseddine, A. Connes, *Conceptual explanation for the algebra in the noncommutative approach to the standard model*, Phys. Rev. Lett. 99 (2007) 191601, arXiv:0706.3690.
8. Why the Standard Model, JGP 58 (2008) 38: OK (optional: add arXiv:0706.3688).
9. CCvS 2013, JHEP 11 (2013) 132: OK.
10. CCvS 2015, JHEP 11 (2015) 011: OK.
11. Karimi: title OK ("Symmetry Breaking and Proton Decay in Spectral Pati-Salam Model"; Hosein Karimi Khozani; never published in a journal). **FIX:** add "(2019)" and "[hep-ph]".
12. Li, PRD 9 (1974) 1723: OK.
13. Boyle–Farnsworth, NJP 16 (2014) 123027: OK.
14. Cartan (Hermann 1966) and Chevalley (Columbia University Press 1954): OK.
15. Kobayashi–Nomizu Vol. II (1969): OK. Chapter XI is Symmetric Spaces.
16. BDGH: **FIX** the title to "multi-graviton" (hyphenated). NPB 597 (2001) 127 and hep-th/0007220 are OK.
17. Porrati, PRD 78 (2008) 065016, arXiv:0804.4672: bibliographic details OK, but it does not support the sentence (see §6).
18. Coleman–Mandula, PR 159 (1967) 1251: OK.
19. Jacobson–Mattingly, PRD 64 (2001) 024028: OK (optional: add gr-qc/0007031).
20. Abbott et al., ApJL 848 (2017) L13: OK; the bound is −3×10⁻¹⁵ ≤ Δv/v ≤ 7×10⁻¹⁶ (optional: add arXiv:1710.05834).
21. Oost–Mukohyama–Wang, PRD 97 (2018) 124023: OK. The abstract gives |c₁₃|≤10⁻¹⁵.
22. Marshall–Olkin–Arnold (2011): OK.
23. Barvinsky–Vilkovisky, NPB 333 (1990) 471: OK.
24. Peskin–Schroeder: OK.
25. Gorenflo–Vessella, LNM 1461 (1991): OK.
26. Kirsten 2001: bibliographic details OK (copyright line says 2002). **UNVERIFIED** that the book contains the Robin half-line trace: it could not be inspected, and the formula is not in hep-th/0108004. The formula itself is correct, sign included: the agent derived it with ∂_yψ=κψ and y inward. Suggested replacement (Crossref verified):
    > J. D. Bondurant, S. A. Fulling, *The Dirichlet-to-Robin transform*, J. Phys. A 38 (2005) 1505, arXiv:math-ph/0408054, eqs. (3.19) and (3.21), which use the same convention. Alternatively Carslaw–Jaeger, *Conduction of Heat in Solids*, 2nd ed. (1959), §14.2.
27. ALMR, J. Éc. polytech. Math. 6 (2019) 329: OK. Thm 1.7 is three-dimensional, spectral convergence, O(1/m) for the lowest cluster.
28. Jackiw–Rebbi, PRD 13 (1976) 3398: OK.
29. Beenakker, PRL 67 (1991) 3836: OK. It gives E=Δ₀[1−T sin²(φ/2)]^{1/2}.
- **To add:** S. Weinberg, E. Witten, *Limits on massless particles*, Phys. Lett. B 96 (1980) 59 (Crossref verified).
- **CCM locators, all OK** (checked in `ccm_0610241.txt`): Prop 2.11 (l.381–385, the unique maximal subalgebra admitting off-diagonal Dirac operators); Remark 2.19 (l.568, "ensure that the photon will remain massless"); Def 2.20 (l.572, commutes with J_F and C_F, anticommutes with γ_F, order one).

## 6. Attributions to external papers
- **"CCvS obtain the first-order condition from such a vacuum, as a spontaneously broken phase": OK.** CCvS 2013 Sec. VIII (pp. 22 and 26) presents it as a vacuum solution and a "spontaneously broken phase of higher symmetry". The vacuum value sits on Δ, and H=kΔΔ then points along ν_Rν_R.
- **Boyle–Farnsworth: FIX.** Associativity gives order zero and order one plus a new condition with four solution branches. Only one of them reproduces the vanishing of the unwanted entries; the others delete Yukawa entries. Corrected text:
  > "Boyle and Farnsworth recover the effect of the photon condition on the Majorana block, the vanishing of the unwanted off-diagonal entries of \(D_F\), as one of four solution branches of the extra condition that associativity of their extended algebra imposes, but they start from the Standard Model algebra \cite{BoyleFarnsworth}."
- **Karimi, "does not provide a suitable vacuum": OK.** This is his abstract; the local text `a4_khozani.txt` l.485 blames the missing double traces. In §1.3, hedge the follow-on clause:
  > "for constant fields in flat space, Theorem~6.5 explains why its Majorana-shape part cannot be repaired within the spectral action"
- **"Karimi Khozani states [Li's regime]": FIX (precision).** In his eq. (7) he writes 0<−2λ₁<λ₂ (or 0<2λ₁<−λ₂). He states it counterfactually ("if there was a freedom to choose the coefficients"), cites Li as his ref. [19], and his potential (7) still leaves degenerate leptoquarks. Corrected text:
  > "the regime of Li \cite{Li1974}; Karimi Khozani identifies this window (\(0<-2\lambda_1<\lambda_2\) in his eq.~(7)) as what the spectral Pati--Salam potential would need if its coefficients were free, and notes that the spectral action supplies no double-trace term \cite{Karimi}."
- **CCvS local minimum with hand-picked Yukawas: OK.** The claim is in CCvS 2013, not 2015. The Hessian is computed in the Δ-directions (p. 22). The Fig. 1 caption sets k^ν=k^e=1 and k^{ν_R}=k^u=k^d=2, and the vacuum values are Δ=1/√2 and φ=1/2, so Dirac and Majorana values are comparable.
  - Optional: write "local minimum in the Δ-directions".
  - Worth one clause: Karimi says his analysis also covers the composite model, which is in tension with this claim.
- **Li 1974: OK.** Sec. III, the symmetric tensor, eqs. (3.9)–(3.15): a negative single-trace coefficient λ₂ with λ₁+λ₂>0 gives SU(n)→SU(n−1). This is exactly c₂>c₁>0.
- **Cor 5.2, BDGH and Porrati: FIX.**
  - BDGH proves no cross-couplings, i.e. no multiplet, under two-derivative, Poincaré and Pauli–Fierz assumptions. It does not address charge.
  - Porrati proves spin≤2 for massless particles coupled to gravity, and e=0 only for massless fermions of spin≥3/2. He explicitly does not exclude more than one graviton, so he supports neither clause.
  - Corrected text:
    > "Several massless spin-two fields with local, Poincaré-invariant, at most two-derivative interactions and a ghost-free Pauli--Fierz free limit admit no cross-couplings, so they cannot form a nontrivial multiplet of an internal gauge symmetry \cite{BDGH}; a massless particle of helicity \(|h|>1/2\) cannot carry a charge with a Lorentz-covariant conserved current \cite{WeinbergWitten}; and internal symmetries of the S-matrix commute with the Lorentz group \cite{ColemanMandula}."
  - Drop Porrati2008. Weinberg–Witten does not cover gauge currents, so BDGH carries the gauged case.
- **ALMR, Beenakker, Jackiw–Rebbi: OK. Kirsten: UNVERIFIED** (see §5).

## Required fixes (most important first)
1. **Thm 4.2 and its proof** (§2). Finite's forced carrier provably is not the Chamseddine–Connes bimodule (Finite Thm 7.6, Prop 7.7), and Reading A's Prop 3.1 compares three candidates only. Change "finite geometry" to "finite algebra" in the abstract, the conclusion and the closing sentence.
2. **Cor 5.2 physics citation.** Porrati does not support the sentence; replace it with the BDGH, Weinberg–Witten and Coleman–Mandula wording above and add the Weinberg–Witten bibitem.
3. **Main Thm F.** The bag clause overstates (area suppression; bulk plus boundary still prefers spread), and the dichotomy is proved only for the outsides tested.
4. **Rem 7.3.** Boyle–Farnsworth "derive the photon condition" overstates (one branch of four), and "Two refinements are [new]" overstates the Notes.
5. **Abstract, Main Thm D, Thm 6.5 and the conclusion.** State the setting (flat space, constant fields) and the cutoff class of Lemma 6.4.
6. **Rem 5.5 aether coefficients.** State the reduced Planck mass, that these are the programme's own observer field, and the c₃=−c₁ caveat.
7. **Rem 6.6.** The independent check used M=0.3, and 34 of its 40 cutoffs change sign.
8. **Rem 8.8.** The self-contradictory wall-weight sentence (Ψ_f).
9. **Karimi.** Precision in the Prop 6.7 paragraph and the hedge in §1.3.
10. **Bibliography.** Barrett title; BDGH hyphen; Karimi year and [hep-ph]; add Weinberg–Witten; cite CC PRL 99 (2007) 191601 for the classification; replace or augment Kirsten with Bondurant–Fulling.
11. **Minor:**
    - g² normalisation "for three families";
    - the a6 sentence;
    - the orientation-choice clause in Rem 5.5;
    - the Rem 7.7 lead sentence;
    - "same dimensions as" the Finite equalizer;
    - "D5 extended from lines";
    - the A5 and A8 notes;
    - the Austermann priority wording;
    - optional arXiv numbers and "in the Δ-directions".
