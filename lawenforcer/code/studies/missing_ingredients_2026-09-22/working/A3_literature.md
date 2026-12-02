# A3 literature lens: what the literature has for each wall that the corpus lacks (2026-09-22)

Scope: ROOT = <repo>, SR = ROOT\spectral_route_2026-09. Walls as stated in
SR\CANDIDATES_2026-09-22.md sections 5-9 and SR\SUMMARY_2026-09-22_return.md. Every reference below was seen via
WebSearch/WebFetch in this session (arXiv number and/or journal record shown in the result); anything not seen is
marked UNVERIFIED. "Corpus knows" was checked by case-insensitive ripgrep over SR, ROOT\topics, ROOT\canon,
ROOT\audits (not the monolith, not archive). Labels: [E] established (corpus or literature, as cited), [I] my
inference, [S] speculation.

## 1. Headline

- **W-vac is a known, generic wall of spectral Pati-Salam, not a fibre artefact.** Karimi Khozani (arXiv:1905.04533)
  already found that the prescribed spectral PS potential "does not provide a suitable vacuum to break to the standard
  model" and located the cause in the missing double-trace terms (Tr H^2)^2, Tr H^2 Tr Sigma^2 - the same diagnosis as
  the corpus's single-trace theorem (SR\paper_reading_A\sec7_spectral.tex:380-386). The corpus cites the paper only as
  "context" (SR\DYNAMICAL_MODEL_2026-09-18.md:264). Every phenomenological spectral-PS paper found (Aydemir et al.
  1509.01606, 1804.05844, review 2511.07672) ASSUMES the Delta_R(10,1,3) vev. [E]
- **The most useful thing the corpus has not connected: the Lorentzian Connes-Lott-Elsner (CLE) action.** The corpus
  built it for its own triple (SR\RESULTS_2026-09-17_connes_lott_elsner.md, E2/E5: exists, V >= 0, vacuum = the input
  D_F) and then set it aside. Besnard-Brouder (PRD 103 (2021) 035003, arXiv:2010.04960) ran exactly this action to
  one-loop RG for the SM and SM+U(1)_{B-L}: SM Higgs >= 30% too heavy, B-L extension compatible with m_t and m_H for
  1.35 <= rho <= 1.58, with the Dirac-Majorana relative angle entering the scalar mixing. CLE is not of the form
  Tr f(D^dag D), so the single-trace eta = -4 alpha theorem does not apply to it, and its zero set is the gauge orbit
  of the input D_F, so no charge-breaking configuration competes. The vacuum becomes a stable input rather than a
  wrong output. [E for the literature and the corpus's E2/E5; I for the application]
- **What the corpus may have missed conceptually: the fibre is a Goldstone coset.** Isham-Salam-Strathdee (Ann. Phys.
  62 (1971) 98) and Borisov-Ogievetsky (TMP 21 (1974) 1179) treat the metric as the Goldstone field of GL(4)/SO(1,3),
  which is the corpus's fibre. In the coset (CCWZ) construction only the isotropy group H = SO(1,3) acts on matter, and
  the frame group so(6,4) of the coset tangent is not a symmetry. That is a single literature explanation for Fact 1,
  Gate 538's naturality bound, and Stage H/E7 ("the fibre talks to the finite space through Lorentz holonomy only",
  SR\CANDIDATES_2026-09-22.md section 9). It also says what an escape would need: a larger G whose isotropy group
  contains the internal symmetry. None of this is in the corpus (grep: no Borisov, Ogievetsky, Isham-Salam-Strathdee). [I]
- **That escape exists in the literature, and it is the only route found that also gives three families.**
  Kac-Moody cosets E10/K(E10): DHN showed the DeWitt metric is the Cartan metric of gravity's hidden Kac-Moody
  algebra (hep-th/0103094, hep-th/0207267, hep-th/0212256). Meissner-Nicolai (1412.1715, 1804.09606, 2503.13155) and
  Kleinschmidt-Nicolai (1504.01586) put 48 = 3 x 16 SM fermions and the SM group into K(E10), with an SU(3) family
  symmetry. In that construction the internal symmetry acts on metric components along extra directions, not on the
  4D graviton. That is the structure the charged-graviton argument demands. Not in the corpus. [E literature; I for
  the Fact-2 reading]
- **Checked on the corpus's own numbers: gravity-supplied boundary data does not fix W-vac.** In Shaposhnikov-Wetterich-
  type asymptotic safety (0912.0208; Eichhorn et al.), the gravitational term in each quartic beta function is linear
  in that coupling and index-blind. At the fixed point, c* = -B/(32 pi^2 f). The corpus's Stage C coefficients
  (SR\CANDIDATES_2026-09-22.md section 2: vectors (99, -264, 192) g^4; Majorana fermions (-2, +8, -8) per weight w)
  need w > 49.5 g^4 for alpha* > 0 but w < 33 g^4 for eta* > 0. Both cannot hold, for any Yukawa size, at leading
  order and g4 = gR. The literature agrees: Held-Kwapisz-Sartore (JHEP 08 (2022) 122, arXiv:2204.03001) find that in
  SO(10) radiative breaking "Pati-Salam breaking chains cannot be realised since the respective minima are never the
  deepest ones". AS remains the best-developed source of W-EW data (m_H) and W-Yuk data (m_t/m_b). [I, computed; E refs]
- **Fixing the cutoff function by the fermionic entropy (CCvS arXiv:1809.02944) fails quantitatively.** The entropy
  function is h(x) = x/(1+e^x) + log(1+e^-x), so f0 = h(0) = log 2. With the corpus's boundary relation
  g^2 = pi^2/(2 f0), that gives g^2(Lambda) = 7.1 (alpha = 0.57), about 20-25 times the unification value. The
  principle is excluded unless there are roughly 20 times more fermionic degrees of freedom. [I, arithmetic; the
  h formula was read from the paper, Thm 3.4 and section 4]
- **W-Lor and W-obs: the literature formalises the observer; it does not derive it.** In twisted spectral triples
  (Martinetti-Singh arXiv:1907.02485; Nieuviarts arXiv:2402.05839, 2502.18105, 2512.15450; Martinetti arXiv:2603.03216,
  Mar 2026) the twist is implemented by a product of the "timelike" gammas K, and the twisted product is a Krein space.
  That is the corpus's R_n / chi_- structure (SR\paper_reading_A\sec:wick; memory note D_E = chi_- D_L). The choice
  of timelike directions is still data. The observer-as-physical-aether option is sharply bounded: the corpus's own
  Cartan observer action has c1 = 6 f_R^2/M^2 and c3 = 0 (ROOT\audits\FOUNDATION_PROPAGATION_OBSTRUCTIONS_2026-09-07.md
  eqs. 11-14a), and GW170817 requires |c13| <= 1e-15 (Oost-Mukohyama-Wang arXiv:1802.04303). So f_R/M <~ 1e-8, which
  makes the observer non-dynamical in practice. [E + I]
- **Two literature templates would make the observer harmless:** (a) a Stelle-West/Wilczek/Percacci compensator,
  i.e. a symmetry-breaking vector in an internal bundle whose vev is a gauge choice, so there is no physical Lorentz
  violation; (b) locking (Jackiw-Rebbi spin-from-isospin, colour-flavour locking), where a background that breaks
  rotations and an internal group leaves their diagonal unbroken. The corpus knows Stelle-West by name only
  (SR\notes\design_report.md:79) and has neither the compensator reading nor locking. [I/S]
- **The Out(D5) = Z2 check kills a triality route to three.** so(6,4) is a real form of D5, and Out(D5) = Z2, so the
  triality of the exceptional-Jordan routes (Boyle arXiv:2006.16265; Dubois-Violette-Todorov arXiv:1808.08110;
  Furey 1910.08395; Furey-Hughes 2409.17948) cannot act on the fibre's frame algebra. Three from triality requires
  structure (D4, F4, E6) that the fibre does not have. This is consistent with the rank-free theorem. [I, standard
  group theory]

## 2. Findings

### F1. Karimi Khozani 2019: the spectral PS potential has no SM vacuum because double traces are missing
- Statement: For the PS model without the first-order condition (H_L+H_R+M4(C); scalars Sigma (15,2,2), H (10,3,1)+(6,1,1)),
  the potential gives unwanted massless states and negative masses, and leptoquarks and diquarks get identical masses. The paper
  names the missing (Tr H^2)^2 and Tr(H^2)Tr(Sigma^2) terms and the lack of adjoint Higgses. As a remedy it suggests
  adding a real singlet on the diagonal of D. The spectral potential is proton-decay free at tree level.
- Label: [E] (arXiv:1905.04533, seen: abstract plus HTML sections 2-4).
- Corpus: KNOWN as a citation (SR\DYNAMICAL_MODEL_2026-09-18.md:264 "analyses difficulties"; SR\paper_reading_A\main.tex:192;
  SR\MANUSCRIPT_UPDATE_2026-09-18.md:34). Its specific diagnosis (missing double traces) is not connected to the corpus's
  single-trace theorem (SR\paper_reading_A\sec7_spectral.tex:380-386; SR\RESULTS_2026-09-22_krein_sector.md:112).
- Why it matters: W-vac is a known obstruction of spectral PS in general. The programme's eta = -4 alpha is a special case.
  The paper should say so (it strengthens the audit's conclusion and removes any suggestion that the fibre caused it).
- Cheap check: map Khozani's (fundamental) potential onto the corpus's composite slice and confirm the same shape ratio. This is an afternoon.
- Confidence: high.

### F2. Lorentzian Connes-Lott-Elsner action + Besnard-Brouder RG (the unconnected working route)
- Statement: Besnard-Brouder use the CLE action in Lorentzian signature, not the spectral action. For the SM they get
  g_w^2 = g_s^2 = (5/3) g^2 = n/96 and a lambda fixed by the curvature square. The SM Higgs comes out >= 30% too heavy.
  The U(1)_{B-L} extension (complex singlet z, B-L charge 2) fits m_t and m_H for 1.35 <= rho = y_nu/y_t <= 1.58. The
  angle between the Dirac and Majorana matrices enters the mixing coupling lambda_3, and the minimum |z| = |H| = 1 is
  fixed by the action. Related: Besnard, J. Math. Phys. 62 (2021) 012301 (arXiv:1911.01100); Besnard arXiv:2011.02708
  (weak order-one extensions).
- Label: [E] literature (arXiv:2010.04960 HTML v3 read). Application to the programme: [I].
- Corpus: BBB (1611.07062) known. Besnard-Brouder 2010.04960 and Besnard 1911.01100 NOT found (grep). The corpus's own CLE result:
  SR\RESULTS_2026-09-17_connes_lott_elsner.md lines 45-73 (Krein form non-degenerate on the junk; with the Majorana line
  FROZEN, V >= 0 and the vacuum is the input D_F; judged "not an improvement on the spectral action").
- Why it matters: (W-vac) CLE's potential is the norm-square of the curvature modulo junk, so it vanishes exactly on the
  gauge orbit of D_F. If D_F is SM-preserving, the vacuum is SM-preserving and stable. The single-trace theorem does not
  apply because the action is not Tr f(D^dag D). (W-Lor) It is a genuine Lorentzian bosonic action for the finite part,
  which the corpus's S3-LOR says is missing for the spectral action. (W-EW) The literature shows it gives testable
  high-scale relations. The cost is that the vacuum (D_F) is an input. This is honest and matches the audit's option 1,
  but with dynamics and predictions.
- Compatibility: finite-space only, so the charged-graviton argument is untouched. The gauge connection is still an input
  (naturality bound respected). KO-6 reading A is kept (BBB rules already used). The z-freedom must be fixed, and
  Besnard-Brouder show how.
- Cheapest decisive test: rerun scripts\cle_action.py with the (10,1,3) Majorana line unfrozen. Check (i) V >= 0 with zero
  set = the gauge orbit of D_F and no spread/charge-breaking zero, and (ii) the boundary relations. Then run the corpus's
  coupled_running engine with CLE boundary data (PS content) against Besnard-Brouder's SM+B-L numbers.
- Confidence: med-high (the literature result is for SM/B-L, not PS; the PS junk structure might differ).

### F3. The fibre as a Goldstone coset (nonlinear realisations): diagnosis of Fact 1, the naturality bound and Stage H
- Statement: ISS reinterpret the vierbein formalism as a nonlinear realisation of GL(4,R). Borisov-Ogievetsky show that
  requiring simultaneous realisations of the affine and conformal groups uniquely gives Einstein's equations (quote from
  record: "gravitation is a theory of spontaneous breaking of affine and conformal symmetries"). West's E11 programme
  (CQG 18 (2001) 4443, hep-th/0104081) and Glennon-West (arXiv:2004.03363, A1+++ for 4D gravity) extend this to a
  Kac-Moody coset whose level 0 is GL(D)/SO(1,D-1), i.e. the corpus's fibre.
- Label: [E] for the references. The reading "only H = SO(1,3) acts on matter, so the so(6,4) frame group and PS inside
  it are not coset symmetries" is [I] (standard CCWZ logic; CCWZ papers themselves not re-verified here: UNVERIFIED
  citation Coleman-Wess-Zumino / Callan-Coleman-Wess-Zumino, Phys. Rev. 177 (1969)).
- Corpus: NOT found (no Borisov, Ogievetsky, Strathdee, E11, A1+++). The corpus does have the metric-affine reading (Hehl et al.,
  SR\NOTE_2026-09-17_dynamical_routes.md section 2(iii)), which is the same coset from the gauge side.
- Why it matters: this is the most economical answer to "what did we miss". The fibre's tangent-frame structure (so(6,4),
  inertia (6,4), PS as compact part) is kinematic data of a Goldstone manifold. Dynamics built canonically on that
  manifold can only see its isometry and isotropy groups (GL(4) and SO(1,3)). That predicts, before any calculation, every
  wall the corpus hit from the fibre side: E2-NOREACH and Gate 538; Stage H's C_R = -(27/16) 1 (the Lorentz-holonomy
  Casimir); the Stage H claim that any Clifford-compatible gauge action on the fibre is induced from spin(6,4) and acts on V.
  It also names the only structural escape: enlarge G so that H contains the internal group (F4, F7).
- Cheapest test: none needed for the diagnosis. To use it, write the CCWZ Maurer-Cartan form for GL(4)/SO(1,3) and confirm
  the H-connection is so(1,3)-valued (a few lines). Then state in the paper that the PS selection is "type-matching of a
  frame algebra", as Fact 2 already says (SR\notes\design_report.md:29).
- Confidence: high (diagnosis); the escape routes are separate questions.

### F4. Twisted spectral triples: the literature's version of the programme's observer (W-Lor, W-obs)
- Statement: Twisting a Euclidean spectral triple gives a Lorentzian fermionic action: Weyl and Dirac equations in Lorentzian
  signature, invariant under a Lorentz action (Martinetti-Singh, J. Noncommut. Geom. 16 (2022) 513, arXiv:1907.02485).
  Nieuviarts builds the passage from twisted to pseudo-Riemannian spectral triples inside an almost-commutative triple
  (arXiv:2402.05839, 2502.18105 v3, 2512.15450 v2 May 2026). The twist is implemented by K, a product of the
  "timelike" gammas, with Krein product <.,K.> (2502.18105 sections 2.2, 3.4). Martinetti (arXiv:2603.03216, Mar 2026) shows
  the minimally twisted SM's twisted product is a Krein space. Devastato-Martinetti (MPAG 20 (2017) 2, arXiv:1411.1320)
  claim a "spontaneous breaking from a pre-geometric Pati-Salam model to the almost-commutative geometry of the SM" induced
  by the spectral action through a twisted first-order condition, with scalar and vector Higgs-like fields. This builds on
  the grand symmetry of Devastato-Lizzi-Martinetti (JHEP 01 (2014) 042, arXiv:1304.0415), which mixes spin and gauge
  degrees of freedom.
- Label: [E] references; "K = the programme's R_n/chi_-" is [I]; "the time direction is still data" is [I] (K requires
  choosing which gammas are timelike; the abstract language of "emergence" did not show a dynamical selection).
- Corpus: DFLM 1710.04965, Filaci-Martinetti 2301.08346 and 2103.15643 are known (SR\paper_reading_A\main.tex:191;
  SR\NOTE_2026-09-17_dynamical_routes.md:19 "possibly a natural home for the (6,6) reading; speculative"). Grand symmetry
  1411.1320 is known in ROOT\audits\EXTERNAL_LITERATURE_MECHANISM_REVIEW_v94.md:120-131 (monolith context, judged "not
  ready-made"). Martinetti-Singh, Nieuviarts and 2603.03216 were NOT found.
- Why it matters: (W-Lor) the literature has a working Lorentzian fermionic action from a twist, and a Krein-space SM.
  The corpus's "finite Wick rotation fixed by the observer" is the same mechanism and can cite it. (W-vac) The grand-symmetry
  twist is the only NCG paper found that claims a dynamical PS -> SM breaking from a spectral action. It has not been
  tested against the corpus's composite slice. (W-obs) No paper found derives the timelike direction; the observer stays an axiom.
- Cheapest test: (1) identify the corpus's twisted extension (SR\TWISTED_EXTENSION_2026-09-21.md) with the
  Devastato-Martinetti grand-symmetry twist, or show it differs. (2) Evaluate the corpus's Stage-G shape coefficient for
  the grand-symmetry twisted action; the structural theorem predicts eta/alpha = -4 again if it is Laplace-type
  Tr f(D_rho^dag D_rho).
- Confidence: medium.

### F5. Gravi-GUTs, extended Plebanski and spontaneous soldering: the dynamical selector field and the connection as fundamental (W-gauge, W-obs, W-vac)
- Statement: Smolin (PRD 80 (2009) 124017, arXiv:0712.0977) extends Plebanski to a group G containing the local Lorentz
  group and avoids Coleman-Mandula "because the theory has no global spacetime symmetry". Lisi-Smolin-Speziale (J. Phys. A 43
  (2010) 445401, arXiv:1004.4866; abstract read) have a gauge field in g that breaks spontaneously to Lorentz + Yang-Mills
  + complement. They recover gravity, YM and Higgs, with all low-energy couplings functions of one parameter and the Higgs
  vev. The precise statement that the complement components are the Higgs is UNVERIFIED beyond the abstract. Other
  examples: Nesti-Percacci SO(3,11) (PRD 81 (2010) 025010, arXiv:0909.4537); Krasnov Spin(11,3) (J. Math. Phys. 63 (2022)
  031701, arXiv:2104.01786: one generation including Lorentz spin = a real 64 semi-spinor); Percacci "Spontaneous soldering"
  PLB 144 (1984) 37 and "The Higgs phenomenon in quantum gravity" NPB 353 (1991) 271; Wilczek PRL 80 (1998) 4851
  (hep-th/9801184, metric from gauge structure + volume by SSB); Stelle-West PRD 21 (1980) 1466 (the Goldstone field is
  a point of an internal AdS space); Chamseddine-Mukhanov JHEP 11 (2013) 095 (arXiv:1308.3199: only the Lorentz or AdS
  tangent groups are consistent); review Krasnov-Percacci arXiv:1712.03061. The literature form of Fact 2 is
  Boulanger-Damour-Gualtieri-Henneaux NPB 597 (2001) 127, hep-th/0007220: no consistent cross-coupled multi-graviton
  theory with at most two derivatives.
- Label: [E] references; the application is [I].
- Corpus: Nesti-Percacci, Stelle-West, MacDowell-Mansouri, Porrati 2008, Weinberg-Witten and Coleman-Mandula are known
  (SR\notes\design_report.md:29,49,79-86). The design critique (4D) rejects a Spin(7,7) gravi-GUT because gauging the
  whole group puts V in the vector. Smolin 0712.0977, Lisi-Smolin-Speziale, Krasnov 2104.01786, Wilczek, Percacci 1984/1991,
  Chamseddine-Mukhanov 1308.3199 and Boulanger et al. were NOT found (Krasnov 2209.05088 appears in
  ROOT\audits\GATE761B_ENLARGED_PARENT_INVOLUTION_SCREEN_AUDIT.md:127 in another context).
- Why it matters: this family reverses the programme's direction. The connection (of a big group, on an internal bundle)
  is fundamental and the metric/observer is a Higgs/soldering field. That addresses (W-gauge) the connection being an
  input under the naturality bound: it is the fundamental variable, not derived from g. (W-obs) The selector field that
  picks Lorentz x internal is the frame, with a dynamical action. In Stelle-West/Wilczek form, its internal direction is
  a gauge choice (unitary gauge), so there is no physical Lorentz violation. That is the harmless version of the corpus's
  R_n: the corpus's local uniqueness theorem ("stabiliser of R_n is PS only at lambda = -1/2") becomes a Nesti-Percacci-type
  vacuum-stabiliser statement.
- Compatibility: requires the internal bundle to be separate from V (Fact 2). As in Nesti-Percacci, the internal vector
  space is abstract and soldered only through its 4D part. So the programme could keep its (6,4)/PS algebra only as the
  internal frame of an abstract rank-10 bundle, which is the design critique's recommended "separate gauge bundle".
- Cheapest test: write a Stelle-West-type compensator R(x) in SO(6,4)/(SO(6)xSO(4)) on a SEPARATE rank-10 bundle with a
  gauged SO(6,4) and check the kinetic signs of the 24 eaten non-compact vectors. The Killing form is indefinite, so the
  literature expects ghosts unless the action is MacDowell-Mansouri-like (non-propagating). This is short algebra with the
  corpus's existing so(6,4) generators.
- Confidence: medium.

### F6. Asymptotic safety as a supplier of scalar-sector boundary data (W-vac negative; W-EW, W-Yuk positive)
- Statement: Shaposhnikov-Wetterich (PLB 683 (2010) 196, arXiv:0912.0208): a positive gravity-induced anomalous dimension gives
  lambda a fixed point at zero, hence m_H ~ 126 GeV. Eichhorn-Held (PRL 121 (2018) 151302, arXiv:1803.04027): a
  hypercharge fixed point and a top/bottom mass difference. Eichhorn-Hamada-Lumma-Yamada (PRD 97 (2018) 086004,
  arXiv:1712.00319): quartics become irrelevant or predicted. Wetterich-Yamada (PLB 770 (2017) 268, arXiv:1612.03069):
  a resurgence mechanism for the hierarchy. Held-Kwapisz-Sartore (JHEP 08 (2022) 122, arXiv:2204.03001): SO(10)
  radiative breaking, where PS chains are never the deepest minima.
- Computed check [I]: take beta_c = f c + B_c/(32 pi^2) for c in {alpha, eta, kappa}, with the gravitational f universal
  across quartic invariants (linear, index-blind: gravity cannot contract internal indices at linear order in the coupling;
  literature statement of universality UNVERIFIED in this session). Use the corpus's composite-slice one-loop coefficients
  (SR\CANDIDATES_2026-09-22.md section 2 table: vectors 99, -264, 192 in g^4; Majorana fermions -2, +8, -8 per w = kappa_c^4 b).
  Then alpha* > 0 requires w > 49.5 g^4 and eta* > 0 requires w < 33 g^4. They are incompatible for any w, at leading order
  in 1/f, for g4 = gR. So a Shaposhnikov-Wetterich fixed point cannot make the SM-preserving rank-one shape the minimum
  on the composite slice.
- Corpus: NOT found (no Shaposhnikov, Wetterich, Eichhorn, asymptotic safety in SR; "asymptotic safe" once in
  ROOT\audits\PQ_UV_COMPLETION_2026-09-07.md:429, a different context).
- Why it matters: it closes one natural "gravity supplies the boundary data" hope for W-vac cheaply, and it matches HKS's
  SO(10) finding. For W-EW (m_H) and W-Yuk (m_t/m_b, alpha_Y) AS is the most developed literature route that turns
  gravity into scalar and Yukawa boundary data. It is compatible with the programme's "gravity half" (join) only as ordinary
  4D metric gravity, not through the fibre.
- Cheap confirm/refute: redo the check with g4 != gR and the full quartic tensor (the corpus's coupled_running engine
  already has it). Also benchmark that engine on one HKS SO(10) point (validation plus physics).
- Confidence: medium (leading order; universality assumption).

### F7. Kac-Moody hidden symmetry (DHN, K(E10)): three families and the SM group from a gravitational coset (W-gen, W-gauge, Fact 2)
- Statement: DHJN (PLB 509 (2001) 323, hep-th/0103094), DHN (PRL 89 (2002) 221601, hep-th/0207267: a small-tension
  expansion of D=11 sugra is null geodesic motion on E10/K(E10)), DHN (CQG 20 (2003) R145, hep-th/0212256: billiards).
  Meissner-Nicolai (PRD 91 (2015) 065029, arXiv:1412.1715): the 48 spin-1/2 fermions of N=8 sugra after removing 8
  goldstinos are 3 x 16 SM fermions, after a U(1) deformation. Kleinschmidt-Nicolai (PLB 747 (2015) 251, arXiv:1504.01586):
  the deformation lies in K(E10), not SU(8). Meissner-Nicolai (PRL 121 (2018) 091601, arXiv:1804.09606): SU(3)_c x SU(2)_w
  x U(1)_Y with a family SU(3)_f, predicting charged massive gravitinos. Meissner-Nicolai (arXiv:2503.13155, 2025; JHEP
  08 (2025) 054 by title match on Springer): the full SM group embedded in a quotient of K(E10).
- Label: [E] references. The "DeWitt metric = Cartan-Killing metric on the Cartan subalgebra" is standard DHN content that
  I did not re-read in this session (UNVERIFIED wording). The Fact-2 reading is [I]: in this construction SU(8) ⊂ K(E7)
  acts on the internal-direction metric and form components, and the 4D graviton is neutral. Charged fields are
  spin-3/2 (gravitinos), not spin-2.
- Corpus: NOT found (the only "E10" hit is ROOT\topics\STRONG_CP_DENOTE_v94.md:70, a different use).
- Why it matters: it is the only literature route in which (a) the number 3 comes with the SM group from the compact
  subgroup of a gravitational coset, and (b) internal charges sit on metric components along extra directions, which is
  exactly what the corpus's Fact 2 says a consistent version must do. It is the natural "bigger fibre" generalisation of
  Y = Lor(T*X) in the language of F3.
- Compatibility: low-medium. It needs the E10 / 11D embedding and replaces the 4D fibre by a Kac-Moody coset. The PS group
  and KO-6 reading are not part of it.
- Cheapest test: read 2503.13155 for whether "3" is forced (56 = 8 + 48 of SU(8)) or chosen. Then ask whether the 4D
  analogue (the A1+++ coset of Glennon-West 2004.03363, level 0 = the corpus's fibre) has a compact subalgebra containing
  so(6)+so(4) or a family SU(3). This is a low-level decomposition, doable with the corpus's sympy tools.
- Confidence: medium on relevance, low on near-term payoff.

### F8. Physical observer fields: aether/khronon bounds and loop percolation (W-obs)
- Statement: Einstein-aether (Jacobson-Mattingly PRD 64 (2001) 024028, gr-qc/0007031); khronon/healthy Horava
  (Blas-Pujolas-Sibiryakov PRL 104 (2010) 181302, arXiv:0909.3525). GW170817/GRB170817A give -3e-15 < c_T - 1 < 7e-16
  (Abbott et al. ApJL 848 (2017) L13, arXiv:1710.05834), which implies |c13| <= 1e-15 (Oost-Mukohyama-Wang PRD 97 (2018)
  124023, arXiv:1802.04303). Collins-Perez-Sudarsky-Urrutia-Vucetich (PRL 93 (2004) 191301): a Planck-scale preferred
  frame coupled to matter percolates O(1) Lorentz violation through loops unless fine-tuned. Balakin-Kiselev (Universe
  2020, arXiv:2005.02058) obtain an aether from spontaneous colour polarisation.
- Corpus: partially KNOWN. ROOT\audits\FOUNDATION_PROPAGATION_OBSTRUCTIONS_2026-09-07.md eqs. (11)-(14a) derive the
  corpus's positive Cartan observer action as a c1-only aether, c1 = 6 f_R^2/M^2, c3 = 0, c_T^2 = 1/(1-c1-c3). It cites
  Jacobson 0801.1547 and notes "requiring a common light cone requires c1+c3=0" as a matching condition, "not an
  observational bound". The GW170817 bound, the khronon, and Collins et al. were NOT found.
- Why it matters [I]: the observational bound turns the audit's matching condition into a number, f_R/M <= ~1.3e-8. A
  dynamical observer of the corpus's own Cartan type is non-propagating in practice. The observer also supplies the
  matter complex structure (framed observer) and the Wick rotation, so it couples to matter. Collins et al. then say
  loop-level Lorentz violation in matter is generic. The framed observer's spatial axis is worse: it breaks rotations,
  which are bounded far more tightly (Kostelecky-Russell data tables: UNVERIFIED in this session). So the observer must be
  either an internal/gauge compensator (F5) or locked (F9). A physical preferred frame is excluded at the precision the
  programme would need.
- Cheapest test: plug c1 = 6 f_R^2/M^2 into |c13| <= 1e-15, which gives f_R/M <= 1.3e-8, and record it. Then check whether
  any corpus claim uses a propagating R_n.
- Confidence: high for the bound arithmetic; medium for the physical-coupling inference.

### F9. Locking templates: an internal symmetry aligned by a spatial frame without breaking isotropy (W-obs, framed observer)
- Statement: Jackiw-Rebbi (PRL 36 (1976) 1116) and Hasenfratz-'t Hooft (PRL 36 (1976) 1119) show that isospin becomes
  spin when a background breaks SO(3)_space x SU(2)_iso to the diagonal. Colour-flavour locking (Alford-Rajagopal-Wilczek,
  NPB 537 (1999) 443, hep-ph/9804403) breaks SU(3)_c x SU(3)_L x SU(3)_R to the diagonal, with a modified unbroken
  electromagnetism. In gauge-flation (Maleknejad-Sheikh-Jabbari arXiv:1102.1513) an SU(2) gauge background locked to
  spatial rotations keeps the cosmology isotropic.
- Label: [E] references; application [S].
- Corpus: Jackiw appears only in ROOT\audits\GATE753B_GEOMETRIC_ACTIVATION_NOFIT_DRAFT.md:58 (not checked for context);
  no locking mechanism was found in SR.
- Why it matters: the framed observer's rotation generator is identified with Q_em + (1/2)(B-L) + a colour Cartan (memory
  note; SR\RESULTS_2026-09-18_framed_observer.md). That is the algebraic signature of locking: the physical unbroken
  "rotation" is a diagonal of a spacetime rotation and an internal charge. If the programme's framed observer is read as
  a locked vacuum, spatial isotropy survives in the diagonal and the axis is not a physical anisotropy.
- Cheapest test: compute the stabiliser of (n, axis, J) inside SO(3)_space x PS and check that it contains a diagonal
  SO(3) or at least a diagonal SO(2) that includes Q_em. Group theory with the corpus's generators.
- Confidence: low-medium.

### F10. Ultralocal / strong-coupling / electric-Carroll gravity: the literature meaning of "pointwise superspace" (W-obs, dynamics of the fibre)
- Statement: Isham (Proc. R. Soc. A 351 (1976) 209); Pilati strong-coupling quantum gravity I-III (PRD 26 (1982) 2645;
  PRD 28 (1983) 729; PRD 31 (1985) 241). Henneaux-Salgado-Rebolledo (JHEP 11 (2021) 180, arXiv:2109.06708, section 8):
  "the electric-type contraction, where spatial gradients are dropped in H, is the strong coupling limit, or zero
  signature limit defined long ago, which are relevant to the BKL behaviour". Neighbouring points decouple, and each point
  evolves under the DeWitt kinetic metric.
- Corpus: NOT found (the corpus's "ultralocal" hits are lattice-measure usages, e.g. ROOT\canon\CONSTRUCTION_CORRECTIONS_2026-09-07.md:38).
- Why it matters [I/S]: it gives a derived dynamics for the pointwise fibre: geodesic or billiard motion on DeWitt
  superspace, near singularities, i.e. where the design critique says "pointwise superspace fixes kinematics". A Carroll
  structure carries a canonical vector field (the kernel of the degenerate metric). So in the strong-coupling regime a
  natural observer exists, which Gate 603 forbids only for non-degenerate Lorentzian jets [S]. Caveat: the ultralocal
  DeWitt metric acts on SPATIAL 3-metrics (lambda = -1 in the corpus's convention), not the corpus's 4D fibre metric at
  lambda = -1/2.
- Cheapest test: write the corpus's fibre G_{-1/2} on 4D metrics restricted to a lapse/shift split and compare with the
  3-metric supermetric plus lapse/shift terms. The corpus's congruence dictionary (expansion -> 1/4 lapse + 3/4 conformal)
  should reproduce the strong-coupling Hamiltonian constraint.
- Confidence: low-medium.

### F11. Fixing the cutoff function by second quantisation (CCvS entropy) gives the wrong gauge coupling (W-gauge)
- Statement: CCvS (arXiv:1809.02944; CMP, DOI 10.1007/s00220-019-03297-8, seen on Springer's listing): the von Neumann entropy of
  the second-quantised fermion KMS state equals Tr h(beta D) with h(x) = x/(1+e^x) + log(1+e^-x) = log 2 - x^2/8 + ...
  (paper Thm 3.4 and section 4, read from the PDF). Follow-up: Dong-Khalkhali-van Suijlekom arXiv:1903.09624 (chemical potentials).
- Computed [I]: the scale-invariant (a4) weight is f0 = h(0) = log 2. The corpus's relation g^2 = pi^2/(2 f0) (SR\CANDIDATES
  section 2) then gives g^2(Lambda) = pi^2/(2 ln 2) = 7.12, alpha = 0.57, versus about 0.3 needed. With g^2 = 6 pi^2/(f0 C)
  one would need C about 20-25 times larger (about 60-75 families at C = 4 per family), using g^2(Lambda) = 0.28 as in the corpus.
- Corpus: NOT found.
- Why it matters: it is the only principled choice of f found, and it fails on the numbers. So "the cutoff function is an
  input" stays, and the programme should not look to the entropy principle for W-gauge.
- Confirm: check factor-2 conventions (real vs complex H, J-doubling) in the CCvS normalisation. At most a factor 2-4
  changes, not 20.
- Confidence: medium-high.

### F12. Exceptional/division-algebra three-family routes, and why the fibre cannot host them (W-gen)
- Statement: Dubois-Violette-Todorov (NPB 938 (2019) 751, arXiv:1808.08110: J3(O) for three generations, F4 containing colour
  SU(3) and an "electroweak" SU(3)); Boyle (arXiv:2006.16265, v2 Jun 2026: one generation = tangent space of the complex
  octonionic plane, three from SO(8) triality); Boyle-Farnsworth (NJP 22 (2020) 073023, arXiv:1910.11888: Jordan geometry
  gives SM + 3 nu_R + complex scalar + U(1)_{B-L}, natural PS extension); Furey (PLB 785 (2018) 84, arXiv:1910.08395);
  Furey-Hughes (arXiv:2409.17948, PLB 2025: third generation merged into scalars); Gillard-Gresnigt (EPJC 79 (2019) 446,
  arXiv:1904.03186, sedenions); Farnsworth (arXiv:2506.21496, nonassociative spectral geometry, G2xG2); Krasnov
  (arXiv:2104.01786). Weinstein's Geometric Unity (self-published draft 1 Apr 2021, not on arXiv) and Nguyen-Polya's
  "A Response to Geometric Unity" (23 Feb 2021, author site) are prior art for Y^14 only.
- Computed [I]: so(6,4) is a real form of D5 and Out(D5) = Z2. So no triality or other Z3 acts on the fibre's frame algebra,
  and a triality mechanism cannot be imported. The 27 of E6 = 16 + 10 + 1 under Spin(10) x U(1) is a curious match to the
  corpus's (spinor 16, fibre tangent 10, singlet), and to the design critique's Alternative 4B (10-plet metric-valued Higgs).
  But in E6 GUTs the 27 is all fermions, so the match conflicts with spin-statistics [S].
- Corpus: Furey 2312.14207 and Krasnov 2209.05088 appear in ROOT\audits\GATE761B_ENLARGED_PARENT_INVOLUTION_SCREEN_AUDIT.md:127-140.
  GU is known (SR\notes\orchestrator_notes.md:59, design_report.md:85). The others were NOT found.
- Why it matters: it confirms the rank-free theorem from the other side. Three generations need an exceptional or triality
  structure (or K(E10), F7) that the fibre does not contain.
- Confidence: high for Out(D5) = Z2; low for any positive use.

### F13. Smaller items
- Chamseddine-Connes, Resilience (JHEP 09 (2012) 104, arXiv:1208.1030): KNOWN (SR\RESULTS_2026-09-21_canonical_higgs.md:7). [E]
- Aydemir-Minic-Sun-Takeuchi (IJMPA 31 (2016) 1550223, arXiv:1509.01606), Aydemir et al. (JHEP 09 (2018) 117,
  arXiv:1804.05844), Aydemir review (arXiv:2511.07672, Nov 2025: "breaking ... proceeds through the SM singlet within
  Delta_R(10,1,3), acquiring a VEV", assumed, no potential analysis). NOT in corpus. Relevance: confirms that the
  literature assumes the vacuum. [E]
- Dabrowski-D'Andrea-Sitarz (LMP 108 (2018) 1323, arXiv:1703.05279: classify D_F with H a self-Morita bimodule of the
  Clifford algebra, "fermions as internal forms"); Dabrowski-Sitarz (JHEP 02 (2019) 068, arXiv:1806.07282: the Hodge duality
  condition requires massive neutrinos and quark/neutrino mass-mixing). Relevance: W-Yuk. The fibre supplies exactly Clifford
  data C- = M4(C), C+ = M2(H) (memory note Q3), so the Hodge-duality condition is a candidate new constraint on the derived
  D_F. The constraint's exact content was not read (see section 3). Kurkov-Lizzi (PRD 97 (2018) 085024, arXiv:1801.00260):
  Clifford structures give extra colour-weak scalars. NOT in corpus. [E refs; I relevance]
- Iochum-Levy-Vassilevich (CMP 316 (2012) 595, arXiv:1108.3749: spectral action beyond weak field; decays as 1/p^4 in the
  UV) is literature precedent for the corpus's Stage A (the exact spectral action is monotone; heat-kernel vacua sit at the
  cutoff). NOT in corpus. [E; relation I]
- van Nuland-van Suijlekom (JHEP 05 (2022) 078, arXiv:2107.08485): one-loop counterterms of the spectral action are "of the
  same form" (spectral). This means one-loop quantisation of the spectral action does NOT generate a new multi-trace
  principle; it is consistent with the corpus's closure of the single-trace route. [E; I]
- Dirac ensembles/random NCG (Barrett-Glaser J. Phys. A 49 (2016) 245001, arXiv:1510.01377; review arXiv:2512.08694;
  arXiv:2601.14141; arXiv:2609.19898, Sep 2026): multi-trace actions arise naturally when D itself is integrated over. In
  that setting a vacuum is a saddle including the measure on the space of D_F [S: for the corpus's cone, the measure
  likely disfavours the lower-dimensional rank-one stratum, i.e. the wrong direction].
- MPP (Froggatt-Nielsen PLB 368 (1996) 96, hep-ph/9511371): known to the corpus via Haba et al. 1608.00087
  (SR\paper_reading_A\main.tex:203). As a W-vac selector MPP only enforces degeneracy of competing vacua, not SM preference. [I]
- Vilkovisky (NPB 234 (1984) 125, unique effective action): the natural home of "DeWitt metric as field-space metric". The
  corpus's Stage E/F pullback-metric covariant Hessian is a Vilkovisky-DeWitt-type construction. It would remove the
  "Landau-gauge CW; gauge-independent comparison is a later obligation" caveat (SR\CANDIDATES section 3). NOT in corpus. [E ref; I]
- Bars-Steinhardt-Turok (PRD 89 (2014) 043515, arXiv:1307.1848): Higgs and conformal factor in one Weyl-invariant
  multiplet. The corpus's conformal mode sits on the negative (weak/Higgs) block of the fibre ((6,4) inertia; join:
  "weak = Higgs half"), and BST's wrong-sign conformal factor + Higgs doublet with SO(1,1)/SO(4,2)-type field space is
  structurally the same sign pattern [S]. NOT in corpus.

## 3. Top 8 by expected value for this programme

1. **F2, Lorentzian CLE + Besnard-Brouder RG.** It addresses W-vac, W-Lor and W-EW at once, using machinery the corpus already
   has (scripts\cle_action.py). It evades the single-trace theorem by construction and has a literature precedent with a
   viable m_H. The cost is "vacuum = input D_F", which the audit already concedes, but here the input is dynamically
   stable. It is the fastest route to a Lorentzian model with numbers.
2. **F3, the fibre as a Goldstone coset (ISS, Borisov-Ogievetsky, E11/A1+++).** It costs nothing and explains Fact 1,
   Gate 538, E2-NOREACH and Stage H together. It tells the authors exactly which structural change could ever work (the
   isotropy group must contain the internal group). It is the best answer to "what did we miss" and should go into the paper.
3. **F4, twisted triples = the observer (Martinetti-Singh, Nieuviarts, 2603.03216, grand symmetry 1411.1320).** It gives W-Lor
   literature support for D_E = chi_- D_L, and the grand symmetry is the only NCG claim of dynamical PS -> SM breaking.
   One cheap run with the corpus's Stage-G machinery decides whether it evades eta = -4 alpha. The single-trace theorem
   predicts it does not, which would be worth recording.
4. **F5, gravi-GUT / extended Plebanski / spontaneous soldering (Smolin, LSS, Krasnov, Percacci, Wilczek, Stelle-West).**
   This is the only family with a dynamical selector field whose vev is gauge (a harmless W-obs), a fundamental connection
   (W-gauge), and Higgs plus couplings from one parameter (LSS). It is compatible with Fact 2 only if the bundle is abstract,
   which matches the design critique's separate-bundle recommendation. Its first test (ghosts in the 24 eaten non-compact
   vectors) is short.
5. **F8 + F9, observer phenomenology and locking.** A cheap, decisive bound (f_R/M <= 1.3e-8 from |c13| <= 1e-15 on the
   corpus's own aether coefficients) plus a positive template (locking) for keeping the framed observer isotropic. It
   converts the vague W-obs into two checkable statements.
6. **F6, asymptotic safety boundary data.** It is already partly decided negatively for W-vac by the arithmetic above and
   by HKS 2204.03001, which is valuable because it closes a tempting route. It remains the best literature source of
   m_H and m_t/m_b if the programme adopts vacuum-as-input and needs W-EW/W-Yuk data.
7. **F7, K(E10) (DHN, Meissner-Nicolai 2025).** This is the only route to 3 = number of families plus the SM group from a
   gravitational coset, and it realises Fact 2's requirement (internal charges on extra-dimensional metric components,
   neutral graviton). Payoff is high but the cost and incompatibility with the 4D fibre are high too. The first step
   is reading plus a low-level decomposition of A1+++.
8. **F10, ultralocal / Carroll gravity.** It gives the "pointwise superspace" claim a literature dynamics and may supply a
   natural vector field in the Carrollian regime (against Gate 603's premise of non-degenerate jets). It is speculative
   but cheap to state and check against the congruence dictionary.

Honourable mentions: F11 (entropy spectral action, already decided negatively: g^2 = 7.1); F13 Dabrowski-Sitarz Hodge
duality as a candidate W-Yuk constraint on the derived D_F; F1 (cite Khozani's double-trace diagnosis explicitly).

## 4. Asked to check but could not (and why)

- Aydemir-Minic-Sun-Takeuchi 2015 "Higgs mass, superconnections and TeV-scale LR model" (arXiv:1409.7574 from memory):
  not searched. UNVERIFIED.
- The CCvS PS potential's vacuum-alignment analysis of the (10,1,3) in 1507.08161 beyond what the corpus holds: not re-read.
  No independent paper on (10,1,3) alignment in the spectral PS potential was found besides Khozani.
- The Jordan-geometry PS paper (Boyle-Farnsworth 1910.11888): abstract only. Whether its scalar potential differs from
  single trace was not checked. *31 Oct (Test JOR, `../../untested_corners_2026-10-31/NOTE.md` §5): the paper defines no action; under the natural completion the potential is a function of spec D_F, in the single trace's class.*
- The Devastato-Martinetti grand-symmetry breaking: abstract only. Whether the PS -> SM breaking is a minimum of the twisted
  action or imposed was not established from the abstract.
- Nieuviarts: only 2502.18105's structure (K = product of timelike gammas) was read, not whether K's choice is dynamical.
- Franco-Eckstein causality (CQG 30 (2013) 135007, arXiv:1212.5171; Eckstein-Franco two-sheeted causality arXiv:1502.04683):
  verified as references. Their bearing on W-Lor (causality constraints on the finite D) was not analysed. Barrett 2007
  (J. Math. Phys. 48 (2007) 012303, hep-th/0608221: Lorentzian SM with KO-dim 6) is verified; it is in the monolith
  bibliography (ROOT\audits\SUBMISSION_READINESS.md:19) but not in SR.
- Universality of the gravitational contribution to multi-field quartic beta functions: argued, not verified from a paper
  this session (F6).
- Lisi-Smolin-Speziale: which components become the Higgs was not verified beyond the abstract.
- Kostelecky-Russell data tables (rotation-violation bounds) and CCWZ 1969: cited from memory, UNVERIFIED this session.
- Dabrowski-D'Andrea-Sitarz: the explicit constraints on D_F were not read.
