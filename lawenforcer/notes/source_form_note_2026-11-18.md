# Scoping SF: the source side of Theorem A (18 Nov 2026)

Author, 18 Nov, with an external referee report on S8: "lets take them into consideration and work on any points
around theorem A that they highlighted". The report's points on Theorem A: §3.2 (its premise (A5) is close to its
conclusion; Theorem B should lead), §3.3 (the identification of the internal form with a Feynman-gauge kinetic form is
gauge dependent), and the routes §4.1 (replace (A5) by coupling to the conserved translation current), §4.2 (fix
λ = −½ on shell through the exchange amplitude), §4.3 (drop irreducibility), §4.5 (an economy principle).

**Status: scoping, REFEREED 18 Nov (`working/REFEREE_SF.txt`, MAJOR REVISION). `DISPOSITIONS_SF.txt` takes
precedence over this note. The body below is as refereed and is NOT corrected: SF1 and SF2 stand (SF1 is now proved,
for n ≥ 4), but §0 bullets 2 and 4, the last sentence of §3, and §5 overclaim, and §6 items 1 and 3 are withdrawn as
drafted.** Originally: scoping, exploratory, not registered, unrefereed. Script `working/sf_check.py`, output
`sf_check_output.txt`. Tags: [C] computed here; [H] hand argument; [R] the record; [L] literature from memory; [I] my
inference. My hand arguments in this line were wrong several times this week; nothing here goes into S8 before a
referee has read it. A characterisation under premises, not a claim about nature.

## 0. Result

- **The referee's §4.2 holds, in a stronger form than asked** [C]. Among *all* bilinear forms on the source space
  Sym²V, with no symmetry or invariance assumed, exactly one restricts on the conserved sources at every null k to the
  helicity-sum residue of a massless spin-two exchange. It is the DeWitt form with parameter −1/(n−2), and its inverse
  is G₋½. Checked for n = 4, 5, 6. In n = 4 it is G₋½ itself, signature (6,4).
- **(P) has an on-shell meaning** [H, C]. For a nondegenerate form B with inverse Q on the sources, the gauge plane is
  null exactly when the exchange between conserved sources has rank dim T − 2 dim P_k, the number of physical states.
  So the premise (N3a) of S8 is a statement about a gauge-invariant quantity, not about a gauge.
- **The referee's §4.3 does not go through** [C]. Irreducibility cannot be dropped in favour of the exchange form. A
  Maxwell field with a two-form passes the source-side condition, with ranks 2 and 1, and its gauge plane is not null.
  It is then excluded only by parity (S8 Prop. 3.5), by irreducibility, or by the premise of §4.1.
- **The referee's §4.1 works as a replacement for (A5), and is still a premise** [H]. If the sources of the internal
  field are values of conserved Noether currents of the spacetime and internal symmetries, a count leaves only the
  symmetric translation current in dimension ten, and conservation gives the gauge planes k⊙V by duality. The premise
  names Poincaré symmetry and universality, not the metric. It is closer to Weinberg's and Deser's arguments than to
  a restatement of the conclusion, but it is not derived.
- **Nothing here lowers an input of the programme.** The result is about how S8 states its premises.

## 1. What the record already had [R]

- The inverse of G_λ is the DeWitt form on upper-index tensors with λ′ = −λ/(1+Dλ); G_λ is self-inverse iff λ = 0 or
  λ = −2/D; "the de Donder propagator numerator is co-G_{−1/(D−2)}"
  (`../double_copy_scoping_2026-10/NOTE.md` l.180–183, computed for D = 3 to 6).
- "The value of λ is invisible on shell" (S8 Remark 2.9; gauge-metric paper §10).
- S8 Lemma 4.12: for a Feynman structure, the on-shell gauge plane is null iff the rank does not drop on shell.
- Not in the record: the uniqueness statement of §2 below, the duality of §3, and the source-current premise of §5.
  Searched by keyword (vDVZ, exchange amplitude, conserved source, self-inverse, universal coupling, stress tensor)
  in SPEC, BIG, S8, the gauge-metric paper and the notes.

## 2. The exchange form [C]

Setting. V = R^{1,n−1}. Fields h_{μν}, sources T^{μν}, pairing ⟨h,T⟩ = h_{μν}T^{μν}. For a covector k, the gauge plane
is N_k = k⊙V and the conserved sources are C_k = Ann(N_k) = {T : T^{μν}k_ν = 0}, of dimension n(n+1)/2 − n. For null k
let R_k be the helicity sum on C_k: R_k(T,T′) = Σ_a ⟨e_a,T⟩⟨e_a,T′⟩ over an orthonormal basis e_a of the transverse
traceless polarisations, n(n−3)/2 of them. On C_k it does not depend on the auxiliary null vector used to define the
transverse space [C].

**Statement SF1** [C for n = 4, 5, 6; no hand proof]. Let Q be a bilinear form on Sym²V, not assumed symmetric or
Lorentz invariant, with Q = R_k on C_k × C_k for every null k. Then Q(T,T′) = T·T′ − (1/(n−2)) tr T tr T′.
- The linear system has full rank: 100 of 100 unknowns for n = 4, 225 of 225 for n = 5, 441 of 441 for n = 6. So the
  spaces C_k ⊗ C_k over null k span everything, and an ultralocal form is fixed by its restrictions to conserved
  on-shell sources.
- The inverse of that form is G₋½ [C]. For n = 4 the two coincide.
- Positivity of the residue fixes the overall sign, and with it the signature (6,4) in n = 4.

What it says. The gauge-dependent terms of a graviton propagator are proportional to k and drop out between conserved
sources, so the residue R_k is gauge independent. SF1 says that there is exactly one k-independent numerator that
reproduces it. S8's internal form is the inverse of that numerator. The trace coefficient −1/(n−2) is the one behind
the van Dam–Veltman–Zakharov discontinuity [L].

What it does not say. It takes the exchange to be that of a massless spin-two field, so it does not select the
module. It replaces "in a Feynman gauge with kinetic form B" by "B is the inverse of the k-independent form that
reproduces the on-shell exchange".

## 3. The duality [H, C]

**Statement SF2.** Let B be a nondegenerate symmetric form on T, Q its inverse on T*, P ⊂ T a subspace and
C = Ann(P). Then the radical of Q restricted to C is C ∩ B♭(P), and so
rank(Q|C) = dim T − dim P − dim(C ∩ B♭(P)). In particular P is totally B-null if and only if
rank(Q|C) = dim T − 2 dim P.
- Proof. The Q-orthogonal complement of Ann(P) is B♭(P). So rad(Q|C) = C ∩ C^⊥ = C ∩ B♭(P), and B♭(P) ⊂ Ann(P)
  exactly when B(P,P) = 0. ∎
- Checked on 20 random nondegenerate forms for each of n = 4, 5, 6, and on the DeWitt family: the rank of Q on C_k
  is n(n−3)/2 at λ = −½ and one more at λ = −0.45, −1, 0, ½ [C].
- With P null, Q on C/rad is the inverse of B on P^⊥/P, so (N3b⁺) is positivity of the exchange [H].

So S8's (N3a) and (N3b⁺), for the space of metrics, read: the exchange between conserved sources propagates exactly
the n(n−3)/2 transverse traceless states, with positive residue. At a general λ one further state propagates, the
scalar that the trace coefficient removes. This is S8 Lemma 4.12 seen from the sources.

## 4. Irreducibility cannot be dropped this way [C]

In n = 4, for the Feynman forms of a Maxwell field and of a two-form field:

| field | gauge plane | null | conserved sources | rank of the source form on them | physical states |
|---|---|---|---|---|---|
| Maxwell | k, dim 1 | yes | 3 | 2 | 2 |
| two-form | k∧V, dim 3 | no | 3 | 1 | 1 |

Both reproduce their exchange with the right rank and sign. So a premise stated only through the exchange admits the
Maxwell field with a two-form on Λ²⊕V₁, which S8 excludes by irreducibility (Remark 4.15). For a reducible symmetry
the count dim T − 2 dim P fails (6 − 6 = 0 against 1), and that is the content of irreducibility on the source side.
Not done: the classification of S8 Theorem 4.3 under the weaker source-side premise. Its list of six was derived with
(N3a), so more modules may pass.

## 5. The source-current premise [H]

Premise (A5″), in place of S8's (iii)–(iv): the internal field enters only through a linear coupling to conserved
currents, and those currents are Noether currents of the symmetries of a Poincaré-invariant theory, the translation
current in its symmetric (Belinfante) form.

- **Gauge planes from conservation.** The directions of T that no conserved source at k detects are Ann(C_k). For
  symmetric second-rank sources that is k⊙V. Nothing about a metric or its diffeomorphisms is used.
- **The module, by a count.** The value spaces of the currents are V⊗V = 1 ⊕ 9 ⊕ 6 for translations, V⊗Λ² = 4 ⊕ 4 ⊕ 16
  for Lorentz transformations, and V = 4 for each internal symmetry. Sums of dimension ten: 9 + 1, the symmetric
  translation current, and 6 + 4, the antisymmetric part of the translation current with one four-vector. The second
  is the module of the rival Λ²⊕V₁. It is removed by the Belinfante form: the antisymmetric part is not an
  independent conserved current, and the Lorentz current is built from the symmetric tensor.
- **Then** T ≅ Sym²V*, P_k = k⊙V, and (N3a), (N3b⁺), or equivalently SF1, give c·G₋½ with c > 0 and (6,4).
- **Status.** The rivals of S8 Theorem 4.3 couple to vector, two-form or spinor sources, none of which is the
  translation current. That is the referee's reason for calling the premise substantive. Against it: "the internal
  field is sourced by energy-momentum" is the weak equivalence principle for that field, and by Weinberg's theorem
  and the Feynman–Deser argument a massless field so coupled is the graviton [L]. So (A5″) is close to the
  conclusion too, from the side of the sources. It differs from (A5) in what it names.

## 6. What this suggests for S8 (not applied)

1. Lead with Theorem B and present Theorem A as the special case in which the gauge planes are named in advance
   (referee §3.2). Abstract, §1 and the conclusion.
2. A proposition after Theorem 2.4: SF2 for the space of metrics, and SF1 as a theorem with its computer check, so
   that the internal form is defined from the on-shell exchange (referee §3.3, §4.2). Remark 2.9 then says: λ is
   invisible on shell, and −½ is the parameter of the one k-independent form that the on-shell exchange determines.
3. A remark at Theorem A: the source-current form (A5″) as an alternative to (iv), with its status (§5).
4. Remark 4.15: irreducibility is what the source-side count fails to see (§4); the referee's §4.3 does not work.
5. The four-dimensional self-inverse property, in Remark 8.2.
6. Small: the sentence before Theorem 4.3 (the eleven modules include the four with no form); tr Y⁵ = 5/9 in the
   proof of Lemma 3.1.

## 7. Limits

- SF1 has no hand proof. The helicity sum was built numerically; n = 3 (no transverse traceless states) was not run.
- §5's count is by hand, uses Coleman–Mandula to list the symmetries, and treats the Belinfante step as known.
- Literature not searched. SF1 may well be known in the propagator literature.
- Curved backgrounds and interactions are untouched, as in S8.

## 8. Added after refereeing: universal coupling (option 2) [H, unrefereed]

Author, 18 Nov: "lets do 1 & 2" (2 = replace "couples to energy-momentum" by "couples universally", with Weinberg's
soft theorems).

- **The module follows at once from helicity two.** In (j₁,j₂) the boost weight is m₁ − m₂ and the helicity m₁ + m₂
  (S8, proof of Theorem 4.3). Helicity ±2 at weight zero needs m₁ = m₂ = ±1, so j₁, j₂ ≥ 1 and integer. Among the
  irreducibles of dimension at most ten that is Y = (1,1) only; the Weyl module (2,0) ⊕ (0,2) has m₂ = 0. Physical
  modes lie in weight zero (S8 Lemma 4.4(i)). So "the internal field has physical modes of helicity two" forces
  T = Y ⊕ 1, for gauge planes of any origin.
- **It does not fix λ.** By S8 Theorem 4.3 the form is then a positive multiple of G_λ with any λ < −¼. In weight
  zero the helicity-zero plane is spanned by k⊙l and the transverse trace, and it has two null lines when λ < −¼.
  The plane k⊙V uses the line of k⊙l, which is null only at λ = −½. So −½ still needs (N3a) for the planes k⊙V.
- **Universal coupling is not an independent premise.** Weinberg 1964 assumes helicity two and derives that the
  couplings to all particles are equal. Read the other way, a soft coupling that grows with the particle's energy has
  the homogeneity of helicity two (helicity one couples to a charge, helicity zero to a constant) [L, from memory of
  the soft factors]. So "an equivalence principle for the internal field" is helicity two, which is the first bullet.
- **Verdict.** Options 1 and 2 give Theorem A a physical vocabulary (conserved sources, helicity two, the exchange),
  and option 1 gave a proved statement about the form. Neither makes the premise weaker or less close to the
  conclusion. The referee's judgement on option 1 (DISPOSITIONS_SF F4) applies to option 2 unchanged.
- Written into S8 as one paragraph of the remark at Theorem A (mine, not refereed).
