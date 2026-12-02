# Rank-free family module and cover-primitivity gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 584 — 2026-08-14**  
**Certificate:** `scripts/584_rank_free_family_module.py`  
**Registered before the certificate was written or run.**  
**Consumes:** the family coefficient theorem and two-form theorem in the
monolith; the exact binary-tetrahedral character facts certified by scripts
382–384; the regular-pushforward obstruction already proved in the monolith;
and the round-4/round-5 arbitrary-rank pairing analyses.  This gate changes no
physical postulate.  It asks exactly what follows when the hidden rank-three
assumption is removed.

## 1. Frozen objects and conventions

Let (G=\mathbb Z_3), with characters (\chi_q), (q\in\mathbb Z_3), and

\[
  K(n)=n_0\chi_0\oplus n_1\chi_1\oplus n_2\chi_2.
\]

A charge-(s) complex bilinear form (B_s:K\times K\to\chi_s) has a block
from charges (i,j) only when (i+j=s\pmod 3).  “Perfect” means
nondegenerate.  The physical Majorana form is taken to be a perfect symmetric
charge-zero form.  The literal Dirac hypothesis in the current theorem is
only that a form at one nonzero charge exists and is nonzero; it is not assumed
perfect.  The stronger two-perfect-form hypothesis will be tested separately.

For the positive cover result, let

\[
  A_{\rm cov}=C(G)\rtimes G,
\]

where (G) acts on itself by translation.  “Cover primitive” means that the
family fibre is a nonzero simple left (A_{\rm cov})-module.  This is an
explicit additional physical identification, not a consequence of flatness,
ungaugedness, or the pairing conditions.

## 2. Frozen computations

- **T1 — arbitrary-rank charge classification.**  Exhaust all triples
  (0\le n_q\le 8) (and prove by the charge involution) that a perfect
  charge-(s) form exists exactly when the multiplicities on the unique
  two-cycle of (i\mapsto s-i) agree.  In particular, a perfect neutral form
  exists iff (n_1=n_2).
- **T2 — literal-hypothesis counterexample and complete deck-abelian
  family.**  Under a perfect neutral Majorana form plus a nonzero form of
  charge (1) or (2), determine all (K(n)).  Check explicitly that
  (K=\chi_1\oplus\chi_2) has a perfect neutral symmetric form and a nonzero
  charged form.  Therefore the stated hypotheses do not force rank three and
  do not even make rank three minimal.
- **T3 — activation and two-perfect ladders.**  Add the physical activation
  requirement (n_0>0): determine whether the regular module is the unique
  minimum and exhibit higher-rank solutions.  Then strengthen the charged
  form to perfect: determine whether this gives exactly
  (K=m(\chi_0\oplus\chi_1\oplus\chi_2)), with (m\) still arbitrary.
- **T4 — full (T^*\) classification and obstruction.**  With irreducibles
  (\chi_a), (\rho_a=\rho_0\otimes\chi_a), and the triplet (\tau), classify
  every module carrying the literal weak pair of forms.  Regress the exact
  facts from script 382: (\rho_0) is quaternionic; the twists pair under
  duality; (\tau) restricts to the regular (\mathbb Z_3)-module, has
  Frobenius–Schur indicator (+1), and
  (\operatorname{Sym}^2\tau=\chi_0\oplus\chi_1\oplus\chi_2\oplus\tau).
  The expected classification is
  \[
  K\cong\chi_0^r\oplus(\chi_1\oplus\chi_2)^p
  \oplus\rho_0^{2q}\oplus(\rho_1\oplus\rho_2)^u\oplus\tau^v,
  \qquad p+u+v>0.
  \]
  Check that two perfect forms of distinct charge instead make multiplicities
  constant on the character-twist orbits, so rank is divisible by three but
  remains arbitrary.  Even then (\tau) survives.  Excluding it requires
  deck-factorisation, a genuinely physical cap/APS consumer, or the
  cover-module axiom.
- **T5 — rank-free positive theorem.**  Construct exact matrix units
  (E_{ij}=p_i u_{i-j}) for (A_{\rm cov}), verify the matrix-unit relations,
  and hence (A_{\rm cov}\cong M_3(\mathbb C)).  Its finite modules are
  (\mathbb C^3\otimes F); its nonzero simple module is (\mathbb C^3), and
  the deck restriction is (\chi_0\oplus\chi_1\oplus\chi_2).  Thus
  cover-primitivity implies three without assuming a rank.
- **T6 — manuscript dependency repair.**  The frozen legacy anchors are the
  implication “flat … hence a three-dimensional representation” and the call
  from the cover-pushforward proof back to that theorem.  Check the repaired
  source removes both pieces of circular reasoning, cites this gate, and labels
  cover-primitivity as an explicit premise.  This test is run only after the
  source repair; the legacy wording remains recorded here rather than being
  required to remain in the manuscript.

The finite exhaustion is a regression aid, not the proof.  The proof is the
charge-involution argument and the matrix-algebra classification recorded in
the gate adjudication and foundation reset.

## 3. Pre-registered exits

- **RANK FORCED:** the literal current hypotheses admit only
  (\chi_0\oplus\chi_1\oplus\chi_2).  The current theorem survives after its
  flatness sentence is repaired.
- **MINIMUM ONLY:** the literal hypotheses do not force rank, but the regular
  module is the unique nonzero minimum.  The theorem must be downgraded to a
  minimality result and any use of minimality declared.
- **NOT FORCED / PRIMITIVITY SUFFICIENT:** a smaller or inequivalent module
  satisfies the literal hypotheses; the rank-free cover-primitivity theorem
  nevertheless proves the regular module under one named extra axiom.  The
  programme must distinguish the no-go from this conditional positive theorem.
- **MACHINERY FAILURE:** an exact character regression, matrix-unit identity,
  or source anchor fails.  No theorem is promoted.

Rails: no numerical fit, cap choice, phenomenological success, or downstream
consumer may be used to infer family rank.  A canonical cover module exists
mathematically; identifying the physical family coefficient with it is a
separate premise unless derived without circularity.

*(Everything above this line was written before script 584 was written or
run.)*

---

## 4. Results

**First execution:** 2026-08-14.  **32/32 computed checks passed; 2/2
standard algebra facts were reported separately as sourced assertions.**

**VERDICT: EXIT NOT FORCED / PRIMITIVITY SUFFICIENT.**  The literal stated
forms admit rank two.  A simple cover-groupoid module gives the regular
rank-three module without a rank premise, but simplicity/physical
identification is an explicit added axiom.

### T1–T3: deck-character classification

- For a charge-(s) perfect form, multiplicities agree on the two-cycle of
  (i\mapsto s-i).  In particular, a perfect neutral form is equivalent to
  (n_1=n_2).
- With a perfect neutral form and a merely nonzero charged form, all solutions
  are
  [
    (n_0,n_1,n_2)=(a,b,b),\qquad b>0.
  ]
  Thus (K=\chi_1\oplus\chi_2) is a rank-two counterexample, and
  (\chi_0^{n-2}\oplus\chi_1\oplus\chi_2) works for every (n\ge2).
- Requiring an activated (\chi_0) slot makes (K_{\rm reg}) the unique
  **minimum** (rank three), but leaves higher ranks.  Making the charged form
  perfect yields (mK_{\rm reg}), with (m) arbitrary.

The explicit rank-two witness was checked exactly:

\[
 R(g)=\operatorname{diag}(\chi_1(g),\chi_2(g)),\quad
 M=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 D_1=\begin{pmatrix}0&0\\0&1\end{pmatrix}.
\]

(M) is invariant, symmetric and nonsingular, while
(R(g)^TD_1R(g)=\chi_1(g)D_1).

### T4: full binary-tetrahedral classification

Exact Hurwitz-unit arithmetic reproduced the seven orthonormal character rows,
irreducible dimensions (1,1,1,2,2,2,3), Frobenius–Schur vector
((+1,0,0,-1,0,0,+1)), all registered tensor products, and

\[
 \operatorname{Sym}^2\tau
 =\chi_0\oplus\chi_1\oplus\chi_2\oplus\tau.
\]

The literal physical hypotheses hold exactly for

\[
 K\cong\chi_0^r\oplus(\chi_1\oplus\chi_2)^p
 \oplus\rho_0^{2q}\oplus(\rho_1\oplus\rho_2)^u\oplus\tau^v,
 \qquad p+u+v>0,
\]

with

\[
 \dim K=r+2p+4q+4u+3v,
 \qquad
 \dim\operatorname{Hom}_{T^*}(K\otimes K,\chi_s)
 =2rp+p^2+4qu+u^2+v^2.
\]

The unique rank-two solution is (\chi_1\oplus\chi_2).  At rank three the
solutions are exactly (K_{\rm reg}) and the triplet (\tau).  Explicit
nonsingular symmetric triplet forms at charges (0,1,2) were verified, so the
triplet also survives the two-perfect-form strengthening.  Under that
strengthening the full-(T^*) classification is

\[
 K\cong mK_{\rm reg}
 \oplus2q(\rho_0\oplus\rho_1\oplus\rho_2)
 \oplus v\tau.
\]

Hence rank is divisible by three, but neither equality to three nor the regular
module is forced.

### T5: the positive rank-free theorem

All 81 products of (E_{ij}=p_i u_{i-j}) obeyed
(E_{ij}E_{k\ell}=\delta_{jk}E_{i\ell}), and the involution obeyed
(E_{ij}^*=E_{ji}).  Thus

\[
 C(\mathbb Z_3)\rtimes\mathbb Z_3\cong M_3(\mathbb C).
\]

By the standard full-matrix-algebra module theorem, every finite module is
(\mathbb C^3\otimes F); it is nonzero and simple iff (\dim F=1).  The deck
character on that simple module was computed as ((3,0,0)), the regular
character.  This proves three generations without a rank premise **conditional
on cover-primitivity/no amplification**.

### T6: source repair

The monolith no longer contains “flat, hence a three-dimensional
representation,” and the cover-pushforward proof no longer imports its rank
from that theorem.  The repaired theorem names cover-primitivity, cites script
584, and treats the physical operator identification as a separate premise.

### Adjudication

The former unconditional generation theorem is closed negative.  What remains
is stronger and cleaner mathematics:

1. an exact arbitrary-rank classification/no-go under the actual weak physical
   hypotheses;
2. a divisibility theorem under two perfect forms; and
3. a positive rank-free regular-module theorem under one explicit
   cover-primitivity axiom.

The APS/eta computation may distinguish the regular and triplet spectra in its
committed cap branch, but it does not select the physical coefficient without
that branch and a physical consumer.  The standalone flavour theorem remains
valid because it already declares rank three and the character category as
hypotheses.

## 5. Gate 592 successor clarification (2026-08-14)

Gate 592 (`OPERATOR_ALGEBRAIC_COVER_PRIMITIVITY_GATE_v94.md`, certificate
`scripts/592_operator_algebraic_cover_primitivity.py`) leaves every original
Gate 584 computation unchanged.  In particular, the arbitrary-rank
classification, the rank-two counterexample, the two-perfect-form divisibility
theorem, the matrix-unit identification

\[
 C(\mathbb Z_3)\rtimes\mathbb Z_3\cong M_3(\mathbb C),
\]

and the classification of its finite modules all stand.

The successor gate sharpens the positive corollary by separating two premises
that Gate 584 packaged together:

1. **`GEN3-COV` — no amplification.**  For
   \(K_m=\mathbb C^3\otimes\mathbb C^m\),
   \[
     \operatorname{End}_{A_{\rm cov}}(K_m)\cong M_m(\mathbb C).
   \]
   Requiring a nonzero simple cover module therefore sets \(m=1\) and gives
   three regular deck modes.
2. **`GEN3-FAC` — quotient factorisation.**  The full \(T^*\)-action must
   separately factor through \(T^*/Q_8\cong\mathbb Z_3\), equivalently be
   supplied by the declared canonical cover-pushforward/operator
   identification, to select
   \(K_{\rm reg}=\chi_0\oplus\chi_1\oplus\chi_2\) over the triplet \(\tau\).

The distinction is necessary because \(K_{\rm reg}\) and \(\tau\) have the
same regular restriction to the relevant \(\mathbb Z_3\) cover and both
normalise the transitive three-position cover system.  Full-\(T^*\)
irreducibility selects \(\tau\), not \(K_{\rm reg}\); quotient factorisation
selects \(K_{\rm reg}\) but leaves \(m\) arbitrary.

Gate 592 also closes the proposed AQFT shortcut in its exact finite obstruction
model: graded locality, cover and \(T^*\) covariance, a pure invariant Fock
vacuum, irreducibility of the CAR GNS representation, and connectedness of the
cover groupoid all survive every finite amplification.  Coefficient-Q-system
haploidity selects \(m=1\) only because, at that inclusion, it is equivalent to
the scalar relative-commutant/simple-module condition; it restates
cover-primitivity rather than deriving it.

Accordingly, Gate 584's verdict remains
**NOT FORCED / PRIMITIVITY SUFFICIENT** at the deck-module and multiplicity
level.  The stronger full-\(T^*\) statement now reads

\[
 \boxed{\texttt{GEN3-COV}+\texttt{GEN3-FAC}
 \Longrightarrow K_{\rm reg}},
\]

with both premises explicit.  The original **32/32 computed checks and 2/2
sourced assertions are unchanged**.
