# The Im(χ₁₆) census — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 524 — 2026-08-09**
**Certificate:** `scripts/524_im_chi16_census.py` (to be written)
**Executes:** gate 523's named successor **(1)** — evaluate
$\mathrm{Im}(\chi_{\mathbf{16}})$, the object `rem:LR-resolution` Candidate 2
actually names, which gate 523 could not reach because the η-defect is real by
construction.
**Consumes:** `thm:Wilson` (eq:Wilson-line), `thm:LR-exact` and its proof
clauses (b)(i)/(b)(ii)/(c), `rem:LR-resolution`, `app:scan-LR`,
`app:topo-selection` (the quoted character values), `rem:trivial-vacuum`;
gates 502, 520, 522, 523.

---

## 0. Why this gate exists

Gate 522 wrote **A5** — the $L\!\leftrightarrow\!R$ assignment — into the
authoritative input ledger with status **O**: load-bearing and *unfilled*.
Gate 523 then tested the boundary η-ledger against it and **K3 fired**: the
η-defect $1/(2-\tr g)$ is real and the two non-trivial $T^*$ cosets carry
identical trace multisets, so $\eta(\chi_1)=\eta(\chi_2)$ identically and the
ledger is Galois-blind to $\omega\leftrightarrow\omega^2$.

Gate 523 explicitly declined to bank that as a closure, because
`rem:LR-resolution` Candidate 2 names a **different** carrier:
$\mathrm{Im}(\chi_{\mathbf{16}})$, entering the 3d Chern–Simons term. It is
different in exactly the way that matters — the η-defect is real *by
construction*, so K3 says nothing about it.

This gate evaluates that carrier.

## 1. Declared question

> Is $\mathrm{Im}(\chi_{\mathbf{16}})$ non-zero on the committed Wilson line;
> does it discriminate the Standard Model from its parity conjugate; and does
> **any committed functional couple to it**?

The third clause is the one that decides A5. A non-zero parity-odd invariant
that nothing couples to selects nothing.

## 2. Frozen configuration set

The committed line is `thm:Wilson` eq:(\ref{eq:Wilson-line}),
$W_{\rm SM}=(\diag(\omega,\omega,\omega,1),\,I,\,\diag(\omega,\omega^2))$,
in the appendix's labelling $B\text{-}I\text{-}\omega$. The frozen set is its
orbit under the two relevant automorphisms plus the trivial vacuum:

| label | $(W_4,W_L,W_R)$ | relation to SM |
|---|---|---|
| $A\text{-}I\text{-}I$ | $(I,I,I)$ | trivial vacuum |
| $B\text{-}I\text{-}\omega$ | $(B,I,\omega)$ | **SM** |
| $B\text{-}\omega\text{-}I$ | $(B,\omega,I)$ | $P$ — the physical mirror |
| $\bar B\text{-}I\text{-}\omega$ | $(\bar B,I,\omega)$ | $C$ — charge conjugate |
| $\bar B\text{-}\omega\text{-}I$ | $(\bar B,\omega,I)$ | $PC$ |

with $B=\diag(\omega,\omega,\omega,1)$, $\bar B=\diag(\omega^2,\omega^2,\omega^2,1)$,
$P:(g_4,g_L,g_R)\mapsto(g_4,g_R,g_L)$, $C:g_4\mapsto\bar g_4$
($\mathbf4\leftrightarrow\bar{\mathbf4}$, the Pati–Salam $D$-parity).

**No configuration may be added or removed after this registration.**

## 3. Frozen census candidates and criteria

Every committed object that could carry a parity-odd selection. For each,
three criteria:

- **C-a — defined**: the functional exists in the committed content.
- **C-b — sensitive**: it is $C$-odd, i.e. it can distinguish $B$ from
  $\bar B$ (equivalently $\omega$ from $\omega^2$).
- **C-c — non-vanishing**: it is non-zero on the committed content.

A candidate fills A5 only if it passes **all three**.

| # | candidate | source |
|---|---|---|
| 1 | one-loop Hosotani potential $V(W)$ | `eq:Hosotani-potential`, `app:topo-selection` |
| 2 | heat kernel on $S^3$ | `thm:LR-exact` (c) |
| 3 | boundary η-ledger | `lem:exact-eta-ledger`, gate 523 |
| 4 | relative determinant $D_{\rm vac}$ | `thm:Dvac-CW-identity` |
| 5 | $\mathrm{Im}(\chi_{\mathbf{16}})$ itself, as a 3d CS/θ term | `rem:LR-resolution` Candidate 2 |

## 4. Pre-registered kills (FROZEN)

- **K1 (voids the run).** The character algebra must reproduce the appendix's
  quoted values: $\mathrm{Re}\,\chi^{\rm SM}_{\rm adj}=9$,
  $\mathrm{Re}\,\chi^{\rm SM}_{\mathbf{16}}=-1/2$,
  $\mathrm{Re}\,\chi^{\rm SM}_{\mathbf{45}}=15$, and the trivial values
  $21,16,45$. If any fails, nothing downstream may be reported.
- **K2 (kills the carrier outright).** If $\mathrm{Im}(\chi_{\mathbf{16}})=0$
  on $W_{\rm SM}$, Candidate 2 has no carrier and A5 is closed negative here.
- **K3 (kills the discrimination).** If $\mathrm{Im}(\chi_{\mathbf{16}})$ takes
  the *same* value on the SM and on its physical mirror $P(W_{\rm SM})$, the
  invariant does not separate them.
- **K4 (symmetry protection).** If $PC$ is an exact automorphism of the gauge
  group fixing $\mathbf{16}$, then $V(W)=V(PC\,W)$ non-perturbatively, and any
  filling of A5 must break $PC$. If in addition the SM's physical mirror lies
  in the $PC$-orbit of the SM, the degeneracy is symmetry-protected and **no
  internal gauge-sector functional can fill A5** — which would convert A5 from
  "unfilled" to "unfillable internally", and would license merging A5 into the
  orientation entry that gate 522's CTRL-3 forbade merging without a
  certificate.
- **K5 (scope guard).** A census over the five frozen candidates is **not** a
  theorem that no functional exists. Any closure claim must be stated at census
  strength and must name what was enumerated.

## 5. Declared exits

- **Exit 1 — A5 FILLED.** A candidate passes C-a, C-b and C-c and selects.
- **Exit 2 — A5 UNFILLABLE INTERNALLY (symmetry-protected).** K4 fires: the
  degeneracy is protected by an exact automorphism, so only non-gauge-sector
  data (the spacetime orientation) can fill it. A5 merges into the orientation
  entry; the ledger **shrinks by one**.
- **Exit 3 — A5 STAYS OPEN.** The carrier is non-zero and discriminating, but
  no committed functional couples to it, and no symmetry protection is
  established. The entry stands as written.
- **Exit 4 — carrier dead.** K2 fires.

## 6. Predictions recorded in advance

- **P1.** K1 holds; all six regression values reproduce exactly.
- **P2.** K2 does **not** fire:
  $\mathrm{Im}(\chi_{\mathbf{16}}(W_{\rm SM}))=\tfrac{9\sqrt3}{2}\neq0$, from
  $\chi_{\mathbf{16}}(W_{\rm SM})=4+9\omega$ (whose real part $-1/2$ is the K1
  anchor). The carrier is real and non-zero.
- **P3.** K3 does **not** fire: $\mathrm{Im}$ flips sign under $P$.
- **P4.** Candidates 1–4 all fail **C-b**: the one-loop potential depends on
  the fermion sector only through $\mathrm{Re}\,\chi_{\mathbf{16}}$
  (`thm:LR-exact` (b)(i)); the heat kernel depends only on Casimirs (c); the
  η-ledger is real (gate 523 K3); and $D_{\rm vac}$ is built from the same
  real spectral data. Only candidate 5 passes C-a…C-c — and candidate 5 is
  not a committed functional, it is the *observation* that a carrier exists.
- **P5.** **K4 fires** — this is the gate's substantive expected content.
  $PC$ is a composition of two group automorphisms, hence an automorphism; it
  maps $\mathbf{16}\to\mathbf{16}$ (`thm:LR-exact` (b)(ii)); and it maps
  $W_{\rm SM}\mapsto\bar B\text{-}\omega\text{-}I$. Whether that is the
  *physical* mirror $B\text{-}\omega\text{-}I$ is the open sub-question this
  gate must decide by computation, **not** assume. → expect **Exit 2 or 3**
  depending on the answer.

## 7. What this gate does NOT do

- It does not compute a Chern–Simons level or an instanton amplitude. It asks
  whether the committed content contains a functional that could carry one.
- It does not re-open A4 (gate 523 K2 closed the η route there).
- It creates no input and promotes no prediction. If Exit 2 fires it *removes*
  a ledger entry, which is a reduction, not a promotion.

---

*(Everything above this line is fixed before evaluation.)*

---

## 8. Results (run of 2026-08-09; script 524, **34/34 computed + 1 asserted**)

**EXIT 3 — A5 STAYS OPEN.** No kill fired. K1 held; K2, K3 and K4 all failed
to fire. Prediction **P5 came out WRONG** and is recorded as wrong — that is
this gate's substantive content.

### 8.1 K1 — anchor held; the appendix's characters independently reproduced

All six quoted values recomputed from the Pati–Salam branchings in exact
$\Z[\omega]$ arithmetic, with $\chi$ built from eigenvalue lists rather than
tabulated:

| | SM ($B\text{-}I\text{-}\omega$) | trivial |
|---|---|---|
| $\mathrm{Re}\,\chi_{\rm adj}$ | $9$ | $21$ |
| $\mathrm{Re}\,\chi_{\mathbf{16}}$ | $-1/2$ | $16$ |
| $\mathrm{Re}\,\chi_{\mathbf{45}}$ | $15$ | $45$ |

### 8.2 K2, K3 — the carrier is real, non-zero, and discriminating

$$\chi_{\mathbf{16}}(W_{\rm SM})=4+9\omega
=-\tfrac12+\tfrac{9\sqrt3}{2}\,i,
\qquad \mathrm{Im}=\tfrac{9\sqrt3}{2}\approx7.794\neq0 .$$

The real part is the K1 anchor $-1/2$; the imaginary part is what
`rem:LR-resolution` Candidate 2 names. It **flips sign under $P$**, so it does
separate the SM from its physical mirror. Moreover it is the **only** invariant
in the committed set that does: $\mathrm{Re}\,\chi_{\mathbf{16}}$,
$\chi_{\rm adj}$ and $\chi_{\mathbf{45}}$ all agree on the pair, and
$\chi_{\rm adj},\chi_{\mathbf{45}}$ are real on *every* configuration — only
the complex representation carries a phase.

### 8.3 K4 did NOT fire — the degeneracy is **accidental, not symmetry-protected**

This reverses P5. The full character table over the frozen set:

| configuration | $\chi_{\mathbf{16}}$ | $\chi_{\rm adj}$ | $\chi_{\mathbf{45}}$ |
|---|---|---|---|
| $A\text{-}I\text{-}I$ (trivial) | $16$ | $21$ | $45$ |
| $B\text{-}I\text{-}\omega$ (**SM**) | $-\tfrac12+\tfrac{9\sqrt3}{2}i$ | $9$ | $15$ |
| $B\text{-}\omega\text{-}I$ ($P$: **mirror**) | $-\tfrac12-\tfrac{9\sqrt3}{2}i$ | $9$ | $15$ |
| $\bar B\text{-}I\text{-}\omega$ ($C$) | $-\tfrac12-\tfrac{9\sqrt3}{2}i$ | $9$ | $15$ |
| $\bar B\text{-}\omega\text{-}I$ ($PC$) | $-\tfrac12+\tfrac{9\sqrt3}{2}i$ | $9$ | $15$ |

Computed structure: $P$ alone and $C$ alone each send
$\mathbf{16}\to\overline{\mathbf{16}}$ ($\chi\mapsto\bar\chi$), while $PC$
fixes $\mathbf{16}$. So $\chi_{\mathbf{16}}$ pairs
$\{\text{SM},PC\}$ and $\{\text{mirror},C\}$ — **two distinct classes**.

The decisive point: $PC(W_{\rm SM})=\bar B\text{-}\omega\text{-}I$, and $B$ and
$\bar B$ are **not** $SU(4)$-conjugate (eigenvalue multisets
$\{\omega,\omega,\omega,1\}$ vs $\{\omega^2,\omega^2,\omega^2,1\}$). So the
exact $PC$ automorphism relates the SM to a configuration that is *not* its
physical mirror.

**Consequence, and it is good news for A5.** There is no exact automorphism of
the committed theory relating the SM to its physical mirror. The
$L\!\leftrightarrow\!R$ degeneracy is therefore **accidental** — a property of
the *real* effective potential — not symmetry-protected. A non-perturbative
object sensitive to $\mathrm{Im}\,\chi_{\mathbf{16}}$ **could** lift it. A5 is
a gap, not a wall. Exit 2 does **not** fire, the ledger does not shrink, and
gate 522's CTRL-3 stands: A5 is *not* merged into the orientation entry.

### 8.4 A finding about the proof of `thm:LR-exact`, recorded not repaired

The proof of `thm:LR-exact` clause (b) offers "**two equivalent statements**"
that rescue the degeneracy:

- **(i)** the one-loop potential depends on the fermion sector only through
  $\mathrm{Re}\,\chi_{\mathbf{16}}$, and $\mathrm{Re}$ is $P$-invariant;
- **(ii)** composing $P$ with $SU(4)$ charge conjugation gives an automorphism
  mapping $\mathbf{16}$ to itself and leaving the full fermion action invariant.

Clause (ii) is **true** — this gate confirms $PC$ fixes $\chi_{\mathbf{16}}$,
$\chi_{\rm adj}$ and $\chi_{\mathbf{45}}$ — but it is **not equivalent to (i)
for the stated purpose**. $PC$-invariance gives $V(W_{\rm SM})=V(\bar
B\text{-}\omega\text{-}I)$; reaching the physical mirror
$B\text{-}\omega\text{-}I$ from there requires $C$-invariance separately, which
is again a $\mathrm{Re}$-only statement, i.e. (i). So (ii) does not
independently establish the theorem's conclusion.

**The theorem's conclusion is unaffected** — clause (i) establishes it, and the
all-orders corollary rests on (i). What is defective is the "two equivalent
statements" framing, and it matters here because (ii) reads as *symmetry
protection*, which would have made A5 unfillable. It does not, and A5's
prospects are better than that reading suggests. Repairing a theorem's proof
is outside this gate's frozen scope; recorded as successor (2).

### 8.5 The census — 0/5

| # | candidate | C-a defined | C-b $C$-odd | C-c non-zero | verdict |
|---|---|---|---|---|---|
| 1 | one-loop Hosotani $V(W)$ | ✓ | ✗ — $\mathrm{Re}$ equal on the $C$-pair | ✓ | fails |
| 2 | heat kernel on $S^3$ | ✓ | ✗ — Casimirs coincide for $R,\bar R$ | ✓ | fails |
| 3 | boundary η-ledger | ✓ | ✗ — gate 523 K3 | ✓ | fails |
| 4 | $D_{\rm vac}$ | ✓ | ✗ — same real spectral content | ✓ | fails |
| 5 | $\mathrm{Im}\,\chi_{\mathbf{16}}$ | **✗** — an invariant, not a functional | ✓ | ✓ | fails |

Every committed functional fails **C-b** for the same structural reason: each
is built from $\mathrm{Re}$ or from Casimirs, and both are blind to
$\omega\leftrightarrow\omega^2$. The one object that *is* sensitive is not a
functional — it is the observation that a carrier exists, which is exactly what
`rem:LR-resolution` already says ("no specific framework-internal mechanism is
identified that delivers this selection").

**Census strength, per K5.** This enumerates five candidates. It is not a
theorem that no functional exists — and §8.3 shows one is not forbidden.

### 8.6 Certificate defect, on the record

Run 1 returned 28/29. The failure was a **coding error in the certificate**: K4
was written as `check()`, which graded a pre-registered kill *not firing* as a
certificate failure. A kill has two legitimate outcomes and the gate must
record which occurred, not grade it. Re-coded as a `[DETERMINATION]` with the
underlying eigenvalue-multiset comparison still checked. No criterion was
relaxed, no configuration altered, and the computed values are identical
between runs.

### 8.7 Named successors (each needs its own registration)

1. **The live target for A5 is now sharp**: exhibit a committed functional that
   couples to $\mathrm{Im}\,\chi_{\mathbf{16}}$ — a 3d Chern–Simons level on
   $S^3/T^*$, or the relative $\theta$-term
   $\delta\theta\int(\Tr_LF\wedge F-\Tr_RF\wedge F)$ of Candidate 2. §8.3
   establishes that this is *not* obstructed by any symmetry, which is the
   precondition the previous state of the record did not have.
2. **Repair `thm:LR-exact`'s proof text**: (i) and (ii) are not equivalent for
   the stated purpose (§8.4). Conclusion unaffected; framing only.
3. Record in `rem:LR-resolution` that the degeneracy is accidental rather than
   symmetry-protected — currently the remark does not say which, and the
   difference decides whether Candidate 2 is worth pursuing.

Next free script: 525.
