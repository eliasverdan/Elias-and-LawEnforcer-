# The bordism/η-obstruction gate — REGISTRATION

**Gate 523 — 2026-08-09**
**Certificate:** `scripts/523_bordism_eta_obstruction.py` (to be written)
**Consumes:** `lem:exact-eta-ledger` and the committed boundary η-ledger
(`scripts/142`); `rem:trivial-vacuum`; `thm:LR-exact`; `rem:LR-resolution`;
`rem:E6-not-E8-contraction`; `rem:bridge-irreducible`; gates 441, 471, 495,
502, 520, 522.

> **FULL DISCLOSURE, made before the certificate is written.** A hand scout
> preceded this registration: the η-ledger arithmetic below was worked through
> informally to decide whether the gate was worth commissioning at all, and it
> indicated a **negative** outcome on both targets. This registration is
> therefore *not* blind. It is written in the idiom of gate 473 (registered
> with full disclosure of its predecessor's output): the kills, criteria and
> exits below are frozen, and the certificate must recompute every number from
> bare character theory rather than import the scout's values. If the
> certificate contradicts the scout, the certificate wins and the disagreement
> is recorded.

---

## 0. Why this gate exists, and why its target moved

Gate 502's forcing-chain analysis concluded, from four independent directions,
that **only the obstruction/anomaly route (bordism) could ever force discrete
data**. Every preference-shaped route is closed: energetics (sc.101/149),
measure (gate 454's decoration corollary — provably blind), minimality
(sc.520 K7 — provably backwards).

This gate was originally scoped to ask whether a bordism obstruction forces the
**colour** locus $A_2\subset E_8$ over a smooth K3. **Gate 522 §8.4 removed that
target.** The monolith does not adopt the carrier $G_{\rm geom}$; the colour
$A_2$ classes are explicitly *not collapsed*; and the paper states that the
non-selection results of scripts 101/118/149/150 are "*not a gap but simply the
absence of a hypothesis the paper does not use*". There is no colour-placement
input awaiting derivation.

The target therefore moves to the two objects that gate 522 has just written
into the authoritative ledger, both of which have the property that made
bordism attractive in the first place — **a preference argument provably cannot
reach them**:

- **A4**, the non-trivial $\Z_3$ holonomy sector. Status **I**. The trivial
  vacuum is *energetically preferred* (`rem:trivial-vacuum`, strict local
  minimum at the derived $r=25/106$), so no energetic argument can select the
  physical sector. An obstruction argument would not care: it would rule the
  trivial sector *inconsistent*.
- **A5**, the $L\!\leftrightarrow\!R$ assignment. Status **O**.
  `thm:LR-exact` proves exact degeneracy **to all orders in perturbation
  theory** and its corollary proves no perturbative computation lifts it.
  `rem:LR-resolution` Candidate 2 names the surviving class explicitly: "a
  non-perturbative phase-sensitive mechanism … the 3D Chern–Simons term of the
  effective action on $L(3,1)$, which is parity-odd and topological". **That is
  an η-invariant.** The corpus itself points at this object.

## 1. Declared question

> Does the committed boundary η-ledger on $S^3/T^*$ supply an obstruction that
> (a) excludes the trivial-holonomy sector, or (b) distinguishes the Standard
> Model from its parity conjugate?

## 2. Frozen computation

1. **Regression anchor.** Re-derive the committed η-ledger
   $\eta(\chi_0)=167/144$, $\eta(\chi_1)=\eta(\chi_2)=-25/144$ **from bare
   $T^*$ character theory** — the conjugacy-class/trace data of the binary
   tetrahedral group and the APS/Gilkey spherical-space-form defect — with **no
   value imported** from `scripts/142` or the monolith. Exact rational
   arithmetic only.
2. **Sector decomposition.** Decompose the committed content
   $3\times\mathbf{16}\oplus2\times\mathbf{45}$ into $\Z_3$ character sectors
   under the canonical Wilson line $W_4=\diag(\omega,\omega,\omega,1)$, from
   the Pati–Salam branchings, computed not tabulated.
3. **Assembled phases.** For each of the trivial-holonomy and SM-holonomy
   vacua, assemble the total η-phase over that content.
4. **The two tests.** (a) Do the two phases differ **mod 1**? (b) Does the
   ledger distinguish $\chi_1$ from $\chi_2$?

## 3. Pre-registered kills (FROZEN)

- **K1 (voids the run).** If the regression anchor fails to reproduce
  $167/144$ and $-25/144$ exactly, the defect formula or the group data is
  wrong and nothing downstream may be reported.
- **K2 (kills the A4 target).** If the trivial and SM assembled phases are
  **equal mod 1**, the exponentiated anomaly phase is identical in the two
  sectors and the η-ledger cannot obstruct the trivial vacuum.
- **K3 (kills the A5 target).** If $\eta(\chi_1)=\eta(\chi_2)$ identically,
  the ledger is Galois-symmetric under $\omega\leftrightarrow\omega^2$ and is
  therefore blind to the very bit A5 needs.
- **K4 (kills both).** If every assembled phase is an integer, there is no
  phase at all and nothing can be obstructed.
- **K5 (scope guard).** The 3d boundary η-ledger is **not** the full 5d
  Dai–Freed anomaly. If a positive forcing claim would require identifying
  $\Omega^{\rm spin}_5(B\Z_3)$ or an equivalent bordism group, that group must
  be **exhibited and verified**, not imported or asserted. Absent that, no
  forcing claim may be made — only the negative results, which need no such
  identification.

## 4. Declared exits

- **Exit 1 — positive.** An obstruction is exhibited that excludes the trivial
  sector, or one orientation. A4 and/or A5 move from input to derived.
- **Exit 2 — negative, structural.** No obstruction, *and the reason is
  exact and structural* rather than a failed search.
- **Exit 3 — negative, contingent.** No obstruction found, but only by
  computation on the committed content, with no structural reason. Weaker.
- **Exit 4 — blocked by K5.** The computation is inconclusive without a
  bordism-group identification this gate did not perform.

## 5. Predictions recorded in advance

Recorded *after* the hand scout and disclosed as such (§ preamble); they are
predictions about what the **certificate** will find, not blind ones.

- **P1.** The regression anchor reproduces both values exactly. The defect
  formula is $\eta(\chi)=\tfrac1{12}\sum_{g\neq1}\chi(g)/(2-\tr g)$ over
  $T^*$, whose class data is $\{1,-1,6\times\text{ord }4,8\times\text{ord }3,
  8\times\text{ord }6\}$ with traces $\{2,-2,0,-1,1\}$.
- **P2.** **K3 fires.** $\eta(\chi_1)=\eta(\chi_2)$ because the defect is real
  and the two non-trivial cosets carry identical trace multisets. The A5
  target dies on reality.
- **P3.** **K2 fires**, and structurally: the trivial/SM phase difference will
  be $(n_1+n_2)\cdot(\eta_0-\eta_1)=(n_1+n_2)\cdot\tfrac43$, an integer
  whenever the charged-weight count is divisible by three — which it is for
  both $\mathbf{16}$ and $\mathbf{45}$. → **Exit 2**.
- **P4.** K4 does **not** fire: the phases are non-integral (expected
  $\equiv\tfrac23\bmod1$), so the ledger carries a genuine phase; it is simply
  the *same* phase in both sectors.

## 6. What this gate does NOT do

- It does not compute $\Omega^{\rm spin}_5(B\Z_3)$ or any bordism group. K5
  forbids a forcing claim that would need one.
- It does not adjudicate `rem:LR-resolution` Candidate 2 in full: it tests the
  η-ledger, which is the object the corpus already owns, not every conceivable
  non-perturbative phase-sensitive mechanism.
- It does not re-open the colour locus (gate 522 §8.4 closed that target).
- It creates no input, promotes no prediction, and changes no result.

---

*(Everything above this line is fixed before the certificate is written.)*

---

## 7. Results (run of 2026-08-09; script 523, **34/34 computed + 1 asserted**)

**EXIT 2 — NEGATIVE, STRUCTURAL.** K2 and K3 both fired. K1 did not fire (the
anchor held). K4 did not fire (there *is* a phase; it is simply the same one in
both sectors). K5 was respected — no bordism group was computed and no positive
forcing claim is made. All four predictions confirmed.

### 7.1 By-product: the η-ledger independently re-derived

The committed values are reproduced **exactly, from bare $T^*$ character theory
alone**, with no value imported from `scripts/142` or the monolith:

$$\eta(\chi)=\frac1{12}\sum_{g\neq1}\frac{\chi(g)}{2-\tr g}
\;\Longrightarrow\;
\eta(\chi_0)=\frac{167}{144},\qquad
\eta(\chi_1)=\eta(\chi_2)=-\frac{25}{144}.$$

The defect $1/(2-\tr g)$ is the spherical-space-form value
$1/\bigl[(z^{1/2}-z^{-1/2})(\bar z^{1/2}-\bar z^{-1/2})\bigr]=1/(4\sin^2(\theta/2))$
for $g\in SU(2)$ with eigenvalues $(z,\bar z)$. Class data used: sizes
$\{1,1,6,4,4,4,4\}$, traces $\{2,-2,0,-1,1,-1,1\}$, with $Q_8$ = the trace
$\{2,-2,0\}$ block. This is a **second, independent derivation** of
`lem:exact-eta-ledger` and should be recorded as such — sc.142 computed it via
the APS-II/Gilkey defect formula; 523 computes it from the group's conjugacy
classes with a different code path and no shared constants.

### 7.2 K2 FIRED — the η-ledger cannot obstruct the trivial holonomy sector [A4]

Sector decomposition under $W_4=\diag(\omega,\omega,\omega,1)$, computed from
the Pati–Salam branchings rather than tabulated:

| content | $(n_0,n_1,n_2)$ |
|---|---|
| $\mathbf{16}\to(\mathbf4,\mathbf2,\mathbf1)\oplus(\bar{\mathbf4},\mathbf1,\mathbf2)$ | $(4,6,6)$ |
| $\mathbf{15}$ of $SU(4)$ | $(9,3,3)$ |
| $\mathbf6=\Lambda^2\mathbf4$ | $(0,3,3)$ |
| $\mathbf{45}$ | $(15,15,15)$ — **equidistributed** |
| $3\times\mathbf{16}$ | $(12,18,18)$ |
| $2\times\mathbf{45}$ | $(30,30,30)$ |

Assembled phases:

| content | SM holonomy | trivial holonomy | difference |
|---|---|---|---|
| $3\times\mathbf{16}$ | $23/3$ | $167/3$ | $\mathbf{48}$ |
| $2\times\mathbf{45}$ | $195/8$ | $835/8$ | $\mathbf{80}$ |
| full | $769/24$ | — | $\mathbf{128}$ |

Every difference is an **integer**, so $\exp(2\pi i\,\Phi)$ is identical in the
two sectors. The trivial vacuum is not obstructed.

**The reason is structural, not an accident of the content.** With
$\eta_1=\eta_2$,

$$\Phi_{\rm triv}-\Phi_{\rm SM}=(n_1+n_2)\bigl(\eta_0-\eta_1\bigr)
=(n_1+n_2)\cdot\tfrac43,$$

so the obstruction vanishes **iff $3\mid(n_1+n_2)$** — and the charged-weight
counts are $36$, $60$, $96$, all divisible by three. The criterion is sharp,
not vacuous: the certificate's probe shows a content with $n_1+n_2=1$ *would*
obstruct, with $\Delta=4/3\notin\Z$. What kills the route is that the committed
content forms complete $\Z_3$ multiplets.

### 7.3 K3 FIRED — the η-ledger is Galois-blind to the orientation bit [A5]

$\eta(\chi_1)=\eta(\chi_2)$ **identically**, for two computed reasons that
compound: the defect $1/(2-\tr g)$ is real, and the two non-trivial cosets
carry **identical trace multisets** $[-1,-1,-1,-1,1,1,1,1]$ (each is one
order-3 class of size 4 plus one order-6 class of size 4). The ledger therefore
cannot see $\omega\leftrightarrow\omega^2$ — which is precisely the bit A5
needs. This reproduces, and supplies the group-theoretic reason for, the
monolith's own statement at the $m_s/m_d$ derivation that the overlap cancels
because "$\chi_2=\bar\chi_1$ and the defect is real".

### 7.4 K4 did not fire

The full-content phase is $769/24\equiv 1/24 \bmod 1$ — genuinely non-integral.
The ledger carries a real phase; it simply carries the *same* phase in both
holonomy sectors. This matters: the negative is not "there is nothing here",
it is "what is here is blind to the two questions asked of it".

### 7.5 What this closes, and what it does not

**Closes.** The boundary η-ledger — the corpus's own natural candidate, and the
object `rem:LR-resolution` Candidate 2 gestures at via the 3d Chern–Simons term
— cannot force either A4 or A5. Combined with the four already-closed routes
(static energetics sc.101, dynamical energetics sc.149, measure/decoration
gate 454, minimality sc.520 K7), this is the **fifth independent negative** on
forcing discrete data, and the first that is an obstruction-shaped rather than
a preference-shaped argument. A4 and A5 stand as ledger entries.

**Does not close** — two objects remain untested, and neither is reached by
anything above:

1. **The 5d Dai–Feed anomaly proper.** $\Omega^{\rm spin}_5(B\Z_3)$ (or its
   spin$^c$ analogue) was not computed; K5 forbade any claim resting on it.
   The 3d boundary ledger's blindness is suggestive but not decisive for the
   5d object.
2. **$\mathrm{Im}(\chi_{\mathbf{16}})$ — and this is the sharper residual.**
   `rem:LR-resolution` Candidate 2 names the *imaginary part of the character*
   as the parity-odd carrier. That is a **different object** from the η-ledger
   tested here, and it is different in exactly the way that matters: the
   η-defect is real *by construction*, so K3 says nothing about
   $\mathrm{Im}(\chi_{\mathbf{16}})$. **A5 is therefore not closed by this
   gate** — the specific object the corpus names has still not been evaluated.
   Recording this rather than banking the broader-sounding null.

### 7.6 Named successors (each needs its own registration)

1. **Evaluate $\mathrm{Im}(\chi_{\mathbf{16}})$ on the $T^*$ classes** and its
   3d Chern–Simons assembly on $S^3/T^*$ — the actual Candidate-2 object, and
   the highest-value remaining shot at A5. Cheap: the same class data, one
   different invariant.
2. **$\Omega^{\rm spin}_5(B\Z_3)$**, if and only if successor 1 is also
   negative. Expensive, and worth commissioning only on a live target.
3. Feed the K2 divisibility criterion $3\mid(n_1+n_2)$ back into
   `rem:trivial-vacuum` as the reason the boundary phase cannot resolve the
   sector choice, complementing the existing energetic statement.

Next free script: 524.
