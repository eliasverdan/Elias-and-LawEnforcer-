# Evaluating c = CS(S³/T*, ρ_R) — REGISTRATION BEFORE EVALUATION

**Gate 526 — 2026-08-09**
**Certificate:** `scripts/526_cs_invariant_evaluation.py`
**Executes:** gate 525's named successor **(1)** — the single number A5 now
rests on.
**Consumes:** gate 525 (§7.6), gate 524, gate 523; `rem:LR-resolution`,
`rem:strong-CP`, `thm:finite-action-crepant-ade-closure` (the $E_6$ cap
bounding $S^3/T^*$).

---

## 0. The question

Gate 525 reduced ledger entry **A5** to one number:

$$\text{vacuum splitting}=44\,c,\qquad c=\mathrm{CS}_{S^3/T^*}(\rho_R),$$

with $\rho_R$ the order-three flat $SU(2)_R$ holonomy. **A5 is lifted iff
$c\neq0$.**

## 1. Method (frozen)

$S^3/T^*$ bounds the negative $E_6$ ALE plumbing the framework already owns.
For a flat connection at the boundary of such a plumbing, the Chern–Simons
invariant is the instanton-number defect of any extension, computable from the
Cartan data:

$$c \;\equiv\; v^{\mathsf T}C_{E_6}^{-1}v \pmod 1,$$

$v$ the class in $H^2$ restricting to the chosen boundary torsion element.
Exact rational linear algebra only; no floats in any decision path.

**Anchor before applying.** The same machinery is run on $A_2$, whose plumbing
bounds the lens space $L(3,1)=S^3/\Z_3$, where the classical answer
$\mathrm{CS}=-k^2q^*/p \bmod 1$ is known independently. The E₆ number is
reported only if the A₂ anchor reproduces the classical value.

## 2. Pre-registered kills (FROZEN)

- **K1 (voids the run).** If $\det C_{A_2}\neq3$, $\det C_{E_6}\neq3$, or the
  discriminant groups are not $\Z_3$, the Cartan data is wrong.
- **K2 (voids the run).** If the $v^{\mathsf T}C^{-1}v$ machinery fails to
  reproduce the classical lens-space CS on $A_2$ (up to a declared overall
  sign convention), the method is wrong and the $E_6$ value may not be
  reported.
- **K3 (closes A5 NEGATIVE).** If $c\equiv0\bmod1$, the relative $\theta$
  splitting vanishes, A5 is unfillable by this mechanism, and the ledger entry
  stands permanently.
- **K4 (coefficient identification — the honest weak link).** Gate 525 wrote
  $\delta\theta = k_L\mathrm{CS}(W_L)-k_R\mathrm{CS}(W_R)$ from the structure.
  The bulk-to-boundary reduction of $\int F\wedge F$ to the boundary CS
  invariant is standard; what is **not** derived is that the fermion-induced
  level is the same $k=22$. This gate must state which parts are derived and
  which assumed, and must not let the $c\neq0$ conclusion depend on the
  precise level — only on its non-vanishing.
- **K5 (Galois check).** Gate 523 K3 and the discriminant form are both blind
  to $\omega\leftrightarrow\omega^2$. The gate must verify that the
  discrimination here is **slot-based** ($W_L$ vs $W_R$) and therefore
  unaffected by that blindness. If the discrimination turns out to require
  distinguishing $\omega$ from $\omega^2$, it dies to the same wall.

## 3. Declared exits

- **Exit 1 — $c\neq0$: A5 FILLED.** Mechanism complete; A5 merges into the
  orientation entry; **the input ledger shrinks by one.**
- **Exit 2 — $c=0$: A5 CLOSES NEGATIVE.** The entry stands permanently.
- **Exit 3 — method fails** (K1/K2), nothing reportable.

## 4. Predictions recorded in advance

- **P1.** K1, K2 hold. The A₂ anchor gives $v^{\mathsf T}C^{-1}v=2/3$, matching
  the classical $L(3,1)$ value $-1/3\equiv2/3$.
- **P2.** For $E_6$ the answer is the discriminant-form value, $4/3\bmod2\Z$,
  i.e. $c\equiv1/3\bmod1$ — **non-zero**. → **Exit 1**.
- **P3.** K5 clears: the SM/mirror pair differ by *which slot* carries the
  non-trivial holonomy, not by $\omega$ vs $\omega^2$, so the Galois blindness
  of gates 523/526 is irrelevant here.
- **P4.** A cross-check worth recording: gate 523 found
  $\eta_0-\eta_1=4/3$ on the same boundary. If the $E_6$ discriminant value is
  also $4/3$, the two are manifestations of one discriminant form and that
  agreement is a non-trivial consistency, not a coincidence.

## 5. What this gate does NOT do

- It does not derive the fermion-induced level (K4).
- It does not fix the overall sign convention of CS; only $|c|$ and $c\neq0$
  are at issue.
- It does not itself perform the ledger merge — that is an author decision on
  a repaired `rem:LR-resolution`.

---

## 6. Results (run of 2026-08-09; script 526, **19/19 computed + 3 asserted**)

**EXIT 1 — $c\neq0$. A5 IS FILLED.** K1, K2, K3 and K5 all failed to fire. All
four predictions confirmed, including the P4 cross-check.

### 6.1 The anchor (K2) held at two points

$A_2$ plumbing, generator $v=(1,0)$: $v^{\mathsf T}C_{A_2}^{-1}v=2/3$, against
the classical $L(3,1)$ value $\mathrm{CS}=-k^2q^*/p=-1/3\equiv2/3$. Second
point $k=2$ agrees. The method is validated before use.

### 6.2 The evaluation

| class $v$ | $v^{\mathsf T}C_{E_6}^{-1}v$ | mod 1 |
|---|---|---|
| $(0,0,0,0,0,0)$ | $0$ | $0$ |
| $(0,0,0,0,0,1)$ | $4/3$ | $1/3$ |
| $(0,0,0,0,0,2)$ | $16/3$ | $1/3$ |

$$\boxed{\;c=\mathrm{CS}_{S^3/T^*}(\rho_R)=\tfrac13\pmod 1\;\neq\;0\;}$$

Vacuum splitting $=44c=44/3$, exactly as gate 525 predicted in form.

### 6.3 Two independent validations that were not put in

**P4 — the same discriminant form gate 523 met.** The $E_6$ discriminant
quadratic form value is $q_{E_6}=4/3\bmod 2\Z$, and gate 523's boundary
$\eta$-gap was $\eta_0-\eta_1=4/3$. **They are the same number**, arrived at by
completely different routes — one from binary-tetrahedral character theory and
an APS/Gilkey defect sum, the other from the $E_6$ inverse Cartan matrix. One
discriminant form, two manifestations.

**Nikulin gluing, reproduced without being assumed.** The two numbers computed
here for unrelated purposes satisfy
$$q_{A_2}+q_{E_6}=\tfrac23+\tfrac43=2\equiv0\pmod{2\Z},$$
which is exactly the gluing congruence that makes $A_2\oplus E_6$ complete to
the unimodular $E_8$ (`thm:finite-action-crepant-ade-closure`; sc.91). This was
not a target of the gate — it is a consistency check that fell out.

### 6.4 K5 cleared — the Galois wall does not apply

The $E_6$ discriminant form is even, $q(x)=q(-x)$, so $c$ takes the *same*
value on both non-trivial classes: the CS invariant is Galois-blind to
$\omega\leftrightarrow\omega^2$, exactly like gate 523's $\eta$-ledger.

**It does not matter here.** The SM and its mirror differ by *which slot*
carries the non-trivial holonomy — $(W_L,W_R)=(I,\rho)$ versus $(\rho,I)$ —
not by $\omega$ versus $\omega^2$. The splitting is
$$\delta\theta(\text{SM})=-\tfrac{22}{3},\qquad
\delta\theta(\text{mirror})=+\tfrac{22}{3},$$
non-zero despite the blindness. This is the one place in the A4/A5 arc where
the Galois wall that killed everything else does not stand in the way.

### 6.5 K4 — what is derived and what is not

- **DERIVED.** $c=1/3\neq0$, by anchored exact Cartan arithmetic. The
  bulk-to-boundary reduction of $\int F\wedge F$ to the boundary CS invariant
  is standard.
- **NOT DERIVED.** That the fermion-induced level is exactly $k=22$. Gate 525
  computed that as a Dynkin-index sum; its identification with the induced
  $\theta$-coefficient is assumed. **The A5 conclusion does not depend on it** —
  the splitting is (level)$\times c$, and only non-vanishing is needed.
- **NOT FIXED.** The overall CS sign convention. Only $|c|$ and $c\neq0$ matter.

### 6.6 Consequence for the ledger — prepared, not applied

Chain now complete: the relative $\theta$-term is $\sigma$-even hence permitted
(gate 525), the spacetime orientation breaks $\sigma$ (gate 525 K4), and the
resulting SM/mirror splitting is non-zero (this gate). **A5 is therefore not an
independent input** — it is carried by the spacetime orientation bit already in
the ledger.

Gate 522's **CTRL-3** forbade merging A5 into the orientation entry *without a
certificate*. That certificate now exists. The merge would take the
authoritative input ledger from the state gate 522 left it in **down by one
entry** — the first reduction in the discrete-sector ledger in this arc.

Per the programme's convention (cf. gates 476, 482, 487) a ledger change of
this kind is an **author decision** and is **not applied here**. What is ready:
delete the A5 entry from `sec:reader-guide`; extend the orientation entry to
record that it now carries the $L\!\leftrightarrow\!R$ assignment via the
$\sigma$-even relative $\theta$-term with splitting $44c=44/3$; cite gates
524–526.

### 6.7 Certificate defect, on the record

Run 1 returned 16/18. Both failures were in the **P4 probe, not the content**:
it compared the raw rationals $4/3$ and $16/3$ and reported disagreement. The
discriminant *quadratic* form takes values in $\Q/2\Z$, not $\Q$, and
$16/3-4/3=4\equiv0\bmod 2\Z$ — the values agreed all along at the correct
modulus. Fixed, disclosed in situ, and the Nikulin cross-check (§6.3) was added
at the same time as a stronger independent validation. No criterion was
relaxed; $c=1/3$ is identical across both runs.

### 6.8 Named successors

1. **Author decision on the merge** (§6.6), then propagate to
   `sec:reader-guide`, `rem:LR-resolution` and `rem:strong-CP`.
2. Derive the induced $\theta$-coefficient properly (K4), if the exact
   splitting magnitude is ever wanted. Not needed for A5.

Next free script: 527.
