# The A₂+A₂ Nikulin glue check — is premise (b) relieved?

**Gate 536 — 2026-08-10**
**Certificate:** `scripts/536_nikulin_glue_a2a2.py`
**Consumes:** `rem:internal-selection-arc`(ii); sc.230/231; sc.520 (premise (b)
= the sole barrier between 3 and 9 generations); gate 526 (the discriminant
values, computed there).

---

## 0. Why this gate exists

In the internal selection scan every ADE total dies a *specific* death:

| total | cap | dies by |
|---|---|---|
| $A$/$D$ series | — | non-root rank-one leftover |
| $E_7$ | $A_5$ | **parity alone** |
| $E_6$ | $A_2{+}A_2$ | **connectedness only** |

The last row is the exposed one. $\operatorname{disc}(A_2{+}A_2)=9$ is **odd**,
so the parity selector misses it, and $9$ is exactly where "nine generations"
would come from. sc.520 concluded that **premise (b) is the sole barrier
between 3 and 9 generations**, and named the untested lever: *the Nikulin glue
integrality condition was never modelled for that case.*

This gate models it.

## 1. Declared question

> Does Nikulin glue integrality exclude the $E_6$-total configuration
> (colour $A_2$, cap $A_2{+}A_2$) **independently of connectedness**?

If yes, premise (b) stops being load-bearing for the generation count. If no,
sc.520's finding is confirmed and its top follow-up closes negative.

## 2. Frozen method

1. **Discriminant data**, recomputed: $\operatorname{disc}(A_2)=\Z_3$ with
   $q=2/3$; $\operatorname{disc}(E_6)=\Z_3$ with $q=4/3$ (both regressed
   against gate 526). Hence $\operatorname{disc}(A_2^{\oplus3})=\Z_3^3$,
   order 27, $q(x,y,z)=\tfrac23(x^2+y^2+z^2)\bmod2\Z$.
2. **Index.** $A_2^{\oplus3}\subset E_6$ requires
   $[\,E_6:A_2^{\oplus3}\,]^2\cdot|\!\operatorname{disc}E_6|=
   |\!\operatorname{disc}A_2^{\oplus3}|$.
3. **Nikulin's criterion.** A primitive embedding needs a glue group $H$,
   **isotropic** in $\operatorname{disc}(A_2^{\oplus3})$, with
   $H^\perp/H\cong\operatorname{disc}(E_6)$ and matching forms. Enumerate all
   subgroups of order 3 and test isotropy exhaustively.
4. **Secondary conditions.** If the glue passes, ask which *other* committed
   criterion could exclude the configuration, and whether any is independent of
   connectedness.

## 3. Pre-registered kills

- **K1 (voids the run).** The discriminant values must regress gate 526
  ($q_{A_2}=2/3$, $q_{E_6}=4/3$) and the index must come out an integer.
- **K2 — premise (b) relieved.** No isotropic glue group of the right order
  exists ⟹ the configuration is excluded by lattice theory alone, and premise
  (b) is no longer the sole barrier.
- **K3 — premise (b) confirmed.** An isotropic glue group exists ⟹ Nikulin
  passes ⟹ sc.520's finding stands and this lever is spent.
- **K4 — scope guard.** "Single-block" and "connectedness" must not be
  conflated. If the only other exclusion is single-blockness, that **is**
  connectedness restated and may not be reported as an independent condition.

## 4. Declared exits

- **Exit 1 — relieved.** K2.
- **Exit 2 — confirmed, lever spent.** K3, with the secondary sweep reported.

## 5. Predictions recorded in advance

- **P1.** K1 passes; the index is 3, since $3^2\cdot3=27$.
- **P2.** **K3 fires — I expect the glue to PASS.** In $\Z_3^3$ with
  $q=\tfrac23(x^2+y^2+z^2)$, squares mod 3 are $\{0,1\}$, so
  $q\equiv0\bmod2\Z$ requires $x^2+y^2+z^2\equiv0\bmod3$, which holds for
  $(1,1,1)$: $q=\tfrac23\cdot3=2\equiv0$. That is an isotropic element, so
  $H=\langle(1,1,1)\rangle$ glues. Nikulin does **not** exclude the
  configuration.
- **P3.** The secondary sweep finds that the only other exclusion available is
  **single-blockness**, which K4 forbids reporting as independent — it is
  connectedness under another name.
- **P4.** → **Exit 2.** Premise (b) is confirmed as the sole barrier, and the
  lever sc.520 named is spent. That is a *useful negative*: it closes the one
  route that might have relieved premise (b), and tells the reader the
  3-vs-9 question rests on exactly one stated premise.

## 6. What this gate does NOT do

- It does not weaken $n_{\rm gen}=3$. Premise (b) is a declared ledger input
  and remains one; this gate settles whether anything else *also* does its job.
- It does not re-open the $E_8$/$E_6$ selection, which is unaffected.

---

*(Everything above this line is fixed before evaluation.)*

---

## 7. Results (run of 2026-08-10; script 536, **12/12 + 1 asserted**)

**EXIT 2 — PREMISE (b) CONFIRMED AS THE SOLE BARRIER.** K2 did not fire; **K3
fired**; K4 held. All four predictions confirmed, including P2, which I
registered against my own hope.

### 7.1 The glue passes

Index: $|{\rm disc}\,A_2^{\oplus3}|=27$, $|{\rm disc}\,E_6|=3$, so
$[\,E_6:A_2^{\oplus3}\,]^2=9$ and the index is **3** — integral.

Exhaustive over all 26 non-zero elements of $\Z_3^3$: **8 are isotropic**, and
they are exactly the all-non-zero ones. The structural reason is computed, not
asserted: squares mod 3 are $\{0,1\}$, so $q=\tfrac23(x^2+y^2+z^2)\equiv0
\bmod2\Z$ requires $x^2+y^2+z^2\equiv0\bmod3$, which forces either all-zero or
all-non-zero.

Full Nikulin condition verified on the witness $H=\langle(1,1,1)\rangle$:
$|H^\perp|=9$, $|H^\perp/H|=3=|{\rm disc}\,E_6|$. **The embedding exists.**

### 7.2 The secondary sweep, and K4

| criterion | verdict on $A_2{+}A_2$ |
|---|---|
| odd discriminant (parity) | **passes** — $\operatorname{disc}=9$ is odd, parity misses it |
| Kronheimer ADE cap | **passes** as a type |
| Nikulin glue integrality | **passes** (this gate) |
| single-block | fails |
| connectedness (premise (b)) | fails — the committed kill |

**K4 held: "single-block" and "connectedness" are the same condition**, not two.
A disconnected ADE configuration is precisely a multi-block one. Kronheimer
attaches one ALE space to each $\Gamma\subset SU(2)$ with a *connected*
exceptional divisor, so $A_2{+}A_2$ is not the resolution of any single
$\C^2/\Gamma$ — it is two separate $A_2$ resolutions. That makes single-blockness
what "one cap" *means* rather than an extra axiom, but it is the same content as
premise (b) and this gate does not double-count it.

### 7.3 What this settles

**sc.520's finding stands, and the lever it named is spent.** The 3-versus-9
question rests on **exactly one stated premise**, and no second condition
independent of connectedness reaches it.

This is a useful negative rather than a disappointment: it closes the one route
that might have relieved premise (b), so the ledger entry is now known to be
load-bearing rather than suspected of being redundant. A reader asking "what
stops nine generations?" gets one answer, and it is a declared input.

Next free script: 537.

---

## Postscript — the "sole barrier" framing is CORRECTED (gate 546, 2026-08-10)

This gate's registration and result are unchanged and remain correct as
computed: the Nikulin glue **passes** for `A₂+A₂`, so lattice theory does not
relieve premise (b), and connectedness is the only condition excluding that
configuration. **What is withdrawn is the inherited sc.520 framing** quoted in
§0 and §5 — "premise (b) is the sole barrier between 3 and 9 generations".

Gate 546 (11/11) shows the "9" was never established. `n_char` is derived in
sc.230 PART D *through the deck group* — `n_char = |Ab(Γ)| = |disc(cap)|`, the
middle equality being McKay **for a single Γ** — and `Z₃×Z₃` is the
discriminant group of **no single ADE cap**. A two-block cap has two deck
groups and no single one, so the chain assigns it no count; the two defensible
readings disagree (9 lattice-multiplicative vs 6 index-additive). sc.230 itself
never claimed the competitor yields nine — its T21 kills the `E₆`-total by K4
alone. Premise (b) is a **well-formedness** condition (there is one deck
group), not a selector between two competing generation counts.

Nothing in this gate's computation depends on the corrected framing.
