# The inflow-chain attack map (v94) — full input/assumption audit of gates 553–560

> **STATUS UPDATE 2026-08-11 (later same day): X1 and X4 are CLOSED by
> gate 565** (`LENS_FIVE_ZERO_EXTENSION_GATE_v94.md`, EXIT E): the (5,0)
> values are exhibited (`ρ(1) = 1/9`, φ-odd), **the extension is `Z/9`,
> EXHIBITED** (the triangle `3[L] = [(1,4) gen]` closes at functional
> level), the physical content is anomaly-blind on BOTH graded pieces,
> and the SPT terms vanish on (1,4) by filtration. X2/X3/X5–X10 stand as
> written.

**2026-08-11, post-rebuild.** Commissioned question: enumerate the chain and
its inputs & assumptions; identify which are attackable. This is an AUDIT
document, not a gate — nothing here changes any verdict. Labels:
**[COMPUTED]** exact arithmetic in a certificate; **[EXHIBITED]** built from
scratch in-certificate (K5 idiom); **[ANCHORED]** verified present in the
monolith, upstream status inherited; **[IMPORTED]** standard mathematics
taken as given; **[ASSERT]** delegated to a named source, not recomputed;
**[FROZEN-DEF]** a declared definitional step, priced in a registration.

---

## 1. The chain, link by link

**L0 — the target group** (g.553). Reduced `Ω̃^spin_5(BZ₃)`: order 9, E² at
`(5,0)` and `(1,4)`, each `Z/3`; extension unresolved AND unused.
Inputs: `H_*(BZ₃)` [EXHIBITED, periodic resolution + SNF]; coefficient
groups `Ω^spin_t(pt), t ≤ 5 = (Z, Z/2, Z/2, 0, Z, 0)` [IMPORTED, textbook];
AHSS convergence + differentials-by-degree [COMPUTED on the displayed
pattern]. Every downstream claim was verified on BOTH candidate extensions.

**L1 — the swap is inversion** (g.556). `u^k` on `H_{2k−1}`: `u = 2, k =
1, 3 ⟹ −1` [COMPUTED + three anchors]. Consequence: any non-zero functional
value separates the vacua.

**L2 — the coefficient formula** (g.557). On `S¹_{Z₃} × K3` every
*representation-content* (eta-type) functional evaluates to
`C = −Σ_q q·m_q·I_q mod 3`. Inputs: circle rho `ρ(q) = −q/3` [EXHIBITED,
two computations]; product factorization `η(S¹_c × M⁴) = ind × η_circle`
[EXHIBITED on finite chiral models; the manifold-level statement is the
standard APS product formula — IMPORTED, mechanism exhibited];
φ-oddness, extension-independence, pure-gravity-zero [COMPUTED].
**Scope**: the formula covers functionals arising from (Spin×Z₃)-content.
The complement — pure group-cohomology SPT terms `H⁵(BZ₃;U(1)) ≅ Z/3` —
lives at filtration 5 and evaluates to **0** on the filtration-1 class
`[S¹×K3]` (standard filtration argument; NOT yet certified in a gate — see
X4).

**L3 — the committed content census** (g.560, correcting g.558). Every
reading the corpus derives computes `C ≡ 0`:
- regular branch (three family-charge conventions; totals (65,50,23) etc.)
  [COMPUTED; branch ANCHORED to `thm:cover-family`];
- inert branch `3χ_v ⊗ 16` [COMPUTED; ANCHORED to
  `rem:regular-versus-inert-branch`];
- committed completed line `L_idx` — accepted total index **3** at ONE
  character [COMPUTED `−3v ≡ 0`; ANCHORED to `thm:austermann-k3-index`
  (`c₁² = 8` conditional) + `prop:character-confinement` (`3χ_v`) +
  clause (i) "the accepted K3 input"];
- the auxiliary sector triple as a SUM [COMPUTED 0; pump rigidity makes the
  per-sector vector `(1,1,1)`].
The two non-zero readings (one sector-unit alone; a bare `m = 1` charged
fermion) are proper sub-objects of committed structures, promoted nowhere
[ANCHORED anti-declarations: "a family ledger… does not assert"; index
space "not identified with copies of the physical fibre"; the monolith's
only inflow-level sentence is the COMPENSATED one].

**L4 — the parity wall** (g.560). All committed 3d responses are
conjugation-EVEN (`ρ_3d(1) = ρ_3d(2) = −4/3`) [COMPUTED]; an even 3d object
cannot determine the odd 5d extension — so no bosonic/CS rescue.

**L5 — the generator** (g.560, upgrading 556 T3a). `[S¹_{Z₃} × K3]`
generates the `(1,4)` piece: `σ/16 = −1` [COMPUTED from the committed
lattice; the iso `Ω^spin_4 ≅ Z` IMPORTED]; `H₁ = Z/3` [EXHIBITED];
`F₁ ≅ Z/3` [EXHIBITED, AHSS re-run]; detection value `−2h/3 ≠ 0`
[COMPUTED]; `F₁`-membership by construction [ASSERT — the classifying map
factors through the circle].

**L6 — the conditional layer** (g.559, rescoped). IF one new mod-3
declaration + the inflow postulate, THEN the three-target system
{A4 `ΔΦ = 292/3 ≡ 1/3` [COMPUTED], A5 separation [COMPUTED], I3 decoration
pair bound by exact v+c fusion [COMPUTED]} has exactly two conjugate global
solutions — one glue bit [COMPUTED]. Controls: boundary self-class `0/0/0`;
`C = 0` matches nothing; even sector cannot substitute [all COMPUTED].

**Definitional layer inherited throughout** [FROZEN-DEF]: (i) reading the
committed determinant-line phase as a functional of the flat `Z₃`
background (the Dai–Freed reading — without it there is no inflow object at
all, which is *more* negative); (ii) orientation/sign conventions (only
conjugation-classes are claimed); (iii) inside L6 only: the specific
matching equation (boundary invariant = bulk value at unit holonomy).
Beneath everything sits the corpus's own priced decision: the
transported-Wick density as the Lorentzian spectral density
(`rem:transported-Wick-surviving-route-status` — "a definitional physical
decision").

---

## 2. The verdict's load-bearing skeleton

`C ≡ 0` as committed rests on exactly three legs:
1. **Multiplicity ≡ 0 mod 3** — the committed chiral content at any single
   character has multiplicity 3 (the generation count!), and `3ρ ≡ 0`.
2. **Conjugation-evenness** — every committed cross-sector structure is
   inversion-invariant (`(a,b,b)` weights, `𝒥₊`-real blocks, equal
   per-sector indices), and even ⟹ 0.
3. **No committing declaration** — the only structures that would give
   `≢ 0` are sub-objects the corpus explicitly declines to promote.

---

## 3. The attack map

| # | item | severity | assessment & action |
|---|---|---|---|
| **X1** | **The `(5,0)` coefficient is UNCOMPUTED.** The census evaluated the committed content only on the `(1,4)` generator. On `S⁵/Z₃`, lens-space Dirac etas can have denominator 9, so "multiplicity 3 ⟹ 0" is NOT automatic there — `3ρ ≡ 0` needs order-3 values, and the unresolved extension (`Z/9`?) lives exactly here. | **MEDIUM — the one real gap** | Cannot flip the D-block verdict: 556's criterion is `(1,4)`-specific because the committed discriminators (A4/A5/I3 targets) are `(1,4)`-realized and `S⁵/Z₃` is not committed — a `(5,0)`-only reference has no committed boundary partner to match. BUT it is the one uncomputed number in the sector, and computing it is (a) well-posed *because* the `(1,4)` part is zero (the quotient value becomes unambiguous), and (b) may EXHIBIT the extension as a byproduct (a committed value with denominator 9 ⟹ `Z/9`). **Proposed follow-up gate (number to be claimed when commissioned; 561–563 were subsequently claimed by the speculation-frontier arc)**: exact lens-space eta (APS cotangent sums, exact cyclotomic arithmetic) of the committed content on `S⁵/Z₃`. |
| **X2** | **The zero rests on the generation count.** Leg 1 is `3 ≡ 0 mod 3`: the same "3" that gives three generations kills the mod-3 response. `prop:hosotani-closure`'s landscape allowed `N_ind ∈ {3,4}` — the 4-branch would have been NON-blind (`4ρ(v) ≡ ρ(v) ≠ 0`). | **LOW risk, HIGH interest** | Not an attack — a falsifiable LINKAGE: anomaly-blindness ⟺ `3 | content`, the same divisibility as g.523/189. If the committed count ever moved off `0 mod 3`, the blindness flips. Worth one sentence in any future write-up: the theory's proudest output and this negative stand or fall together. |
| **X3** | **`thm:cover-family`'s hypotheses** (family label not gauged; Majorana nondegenerate; Dirac charge distinct) — the regular branch is conditional on the known family hypothesis. | **LOW for this chain** | The census is ROBUST to it: the inert branch (no cover hypothesis) also computes 0, and so does the completed line. The verdict does not need the cover theorem. The hypothesis remains the discrete sector's separately-ledgered input, unchanged. |
| **X4** | **Group-cohomology SPT terms not gate-certified.** The claim that `H⁵(BZ₃;U(1))`-type terms vanish on `(1,4)` (filtration) is stated here from the standard argument, not certified. | **LOW** | Cheap: fold a filtration check into gate 561 (they are exactly the natural `(5,0)` detectors, so 561 must handle them anyway). |
| **X5** | **The matching-equation form in L6** (which boundary invariant equals which bulk value, at which holonomy) was chosen, not derived. | **MOOT now; MEDIUM if ever adopted** | Only alive inside the conditional. If the author ever makes the declaration, the pairing form needs its own derivation gate before any closure claim. Flagged so it cannot slip through silently. |
| **X6** | **Manifold-level product formula and point-group values are imports** (`Ω^spin_t(pt)`, `Ω^spin_4 ≅ Z` via `σ/16`, APS product). | **LOW** | Textbook; mechanisms exhibited on models; consistent with the corpus's treatment in 553 (coefficients standard, the `BZ₃` answer exhibited). An adversary demanding full analytic proofs is demanding the literature. |
| **X7** | **Metric-dependence of the eta ledger.** The ledger values are round-metric; eta is metric-dependent in general. | **LOW** | All used combinations are flat-twist RHO differences (APS II: metric-independent) or mod-1 classes; `ΔΦ` has `ΔN_tot = 0`. Worth one explicit sentence if this enters the paper. |
| **X8** | **Inherited bookkeeping debts — CORRECTED 2026-08-11: BOTH WERE ALREADY PAID.** This map's audit carried a stale summary: (i) the A4/A5/E3 ledger entries were written into `sec:reader-guide` by **g.522 (2026-08-09, 50/50)**, and (ii) the `cor:WL`/`cor:Wilson-unique` correction was applied in the author-authorized g.544 propagation (2026-08-10, backup `.bak_20260810_pre_544_a5`, new `rem:WL-orientation-correction`). | **RESOLVED (verified in-monolith 2026-08-11)** | The referee-proofing batch re-verified all four anchors present (reader-guide entries; the correction remark; the row-21 withdrawal at `rem:octant-row-status`; the benchmark-labeled neutrino rows pointing to the ledger). No debt remains in this row. |
| **X9** | **The committed configuration's own bordism class was never computed** (which element of `Ω̃₅` the physical setup sources). | **LOW** | The negative does not need it (the functional vanishes on all of `F₁` regardless). Becomes relevant only under the declaration scenario. |
| **X10** | **The full 13D tangential family remains unwritten.** Guard (v) was paid at the one-coefficient scope only; the monolith's debt line stands (correctly). | **KNOWN, unchanged** | This chain deliberately answered the one question 556 reduced to. The wider debt (and the open mod-2 classification of `B(T*×G_SM)` noted in the monolith) is untouched. |

---

## 4. What was previously attacked and is NOT reopenable here

The vanishing-form route (553), the real-invariant family (543/544), premise
(b) (545/546/548), η-stabilisation (552), the `(a,b,b)`/summed readings
(558 T5 / 560 census — now including the superselection and confinement
anchors). The 557–560 negatives are CONSONANT with all of these: evenness
and multiplicity-3 are the same walls seen from the 5d side.

## 5. Recommended actions (all author decisions except 561's execution)

1. **Gate 561 — the `(5,0)` completion** (X1 + X4): exact `S⁵/Z₃` etas of
   the committed content; group-cohomology filtration check; possible
   extension exhibit as a byproduct. Well-posed, bounded, and it finishes
   the LAST uncomputed number in the 5d sector.
2. Pay X8's two bookkeeping debts (ledger listing; g.543 correction).
3. If the one-bit declaration is ever contemplated: X5's pairing-form gate
   first.
4. One-sentence linkage note (X2) wherever the result is written up.

*Archive note: the deposit zip rebuilt earlier today (980 files,
`69ddd37a…`) predates this audit document by a few hours; the next rebuild
sweeps it in automatically.*
