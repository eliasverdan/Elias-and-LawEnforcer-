> # ⚠ STALE — SUPERSEDED 2026-08-09 (gates 522, 528)
>
> **This report describes an architecture the programme no longer uses. Do not
> quote it as current.**
>
> It presents "colour = a primitive `A₂ ⊂ E₈`" as the framework's one
> irreducible identification. The RA decision of 2026-07-26 removed that
> reading: the carrier `G_geom` is **unavailable and not adopted**
> (`rem:E6-not-E8-contraction`, `rem:bridge-irreducible`). Imposing the
> colour-period condition alongside the derived cap condition collapses all 240
> `E₈` roots, giving link `S³/2I` with `H₁ = 0` — destroying the `S³/T*`
> boundary the entire generation sector requires. **Colour is realised in the
> fibre/Wilson sector, not by collapsed K3 cycles.**
>
> Consequences: there is **no colour-placement input awaiting derivation**
> (gate 522); the sc.101/118/149/150 non-selection results concern a hypothesis
> the paper does not use; and the residual colour clause in
> `thm:finite-action-crepant-ade-closure` was audited at gate 528 and found
> **redundant, not an input** — the `E₆` cap is derived colour-free from
> {Kronheimer ADE cap, Nikulin glue integrality, parity selector, premise (b)}.
>
> What survives unaffected: the *lattice* fact `A₂^⊥ = E₆` inside `E₈`, which is
> a theorem (`lem:colour-cap-index-three`, gate 502 CTRL-1 = **T**), and the
> uniqueness enumeration below.

# Input 3 — colour `A₂⊂E₈`: derivation attempt and clean certification

**v94, 2026-06-28.** Settles the programme's last reducible-looking structural identification:
the placement of colour as a primitive `A₂` root subsystem inside an `E₈` summand of the K3
lattice (the "no-mixing" / `E₈`-singularity locus). New committed scripts: **148** (uniqueness),
**149** (dynamical determinant), **150** (non-energetic/anomaly). All passing (15/15, 12/12, 12/12).

> **One-line verdict.** The locus is **NOT independently derived** (no static spectral-action
> functional selects it — the static determinant points the *other* way, and the full/dynamical
> determinant confirms rather than reverses that), but it **IS cleanly certified as the unique
> placement consistent with the observed colour `SU(3)` and three chiral generations**. The input
> reduces to *the observed spectrum*, exactly as the order-three restriction was reduced to
> `Z(SU(3)_C)`. **Result: WIN B (certified-irreducible + uniqueness-reduced).** WIN A is not opened
> by any static energetic or consistency route.

---

## 0. The question and the prior arc

A companion coherency analysis reduced the paper's apparent four structural inputs to **two
postulates** (the bundle-of-Lorentzian-metrics ontology; the NCG/spectral-action principle) plus
**one structural identification** — colour `= A₂⊂E₈`. Everything else discrete is a consequence:
complement `E₆`, link `S³/T*`, Wilson `Z₃=Z(SU(3)_C)` (sc.117), generations `disc(E₆)=3` (sc.121).
The prior arc leaned toward "irreducible":

- **sc.95** — a primitive `A₂` that genuinely mixes with `3H` and still admits unbroken `SU(3)`
  *exists*: no-mixing is a genuine **geometric input**, not a lattice tautology.
- **sc.96** — the primitive `A₂(−1)→Λ_K3` embedding is **unique** (Nikulin 1.14.4); the residual is
  *placement*, not an alternative embedding class.
- **sc.99/102** — no-mixing `⟺` `A₂⊕E₆` saturating to one `E₈` singularity `⟺` the index-three
  chiral generations exist.
- **sc.101** — the static heat-kernel `a₀ ~ +Str(1)·Vol` rises with massless gauge dof, so the
  **static determinant disprefers** enhancement (prefers a smooth, gauge-broken K3).
- **sc.118** — the colour↔cap-`E₈` identification is the irreducible **"two geometries"**
  obstruction (rank `E₆=6`, `E₈=8 > 5 =` rank of the fibre gauge `K`); no energetic/Hosotani/
  anomaly functional selects it.

This session settles the status along the three lines of attack in the brief.

---

## 1. Uniqueness verdict — `scripts/148_colour_locus_uniqueness.py` (15/15)

**Claim proved (computationally, by full ADE enumeration):** conditioning on (a) the observed colour
`SU(3)` realised as ADE gauge enhancement and (b) exactly three chiral generations, the placement

```
   colour A₂ ⊂ E₈ ,   cap = A₂^⊥ = E₆ ,   Wilson deck = Z₃ ,   n_gen = 3
```

is the **unique** primitive ADE configuration in the K3 lattice. Each arrow is a separate,
non-circular check:

| Step | Forcing | Reason | Status |
|---|---|---|---|
| 1 | colour `SU(3)` → colour roots `= A₂` | `A₂` is the **unique** rank-2 simply-laced root system of `su(3)` (`A₁⊕A₁=su(2)²`; `B₂/C₂/G₂` non-simply-laced, excluded by ADE). `disc(A₂)=3`. | forced |
| 2 | `n_gen=3` → deck `= Z₃` → `disc(cap)=3` | `n_gen = |Γ_W|` (APS index, `thm:regular-z3-k3`); `3` ⇒ `Γ_W=Z₃` (only order-3 group) ⇒ cap discriminant `3`. | forced |
| 3 | `disc(cap)=3` + single ADE + zero residual gauge → cap `= E₆` | Enumerated over **every** simple ADE `G`: only `G=E₈` has a colour-`A₂` whose orthogonal cap (`A₂^⊥`) has discriminant `3` (it is `E₆`); `E₆` also uniquely leaves zero residual massless gauge (sc.100). | forced |
| 4 | `A₂⊕E₆` one ADE → `G=E₈` | `A₂⊕E₆` (rank 8, disc 9) has an index-3 even overlattice of disc 1 = the **unique** even unimodular rank-8 lattice `E₈`. | forced |

**The enumeration table (computed):**

```
  G    rkG      cap  rk disc(cap) glue idx  A₂⊕cap=G?
  A3..D6 ......  (caps fail "A₂⊕cap spans G": colour A₂ is not half the singularity)
  E6     6    A2+A2   4         9        3         True
  E7     7       A5   5         6        3         True
  E8     8       E6   6         3        3         True   ← unique survivor of disc(cap)=3
```

Among the exceptional `G` (the only ones where `A₂⊕cap` spans `G`), the candidate generation count
`disc(cap)` is `9 / 6 / 3` for `E₆ / E₇ / E₈`. **Only `E₈` gives `3`.** The `A_n/D_n` totals fail
even the "factor" condition (colour `A₂` plus its complement do not span the singularity).

**The decisive move (Step 5 of the script).** The mixing competitor of sc.95 carries an *orthogonal*
`A₂⊕E₆` (disc 9, **no glue**), hence **no mixed roots, hence no index-three chiral sector**.
Requiring three chiral generations therefore **excludes** the mixing `A₂`. Combined with sc.102's
equivalence:

```
   no-mixing  ⟺  E₈ local singularity  ⟺  three chiral generations exist.
```

**Reduction achieved.** "Colour `A₂⊂E₈`" adds **no free geometric choice beyond the observed
spectrum**: it is the geometric encoding of "colour `SU(3)` + three chiral generations." This is the
sought analogue of the order-three → `Z(SU(3)_C)` reduction. **The input list shrinks honestly: I3 is
not an extra postulate — it is the chiral-matter content in geometric clothing.**

---

## 2. Dynamical-selection verdict — `scripts/149_dynamical_determinant_locus.py` (12/12)

**The brief's failure mode confronted head-on: does the *full/dynamical* determinant overturn the
static dispreference of sc.101?** **No — it confirms it.**

Model the enhancement modulus `a ≥ 0` = area of the collapsing colour `A₂` cycles (`a=0`: singular,
`SU(3)` unbroken, the 6 colour W-bosons massless; `a>0`: resolved, `m_W(a)=g·a`). The
moduli-dependent piece of the relative determinant — the finite vacuum energy that forwards `Λ_det`
(sc.105/106/122/129/130) — is the one-loop Coleman–Weinberg energy of that **purely bosonic** tower
(cap-dependent content is pure gauge, sc.101, so no Bose–Fermi cancellation):

```
   V(a) = (N_B / 64π²) (g a)⁴ [ ln((g a)²/μ²) − 3/2 ].
```

- **`V(0) = 0` and `V(a) < 0` for small `a>0`** ⇒ the enhanced point `a=0` is a **local maximum** of
  the dynamical vacuum energy: the saddle *lowers* its energy by resolving the singularity.
- The minimiser sits on the **smooth** side: `a_min = (μ/g)·exp((c−½)/2) ≈ 2.355` (analytic =
  numeric), with `V(a_min) ≈ −0.035 < 0 = V(0)`.
- The two other static pieces point the **same way**: the leading `a₀ ~ +Str(1)` is maximal at `a=0`
  (more massless dof), and the gravitational BPS action `12π²(r−η)` increases with enhancement rank
  (`E₈, r=8` costs most). **All three static pieces disprefer the locus; there is no static
  reversal.**

**The only object that traps the modulus at `a=0` is non-static.** The Dvali–Kofman "Beauty is
Attractive" mechanism produces `n_χ ~ (g|ȧ|)^{3/2}` quanta of the becoming-massless field during
cosmological *rolling*, giving a linear cusp `V_trap = g|a|·n_χ` that traps `a→0`. In the static
limit `ȧ→0` this vanishes identically (`n_χ=0`, no force). It is a particle-production backreaction
**outside the spectral-action variational principle.**

**Verdict: no WIN A from the dynamical determinant.** Quantitatively, the finite/dynamical
determinant *strengthens* sc.101 — it upgrades the numerical dispreference to an analytic statement
(`a=0` is a CW maximum). Any selection of the locus is **cosmological, not vacuum-energetic**.

---

## 3. Non-energetic verdict — `scripts/150_nonenergetic_anomaly_selection.py` (12/12)

**Does an index/anomaly/consistency condition select the locus where energetics cannot?** It selects
the **cap**, given the observed matter — reinforcing WIN B — but it does **not** force the locus over
a smooth K3 (no WIN A).

- **Anomaly-safety.** A simple algebra is free of a cubic gauge anomaly iff it has **no degree-3
  Casimir**. Computed degrees: `E₆ = {2,5,6,8,9,12}` and `SO(10)=D₅ = {2,4,5,6,8}` are **safe**;
  `SU(3)=A₂ = {2,3}` and `SU(6)=A₅ = {2,3,4,5,6}` are **not**.
- **The SM family.** `27` of `E₆` branches `27 → 16+10+1` of `SO(10)`: it uniquely **contains** the
  complete anomaly-free SM family (the `16`, incl. `ν_R`). The index-three glue sector is exactly
  `(27,3)+(\overline{27},\overline 3)` (`162 = 81+81`, 27 distinct `E₆` weights per triality class,
  reproducing sc.117) `= 3×27 = 3` SM families.
- **Integer index / McKay.** Relative APS index `= glue index = 3` (integer); `Z₃` deck `= disc(E₆)
  = |T*/Q₈| = 3`.
- **Cap selection.** Among the rivals that can pair with colour `A₂` (`E₆` in `E₈`, `A₅` in `E₇`,
  `A₂⊕A₂` in `E₆`), **only `E₆` is simultaneously anomaly-safe, contains the `16`, and has disc 3.**

**Honest scope (Part E).** A smooth K3 (0 generations) is *also* anomaly-free. So anomaly
cancellation **cannot** force enhancement over a smooth K3; it discriminates the cap **given** that
we demand the observed chiral family. This is a reduction to the observed spectrum (WIN B), not a
from-nothing forcing (WIN A).

---

## 4. Final status

| Line of attack | Outcome |
|---|---|
| **Uniqueness given observation** (sc.148) | **WIN B.** `A₂⊂E₈`/`E₆` is the *unique* placement consistent with observed colour `SU(3)` + 3 chiral generations. Input I3 reduces to the observed spectrum. |
| **Dynamical determinant** (sc.149) | **No WIN A.** The full/finite relative determinant *confirms* sc.101 (the enhanced point is a CW maximum); the minimiser is the smooth K3. Selection, if any, is non-static (cosmological trapping). |
| **Non-energetic / anomaly** (sc.150) | **No WIN A; reinforces WIN B.** Consistency selects the cap `E₆` given the SM family, but does not force enhancement over a smooth K3. |

**Headline: CERTIFIED-IRREDUCIBLE + UNIQUENESS-REDUCED (WIN B), as the brief anticipated.**

The colour-`A₂⊂E₈` identification is **not independently derivable** within this architecture: no
static spectral-action functional selects it (the static determinant points the other way, and the
dynamical determinant confirms that), and the "two geometries" rank obstruction (sc.118) is
genuine. But it is now **cleanly certified as the unique placement** consistent with the observed
gauge group and three chiral generations, and is *equivalent* to "three chiral generations exist."
The unconditional core's assumption surface is therefore **provably minimal**:

> **Two postulates** (Lorentzian-metric-bundle ontology; NCG/spectral-action) **+ one structural
> identification** (colour geometrised in `E₈`) **= the chiral-matter content of the observed
> spectrum.**

This makes I3 honestly the *same kind of object* as "the SM gauge group" — an observed input the
geometry encodes, not a free dial.

### Why this is a result, not a failure

The static determinant pointing the "wrong way" (sc.101) is not a defect to be papered over — it is
**the** content: it proves the locus is *not* energetically selected, which is exactly why the only
honest status is "unique given the observed spectrum." A clean no-go on energetic derivation +
a uniqueness theorem on consistency is a stronger, more defensible position than a fragile claimed
"derivation," and it leaves the input list provably minimal.

---

## 5. Feedback into the paper (recommended edits)

1. **Abstract — "two postulates + one identification" framing.** Add a clause that the single
   structural identification (colour in `E₈`) is now *certified unique given the observed gauge group
   and three chiral generations* (sc.148), and is *equivalent to the chiral-matter content* — not an
   independent geometric dial. Note the static and dynamical determinants both disprefer it (sc.101/
   149), so it is an honest input, not a derivation.

2. **`rem:colour-period-sources` (L5299–5375).** This remark already states the no-mixing⟺E₈⟺3-gen
   chain and the static-determinant dispreference. **Append** the sc.148 uniqueness result (only `E₈`
   among all simple ADE `G` yields a colour-`A₂` cap of disc 3 = `E₆`) and the sc.149 sharpening
   (the *finite/dynamical* relative determinant also makes the enhanced point a CW maximum; selection
   is cosmological, not vacuum-energetic). Replace "single dynamical selection question" with
   "uniqueness-certified given the observed spectrum; energetic selection is a clean no-go (static +
   dynamical), the only candidate selector being non-static moduli-trapping."

3. **`thm:k3-ade-wilson-link` / `discrete_sector_parameter_free.tex`.** Add a one-line corollary:
   the placement is the unique ADE configuration consistent with `SU(3)_C` + 3 chiral generations
   (sc.148), so the discrete sector's single irreducible input (route (a)) is exactly the observed
   chiral spectrum.

4. **`PROGRAMME_STOCKTAKE_v94_CURRENT.md` Tier-2 #5 ("Dynamical vacuum selection").** Update: the
   dynamical/finite determinant question is **resolved as a no-go** (sc.149 — confirms the static
   dispreference; the enhanced point is a CW maximum). Move the item from "open" to "settled no-go;
   the locus is uniqueness-certified given the observed spectrum (sc.148), selection is cosmological
   (trapping), outside the static saddle." I3 remains an honest **input**, but a *provably minimal*
   one (= the observed spectrum).

---

## 6. Scripts (committed, all passing)

- `scripts/148_colour_locus_uniqueness.py` (15/15) — ADE enumeration; uniqueness of `A₂⊂E₈`/`E₆`
  given `SU(3)` + 3 generations.
- `scripts/149_dynamical_determinant_locus.py` (12/12) — the finite/dynamical relative determinant
  confirms (does not reverse) sc.101; enhanced point is a CW maximum; only non-static trapping
  selects it.
- `scripts/150_nonenergetic_anomaly_selection.py` (12/12) — anomaly-safety + `27→16+10+1` + integer
  index select cap `E₆` given the SM family; do not force the locus over a smooth K3.
