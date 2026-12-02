# Deriving r — and dissolving it: parameter-free SM selection on S³/T*

**v94, 2026-07-14 (part 4 of the topological-selection arc; follows sc.221/230/231).**
New committed script: **232** (32/32). Topology lane = 230+ block.

> **One-line verdict.** The task was "derive r = c_F/c_B from the committed heat-kernel
> coefficients and check r > 4/3". Outcome, in three steps: **(1)** the committed Casimir
> ζ(−1/2) towers give **r = 25/106 exactly** — the sign leg (r > 8/73 ⟹ D_CW < 1) is
> internal, but the proxy stability threshold 4/3 **fails** (honest negative); **(2)** the
> proxy's r is an **artifact** — on the actual S³/T* the one-loop functional has *no free
> ratio*: the T*-equivariant per-weight Casimirs are fixed exact rationals e_s = 7/9,
> e_v = −2/9 (sc.197 Layer B, independently re-derived here by a per-element route);
> **(3)** with those kernels the exact 20-sector table puts the **SM Wilson class at the
> strict global minimum among all non-trivial sectors** (V·9 = 527 vs 536 next) —
> **the dynamical-selection leg closes parameter-free**, one level deeper than the task
> asked. Bonus coherence: on the lens L(3,1) the SM would *not* win — only on the very
> space the sc.231 placement scan forces do the dynamics select the SM.

---

## 1. The derived r and the honest negative (T1–T7)

Re-derived exactly from the committed towers (sc.129/130/197 Bernoulli scheme):
f_spin = 25/972, f_vec = 53/486, hence

- **r = c_F/c_B = 25/106 ≈ 0.236**, c_B = 53/1458 > 0, c_F = 25/2916 > 0;
- method-2 identity: V_dim = c_B(−12 + (219/2)r) = **977/1944** — the committed V_CW to
  the last digit (the whole D_CW/Λ_det chain is reproduced by the derived pair);
- **r > 8/73** by the exact factor 1825/848 ≈ 2.152 (sign leg internal; NB the monolith
  prose "clears by ≳2.6×" is a nit — exact factor 2.15);
- **r < 4/3**: within the shifted-tower proxy the SM is *not* the energetic minimum at
  the derived r (the winner there is C-ω-ω) — sc.116's standing verdict, now with the
  exact value. No committed first-principles object (flat r = 1, curved ζ'(0) O(1),
  Bernoulli 25/106) reaches 4/3.

## 2. The r parameter is a proxy artifact (T8–T17)

On the actual quotient there is nothing to derive a *ratio* of: the T*-equivariant
per-weight Casimirs are fixed rationals. Script 232 re-derives them by an independent
route — exact per-element kernels Ê(θ) at θ = π/3, 2π/3 (Hurwitz/Bernoulli over period-6/
period-3 character patterns), explicit T* coset census (4×trace(+1) + 4×trace(−1) per
non-trivial coset), reduction e = −½[Ê(π/3) + Ê(2π/3)]:

- **e_s = 7/9** (spinor), **e_v = −2/9** (transverse vector) — sc.197 Layer B reproduced
  exactly by a different method;
- anchors validate towers and d.o.f. normalisation in the committed frequency scheme:
  conformal scalar 1/240, photon 11/120, Weyl fermion +17/960;
- scheme-robustness proven: the twisted (mean-zero-pattern) kernels are *exactly*
  offset-independent — the regularization anomaly lives only in the untwisted part;
  Abel/Richardson numeric cross-check to 1e-4;
- the lens L(3,1) kernels differ (1/18, −4/9): proxy, lens, and T* are three distinct
  objects. The proxy's single r compresses an object-dependence the actual space does not
  have. **Note e_v < 0: the c_B > 0 convention does not transfer to the quotient.**

## 3. Parameter-free selection: the SM wins on S³/T* (T18–T24)

With the committed orientation (the one anchored by the verified sign chain
V_dim > 0 ⟹ D_CW < 1 ⟹ the scale tower), the sector energy relative to the trivial
vacuum is V·9 = 7F + 2G, where F, G are the charged fermion/gauge weight counts (exact
ℚ(ω) Fourier of the committed characters; SM: F = 73, G = 8 — sc.197's 527/9 anchor).
The full exact table:

| sector | F | G | 9·V |
|---|---|---|---|
| A-I-I (trivial) | 0 | 0 | 0 |
| **B-I-ω (SM) + mirror + conjugates** | **73** | **8** | **527** |
| A-I-ω / A-ω-I | 76 | 2 | 536 |
| D-I-I | 76 | 10 | 552 |
| C-ω-ω (proxy's worst competitor) | 76 | 12 | 556 |
| A-ω-ω | 80 | 4 | 568 |
| C-I-I | 80 | 8 | 576 |
| B-ω-ω | 86 | 10 | 622 |
| D-I-ω / D-ω-I | 86 | 12 | 626 |
| B-I-I | 96 | 6 | 684 |
| C-I-ω / C-ω-I | 96 | 10 | 692 |
| D-ω-ω | 96 | 14 | 700 |

- Trivial = global minimum (every breaking costs energy — consistent with the committed
  V_dim > 0; the trivial branch is `rem:trivial-vacuum`'s remit, outside premise (b)).
- **Among non-trivial sectors the SM class is the strict minimum** — with exact LR-mirror
  and charge-conjugate degeneracies, and a clean structural reason: the SM Wilson line
  *minimizes the charged fermion content* (F = 73, least of all non-trivial sectors).
- **Normalisation-independent:** the ordering survives any overall positive rescaling, so
  it inherits nothing from the model-vs-quotient magnitude item (sc.197 finding B4).
- **Coherence (T23b):** on the lens L(3,1) the minimum is A-I-ω, not the SM. The forced
  topology (S³/T*, sc.231) and the SM-selecting dynamics coincide exactly.

## 4. Consequences

1. **The fixed point (sc.231) is upgraded, not weakened.** Its Hosotani leg no longer
   rests on the counterfactual r > 4/3 conditional; it rests on the exact T*-equivariant
   ordering. Three independent legs now select the SM Wilson line within Z₃: sc.117's
   geometric canonicity, sc.231's consistency requirement (unbroken SU(3) for the
   geometrised A₂), and this parameter-free energetic ordering.
2. **The appendix's r-threshold phrasing at p = 3 is superseded** by the quotient
   computation; the lens-proxy scan retains its role for the p-scan (and the other-p
   eliminations were anyway internalized by sc.231's placement theorem).
3. **sc.116's "global minimum is not the SM"** is confirmed *within the proxy* at the
   derived r, and superseded *on the actual quotient*. Supersession note = author's call.

## 5. Honesty ledger

- **Orientation:** the quotient ordering uses the committed orientation (fermion +,
  gauge −) — the same one that yields the verified D_CW < 1 chain. It is anchored, not
  independently derived here.
- **Magnitude untouched:** the committed V_CW = 977/1944 (feeding D_CW, Λ_det) remains
  the model value; this script's claim is ordering-only (sc.197-B4 Layer-B item intact).
- **Field content:** committed (3×16 ⊕ 2×45 fermions, PS 21 gauge, N_g = 8 adjudicated by
  −12 = −(3/2)·8; coset scalars excluded per sc.130's pin-down).
- **The I3 wall** (geometrisation identification) is untouched, as everywhere in this arc.
- **Margin note:** the SM-vs-nearest gap is 527 vs 536 (~1.7%) — exact integers, no
  tuning, but a fair thing to know.

## 6. Proposed manuscript propagation (NOT applied — .tex shared with the parallel session)

1. In `app:topo-selection`/`app:Z3-enumeration`: record the derived r = 25/106 (proxy),
   the quotient kernels (7/9, −2/9), and replace the r > 4/3 phrasing at p = 3 with the
   parameter-free quotient table (this report §3).
2. A supersession pointer at the sc.116-derived "energetics prefers non-SM" passages:
   proxy-level statement, superseded on the quotient.
3. The "clears by ≳2.6×" prose nit → exact 2.15 (or 1825/848).
4. Colour-bootstrap remark (sc.231 report §6) can now cite the dynamical leg as
   parameter-free.

## 7. Scripts

- `scripts/232_hosotani_r_derivation_quotient_selection.py` (32/32) — committed proxy
  towers re-derived (f_spin, f_vec, r, V_dim identity); thresholds; per-element kernels
  with anchors, scheme-robustness, Abel cross-check, T* coset census; e_s/e_v re-derived;
  exact 20-sector quotient table; lens counterfactual; guards.
- Builds on: 197 (Layer B equivariant Casimirs, method-2), 129/130 (ζ(−1/2) commitment),
  122 (character functional, 8/73), 116 (proxy verdict), 110 (superseded ζ'(0) object),
  `app:Z3-enumeration`, `rem:vcw-exact-status`, `rem:trivial-vacuum`, sc.231 (fixed point).
