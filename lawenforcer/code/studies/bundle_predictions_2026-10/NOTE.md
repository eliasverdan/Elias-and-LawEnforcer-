# What only the bundle forces, and what of it is observable (18 October 2026)

*Exploratory assessment, not pre-registered. Nothing here edits the record; propagating it is a separate turn.*
- *The author's brief: "Collect the consequences only the bundle forces (λ = −½ and the de Sitter sign, the spin-PS
  global form with its ℤ₂ strings, triplet-only breaking under strict K2) and assess which are observable."*
- *Record inventory: `working/A_inventory.txt`, with every file:line cited there. Current experimental bounds:
  `working/B_bounds.txt`, from a web search, tagged [L], corrected after the referee.*
- *An independent referee checked the record claims at source, the physics and the literature (`working/referee.txt`,
  with checks in `working/referee_checks/`). It found 4 MUST-FIX, 6 SHOULD-FIX and 12 MINOR items, all accepted (§5).*
- *Tags: [R] record, [L] literature, [C, ref] computed by the referee, [A] short algebra, [I] inference.*
- *The test applied throughout is the 7 Oct screen (START_HERE): would a generic left–right-symmetric Pati–Salam
  model with the same declared inputs give the same answer?*

## 0. Short answer

- **Nothing observable is bundle-only.** The record says so itself, each time naming one exception that is not
  bundle-only either:
  - "Almost nothing that a generic left–right-symmetric Pati–Salam model with the same fields and inputs does not. The
    one exception is shared with the spectral Pati–Salam model: if the scalar potential keeps the symmetries of the
    fluctuated action, the proton does not decay in any channel" (RS l.2469-2472);
  - "Bundle-specific outputs: none"; "Null outputs beyond generic LR-PS: one (O1, NCG-shared, reading N, ...)" (JP
    l.490-491).
- **Unobservable:**
  - λ = −½: "no on-shell consequence" (RS l.672), "unobservable on shell" (SH l.539-540);
  - LR parity as spacetime parity: its scale is untestable, and strong CP stays declared;
  - the KO-6 / Majorana–Weyl datum itself.
- **Not claimed: the de Sitter sign.** It holds only under a product reduction outside the adopted reading
  (SPEC l.284). Λ > 0 is observed, but the adopted reading says nothing about it.
  *25 Oct: the sign also holds only for the unweighted, GL(4)-invariant fibre metric; the density-weighted form has
  the opposite curvature sign at λ = −1/2 (`../topology_cosmology_2026-09-29/SCOPING.md`, note of 25 Oct). The
  cited SPEC line, "Λ is outside the construction", is now l.306.*
- **Observable, but generic:** the declared packages' neutrino masses and 0νββ, and the absence of gauge-mediated
  proton decay.
- **Observable, shared with the spectral PS model (not bundle-forced):** reading N's exact baryon number, so no nucleon
  decay in any channel (DIP A4p). The caveat is that its discriminating label rests on a threshold.
- **Forced under strict K2** (the fermion half derived, its extension to every state declared, and kept by the author
  on 16 Oct). Breaking must go through a triplet, and that gives topologically stable ℤ₂ strings.
  - There is no signal in the record's declared histories. The defect sector is a conditional handle, shared with any
    PS model broken by triplets (§2).
  - There is one falsifier criterion: any R-odd state (§2).
- **Against current data.** These are restated from the record, plus the July 2026 DESI update (§3).
  - Under the record's own rules DESI cuts no band.
  - The newest ΛCDM bounds squeeze normal ordering itself, not the packages.

## 1. The items

| item | forced by the bundle? | shared by generic LR-PS? | observable consequence | against current data |
|---|---|---|---|---|
| λ = −½ | characterised under the closure premise (thm:gauge); the selection uses only λ < −¼ | n/a: any GR-coupled model has GR's field-space metric | none: "no on-shell consequence" (RS l.672); "unobservable on shell" (SH l.539-540) | — |
| de Sitter sign of Λ (R_F = −9) | no, in the adopted reading; only under a conditional product reduction with a regulated fibre volume | n/a | not claimed; "Λ is outside the construction" (SPEC l.284) | Λ > 0 is observed. DESI's evolving-dark-energy hint (Results II 2.8–4.2σ; Results IV 2.7σ, or 3.2σ with SNe) does not bear on a claim the reading does not make |
| spin-PS global form (Spin(1,3) × G_PS)/ℤ₂, fermion parity gauged | yes for the fermions (theorem); for bosons once G_F is the whole theory's group | yes, for any PS model that adopts G_F | ℤ₂ strings and monopoles (§2) | §2 |
| strict K2, triplet-only breaking | under strict K2: an elementary breaking Higgs (10,1,3) or larger (theorem; prior art Martin 1992). A1's composite cone is c-invariant too | yes for the observables (a type-II term with its size declared) | Σm_ν and m_ββ of the declared packages; ℤ₂ strings | §3 |
| LR parity = spacetime parity | yes, as a theorem on the fibre; as an exact symmetry, declared | yes | m_R = 4.52 × 10¹³ GeV (a fit); θ̄ = O(1), so strong CP is not solved | untestable scales |
| PS rather than SO(10) | yes for the type (theorem); the gauged group is matched by declaration (RS l.889-892) | yes: no gauge-mediated proton decay is generic to PS | proton decay; exact B only in reading N | Hyper-K (from 2028; long-term reach ~10³⁵ yr) |
| KO-6 / Majorana–Weyl | yes, given an admitted Majorana mass (theorem) | yes: Majorana neutrinos are seesaw-generic | 0νββ: m_ββ ≲ 11–19 meV in the strict-K2 packages | KamLAND-Zen < 28–122 meV; LEGEND-1000 and nEXO reach part of it |

## 2. Defects and falsifiers

- **What is forced** [A; R; confirmed by the referee].
  - Under strict K2 an elementary breaking Higgs is a (10,1,3) or larger, with B − L = 2 and even under c. Breaking by
    it leaves G_SM × ⟨c⟩.
  - c is not in G_SM (RS l.1590-1595), so π₁ = ℤ₂ and the strings are topological.
  - Under strict K2, c = (−1)^F, so no later condensate can break it.
  - A (4̄,1,2) vev breaks c and gives no strings. Generic PS broken by doublets therefore has none, but any PS model
    broken by triplets has them.
- **Their size, loop model by loop model** [R; L; C, ref]. The two packages give Gμ ≈ 2.9 × 10⁻¹⁰ (B) and 2.0–7.7 ×
  10⁻¹¹ (A1). If the strings formed after inflation:
  - B exceeds the PTA bound (NANOGrav, ~10⁻¹⁰, Nambu–Goto loops of model-A type) and LVK's model-B bound (4 × 10⁻¹⁵);
  - A1 lies below the PTA bound and below LVK's model-A bound (9.6 × 10⁻⁹). It exceeds only LVK's model-B and model-C
    bounds (2.1–7.0 × 10⁻¹⁵);
  - LISA probes Gμ ≳ 10⁻¹⁷.
- **The histories** [R; I].
  - The record requires "PS must break before the end of inflation, with T_RH < m_R = 4.52 × 10¹³ GeV and no
    restoration" (TCS l.92).
  - In its declared histories, with PS broken well before the last ~60 e-folds, the strings and monopoles are diluted
    beyond observation.
  - For B, the monopoles of a PS breaking at m_R (M ~ 1.85 × 10¹⁵ GeV) force that history (RS l.1598-1601).
  - For A1 the record has not assessed monopoles: "In A, SU(4) is broken by the holonomy, not by a four-dimensional
    vev" (JP l.585). Its strings would be excluded after inflation only for LVK's model-B and model-C loops.
  - So a partially inflated or post-inflation A1 network would be a gravitational-wave target. The defect sector is a
    conditional handle, not a null.
- **No B-mode statement** [C, ref; I]. Requiring no restoration bounds the Hubble rate at the end of inflation:
  H_end < (T_c/c)⁴/(T_RH² M_Pl), with c ≈ 0.45 for perturbative reheating.
  - For H2 (T_RH = 10¹² GeV) and T_c ~ m_R, this is about 4 × 10¹³ GeV, the level of the current CMB bound.
  - The bound scales as T_c⁴, and T_c is not computed in the record.
  - It constrains r only if H_* ~ H_end.
  - So the history says nothing definite about B-modes. (The draft's "r ≲ 5 × 10⁻⁵" used TCS's order-of-magnitude
    rule, which drops the prefactor; see §5.)
- **One falsifier criterion: any R-odd state** [R]. This means any state with (−1)^(2s) c = −1, with R = P_M (−1)^(2s)
  (COS l.305-307).
  - Its instances are a superpartner, a stable R-odd relic and a light Pati–Salam-singlet fermion. In SPEC's words: "a
    superpartner, a gravitino, or any other fermion with c = +1 (for example a Pati-Salam-singlet fermion), at any
    mass, falsifies strict K2" (SPEC l.136-137).
  - These falsifiers restate a declared input, strict K2's extension to every state (JP O8), so they are not
    predictions. Reading N's null is different: it follows from the action (O1).
  - They are shared with any model that declares G_F. The record asks for further checks before claiming novelty for
    the SUSY exclusion (COS l.329-330).

## 3. The packages against current data [R; L; C, ref]

These items are restated from the record (DIP rows D2, D9, D13, B9; COS l.43-46; JP O3, O9), plus the July 2026 DESI
update. They test the declared completion packages, not the bundle.
- **Σm_ν under the record's rules.** Under DIP's OD1 and K12, the deciding DESI row is D2′: the oscillation prior,
  Σ(NO) < 103 meV. Every band passes it by construction. The Σ ≥ 0 bounds are reported only.
- **The Σ ≥ 0 bounds, for orientation.**
  - 64.2 meV (DR2 BAO + Planck PR4 + lensing) leaves the bottom 4.0 meV of B's band and 1.7 meV of A1's. That covers
    13 of A1's 20 carriers, and passes the P_F best fit (64.1 meV) by 0.1 meV.
  - DESI DR2 Results IV (July 2026) adds ACT DR6 and SPT-3G D1 and gives 59.2 meV with Lyα full shape. That is below
    every band, and 0.4 meV above the normal-ordering floor (58.8 meV).
  - Without Lyα full shape it gives 56.5 meV. That fails K12, as D4 does, since it excludes normal ordering itself.
  - The packages sit 1.4–5.3 meV above the floor, well inside σ(Σ) = 20 meV. So the squeeze falls on normal ordering,
    not on the packages: "a data hook shared with every normal-ordering model; not a test of the bundle" (COS l.281).
    Type-I content is squeezed as well: T0 gives Σ ≥ 62.2 meV at its primary point.
  - BAU-D's H2 edge, Σ ≥ 62.4–64.2 meV, holds only for δ = 124–244°. For δ = 304–364° there is no certified edge, and
    strict passes reach 60.2 meV. H1 certifies nothing.
  - In w₀w_a cosmology, < 163 meV (record D3; Results IV gives 166 meV), every band survives.
- **Strings.** As in §2: the outcome depends on the loop model and on the history.
- **Proton decay.**
  - Reading N's exact baryon number says no decay in any channel. Its discriminating label is fragile under the
    factor-100 variant, but its physical content is the same under both rules.
  - Hyper-K, from 2028, would exclude reading N by seeing a decay. It would also test the SO(10) cousin's
    τ_p ~ 5 × 10³⁴ yr against Super-K's current 2.4 × 10³⁴ yr.
  - A null result confirms nothing.
- **0νββ.** The strict-K2 packages give m_ββ ≲ 11–19 meV: A1 0.47–11.3 meV, B ≤ 17.5 meV (18.6 meV with free angles).
  That is below KamLAND-Zen's 28–122 meV; LEGEND-1000 and nEXO reach part of the range.

## 4. What this means

- The bundle's content is kinematic, and its observable footprint is the generic left–right Pati–Salam one. The
  restatement already says so.
- What the bundle forces under strict K2 with any observational reach comes in two kinds:
  - one falsifier criterion, any R-odd state, which restates a declared input;
  - a conditional defect handle. B's defects are diluted in the record's histories. A1's would be a
    gravitational-wave target only in a history the record does not declare, and only for model-A-type loops.
- The nearest-to-data numbers, DESI's Σm_ν bounds, squeeze normal ordering itself. They cannot separate the packages
  from it, let alone test the bundle.
- So there is no bundle-only prediction to test. The best use of this inventory is to state the falsifier criterion,
  the conditional defect handle and the DESI status correctly in the papers. The record errors below should be fixed
  in a later record turn.

## 5. Referee and dispositions

Referee: `working/referee.txt` (18 Oct), with checks in `working/referee_checks/`. It found 4 MUST-FIX, 6 SHOULD-FIX and
12 MINOR items. All were accepted.

| item | disposition |
|---|---|
| M1, "new" items were already in the record | Accepted. Retitled "restated from the record, plus the July 2026 DESI update", with the rows cited. The string clause is stated per loop model. |
| M2, the DESI claim | Accepted. §3 rewritten under DIP's OD1 and K12: D2′ decides and every band passes it; the Σ ≥ 0 bounds are reported only. Results IV's 59.2 meV is quoted correctly; the squeeze is on normal ordering. |
| M3, the B-mode inference | Accepted. Replaced by the H_end bound with the standard prefactor (c ≈ 0.45): about 4 × 10¹³ GeV, no definite B-mode statement. |
| M4, "no defect signal" | Accepted. It holds for B in the record's histories. A1's monopoles are not assessed, and its strings are a conditional GW target. |
| S1, the headline quotes | Accepted. Both quotes are given with their exceptions, and the NCG-shared null has its own line. |
| S2, the falsifiers | Accepted. One criterion (any R-odd state) with three instances. They restate a declared input (JP O8), unlike reading N's null. Novelty caveat carried. |
| S3, the de Sitter sign | Accepted. It now reads "Not claimed". |
| S4, LVK's loop models | Accepted. 4 × 10⁻¹⁵ is model B; model A is 9.6 × 10⁻⁹, with the PTA bound strongest. B_bounds corrected. |
| S5, Hyper-K's date | Accepted. 2028. |
| S6, record errors | Accepted, and fixed in the record turn of 18 Oct. Fixes: TCS l.354-357's prefactor (T_RH ≲ 2.1 × 10¹² GeV at H_inf = 10¹³ GeV, not 4 × 10¹¹); the loop-model labels in DIP D13 and D9 and TCS l.92; COS l.289's citation of 2601.16165, now M_ν < 0.049 eV and a reanalysis outside the collaboration; the DESI Results IV update in COS and DIP. Method: dated correction notes beside the original text in TCS and COS; an erratum appended below DIP's frozen marker, whose prefix sha256 (2ac9f5c7…) is unchanged. Uncommitted. |
| m1, m2 | Accepted. SPEC l.136-137 is quoted exactly; SH l.539-540 cited. |
| m3 | Accepted. Tags corrected; the B-mode arithmetic is marked as not in the record. |
| m4 | Accepted. m_ββ ≲ 11–19 meV for the strict-K2 packages. |
| m5 | Accepted. The fragile part is the discriminating label, not the null. |
| m6 | Accepted. Every normal-ordering spectrum shares the squeeze. |
| m7 | Accepted. "A PS breaking at m_R". |
| m8 | Accepted. BAU-D's conditions are stated. |
| m9, m10 | Accepted. Results IV's 2.7σ and 3.2σ added; the w₀w_a bound is 163 meV (166 in Results IV). |
| m11, m12 | Accepted. "An elementary (10,1,3) or larger", A1's c-invariant cone, and "the gauged group matched by declaration". |
