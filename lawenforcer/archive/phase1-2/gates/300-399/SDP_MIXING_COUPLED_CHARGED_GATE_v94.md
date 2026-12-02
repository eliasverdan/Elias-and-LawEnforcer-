> # PARTLY STALE — the B4 diagonal-correction conjecture is CORRECTED AWAY
> **Withdrawn:** B4's conjectured diagonal corrections. The diagonals have no
> b-channel: `E2 = k1·p` and `E3 = 9k1·r` are exact, so there was nothing to
> correct. **Stands:** the adjudication itself — the d/e coupling does not
> close the maximality corner, and the ladder re-scoping to the model
> declaration. **Successor:** `SEESAW_PINNED_MIXING_GATE_v94.md`.

# A6 ladder step 1 executed and ADJUDICATED: the d/e coupling does not close the maximality corner — the ladder is re-scoped to the model declaration (v94)

**Gate 392 - 2026-07-31**
**Certificate:** `scripts/392_sdp_mixing_coupled_charged.py` (12/12)
**Dependencies:** numpy + scipy only (the SDP solve is provably moot — see below — so the cvxpy dependency is not exercised)
**Follows:** gate 390 (trace propagation), gate 391 (Lasserre-2 pipeline, s_ub = 0.9997, four-step ladder)

---

## What was built

Gate 391's mixing POP carried only the up-sector charged bands. This gate
coupled in gate 390's full down/lepton system — the trace inversion
(AX ∈ c1-band, BU ∈ c2-band) and the α/β determinant system — via an
**exact elimination of the spurion moduli**: for X, p, y ≥ 0,

> ∃A with A·X ∈ [c1_lo, c1_hi] and A^{3/2}p|y| ∈ [al_lo, al_hi]
> ⟺ c1_lo³(py)² ≤ al_hi²X³ (**D1**) and al_lo²X³ ≤ c1_hi³(py)² (**D2**),

two degree-4 polynomials once X = y² + 2p is a variable (same for B →
E1/E2c). Verified exact in both directions (I1). The coupling costs only
two new variables — Lasserre-2 stays at a 120-monomial basis.

## The adjudication (the actual result)

1. **The β-floor is empty at every budget.** At M3 the lepton determinant
   exceeds the down determinant (De/Dd = 1.426 centrally), so
   be_lo = max(0, (Dd_lo − De_hi)/28) = 0 for **all** C: the trace+det
   d/e system contains no floor on |rv| — the E3-side pinning assumed in
   the ladder scoping does not exist.

2. **The maximality corner survives the coupling.** An explicit interior
   point of the fully coupled constraint set at C = 9 is frozen in the
   script (machine-exact, ≥ 1e-3 dex inside every band edge) with
   **s = sin²(2θ₂₃) = 0.999999968**: the ν 2–3 block goes pseudo-Dirac
   (E2 ≈ 5.0e-4, E3 ≈ 4.7e-4 eV — both tiny), the atmospheric scale is
   carried entirely by the off-diagonal (o ≈ 0.077 eV), the solar
   splitting by 4o²(E2+E3)². Feasible at every budget ≥ 9 (monotonic),
   and verified against the scaled polynomial system the SDP would relax
   (39 inequalities, 7 equalities — the mask-rank lesson applied).

3. **Consequence — ladder steps 2–4 are moot on the current declared
   model.** True max ≥ 0.999999968 > 0.9787 = 4·0.573·0.427, so no
   upper-bound certificate on this POP — any Lasserre order, any solver
   precision, rational SOS included — can exclude the observed
   sin²θ₂₃ = 0.573. This is a structural fact about the declared
   constraint set, not relaxation looseness (the G361 lesson one level
   up: gate 391's 0.9997 was near-sharp, not loose).

4. **The single enabling freedom is identified: the k2|vy| Dirac channel
   of the o-ceiling.** At the corner, o exceeds the seesaw
   √(pr)-channel ceiling 3k1√(pr) by **159×** — the corner lives
   entirely in the declared triangle-inequality term 3k2|vy|.

5. **The coupling does bite once o is confined to its √-channel.** In
   the restricted counterfactual (o ≤ 3k1√(pr), i.e. o² ≤ E2E3), the
   restricted model forces the E's to carry ≥ half the atmospheric
   floor and the solar cap then forces near-degeneracy |E3/E2 − 1| ≲ 3%
   — a complete deterministic family sweep (up-det-pinned cancellation
   structure v ≈ 9y, ζ-parametrised degeneracy, 55,251 ν-side-viable
   candidates) finds **zero survivors**: every candidate violates D1 by
   a factor ≥ **12.5**. A control sweep with the unrestricted ceiling
   finds thousands of survivors — the exclusion is the channel
   restriction, not the sweep. This is G369's ×38 pinning mechanism
   recovered at the certified-band level.

## The re-scoped ladder

The decisive branch-retiring certificate must replace the
triangle-inequality o-ceiling by the **actual pencil-seesaw entries**:
the M_R-texture map that generates the k2 (Dirac) channel in the (2,3)
entry also generates correlated contributions to the diagonal entries
E2, E3 — the declared model lets o use the k2 channel while the
diagonals keep only the k1 √-channel, and that asymmetry *is* the
corner. Next rung, in order:

1. derive the o- and E-equalities from the actual M_R⁻¹ structure of
   the exploratory branch (G353–369 model files);
2. re-run this gate's coupled POP through the gate-391 SDP pipeline
   with those equalities — per finding 5, the d/e coupling then retires
   near-maximal mixing;
3. only then: solver precision and rational SOS extraction (the former
   ladder steps 3–4).

## Grades

The corner point and the polynomial-consistency check are machine-exact;
the B3 exclusion is grid-grade over a complete parametrisation (the
completeness reductions — E's carry the atm floor, near-degeneracy —
are derived analytically in the script header and enforced in-sweep).
Relaxation safety is unchanged: D1/D2/E1/E2c are exact projections;
every remaining dropped constraint only enlarges the feasible set.
