# APS/Berry curvature-span gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 589 — 2026-08-14**  
**Certificate:** `scripts/589_aps_berry_curvature_span.py`  
**Registered before the certificate was written or run.**

## Question

Can the still-open varying-vacuum construction in the orbifold/APS paper
generate the missing 21-component Pati--Salam connection, rather than only a
connection on the kernel/family multiplicity bundle?

The fixed inputs are the paper's own compression theorem:

1. the wall operator acts trivially on the finite coefficient
   `V_16 + conjugate(V_16)`;
2. its spectral projection `P` commutes with the represented finite algebra,
   grading, and CPT structure;
3. a varying vacuum would carry the projected connection
   `nabla^E = P nabla^H P`, provided graph-smooth domains, a uniform gap (or
   spectral section), and horizontal commutator estimates are first proved.

This gate grants item 3 conditionally. It does not pretend to prove the open
family-domain theorem. It asks the cheaper prior question: even if that
analysis succeeds, in which Lie-algebra directions can its curvature lie?

## Frozen algebraic tests

- **T1 — faithful Pati--Salam action.** Construct the 21 generators on
  `V_16 = (4,2,1) + (bar 4,1,2)` and certify their real-linear independence.
- **T2 — coefficient-trivial wall.** For `P = I_16 tensor p`, differentiate a
  two-parameter family of rank-one family projectors and compute
  `F_B = P[d_1P,d_2P]P`. Verify that the curvature can be nonzero, but is of
  the form `I_16 tensor f`.
- **T3 — curvature-span projection.** Compute every Hilbert--Schmidt pairing
  between the Berry curvature and the 21 represented Pati--Salam generators.
  The expected value is exactly zero because every semisimple generator is
  traceless on each irreducible coefficient block.
- **T4 — most general algebra-compatible projection.** Replace
  `I_16 tensor p` by independent family projectors on the two inequivalent
  Pati--Salam summands. Verify that its derivatives and curvature remain in
  the commutant and still have zero Pati--Salam projection.
- **T5 — escape/circularity test.** Exhibit that a coefficient-space motion
  capable of leaving the commutant necessarily makes `[P,rho(a)] != 0` for
  some represented algebra element. Such a motion abandons the current APS
  theorem's algebra compatibility (or must be driven by an already supplied
  Pati--Salam connection).
- **T6 — source scope.** Check that the orbifold/APS source calls the varying
  projection theorem open, states that the wall acts trivially on the finite
  coefficient, and does not already claim a Pati--Salam Berry connection.

## Pre-registered exits

- **FULL PS SPAN:** an algebra-compatible, coefficient-trivial APS projector
  has Berry curvature with rank 21 in the represented Pati--Salam directions.
  The mechanism survives for analytic completion.
- **FAMILY/COMMUTANT ONLY:** the Berry curvature may be nonzero but is
  orthogonal to all 21 Pati--Salam directions. It can support flavour,
  determinant, or multiplicity transport, not the missing gauge connection.
- **CIRCULAR ESCAPE:** a full span appears only after coefficient-space
  Pati--Salam rotation or an ambient Pati--Salam connection is supplied.
  This reconstructs/uses `AX-PHYS`; it does not derive it.
- **MACHINERY FAILURE:** the exact representation, commutant, or source
  regressions fail; no conclusion is promoted.

The decisive negative is a useful result: it prevents a technically difficult
graph-smooth family theorem from being pursued under the mistaken expectation
that it could supply the 21 gauge bosons. A family Berry connection could
still be valuable for flavour mixing and determinant phases.

*(Everything above this line was written before script 589 was written or
run.)*

---

## Results

**Final execution:** 2026-08-14. **18/18 computed checks passed.** The first
execution was 17/17; the final regression also includes the full
`V_16 + conjugate(V_16)` carrier, with no change to the hypotheses or exit.

**VERDICT: EXIT FAMILY/COMMUTANT ONLY.** A varying APS projector can have
nonzero Berry curvature, but under the compression theorem's own algebra
compatibility it has exactly zero projection onto all 21 represented
Pati--Salam generators.

The obstruction is structural. On

\[
 V_{16}=(4,2,1)\oplus(\bar4,1,2),
\]

the 21 generators were constructed explicitly and certified independent. For
the coefficient-trivial wall, `P=I_16 tensor p`, so

\[
 F_B=I_{16}\otimes p[\partial_1p,\partial_2p]p.
\]

The family factor was chosen so that this curvature is genuinely nonzero.
Nevertheless, its Hilbert--Schmidt pairing with each Pati--Salam generator is
zero. The same check passes after adjoining the full CPT-conjugate `16`. The
calculation was also repeated for the most general projection with
independent family projectors on the two inequivalent eight-dimensional
Pati--Salam summands. Its tangent and curvature remain in the commutant and
the same 21 pairings vanish.

A projector that moves nontrivially inside the finite coefficient was also
tested. It fails to commute with the represented algebra. Thus the apparent
escape either abandons the current APS theorem or requires an already supplied
Pati--Salam rotation/ambient connection; that is `AX-PHYS` in spectral
language, not a derivation of it.

Equivalently, differentiating `[P,rho(a)]=0` gives
`[nabla P,rho(a)]=0` only when the represented algebra is parallel. If
`nabla rho(a)` is allowed to rotate the coefficient blocks, the connection
that defines that rotation is precisely the missing gauge/compact-reduction
datum. The two cases are therefore commutant-only or circular; there is no
third algebra-compatible source of a Pati--Salam curvature component.

This result does **not** make the graph-smooth family problem worthless. If
completed, it could still produce a flavour/multiplicity connection or a
Bismut--Freed determinant connection. It should no longer be pursued as a
candidate source of the 21 physical gauge directions.
