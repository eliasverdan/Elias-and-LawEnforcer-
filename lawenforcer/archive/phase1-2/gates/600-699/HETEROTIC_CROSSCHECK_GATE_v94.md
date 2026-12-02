# Gate 668: the heterotic cross-check census — resemblance or identification? (v94)

**Planned certificate:** `scripts/668_heterotic_crosscheck.py`

**Registration frozen on 2026-08-20 before the certificate existed.**
Read-only inputs: `canon/LOGICAL_CHAIN_v94.md`, `canon/FOUNDATION_CONTRACT_v94.md`,
the 667 note, `scripts/198_ps_matching_one_loop.py`.  As at 667: our side is
verified by quotation; the literature side is JUDGMENT-tagged (not
machine-verifiable in-repo).  No adoption here.

**Scout disclosed — the expected verdict is PARTIAL MATCH, with the skeleton
matching and THREE JOINTS carrying NAMED RESIDUES:**

| joint | our side (quote) | heterotic side (judgment) | expected status |
|---|---|---|---|
| gauge skeleton | unique `E₈` survivor, cap `E₆`, `A₂⊥E₆` | standard embedding `E₈ → E₆` | MATCH |
| geometry class | crepant ADE bubbles, K3 apparatus, McKay `E₆↔T*` | ADE-degenerate K3, McKay | MATCH |
| breaking mechanism | dynamics-free `Z₃` Wilson line on the `π₁ = T*` link | Hosotani/Witten Wilson lines (require nontrivial `π₁`) | MATCH (mechanism), residue on carrier (boundary link vs CY quotient) |
| **R1 matter frame** | committed matter is **16-based** (`3×16 + 2×45`) | standard-embedding matter is **27-based** (`27` of `E₆` ⊃ `16+10+1`) | **RESIDUE: branching-compatible, projection of the `10+1` unproven** |
| **R2 generation principle** | `disc(E₆) = 3` (under `GEN3-COV`) | index/Euler counting (`χ/2`; `Z₃`-orbifold constructions) | **RESIDUE: same number, DIFFERENT counting mechanism** |
| **R3 instanton condition** | the scan uses the FULL `E₈` (unique survivor is `E₈`-total) | anomaly cancellation demands 24 instantons; standard embedding = all 24 in one `E₈` | **RESIDUE: structurally consonant, not a committed equation** |

Expected exit **PM**: the correspondence is a strong research pointer, NOT an
identification; adoption would require discharging R1–R3, each of which is a
concrete, well-posed open test.  Registered blind: whether the our-side
quotations verify.

## Registered exits

1. **EXIT PM — PARTIAL MATCH; THREE RESIDUES NAMED** (identification not
   established; the residues are the open tests).
2. **EXIT I — IDENTIFICATION** (all residues discharged — not expected and
   not achievable by quotation alone).
3. **EXIT X — an our-side item fails quotation.**  4. **EXIT H/P.**

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-20)

```text
8/8 checks passed -- FIRST RUN, no corrections
EXIT PM -- PARTIAL MATCH; THREE RESIDUES NAMED
COMMON_ID=sc668-6d67dca1f8a90ea64b69
PAYLOAD_SHA256=6d67dca1f8a90ea64b6973f95849a2a38215f989ec2487bbc7356346a1707f61
```

The skeleton matches at all three joints (gauge: E8 survivor/E6 cap =
standard embedding; geometry: crepant ADE/McKay = ADE-degenerate K3;
mechanism: dynamics-free Z3 Wilson on the pi_1 = T* link = Hosotani/Witten,
with the carrier residue named).  The three residues that separate
resemblance from identification, each a well-posed open test:
**R1** the matter frame (our 16-based towers vs the heterotic 27-frame;
27 = 16+10+1 branching-compatible, the 10+1 projection unproven);
**R2** the generation principle (disc(E6)=3 vs index/Euler counting -- same
number, different mechanism); **R3** the instanton condition (E8-total scan
survivor consonant with 24-in-one-E8, not a committed equation).
Identification NOT claimed; adoption requires discharging R1-R3.
