# Door H22†, sub-case (g): does left–right parity give the Chern–Simons integrality filter a reason? (kill test, 15 October 2026)

*This note runs the kill test in the door-H22† scoping's §6, follow-up 2. It was requested by the session that ran that
scoping.*
- *The test was stated in `working/KILL_TEST.txt` before any script existed. That file also discloses what was
  expected analytically beforehand: the run was not blind.*
- *It is not frozen: no hash and no pins.*
- *One independent referee read it against the record and re-derived its numbers by other methods
  (`working/referee.txt`). It reported 1 MUST-FIX, 3 SHOULD-FIX and 10 MINOR findings. All were accepted; the
  post hoc checks are in `working/g_post_referee.py`, and the dispositions in §8.*
- *Nothing here edits a paper, canon/, START_HERE.md, PAPERS.md or an existing note, and nothing is committed. The
  scoping's folder was only read: its MEH module was imported with bytecode writing switched off.*
- *The wording stays at the record's level: the statements concern the constructions and principles tested, not
  nature.*

Labels:
- **[R]** the record, cited by file and section or by restatement label;
- **[L]** literature, from memory unless stated;
- **[I]** an inference made here;
- **[C]** computed here, in `working/`;
- **[C, referee]** computed by the referee, in its own scratch scripts.

Aliases (paths from `spectral_route_2026-09/`):
- **H22** = `notes/door_h22_sector_selection_2026-10/NOTE.md`, the scoping;
- **TOP** = `notes/topology_2026-09-25/TOPOLOGY_AND_BEYOND.md`;
- **TS** = `RESULTS_2026-09-30_testS_superselected_D5.md`;
- **BP** and **SPEC** = `notes/dynamics_blueprint_2026-10/NOTE.md` and `SPEC.md`;
- **RS** = `../restatement_paper/restatement.tex`, cited by label.

Scripts (all in `working/`):

| script | what it does | output |
|---|---|---|
| `g_checks.py` | the test itself: 76 checks, all passing (66 exact, 10 floating-point cross-checks) | `g_checks_output.txt`, `g_checks.json` |
| `g_meh_filters.py` | post hoc, no kill condition | `g_meh_filters_output.txt` |
| `g_post_referee.py` | post hoc checks of referee findings F1, F2 and F10 | `g_post_referee_output.txt` |

## 0. Verdict: CLOSED, for K = L(3,1) as in Test S

The candidate reason for the pair (g) does not supply the filter. That reason is a seven-dimensional CS term together
with exact left–right parity. The pair is CS integrality in every factor, plus the Haar quench.
- The verdict rests on condition (ii).
- The content condition is a second kill, under the scoping's wording.
- Condition (i) fails only factor by factor.

1. **(ii) fails: exact parity forbids no sector** (§3) [C + I; confirmed by the referee].
   - **Parity flips the sign of every CS term.** L(3,1) has no orientation-reversing self-homotopy equivalence. So
     every lift of spacetime parity to M⁴ × L(3,1) reverses the seven-dimensional orientation, and with it the sign of
     any CS term.
   - **So the pure-SU(4) levels vanish.** Parity maps SU(4) to itself, and every automorphism of su(4) fixes the
     quartic invariants. So exact parity sets every pure-SU(4) level to zero. It also forces k_R = −k_L, k_4R = −k_4L
     and k_LR = 0, with the matching relations for the gravitational and fermionic terms.
   - **What it allows, it allows consistently.** With such levels, the induced four-dimensional terms are
     parity-consistent in every parity-symmetric sector, fractional values included. An example: in C-I-I,
     (θ_L, θ_R) = 2π(−2/3, +2/3).
   - **The rest are mirror pairs.** The parity-asymmetric sectors come in degenerate mirror pairs.
   - **Without exact parity, the filter can be rebuilt, but not from parity** (referee F1). A sector-by-sector rule —
     keep a sector only if its induced terms are parity-consistent — does reproduce the CS filter exactly.
     - It needs a *declared, parity-violating* mixed term. For example, c₂(4)c₂(L) at level 1 does it: 486 of the 2187
       gauge-level classes mod 3 work, and every one of them violates parity.
     - The rule itself is not a symmetry. It imposes parity on the vacuum angles of a theory that violates parity. The
       record has no such condition: θ̄ = O(1) is declared (RS open problem (d)).
     - Fermion-induced parity-violating terms pass the rule in no sector.
2. **(i) fails as stated, factor by factor, but not sector by sector** (§2) [C; referee F2].
   - **Per factor**, in both readings, the induced θ of a factor is not tied to that factor's CS(ρ):
     - SU(2), class ω (CS 2/3): the induced term on the unbroken U(1) is trivial for every SU(2) CS term.
     - SU(4), class B = W_B (CS 0): the factor's own double-trace term induces a non-trivial discrete angle,
       2πk/3 per unit c₁(E₃)²/2 on U(3) bundles.
     - Mixed terms move θ's between factors.
   - **Per sector**, the match is restored. In the NA reading, the own and mixed double-trace terms together keep
     exactly A-I-I and B-I-I, the CS filter. The mixed terms alone do so in both readings.
     - So (i) does not kill the pair by itself. What the pair lacks is (ii).
   - **Gravitational and fermion-induced terms** give fractional θ's in every sector, A-I-I and B-I-I included:
     thirds from the gravitational term, ninths from fermions, since η(D) = −4/9 on round L(3,1).
3. **The content cannot induce the term** (§4) [R + I + C].
   - **The bulk.** Test S's bulk is bosonic, and its action is invariant under an orientation-reversing reflection
     that flips a CS term. So the bulk fields induce none, at any order.
   - **The brane.** The brane fields are four-dimensional and induce only brane-localised terms.
   - **The construction's own functional.** The spectral action is a real trace invariant.
   - **No bulk families.** A seven-dimensional Dirac fermion on round L(3,1), with constant mass and a flat twist, has
     no four-dimensional zero mode in any sector (|λ| ≥ 3/(2R)). So bulk families do not exist there.
   - **Under the scoping's wording this condition fires:** "It dies if … the construction's content cannot induce such
     a term".
   - **Under `KILL_TEST.txt`'s rule it is weaker** (referee F3). That rule also counts terms "declared without breaking
     P". So it excludes the declared parity-violating terms of item 1, and leaves the declared parity-invariant ones to
     (ii).

**Post hoc** [C, `g_meh_filters_output.txt`, `g_post_referee_output.txt`]: the Haar quench under each filter.

| filter (sectors kept) | winner on G; on G_PS | P(B-I-I) on G; on G_PS |
|---|---|---|
| CS integrality (scoping): A-I-I, B-I-I | B-I-I (scoping: 0.949, 0.956) | 0.948; 0.955 |
| sector-by-sector parity rule with a declared parity-violating mixed term: A-I-I, B-I-I | as the CS row | 0.948; 0.955 |
| own term per factor, FULL: the four A sectors | A-ω-ω 0.648; 0.686 | excluded |
| own term per factor, NA: {A, B} × {I, ω}² | B-ω-ω 0.614; 0.729 | 0.036; 0.014 |
| parity-symmetric sectors (8) | C-ω-ω 0.658; 0.765 | 0.008; 0.0003 |

The 0.95 of (g) comes back only where the CS filter comes back. That needs a declared parity-violating term and a
parity condition on its induced angles, and exact parity supplies neither.

**What changes** (§6).
- **(g):** UNCLEAR → **CLOSED**.
- **Door H22†:** for K = L(3,1) it has no UNCLEAR sub-case left. Its recommended row stays **MODEL-BUILDING**: the
  sector holds D5 only as a declared initial condition.
- **What remains of (g)** is a declared construction with three declared ingredients for one datum: a
  parity-violating mixed CS term, a parity condition on its induced angles, and the Haar quench. So it fails the
  scoping's (S-iv), as H22 §2.7 already said of the pair.

## 1. The question and the record

- **The pair** [R: H22 §2.5, §2.7].
  - The filter "integral CS in every factor" keeps exactly A-I-I and B-I-I of the 16 ℤ₃ sectors on L(3,1).
  - The per-factor CS values (mod 1) are: SU(4) A 0, B 0, C 2/3, D 1/3; SU(2) I 0, ω 2/3.
  - With a Haar quench that relaxes to the nearest CS-integral class, P(B-I-I) ≈ 0.95.
  - For ℤ₃ sectors the filter coincides with Standard-Model compatibility, so adopting it for that reason is circular.
- **The candidate reason** (H22 §2.7) and **the test** (H22 §6, quoted in `KILL_TEST.txt`).
  - The candidate: a seven-dimensional CS term gives each sector four-dimensional θ-terms, and exact left–right parity
    forbids fractional θ.
  - The pair survives only if two things hold:
    - (i) the induced θ of a factor is fractional exactly when that factor's CS(ρ) is;
    - (ii) parity forbids the fractional values.
  - It also dies if the construction's content cannot induce such a term.
  - `KILL_TEST.txt`'s verdict rule is weaker on that last point. It counts a term as available if it is "induced by
    the content, or declared without breaking P". Both wordings are applied in §0 and §4.
- **Record items used** [R].
  - **RS `prop:parity`.** Spacetime parity acts on the fibre as left–right parity: its lift commutes with su(4) and
    exchanges su(2)_L with su(2)_R. The same proposition says "Time reversal acts on V as P does, so PT acts
    trivially". This is 𝒦3 in BP §1.1 and K1 in SPEC.
    - [I] The proposition says how parity acts, not that it is a symmetry of the dynamics.
    - Test M declares left–right parity in its completion (RS `app:completions`, the paragraph "Planck-scale
      criticality with parity (Test M)").
  - **RS open problem (d):** "The left–right parity solution fails already at tree level … so θ̄ is a declared input".
  - **TOP §1 table.** The monolith's "L↔R bit via orientation, η phases, Dai–Freed Ω₅^spin(BZ3)" was "INPUT,
    certified irreducible", because "every real trace invariant is blind to it".
  - **TOP §0 item 2** (l.41–42): "No SU(4)-breaking holonomy keeps complete bulk families: quarks lose their zero
    modes. Families must be brane-localised, or compensated by internal Z3 characters (the monolith's K3/APS
    machinery)". TOP §3 (l.183) gives the scan count behind it.
  - **TS §0.3.** The bulk holds the elementary gauge fields, X_R and X_L. The families are complete 16s on a
    point-like brane.

## 2. The induced four-dimensional terms (condition (i))

### 2.1 Method [I + C]

- **The reduction.** Take a level-k term 2πk ∫ CS₇[Q] for a quartic characteristic polynomial Q.
  - Choose a filling W with ∂W = L(3,1) over which the sector's flat connection extends as a reducible connection.
  - Its value on M⁴ × L(3,1), with a four-dimensional bundle of the unbroken group H_s, is 2πk ∫_{M⁴×W} Q(F_M + F_W)
    restricted to bidegree (4,4), mod 2π.
  - Changing W, the lift or the extension changes this by 2πk times the integral of Q over a closed 8-manifold, which
    is an integer.
- **Checked** [C, R1]. 2820 evaluations agree mod 1 across:
  - two fillings: W1, the disk bundle of Euler number −3, and W2, the A₂ plumbing with reversed orientation (both bound
    the same oriented L(3,1), checked by the linking form);
  - several lifts and extension classes;
  - the deck inversion.
  - The referee confirmed this on two further fillings, the plumbings [4,1] and [1,4].
- **The test bundles.** The terms are evaluated on maximal-torus (reducible) bundles over S² × S².
  - Its intersection form is even and unimodular, so a term trivial there is trivial on every torus bundle over a spin
    4-manifold. A term non-trivial there is non-trivial.
  - The triviality claims used below hold for all bundles, not only torus bundles. They concern either sectors with
    F_W = 0 in the factor concerned, or the class ω, whose unbroken group is a torus.
  - Torus bundles do not realise odd SU(2) instanton numbers on spin manifolds. So a θ of exactly π would be invisible
    to them. The non-abelian θ_h are therefore extracted as coefficients of c₂(h), not as values.
- **The two readings of "fractional"** (`KILL_TEST.txt`):
  - FULL: the induced term is not identically trivial mod 1;
  - NA: some non-abelian factor h of H_s has θ_h ∉ 2πℤ.

### 2.2 One double-trace term per simple factor [C, R3–R6, R9; post hoc F10]

For Q = c₂(f)², the (4,4) part is 2 c₂(F_M) c₂(F_W) + [tr(F_M F_W)/4π²]².
- **Non-abelian factors.** On a non-abelian h the cross term vanishes, so θ_h/2π ≡ −2k CS_f(ρ) (mod 1).
- **Abelian directions that contain the holonomy.** These get the second term as well: a linking pairing between the
  four-dimensional flux and ρ.

| class | CS | non-abelian θ_h/2π (own term, k = 1, W2) | FULL: own induced term |
|---|---|---|---|
| SU(4) A | 0 | SU(4): 0 | trivial (F_W = 0) |
| SU(4) B = W_B | 0 | SU(3): integral | **non-trivial**: k/3 per unit c₁(E₃)²/2, on U(3) = S(U(3)×U(1)) bundles |
| SU(4) C | 2/3 | SU(2): 2/3 | non-trivial |
| SU(4) D | 1/3 | SU(2) × SU(2): 1/3 each | non-trivial |
| SU(2) I | 0 | SU(2): 0 | trivial |
| SU(2) ω | 2/3 | none (H = U(1)) | **trivial**: 4k w·w on W2, −2k w·w on W1 |

- **B in closed form** (on W1). The term is 2πk [4 c₂(E₃) − (28/3) c₁(E₃)²].
  - Example: E₃ = L(h₁+h₂) ⊕ O ⊕ O, with c₁² = 2. It gives 112/3 ≡ 1/3 on W2 and −56/3 ≡ 1/3 on W1.
  - [I] On spin 4-manifolds it depends only on c₁ mod 3. So it is a discrete θ for the ℤ₃ centre flux of
    (SU(3)_c × U(1))/ℤ₃, and that ℤ₃ is generated by W_B.
- **ω.** The linking term cancels the fractional part of the "2k·CS(ρ)" term. It stays trivial on G_PS-type
  half-integral U(1) fluxes over spin manifolds (R9).
- **The fourth Chern class c₄(4)** behaves the same way (post hoc, F10) [C; C, referee]. It is the properly quantized
  partner of c₂(4)², and together they give the single trace.
  - Its NA values are A 0, B 0, C 1/3 and D 2/3. It is non-trivial in FULL in B, C and D.
  - In B on W1 it is c₂(E₃) + (1/3) c₁(E₃)².
  - So the B-sector discrete angle cancels exactly when k_c4 ≡ k_4 (mod 3).

**(i) as stated: fails per factor, in both readings** [C, R4]. With the own terms:
- FULL has 20 mismatches: B with CS 0 is non-trivial, and every ω with CS 2/3 is trivial;
- NA has 16, all at ω.

The per-factor filters keep different sets from the CS filter:

| filter (own term, per factor) | sectors kept |
|---|---|
| CS integrality | A-I-I, B-I-I |
| FULL | A-I-I, A-I-ω, A-ω-I, A-ω-ω |
| NA | {A, B} × {I, ω}² |

**At the level of sectors, the match comes back** (referee F2) [C, `g_post_referee`; C, referee]. Keep a sector when no
term in a set induces a fractional term:

| terms counted | NA keeps | FULL keeps |
|---|---|---|
| own and mixed double traces | A-I-I, B-I-I | A-I-I only |
| mixed terms alone | A-I-I, B-I-I | A-I-I, B-I-I |
| adding p₁c₂ | nothing | nothing |

- For a single total term with no parity at all, the NA filter keeps exactly the pair in 162 of the 2187 gauge-level
  classes mod 3.
- So (i) fails as stated, per factor, but its sector-level analogue holds. On its own, (i) does not kill the pair.

### 2.3 Mixed, gravitational and fermion-induced terms [C, R2, R7, R8; E]

- **Mixed c₂(4) c₂(L).** It adds −k CS_L(ρ_L) to every non-abelian θ inside SU(4), and −k CS_4(ρ₄) to θ_L.
  - Example: in C-I-I at k_4L = 1, θ_L/2π ≡ 1/3 although CS_L = 0.
  - It is non-trivial in 12 of the 16 sectors, and trivial in A-I-I and B-I-I in both readings (post hoc).
- **Gravitational p₁ c₂(f).** It adds θ_h/2π ≡ k_g/3 to every non-abelian h in factor f, in all 16 sectors.
  - The value comes from ∫_W p₁ = 3σ(W) + 3η_sign(L(3,1)), with η_sign = −2/9 by the cot formula [L: Atiyah–Patodi–
    Singer II]. The referee obtained the same value from the G-signature defect.
  - [I] It is the gravitational CS invariant of the round metric, which changes with the metric. So this θ is not even
    quantized in general.
- **Fermion-induced.** Take a seven-dimensional Dirac fermion in a representation R.
  - **The convention.** Both bulk-mass signs are compared, with a Pauli–Villars regulator of fixed sign. That gives an
    effective level ε = ±1, and the phase −πε Σ_χ ind₄(R_χ) η(D_K^χ).
    - A symmetric scheme gives level ±1/2 and halves the values below. Whether they are fractional, and how parity
      pairs them, do not change (referee F11).
  - **The η-invariants.** For the twisted Dirac operators on round L(3,1), computed three ways (E1–E2): Hurwitz ζ, Abel
    sums of the projected series, and an equivariant Abel sum. The results:
    - η(D) = −4/9;
    - η(D_ω) = η(D_ω̄) = 2/9;
    - spectral gap |λ| ≥ 3/(2R) in every character.
  - **Checks.** They pass the APS checks on the spin filling W2, and on the A₂ plumbing for the reverse orientation
    (E4). The referee obtained the same values from the fixed-point formula and from explicit numerical Dirac spectra.
    The phase equals the local index density ch₄(R) − p₁ ch₂(R)/24 mod 1 in all 80 cases (R2).
  - **A disclosure** (referee F6). The values written in `KILL_TEST.txt` before any script (4/9 and −2/9 "on L(3,1)")
    have the orientation reversed. They are the values on L(3,2) = −L(3,1). No verdict depends on the sign.
  - **R = (4,2,1)**, which is admissible under strict K2, gives fractional θ's in every sector, in ninths:
    - A-I-I: SU(4) 4/9, SU(2)_L 8/9;
    - B-I-I: SU(3) 7/9, SU(2)_L 8/9.
  - **Two parts.** The sector-independent part tracks η(D), which depends on the metric. The sector-dependent part is
    the topological ρ-invariant, η(D_ω) − η(D) = 2/3 [I, APS].

**Reading** [I]. A seven-dimensional CS term does not induce "θ ∝ CS(ρ)" factor by factor. The induced term pairs the
holonomy with the four-dimensional bundle in two ways: through CS(ρ) for non-abelian factors, and through the linking
form for abelian ones.
- **The mixed terms restore the match at the level of sectors.** Each factor's fractional CS shows up in another
  factor's non-abelian θ, so the sectors with any fractional θ are those with any fractional CS.
- **What (g) lacks** is therefore not (i). It is a reason why fractional values should be forbidden, which is (ii).

## 3. Parity (condition (ii))

### 3.1 Lemma P [C: T3, T4, P1, P2; I; confirmed by the referee]

**Statement.** Let a symmetry of the seven-dimensional theory on M⁴ × L(3,1) act on M⁴ as spacetime parity and map each
fibre {x} × K to a fibre. Let it map SU(4) to itself and exchange su(2)_L with su(2)_R, as `prop:parity` says. Then:
- it reverses the orientation of M⁴ × K;
- a CS term Σ_Q k_Q CS₇[Q] is invariant if and only if k_Q = −k_{σQ}, where σ exchanges L and R;
- in particular, every level of c₂(4)², c₄(4), p₁c₂(4) and c₂(L)c₂(R) vanishes.

**Proof.**
- **The fibre map preserves orientation.** The restriction to the fibres is a self-diffeomorphism of K. It preserves
  orientation, because L(3,1) has no orientation-reversing self-homotopy equivalence [C, T3]:
  - the linking form of L(3,1) is {0, 1/3} and that of −L(3,1) is {0, 2/3}, and n² ≡ −1 mod 3 has no solution;
  - equivalently, the SU(2) CS value sets {0, 2/3} and {0, 1/3} differ.
  - Hence the total map has determinant −1.
- **A CS term changes sign** under orientation reversal.
- **No internal action can compensate.** σ acts on the polynomials by relabelling. Every automorphism of su(4) fixes
  the quartic invariants, charge conjugation included (T4). So the vanishing of the pure-SU(4) levels uses only the
  orientation reversal, not the details of `prop:parity`. Inverting the deck generator does not change any induced
  term (R1).
- **Fermions.** The seven-dimensional fermion mass is odd under the reversal, so a parity pair has ε_{σR} = −ε_R. ∎

**Remarks** (referee F9, accepted).
- **"Fibre-preserving" costs nothing.** The isometries of flat M⁴ × round L(3,1) preserve the product (de Rham), and
  the referee found no loophole in non-fibre-preserving lifts.
- **Other discrete symmetries.** By `prop:parity`, time reversal acts as P does, so T gives the same constraint. PT
  and CPT preserve orientation, constrain nothing, and are always symmetries. CP acts on the quartic levels as P does
  (T4).
- **General background** [L]. Every closed 3-manifold with π₁ = ℤ₃ is ±L(3,1) (elliptization). The lens spaces L(p,q)
  are amphicheiral only when q² ≡ −1 mod p, which is impossible when 3 | p (checked for p ≤ 60).
- **The contrast, recorded only.** S⁵/ℤ₃ is amphicheiral: complex conjugation reverses orientation on ℂ³ (T3). Its CS
  term is nine-dimensional and quintic, so it lies outside this test (§7). The scoping records S⁵/ℤ₃ as a variant that
  "would hold D5 at least as well" (H22 §2.5).

### 3.2 What exact parity leaves [C, P2–P5]

- **The relabelling identity.** In the notation I^s_Q(c) for structure Q, sector s and four-dimensional
  configuration c, the identity I^{P(s)}_Q(σ·c) = I^s_{σQ}(c) holds exactly, for 13 structures in 16 sectors.
  - So parity-invariant levels give parity-consistent four-dimensional terms in every sector.
  - Random parity-invariant levels (four draws) confirm this.
  - The control, a lone c₂(4)² level, is caught as parity-violating in the 12 sectors of classes B, C and D.
- **Fractional terms that parity allows.** Each combination below is parity-invariant:

  | parity-invariant combination | parity-symmetric sectors with a fractional term |
  |---|---|
  | c₂(4)c₂(L) − c₂(4)c₂(R) | B-ω-ω, C-I-I, C-ω-ω, D-I-I, D-ω-ω |
  | p₁c₂(L) − p₁c₂(R) | all 8 |
  | a fermion pair, (4,2,1) at ε with (4,1,2) at −ε | all 8 |

  - In C-I-I, with k_4L = −k_4R = 1: (θ_L, θ_R)/2π = (−2/3, +2/3), and the SU(2) inside SU(4) has θ = 0.
  - In D-I-I: (θ_L, θ_R)/2π = (−1/3, +1/3) mod 1.
  - In A-I-I, with the fermion pair: (θ_L, θ_R)/2π = (8/9, 1/9).
- **Sectors.**
  - Parity maps the 16 sectors to themselves. Eight are fixed: A-I-I, A-ω-ω, B-I-I, B-ω-ω, C-I-I, C-ω-ω, D-I-I and
    D-ω-ω.
  - The other eight form four mirror pairs, X-I-ω ↔ X-ω-I.
  - The CS filter removes six fixed sectors: A-ω-ω, B-ω-ω, C-I-I, C-ω-ω, D-I-I and D-ω-ω.
  - With the fermion pair, the SU(4) θ's vanish in every fixed sector and are opposite between mirrors (P4).

### 3.3 Exact parity, its absence, and a sector-by-sector rule [C + I + R]

- **Exact parity.**
  - It removes the SU(4) term, and with it the only parity-odd source that could separate C and D from A and B. The
    parity-invariant mixed term still separates them, but parity-consistently (§3.2).
  - For the SU(2) factors it allows (θ, −θ) for any θ.
  - It forbids no sector. In a mirror pair it makes the two sectors degenerate, and a vacuum in either breaks parity
    spontaneously. D5 breaks parity anyway, since X_R ≠ 0 and X_L = 0.
  - **Spontaneous breaking.** Suppose parity is exact but spontaneously broken in the bulk, by a parity-odd scalar
    that gives the bulk fermions their masses. Then the two vacua carry opposite induced terms and are mirror images.
    Again nothing is forbidden.
- **No exact parity.**
  - An SU(4) or mixed CS term is then possible, but nothing forbids a fractional θ.
  - It is one more CP-violating angle, beside the θ̄ = O(1) that RS open problem (d) already declares.
- **A sector-by-sector parity rule** (referee F1; checked post hoc) [C, `g_post_referee`; C, referee]. The rule keeps
  sector s only if its induced terms are the parity images of those of P(s).
  - **A lone c₂(4)² or c₄(4) level** keeps the four A sectors in FULL, which removes W_B. In NA it keeps
    {A, B} × {I, ω}².
  - **A parity-violating mixed level reproduces the CS filter.** At k_4L = 1, or at k_4L = k_4R = 1, it keeps exactly
    A-I-I and B-I-I, in both readings.
    - Over all 2187 gauge-level classes mod 3, exactly 486 keep the pair in each reading. All 486 violate parity: they
      have k_4L + k_4R ≢ 0 and k_c4 ≡ k_4 (mod 3).
    - With the three p₁c₂ levels added, 1458 of the 59049 classes keep the pair. Their gravitational levels are
      exactly the parity-invariant ones.
    - Every parity-invariant class keeps all 16 sectors.
  - **Fermion-induced parity-violating terms keep no sector.** This holds for a single (4,2,1), and for (4,2,1) and
    (4,1,2) at equal ε, which is what a parity-odd scalar's vev gives. The sector-independent part, from
    η(D) = −4/9, violates parity in every sector [C, post hoc].
  - **So the rule rebuilds the CS filter only with a declared term.** That term is a parity-violating mixed CS term
    whose gravitational levels are parity-invariant. With the Haar quench, the result is the scoping's 0.948 and 0.955.
  - **Three things exclude it:**
    - the term is declared and violates parity. `KILL_TEST.txt`'s availability clause excludes that, and so does the
      scoping's content clause;
    - the rule is not exact parity. It imposes parity on the induced vacuum angles of a theory that violates parity,
      and the record has no such condition: θ̄ = O(1) is declared (RS open problem (d));
    - it leaves three declared ingredients (the term, the rule and the quench) for one datum, which is H22's (S-iv).
- **The kind of datum.** A CS term with k₄ ≠ 0, or with k_4L ≠ −k_4R, is a parity-odd η-phase datum: the sign of the
  level relative to the orientation of K. [I] It is of the same type as the monolith's L↔R bit, which the record holds
  as "INPUT, certified irreducible", "every real trace invariant is blind to it" (TOP §1 table).

## 4. Content [R + I + C]

- **A bosonic bulk induces no CS term.** Test S's declared bulk density (TS §0.3) contains no ε-tensor.
  - So the reflection of one coordinate of M⁴, acting on the fields as on scalars and vectors with no internal action,
    is an exact symmetry of the bulk action, in any vacuum of the scalars. A CS term is odd under it, so bulk loops
    induce none, at any order.
  - At one loop this is also visible directly: bosonic and ghost determinants are real.
  - The brane's chiral families break that reflection. But they are four-dimensional fields at a point of K, so they
    induce brane-localised four-dimensional terms, not a seven-dimensional CS term [I].
  - Whether non-local bulk–brane effects make the brane's θ depend on the sector is the generic θ̄ question of RS open
    problem (d). It is not a CS filter, and it is not examined here.
- **The construction's functional cannot supply it.** The spectral action Tr f(D²/Λ²) is even in D, so it carries no
  η-phase. [I] This generalises TOP §1's "every real trace invariant is blind to it", which was said of the L↔R bit.
- **Bulk families cannot supply it** [C, E3; I].
  - On round L(3,1), a seven-dimensional Dirac fermion with a constant bulk mass and a flat twist has four-dimensional
    masses √(λ² + m²) ≥ 3/(2R). So there is no zero mode in any sector, the trivial one included.
  - TOP §0 item 2 offers brane localisation "or compensated by internal Z3 characters". The second option is
    unavailable here too: there are no internal zero modes to compensate with.
  - Walls inside K are a different setting (§7).
- **What remains is declared.** The term would be declared, or induced by declared massive bulk fermions.
  - Under strict K2 such fermions must be in representations with c = −1, such as (4,2,1) and (4,1,2) (SPEC K2).
  - With exact parity they come in pairs of opposite ε, and the pair's SU(4) term cancels in every parity-symmetric
    sector (P4).
  - Without exact parity their induced terms pass the sector-by-sector rule in no sector (§3.3).
  - [I] Cancelling the single-trace and gravitational parts while keeping a pure double trace would need tuned
    representations of higher quadrality.

## 5. Post hoc: what the filters select under the Haar quench [C, `g_meh_filters.py`]

- **Method.**
  - The script imports the scoping's MEH functions read-only: Haar sampling, torus distances and the G_PS lifts.
  - It relaxes to the nearest class inside each filter, with N = 4 × 10⁵ draws per group and seed 20261015.
  - It reproduces the scoping's values: the CS filter gives 0.948 and 0.955, against 0.949 and 0.956; and with no
    filter, C-ω-ω 0.474 and B-I-I 0.0031 (12th) on G.
  - The referee's independent run used rejection sampling with the Weyl density. It agrees within Monte Carlo error.
- **Results.** The table in §0.
  - The conditionals (nearest class first, then the filter) agree in ranking: NA gives B-ω-ω 0.648 on G and 0.818 on
    G_PS; the parity-symmetric sectors give C-ω-ω 0.692 and 0.778.
  - The sector-by-sector rule with a declared parity-violating mixed term keeps the CS filter's sectors, so its numbers
    are the CS row (§3.3).
- **Reading** [I].
  - The per-factor θ-filters of the own terms, and the parity-symmetric restriction, select against W_B.
  - The 0.95 of (g) returns exactly when the kept set is {A-I-I, B-I-I}. In this test that happens only through a
    declared parity-violating mixed term and a parity condition on its induced angles (§3.3).
  - Or through the sector-level NA filter, which needs a reason to forbid fractional values, and parity does not
    give one (§2.2).

## 6. What this changes (nothing edited here)

The scope throughout is K = L(3,1), as in Test S, which is what (g) as H22 defined it uses. The S⁵/ℤ₃ variant is
untested (referee F4).

- **H22** (the scoping):
  - §0 table, row (g): UNCLEAR → **CLOSED (for K = L(3,1); this note)**.
  - §0 item 1: drop "with one sub-case left UNCLEAR".
  - §0 item 5 (l.98–99): "One sub-case, (g), is UNCLEAR." becomes "Sub-case (g) was tested on 15 Oct: CLOSED".
  - §2.7 "Status: UNCLEAR" becomes CLOSED, citing §0 here.
  - §5 table, row (g): verdict CLOSED.
  - §6 follow-up 2: mark it as run.
  - §6 "For a new framework" (l.716–717), "The only one in sight is the pair (g), and it needs a reason for the CS
    filter", becomes "(g) was the only one in sight and is CLOSED (15 Oct): parity does not give the filter a reason".
- **BP** (blueprint). BP has not yet been edited for H22 either. The changes below are to H22 §6's suggested wording.
  - **The H22† row in BP §3.1.** Drop the clause "; one sub-case UNCLEAR, a CS-integrality filter with a Haar quench,
    the filter unmotivated" from H22 §6's suggested cell.
  - **BP §3.2 item 7** (l.811) leaves the list headed "Untested or unclear" (l.798). The same door already appears in
    the list "Open only as declared input" (l.815–818) as "W_B as a declared sector (H22†)". That list then also
    covers the closed sub-case (g).
  - **The door counts** do not change. H22 §6 already moves H22† from UNTESTED to MODEL-BUILDING, and its UNCLEAR
    sub-case was a qualifier in the cell, not a count. BP's one UNCLEAR door is door 0, matrix models and causal
    fermion systems (BP l.782 and l.792) [R].
- **SPEC** §4, the J3 row (SPEC l.268): H22 §6's "(declared sector; screened 14 Oct; one UNCLEAR sub-case)" becomes
  "(declared sector; screened 14–15 Oct; no principle found)".
- **For a new framework** [I].
  - H22 §6 asked for a sector weight with four properties:
    - not a functional of the energy;
    - free of the Standard Model;
    - acting in the cone content;
    - reaching beyond the monotone one-loop class.
  - On K = L(3,1), a topological term with exact parity does not give one: parity removes the SU(4) term and forbids no
    sector.
  - The version that does reproduce the filter is a parity-violating mixed term plus a parity condition on its induced
    angles. That is two more declared principles, not a reason.

## 7. Limits

- **Not frozen, and not blind.** The expectations formed before the scripts are disclosed in `KILL_TEST.txt`. That
  file's η values have the orientation reversed (§2.3).
- **Scope.** The test covers M⁴ × L(3,1), round, as in Test S, and quartic CS terms.
  - It does not cover the S⁵/ℤ₃ variant (amphicheiral; a nine-dimensional quintic CS term).
  - It does not cover non-product metrics, or walls inside K. Families as zero modes of a codimension-one wall in K
    would be a different setting from Test S's point-like brane.
- **Groups and manifolds.**
  - The levels and test bundles are those of G = SU(4) × SU(2)², which is where the scoping computed its CS values.
  - On G_PS the per-factor levels need stronger quantization, and more four-dimensional bundles exist. The ω result was
    checked on half-integral U(1) fluxes (R9); B's non-triviality uses G-bundles, which are G_PS bundles too.
  - Non-spin 4-manifolds with a spin–Pati–Salam structure (RS `prop:spinps-exist`) were not tested. [I] They can add
    half-integral values, which parity allows.
- **Metric dependence.** The gravitational and fermion values (k_g/3; the ninths) are those of the round metric (§2.3).
- **The post hoc parts.** §3.3's sector-by-sector rule, the scans and the c₄ term were added after the referee, and
  are labelled post hoc.
- **Not examined** [I]:
  - A sum over CS levels (a "dynamical level") would act on the four-dimensional configurations inside each sector,
    not on the sectors: the trivial configuration has weight 1 in every sector.
  - A parity anomaly, from an odd number of massless seven-dimensional fermions, makes parity non-exact rather than
    filtering.
  - A parity-odd field multiplying the level is not a CS term.
- **Literature from memory** [L]:
  - the amphicheirality criterion for lens spaces, and elliptization;
  - the APS index and signature theorems, and the cot formula for η_sign;
  - the Lichnerowicz bound;
  - the parity oddness of odd-dimensional fermion masses and CS terms.

  The scripts check what they can: the linking forms, the APS relations between η, η_sign and the fillings, and the
  spectral gap. The referee checked the η-invariants by the fixed-point formula and by explicit spectra.

## 8. Referee and dispositions

One independent referee, a fresh subagent, read the note, the scripts and the cited record on 15 Oct, and wrote
`working/referee.txt`.
- **What it ran:** its own scripts, outside the repo. These were a cohomology expansion on four fillings, η by the
  fixed-point formula and by numerical spectra, an exhaustive scan of level classes mod 3, and an independent Haar
  quench.
- **What it reproduced:** `g_checks.py` byte for byte, from a scratch copy.
- **How the findings were handled:** every finding was checked here before it was applied, and the decisive numbers
  of F1, F2 and F10 were recomputed in `g_post_referee.py`.

| # | finding | disposition |
|---|---|---|
| F1 (MUST-FIX) | a sector-by-sector parity rule with a parity-violating *mixed* level keeps exactly {A-I-I, B-I-I}; the note had tested only a lone c₂(4)² level and said the rule "removes W_B" | **Accepted, confirmed and extended.** `g_post_referee` reproduces the referee's counts: 486 of 2187 classes in each reading, all parity-violating; 1458 of 59049 with gravity; parity-invariant classes keep all 16. Added: fermion-induced parity-violating terms keep no sector. §0, §3.3, §5 and §6 rewritten. The table row is added. The verdict now rests on (ii) as exact parity, and the rebuilt filter is described as declared. |
| F2 (SHOULD-FIX) | (i) fails per factor, but the sector-level analogue holds in NA with the mixed terms; one §0 sentence about mixed terms was false | **Accepted.** Confirmed post hoc (own + mixed: NA keeps the pair; mixed alone: both readings; 162 of 2187 for single total terms). §0 item 2, §2.2, §2.3 and the reading rewritten; "own term, per factor" labels added; "each condition fires on its own" dropped. |
| F3 (SHOULD-FIX) | the content condition fires under the scoping's wording, not under `KILL_TEST.txt`'s verdict rule | **Accepted.** §0 item 3 and §1 state both wordings, and what each excludes. |
| F4 (SHOULD-FIX) | §6 generalised to "a ℤ₃ internal space"; S⁵/ℤ₃ is amphicheiral | **Accepted.** The scope "K = L(3,1)" is added to §0, §3.1 and §6. |
| F5 | TOP quote misattributed (§0 item 2, not §3) and truncated | **Accepted.** Cited with the alternative; §4 explains why it is unavailable on L(3,1). |
| F6 | `KILL_TEST.txt`'s η values had the orientation reversed | **Accepted.** Disclosed in §2.3 and §7. `KILL_TEST.txt` is not edited. |
| F7 | the parity-invariant mixed term still separates C, D from A, B | **Accepted:** "the only parity-odd source". |
| F8 | the §6 propagation list was incomplete; BP §3.2 item 7 belongs under "Open only as declared input" | **Accepted.** Added H22 §0 item 5 and §6 "For a new framework". BP item 7 now moves lists. |
| F9 | Lemma P: de Rham; T, PT, CPT, CP; generality | **Accepted.** Remarks added to §3.1. |
| F10 | the single trace was not computed alone | **Accepted.** c₄(4) computed post hoc (§2.2): NA A 0, B 0, C 1/3, D 2/3; B on W1 c₂(E₃) + (1/3)c₁(E₃)². Nothing changes. |
| F11 | the fermion normalisation was not stated | **Accepted.** Stated in §2.3. |
| F12 | "bulk families do not exist" needs qualifiers | **Accepted:** round metric, constant mass, flat twist. |
| F13 | notation clash (X for structure and configuration) | **Accepted:** I^s_Q(c). |
| F14 | citation details; the check count | **Accepted.** The TOP cell is quoted in full; the generalisation is marked [I]; the count is 66 exact plus 10 floating-point. |
| author, during the referee pass | three of the author's own corrections | (a) the scope of the torus-bundle test: triviality on torus bundles, θ = π invisible, θ_h taken as coefficients (§2.1); (b) Test M is cited as RS `app:completions`; (c) §0 item 2's wording, "cancels the fractional part". |

## Sources

- **Record:**
  - H22 §0, §1.1, §2.5, §2.7, §4.3, §5, §6, and its working outputs (block CS; the MEH outputs);
  - TOP §0 item 2, the §1 table and §3 (l.183);
  - TS §0.1 and §0.3;
  - BP §1.1 (𝒦3), §3.1 counts (l.782–792) and §3.2 (l.796–820);
  - SPEC K1–K2, J8 and the J3 row (l.268);
  - RS `prop:parity`, `mt:type`, `rem:principles`, `prop:spinps-exist`, `app:completions` (Test M), and open problem
    (d).
- **Computations** (`working/`):
  - `KILL_TEST.txt`, written before the scripts;
  - `g_checks.py`, with `g_checks_output.txt` and `g_checks.json`;
  - `g_meh_filters.py` (post hoc), with `g_meh_filters_output.txt`;
  - `g_post_referee.py` (post hoc), with `g_post_referee_output.txt`;
  - `referee.txt`.
- **Runtime:** the Codex CPython 3.12.14, with numpy 2.5.3, sympy 1.14.0 and mpmath 1.3.0 from `scripts/_deps`.
