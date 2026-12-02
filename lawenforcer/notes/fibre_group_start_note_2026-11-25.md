# Can the fibre group supply the shape-blind start, and does excluding the sextet matter? (25 November 2026)

Author's request (25 Nov): "on 1. is the B2 premise fixed? i dont want to exclude things arbitrarily. on 2. lets look
at the fibre group option. on 3. if the shape-blind start holds purely at the starting scale this is good no? lets run
whatever checks we need to". Two pre-registered tests, run by separate agents with independent engines, one referee.
**`DISPOSITIONS_FG_SX.txt` takes precedence over this note and over the two reports.**

- Tests: `working/SEXTET_REPORT.txt` (V-6, protocol `working/sextet/PROTOCOL_SX.txt`, frozen 13:40:24Z) and
  `working/FIBRE_REPORT.txt` (FG, protocol `working/fibre/PROTOCOL_FG.txt`, frozen 13:32:25Z).
- Referee: `working/REFEREE_FG_SX.txt`, own code in `working/referee/`: both SOUND WITH CORRECTIONS.

## 1. B2 (no colour sextet) was a declared choice; dropping it changes the scale, not the selection

B2 was declared as "the strict reading's minimal elementary carrier" (GL NOTE §0 table; W1 R7). W1 planned the
sextet variant V-6 and never ran it. Now run:

- With the sextet completing the right-handed field to Sym²(ℂ⁸) and its parity image (S2R), or as the 126's single
  sextet (S1), D5 is still the first flat direction at every point run, with no tachyon. The other local minima are
  pure Φ and pure sextet, well above zero.
- The breaking scale rises by 25–50 % at fixed Λ_b, so the Λ_b window moves down rigidly. Under the record's
  criterion, at the strong-coupling limit, pattern D 0.5681, it becomes [7.3e15, 1.2e16] GeV (S1) or
  [6.0e15, 9.8e15] GeV (S2R), against [9.1e15, 1.5e16] for B2.
- The shift comes from the extra scalars (the norm coupling runs faster), not from the sextet's Yukawa coupling.
- Under Majorana stress a new colour-breaking competitor containing the sextet appears (critical f 0.934 instead of
  0.961). It needs 1.64 times the physical coupling, so it is irrelevant at the record's couplings.

So excluding the sextet was not hiding a failure of the selection. It was hiding a shift of the window, which the
declared Λ_b absorbs.

## 2. The fibre group fixes the shape only on the 126, and there it gives no hierarchy

- **The group's own start fails.** On the 126 = Λ⁵V the only bounded SO(6,4)-invariant quartic is λQ₂² (record S3-a,
  now confirmed by an LP), with Q₂ indefinite: + on Δ_R, Δ_L and the sextet, − on Σ (15,2,2). With positive
  kinetic terms the tree potential vanishes on the null cone Q₂ = 0, and the one-loop running is positive on the
  whole cone (proved bound: β ≥ 1.3×10⁻² per e-fold at λ = 1). So the potential turns negative just below Λ_b
  along every cone direction: the vacuum forms at the boundary, with SU(2)_L broken there and no hierarchy.
- **Keeping the group's kinetic term makes Σ a ghost.** The only SO(6,4)-invariant kinetic term is indefinite.
- **Dropping Σ helps only partly.** On the Krein-positive part (Δ_R, Δ_L, sextet) λQ₂² is the shape-blind start, but:
  - Φ sits in a different piece (the 10), so the group fixes nothing across pieces;
  - with Φ inside the same norm (B1 by hand) D5 is first;
  - with Φ outside and no portal, a D5 + Φ mixture goes first;
  - and Σ is lost, which the record needs for the fermion masses.
- **The compact norm on the whole 126 + Φ works** (D5 first; in the 1.5–2×10¹⁵ GeV window with the sextet), but it
  is invariant only under Pati–Salam, so the group does not supply it.

Verdict as frozen: FIBRE-START-PARTIAL. The group supplies the content and, inside each irreducible piece, the form;
the mechanism needs two further choices the group does not make (a positive kinetic term with Σ removed or
decoupled, and Φ's weight in the same norm).

## 3. A start that holds at one scale only

A boundary condition imposed at one scale is how the gauge-loop line was always set up, and it needs no protection
below that scale. The running is what produces the vacuum. What it needs is a reason at that scale. These tests
show the fibre group does not provide one by itself.
