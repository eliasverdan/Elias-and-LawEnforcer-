# Scoping WL: worldline fermions valued in the bundle of metric variations (18 Nov 2026)

Author, 18 Nov: "Yes, scope it" (it = the worldline form that the referee of Scoping FSS found unscreened:
`../field_space_susy_2026-11-18/DISPOSITIONS_FSS.txt`, item M1).

**REFEREED 18 Nov (`working/REFEREE_WL.txt`, MAJOR REVISION; the conclusion stands). `DISPOSITIONS_WL.txt` takes
precedence: the worldline form is a restatement of (A2), weaker than stated below (the parity projection and the
reality condition are inputs; the complex 64 is two families; with a compact connection the signature is not seen).
The body is as refereed and not corrected.** Originally: scoping, unrefereed. One computation (`working/wl_check.py`, output
`wl_check_output.txt`). Tags: [C] computed here; [H] hand argument; [R] the record; [L] literature from memory, not
re-read; [I] my inference. My hand arguments were corrected by referees many times this week, and my last prediction
in this line (that the neighbouring idea was closed) was withdrawn. Internal note; a characterisation under premises.

## 0. Result (prediction before refereeing: a RESTATEMENT of (A2), with three things gained)

- **The mechanism works as kinematics.** A relativistic particle with odd worldline coordinates θ^μ in TX and ψ_A in
  E = Sym²T*X, with kinetic forms η and G₋½, has after quantisation the Clifford algebra of TX ⊕ E, of signature
  (7,7). Its wave function is a field on X with values in a space of dimension 128.
- **Gained 1: chirality and the count come out right** [C]. The half selected by the total worldline fermion parity
  is 64 = (2,1) ⊗ 16 ⊕ (1,2) ⊗ 16-bar under (spacetime Lorentz on θ) × (K on ψ): one left-handed family and its
  conjugate, and nothing else. So S8's premise (A2), "a half-spin module of (T,B) carries one family", is the
  statement that matter worldlines carry odd coordinates in E, with the parity projection that a spinning particle
  has anyway.
- **Gained 2: the two readings of S8 §8.4 become two connections in one covariant derivative** [C, H]. The term
  ψ D_τ ψ needs a connection on E. With the Levi-Civita connection, which E has as a tensor bundle, the 64 has
  Lorentz content up to (2,½) ⊕ (½,2), spins up to 5/2, with an indefinite form: S8's "not physical" case. With an
  independent connection it must lie in K for the wave operator to be symmetric for the positive form: only 21 of
  the 45 generators are anti-Hermitian, and the invariant form on the 16 is indefinite, (8,8).
- **Gained 3: where the odd coordinates could come from is settled negatively** [C, H]. If ψ_A were the partners of
  fibre coordinates of a superparticle on the total space of the bundle of metrics, confinement to the section slaves
  them, ψ_A = θ^μ ∂_μ g_A. They then span at most four dimensions inside the θ's, their form has rank at most four,
  and for the metric's own section with the Levi-Civita connection they vanish. A particle free to move in the fibre
  is the fourteen-dimensional arena, which the record has blocked.
- **So the premise moves, and is not derived.** "The fermions of nature are sections of S(TX) ⊗ S⁺(E)" becomes "matter
  worldlines carry ten odd coordinates valued in the metric variations, as multiplets without bosonic partners".
  Nothing found forces those coordinates to exist.

## 1. The model [L, H]

Worldline fields: x^μ(τ); real odd θ^μ(τ), the partner of x^μ under N = 1 worldline supersymmetry; real odd ψ_A(τ),
A = 1…10, sections of the pull-back of E, in fermi multiplets (no propagating bosonic partner).

  L = ½ ẋ² + (i/2) η_{μν} θ^μ Dθ^ν/dτ + (i/2) G^{AB} ψ_A D_τ ψ_B + (curvature term ½ θ^μ θ^ν F_{μν}{}^{AB} ψ_A ψ_B),
  D_τ ψ_A = ψ̇_A + ẋ^μ ω_{μ A}{}^B ψ_B,

with ω a connection on E preserving G. Quantisation: {θ^μ, θ^ν} = η^{μν}, {ψ_A, ψ_B} = G_{AB}. The supercharge is
the Dirac operator on S(TX) twisted by S(E) with the connection ω, and the constraint is the Dirac equation
[L: Brink, Di Vecchia and Howe 1977 for the spinning particle; Barducci, Casalbuoni and Lusanna 1977 and Balachandran
et al. 1977 for internal Grassmann variables; Alvarez-Gaumé 1983 and Friedan–Windey 1984 for twisted Dirac operators;
all from memory].

## 2. The computations [C]

- Signatures: G₋½ is (6,4); with η = (+,−,−,−) the total form on TX ⊕ E is (7,7). With the other sign convention for η
  the total is (9,5); the convention in which the total is neutral ties the sign of the internal form to that of η.
- Total parity = (chirality of θ) × (chirality of ψ). The selected half has dimension 64.
- Under spacetime Lorentz on θ alone: 16 copies of (½,0) and 16 of (0,½). Each θ-chirality carries one half-spin
  module of V, and the two carry opposite ones.
- Under the diagonal Lorentz algebra (ψ transported as a tensor): (3/2,0), (1,½), (2,½), (3/2,1), (1,3/2), (½,2),
  (½,1), (0,3/2), once each: dimensions 4 + 6 + 10 + 12 + 12 + 10 + 6 + 4 = 64. All have half-integer total spin; the
  largest is 5/2.
- The ψ sector alone: 8 copies each of (3/2,½) and (½,3/2), as in the record.
- 21 of the 45 generators of so(6,4) are anti-Hermitian for the positive inner product; the so(6,4)-invariant
  Hermitian form is (8,8) on each 16.
- Slaved coordinates θ^μ ∂_μ g_A for a generic section: span of dimension 4.

## 3. What each ingredient costs [H, I]

| ingredient | status |
|---|---|
| θ^μ and the parity projection | standard for a spin-½ particle; not an extra premise |
| ψ_A valued in E | **the premise.** Fermi multiplets, put in by hand |
| the form G₋½ for their kinetic term | the internal form of S8; no new input |
| the connection on E | Levi-Civita (S8's unphysical case) or an independent K-connection (declared) |
| positivity | the K-reduction, i.e. a polarisation of E, which needs an observer or is declared |
| a spin structure | the worldline measure needs w₂(TX) + w₂(E) = 0; here w₂(E) = 0 for X oriented, so X spin [R: S8 Prop. 8.4] |

## 4. Could anything force the ψ_A? [H, I] (for the referee to attack)

1. *Partners of fibre coordinates.* Closed, §0 Gained 3.
2. *Extended worldline supersymmetry.* N real supercharges with θ^μ_i, i = 1…N, describe spin N/2 [L: Gershun–Tkach;
   Howe, Penati, Pernici and Townsend]. The odd coordinates are then N copies of TX, 4N of them. Fourteen is not a
   multiple of four, and Sym²T*X is not a sum of copies of TX. So ψ_A are not the extra θ's of an extended spinning
   particle. Composite ψ_{μν} ∝ θ_μ θ_ν is even, not odd.
3. *Kaluza–Klein.* TX ⊕ Sym²T*X has the index structure of a five-dimensional metric without its scalar
   (10 + 4 of 15), and is the tangent space of the total space of the bundle of metrics, with its (7,7) form. A
   spinning particle on that fourteen-dimensional space has exactly these odd coordinates. That is the record's
   closed arena [R: BIG §9.1 (a); design report §4D; doors H2, H6].
4. *Anomalies.* The worldline theory with these fermions has no condition that I can see beyond the spin structure
   of TX ⊕ E. A condition that selected rank ten or signature (6,4) would be new; the reality count gives only the
   known statement that a real 64 needs total signature (7,7) or (3,11) [R: S8 §9].

## 5. Against the record [R]

- The (7,7) half-spin 64 = (2,16) ⊕ (2̄,16-bar) is in the record (gauge-first note, F4; Maraner; S8 §9). New here is
  only the worldline as its origin, and the parity projection as the reason for one family and its conjugate.
- The dichotomy of connections is S8 §8.4. The worldline puts both in one formula.
- The confinement result is new as a computation and lands on the soldering closure and on the blocked arena.

## 6. Limits

- No action was varied and no supersymmetry algebra checked; §1 is the textbook model quoted from memory.
- The curvature term, the role of the auxiliary fields and the gauge-fixing of local worldline supersymmetry are not
  examined.
- Everything is first-quantised and free; nothing is said about interactions or about the gauge fields.
