# Frozen protocol: Stage G, the Krein (rho-adjoint) sector of the full-grading twist (22 September 2026)

Candidate 2 of `CANDIDATES_2026-09-22.md`. Script `scripts/krein_sector.py`; log `results/krein_sector_runN_output.txt`;
record `results/krein_sector.json`. Non-canonical. Uses the exact twisted machinery of
`scripts/twisted_extension.py` (re-implemented locally: same projectors, same two-sided normalized map, same seed).

## Question

The twisted fluctuation of the full-grading twist is D_P = -i gamma.d + Pi_+ A + Pi_- B with Pi_+- = (1 +- gamma_5)/2
and A, B the finite blocks on the two chiral sectors. The programme's reality pairing of tensor terms,
(s, a) x (-s, b) with (-s, b^dagger) x (s, a^dagger), makes A and B Hermitian and independent (S = (A+B)/2
Hermitian), and Stage B confirmed the negative kinetic sign of S. The Krein sector is the reality prescription
in which the two chiral blocks are related by B = -A^dagger with A non-Hermitian (S anti-Hermitian, P Hermitian),
for which Stage B3 found a positive kinetic sign under Tr f(D_P^dagger D_P). Two things decide the candidate:
(G1) whether the twisted perturbation semigroup, with a rho-adjoint pairing of tensor terms, produces the relation
B = -A^dagger with a nonzero relative field; (G2) whether the a_2/a_4 bosonic action of that sector changes the
tree-level shape coefficient of the composite, i.e. whether eta(Lambda)/alpha(Lambda) differs from -4.

## Constructions (declared)

Term types built from the seed data, with q_j = (1, -epsilon) and n_j the colour matrix whose lepton row is column
j of X (as in the programme's section): T1(s, X) = (s, q_j,R) x (-s, n_j,C); T2(s, X) = (-s, n_j^dagger) x (s, q_j^dagger)
(the programme's partner, flipped labels); T2'(s, X) = (s, n_j^dagger) x (-s, q_j^dagger) (partner with unflipped
labels). Base terms (s, E_K) x (-s, E_K) for both s and the three central projectors. Families:
- F_H (control, programme): T1(-1, X+) + T2(-1, X+) + T1(+1, X-) + T2(+1, X-).
- F_K1: T1(-1, X+) + T2'(-1, X+) + T1(+1, X-) + T2'(+1, X-).
- F_K2 (cross data): T1(-1, X+) + T2(-1, X-) + T1(+1, X-) + T2(+1, X+).
- F_K3: T1(-1, X+) + T2'(-1, X-) + T1(+1, X-) + T2'(+1, X+).
For each: twisted normalization on both chiral blocks; outputs A (spin +) and B (spin -) by the two-sided map;
classification: A, B Hermitian; B + A^dagger = 0; J-real; odd under the finite grading; block content of the
particle-antiparticle Majorana blocks compared with the composites H(X+), H(X-) and the mixed bilinears
M(X, Y)_(Ia,Jb) = X_(Ja) Y_(Ib).

Bosonic action for any (A, B): D^dagger D = -(d + omega)^2 - E with omega_mu = (i/2) gamma_mu Xi,
Xi = Pi_+(A + B^dagger) + Pi_-(A^dagger + B), E = -Pi_+ A^dagger A - Pi_- B^dagger B - omega^2, computed as
explicit 128 x 128 matrices; V = (c_2/4) tr E + (c_4/2)[tr E^2/2 + tr Omega^2/12], normalized so that the untwisted
slice A = -B = D_F gives c_4 tr D_F^4 - c_2 tr D_F^2. Two-derivative term from E_deriv = i gamma^mu (Pi_- d_mu A + Pi_+ d_mu B)
plus the omega-derivative pieces, evaluated on plane-wave directions.

## Mathematical checks (must PASS)

- G0: twisted normalization holds on both chiral blocks for all four families; the untwisted slice reproduces
  c_4 tr D_F^4 - c_2 tr D_F^2; the Hermitian sector reproduces the programme's V = (c_2/2) tr(A^2 + B^2 + 4AB) + c_4 tr(ABAB)
  and omega = i gamma S.
- G1: the classification table is produced exactly (sympy) for a nontrivial complex X+ != X-.
- G2: for every family with B = -A^dagger, the first-order coefficient Xi vanishes, and V equals
  -c_2 tr(A^dagger A) + c_4 tr[(A^dagger A)^2] to 1e-10; the two-derivative form on the relative directions is positive.

## Decisive physical criteria (declared before the run)

- G3 PASS: some family produces B = -A^dagger with a nonzero relative field (A not Hermitian) AND the shape ratio
  eta/alpha of its tree quartic on the composite slice X+ = X- = x e_4 e_0^T + y e_1 e_1^T (fit of the c_4 term
  to alpha z^4 + eta z^2 d + kappa d^2) is larger than -4 (a changed shape preference), with positive kinetic
  signs. Decisive PASS if eta >= 0.
- G3 FAIL: no family produces the Krein relation, or every family that does has eta/alpha = -4 on the composite
  slice (unchanged), with the reason (single-trace structure of a_4) stated. Report also the potential's
  structure off the diagonal slice (X+ != X-).
- G4 INFORMATIVE: general statement about a_4 of Laplace-type operators (single internal trace) and its
  consequence for any spectral-type action.

No parameter is fitted.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended after the runs; nothing above the marker was edited)

Frozen prefix and source hashes are printed at the top of `results/krein_sector_run2_output.txt` and recorded in
`results/krein_sector.json`. Run 1 (`_run1_output.txt`, `_run1_source.py.txt`) stopped on a script defect in the
control check (an exact list comparison where the symmetric composite also matches its transpose); repaired to a
membership test. No physical quantity changed. Run 2: 10 mathematical checks PASS, physical criterion G3 FAIL.

### G1: classification of the four tensor families (exact, sympy, X+ != X- complex Gaussian rationals)

| Family | normalization | A Hermitian | B = -A^dagger | J-real, odd | A upper block | A lower block | B upper | B lower |
|---|---|---|---|---|---|---|---|---|
| F_H (programme) | yes | yes (B too) | no | yes | H(X+) | H(X+)^dagger | -H(X-) | -H(X-)^dagger |
| F_K1 (rho-adjoint) | yes | no | **yes** | yes | M(X+,X-) | M(X-,X+)^dagger | -M(X-,X+) | -M(X+,X-)^dagger |
| F_K2 (cross data) | yes | no | **yes** | yes | identical to F_K1 | | | |
| F_K3 | yes | yes | no | yes | identical to F_H | | | |

So the twisted perturbation semigroup does realise the Krein relation B = -A^dagger with a nonzero relative
field: the unflipped-label partner pairing (F_K1) produces, on each chiral block, the mixed bilinear composite
M(X+,X-)_(Ia,Jb) = X+_(Ja) X-_(Ib) in one Majorana slot and M(X-,X+)^dagger in the other. The relative field
A - A^dagger is the antisymmetric part of M(X+,X-), which lies in Lambda^2(C^8) = (6,1,3) + (10,1,1), a different
representation from the symmetric composite (10,1,3) + (6,1,1); its norm is 402 for the sample. (Remark, not a
computed check: an antisymmetric Majorana block drops out of a Grassmann bilinear psi^T M psi, so this relative
field does not couple to the fermions at tree level.) Both Krein families are J-real and odd and have vanishing
Dirac blocks, i.e. they are admissible twisted fluctuations of the same seed.

### G0/G2: action of the sector (explicit 128 x 128 heat-kernel data)
Controls: the untwisted slice reproduces c_4 tr D_F^4 - c_2 tr D_F^2; the Hermitian sector reproduces the
programme's V = (c_2/2) tr(A^2 + B^2 + 4AB) + c_4 tr(ABAB) and omega = i gamma S; the untwisted kinetic
normalisation c_4 tr(dD_F)^2 is reproduced; the Hermitian relative direction gives -c_4 tr(dS)^2 (Stage B).
Krein families: the first-order coefficient Xi vanishes identically (omega = 0); the potential equals
-c_2 tr(A^dagger A) + c_4 tr[(A^dagger A)^2] to 1e-9; the two-derivative form equals +c_4 tr(dA^dagger dA) and is
positive on twenty random directions of the sector, Hermitian and non-Hermitian alike. So the Krein sector is
kinetically healthy, as Stage B3 predicted.

### G3: shape coefficient
On the composite slice X+ = X- = x e_4 e_0^T + y e_1 e_1^T, the c_4 part of the Krein-sector potential fits
alpha z^4 + eta z^2 d + kappa d^2 exactly (residual 2e-16) with (alpha, eta, kappa) = (2, -8, 8) c_4, i.e.
**eta/alpha = -4, unchanged.** Off the diagonal the potential has the product structure
tr(A^dagger A) = 2 z_+ z_- (532 = 532) and tr[(A^dagger A)^2] = 2 p_2+ p_2- (68200 = 68200): each Majorana slot
carries the bilinear of the two precursors, and at fixed norms the quartic still prefers spread precursors.
**G3 FAIL**: the Krein relation is realised with positive kinetic signs, but the tree-level shape preference of
the composite is exactly the one of the Hermitian and untwisted sectors.

### G4: why no reality sector or pairing can change it
For any Laplace-type operator D^dagger D the coefficient a_4 is a single trace over spin times finite space,
tr(E^2)/2 + tr(Omega^2)/12 plus total derivatives. Restricted to the composite slice this is a single-trace
quartic in H, tr[(H^dagger H)^2] = (z^2 - 2d)^2, whose shape ratio is -4. A different shape preference at the
cutoff would need a multi-trace term, which no spectral-type action Tr f(D^dagger D) can produce at this order.
Within the spectral action principle, eta(Lambda) = -4 alpha(Lambda) is therefore universal for this composite,
independent of twist, pairing and reality prescription. Candidate 2 is closed for the vacuum problem.
