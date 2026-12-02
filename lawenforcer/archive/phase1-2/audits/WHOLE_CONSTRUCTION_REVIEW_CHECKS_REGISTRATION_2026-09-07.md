# Whole-construction review: bounded verification registration

Independent, noncanonical review checks. No gate or canonical claim is promoted.

Registered before executing the new script. Source inspection has already identified the candidate factor-four curvature mismatch and the Hermitian determinant-sign counterexample; the expected answers are therefore disclosed, not blind predictions.

1. Compute curvature from the coordinate Levi-Civita connection of the printed metric on symmetric matrices, rather than reusing the repository's symmetric-pair commutator normalization. Use exact rational arithmetic in dimensions two and four, Euclidean and Lorentzian signatures, and nondegenerate lambda values 0, -1/2, 1 (omit the degenerate n=2, lambda=-1/2 case). Expected scalar: -n(n-1)(n+2)/8. Check the connection against the Koszul identity, and the Ricci tensor against the coordinate formula. Contract Riemann and Ricci at lambda=0.
2. Display Hermitian up/down Yukawas with negative determinant product, positive singular masses, and tree theta-bar equal to pi when theta-gauge=0. This tests the stated Hermiticity implication, not a completed physical vacuum.
3. Test the printed Mellin-to-heat normalization using the exact profile f(u)=exp(-u): Mellin moments are Gamma(k), whereas every heat coefficient is weighted by one. This checks conventions, not the physical spectral prescription.

Outputs: sibling Python source and JSON result. Original programme sources and gates remain unchanged. Failure of any exact identity must be reported and investigated, not rounded into a pass.

## Addendum before the additional checks

The first execution could not import SymPy. The implementation was changed to NumPy object arrays with standard-library Fraction arithmetic and exact Gaussian elimination; no numerical tolerance was introduced. The first completed run confirmed all registered identities.

Additional source review has identified two explicit isometry counterexamples, registered here before their computational check. For a fixed spatial rotation generator, the congruence Killing field vanishes at diag(1,-1,-1,-1) but has norm 1 at diag(1,-2,-1,-1). Also, at lambda=-1/2 a trace tangent and a traceless mixed tangent both have norm -4, but have Ricci contractions 0 and 4. A rotation in the negative four-plane can therefore preserve the tangent metric without preserving Ricci. These distinguish pointwise orthogonal frame rotations, genuine fibre isometries, and the evaluation of a Killing field at a point.
