# Supplementary validation of the gauge-restriction result

9 September 2026, after the registered 1854-case run completed, before this supplementary calculation. The original registration, source and result are preserved.

The first checker compared every case at quadrature orders 64 and 128, checked the weighted full gauge matrix, and adaptively checked the explicitly balanced diagnostic and its one-percent perturbations. Its adaptive loop did not include the separate positive witnesses in the original 1854-case grid. This validation closes that implementation omission, without overwriting the first result.

For each grid witness whose detected lowest point is interior, independently integrate the energy and first x derivative at x=0,.5,1 and all detected stationary points, and the second x derivative at interior points, using adaptive quadrature on [0,32]. Compare to the stored result and fresh order-128 values with tolerance 1e-8. Check the actual static Wilson normalization for both reciprocal contrasts.

Transcribe the exact general contrast identity, reciprocal-contrast invariance, the homogeneous-Spin5 no-go coefficient and its rational positive margin, the common-trace tree coupling relation, and the single-trace matrix norms into independent algebraic controls. These controls do not replace the written inequalities or domain assumptions.

The first run located the balanced-diagnostic change between r=64 and r=256, with the reciprocal bracket, but did not resolve a zero of an existing interior stationary branch. For explanatory purposes only, refine the two endpoint-curvature zeroes on this fixed balanced slice at orders 64 and 128. Label these local-stability thresholds; do not infer that either is the global coexistence boundary. Preserve the original unresolved global bracket. No further search over fermion inputs or density tuples is authorized by this validation plan.

Record new-source and input SHA256 hashes and report any failure. Any additional scientific changes must be identified separately from this validation.
