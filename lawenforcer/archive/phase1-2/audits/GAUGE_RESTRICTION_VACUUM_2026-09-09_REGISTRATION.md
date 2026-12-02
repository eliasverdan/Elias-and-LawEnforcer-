# Gauge restrictions and the Wilson vacuum: registered numerical test

9 September 2026. Written before new numerical gauge-contrast integration or vacuum searches. This successor preserves the protected-junction action/domain and all preceding experiment files. It does not open a numbered gate.

## Question and action

Can a restriction of the four positive minimal bulk gauge densities weaken the previous endpoint barrier while reducing independent action inputs? Separate three claims: a mathematically admissible escape, a physically motivated restricted action, and a physically determined vacuum. No observed angle or mass enters this test.

Retain the previously derived gauge/normal/ghost and 24 physical Dirac pair determinants, three families, flat R4, zero temperature, positive boundary kinetic terms, and no localized gauge terms or primitive angular selector. Numerical fermions remain massless with Ls=.25 and Ll=1 in L0 units. No old scalar, PQ, radion or gravity determinant is imported.

Evaluate the general weighted gauge factors from PROTECTED_PARENT_VACUUM_2026-09-09_GAUGE.md. The common-trace restricted family is rho_s4=rho_s5=r*rho and rho_l4=rho_l5=rho, with rho>0 and r>0. The potential is independent of rho. This reduces four gauge density coordinates to two, but does not by itself determine r or protect the relation against all allowed corrections. The aligned coupling ratio is a consequence at the declared tree matching scale, not an observed calibration.

## Frozen grid and adaptive diagnostic

1. Reuse exactly the previous 206 fermion input cases. For each, evaluate r in {1/256,1/64,1/16,1/4,1,4,16,64,256}: 1854 cases. The r=1 slice must reproduce the preserved outcome. In particular r=4 is the equal integrated edge-strength proposal rho_s Ls=rho_l Ll. It is an explicit candidate axiom whose physical basis is separately audited.
2. Use the preceding endpoint-inclusive x=sin^2(theta/2) mesh of 257 nodes plus 10^-j and 1-10^-j for j=2,...,10. Bracket analytic first-derivative sign changes and classify with second derivatives. Compare order-64 and order-128 panel quadrature for every case, including negative results. No finite mesh is described as a global certificate.
3. For the fixed diagnostic fermion slice eta=a=.1, lambda=1, locate every endpoint-energy equality in log b on [.01,30] with 257 log-spaced nodes. This is explicitly an energy-balanced parameter choice, not a prediction. At each equality, evaluate the same contrast grid; if no escape appears, extend by factors of four in both directions to r in [4^-12,4^12]. Locate brackets where the lowest detected interior stationary energy crosses the common endpoint energy; if branches are discontinuous or unresolved, report a bracket rather than claim a unique threshold.
4. At a successful equal-energy point, verify a concrete witness at a nearby grid contrast and calculate changes under b multiplied by .99 and 1.01. Evaluate the complete energy and theta curvature, the new Wilson metric f^2=2/(Ls/rho_s5+Ll/rho_l5), and E5=rho_s5 Ls+rho_l5 Ll. A curvature mass is not a loop-corrected particle pole.

## Independent verification and decision rules

Check the general factors against the full 58-by-58 weighted endpoint matrix at p=.07,.7,2.3 and theta=.4,1.1,2.5 for density tuples (1,1,1,1), (4,4,1,1), (1/16,1/16,1,1), (3,.2,.7,5), (256,256,1,1). Tuple order is short SU4, short Spin5, long SU4, long Spin5. Caps remain in the full matrix and cancel only in same-input ratios. Check homogeneous limits and positive factors. For positive witnesses and the equal-energy diagnostic, compare adaptive integration over p in [0,32] against the order-128 panels for energy and x derivatives, including both endpoints and stationary points. Require errors below 1e-8; stationary energy advantages and curvatures must exceed those numerical errors to be reported as resolved. Record omitted energy-tail estimates separately from floating quadrature errors. Preserve input and source SHA256 hashes.

Analytic agents separately assess broader endpoint bounds, fermion-only existence/convexity, and the physical status of restrictions. A successful contrast choice demonstrates an admissible selector-free angular vacuum only. It does not demonstrate that a microscopic restriction fixed the contrast or that the whole framework predicts an observable relation. If natural restrictions stay inside an analytic obstruction, report that negative result directly.
