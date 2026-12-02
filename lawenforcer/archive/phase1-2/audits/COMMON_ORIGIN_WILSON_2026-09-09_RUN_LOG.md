# Validation execution record

9 September 2026. The first checker run stopped at its smooth-profile absolute-resolution control. At 8192 midpoint segments, the fermion transfer differed from the independent adaptive ODE by 2.13566 x 10^-8, above the required 10^-8 tolerance; the gauge error was 2.31941 x 10^-9. The expected second-order convergence had already been observed. No completed result file was written by that run.

The deterministic midpoint refinement was extended to 16384 and 32768 segments, retaining the same profile, ODE, formulas and tolerance. The final errors are 1.33399 x 10^-9 for the fermion transfer and 1.44806 x 10^-10 for the gauge transfer. The completed rerun passes all 34 controls and is recorded in COMMON_ORIGIN_WILSON_2026-09-09_RESULT.json. This was numerical resolution refinement under the registered convergence test, not a change of scientific inputs or a vacuum search.

The initial source was adjusted before its first execution to omit endpoint second-x-derivative comparisons: those correspond to an infrared-logarithmic fourth theta derivative, whereas the registered physical endpoint curvature uses the finite first x derivative. The final result records only the finite endpoint quantities. The scientific registrations and all earlier experiments were preserved throughout.

Independent review subsequently noted that the explicit d=.2 connector matrix control was fermionic, although the general gauge profile matrices had been checked. The separately registered 83-dimensional finite-connector gauge validation closes that coverage gap, retains both entrance values and the full interior determinant cap, and passes all 12 supplementary controls. It preserves the initial 34-control source and result.
