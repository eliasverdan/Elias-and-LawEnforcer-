# Supplemental long-cap diagnostic, before evaluation

The original 317 checks passed. Its 60 off-shell backgrounds contain no endpoint with both positive angular curvature and positive common-length curvature. This is not an all-length exclusion. The independently derived large-delta expansion for N=2, theta=0 has a positive leading correction

    V_nonlocal=V_infinity+117 zeta(5)/(512 pi^2 delta^4)+O(T/delta^5).

The first relative correction to the common-length curvature is -48T/delta, explaining why the original delta/T<=16 grid need not reach its eventual positive curvature.

Register one further off-shell point N=2, theta=0, delta/T=128. Evaluate order 96 and 192, with a separate adaptive integral of the analytic common-length force and curvature. Integrate the shape kernel independently in v=p delta. Compare dimensionless errors scaled by delta^5 or delta^6 against 2e-7; record warnings. Store a separate JSON, preserving the original result.

Record epsilon_G,required=-V_delta/2 as the coefficient that would make this one point stationary along the common-length line. This does not determine epsilon_G physically or satisfy the T/gravitational equations. If angular and common-length curvatures are positive, the exact negative antisymmetric shape curvature still makes the full admitted equal-branch configuration a saddle. This diagnostic illustrates why restricting the metric ansatz can create a false stability claim.
