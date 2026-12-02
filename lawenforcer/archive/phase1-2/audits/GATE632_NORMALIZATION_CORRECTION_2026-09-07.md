# Additive correction to Gate 632

7 September 2026. This note supersedes the geometric normalization and physical interpretation of the August Gate 632 evaluator without rewriting its frozen registration, original PASS counts or historical result.

The printed metric is on actual metric variations. For the congruence orbit map, `h=2qS`; therefore its pullback to symmetric-pair generators is `4[tr(ST)+lambda trS trT]`. Gate 632 omitted that factor in the metric while retaining generator curvature `R(S,T)U=-[[S,T],U]`. Its -36 and -9 were scalar curvature and R/4 in unscaled generator units, not in the manuscript's printed variation metric.

The corrected geometric identities are:

\[
\operatorname{Ric}_q(h,k)=\tfrac14\bigl(\operatorname{tr}(q^{-1}h)\operatorname{tr}(q^{-1}k)-4\operatorname{tr}(q^{-1}h q^{-1}k)\bigr),
\quad R_F=-9,\quad R_F/4=-9/4.
\]

The signatures remain (6,4), (6,3,1) and (7,3) at lambda=-1/2,-1/4,0. The trace-free Ricci endomorphism is -1 and the trace line is annihilated. For every nondegenerate lambda, the fibre is not Einstein. The formal tensor equality `Ric=-G_{-1/4}` involves a degenerate form and is not an Einstein metric.

The repaired evaluator computes all these statements using exact Fraction arithmetic. It checks the rank-one inverse formula

`G_lambda^-1 = G0^-1 - lambda/(1+4lambda) u u^T`,

where `u=G0^-1 v`, `v.u=4` and `Ric u=0`. These identities establish lambda-independence for all nondegenerate lambda, not merely the finite samples also printed. The involution with fixed subgroup O(1,3) is described as a symmetric-pair involution, not a Cartan involution.

Gate 632 never constructed a physical spectrum or full Dirac realization. Consequently there is no existing spectrum whose normalization this repair can certify as transported. The new result is an intrinsic geometric curvature term, and the physical operator, domain, twisting curvature, zero modes and four-dimensional masses remain OPEN.

The earlier phrase that negative curvature "works against masslessness" is withdrawn. A negative scalar term alone neither proves nor excludes harmonic spinors; the complete connection Laplacian, twisting terms and global/domain data enter. Moreover the familiar positive-scalar-curvature vanishing theorem presupposes a positive Riemannian elliptic setting and appropriate global/domain hypotheses, which the indefinite physical fibre does not automatically satisfy.

The script exits successfully when its finite exact checks succeed, with verdict `GEOMETRY CHECKED; PHYSICAL OPERATOR OPEN`. This is not a retrospective replacement of the original Gate 632 registration or a physical mass certificate.
