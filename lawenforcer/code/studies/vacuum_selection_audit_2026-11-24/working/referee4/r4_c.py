# Part C: the hand estimate "boundary at lambda_N = 4B".  Fixed order at mu = Lambda_b (norm-only quartic, no running):
#   V(x) = lamN r^4/4 + S(r) [isotropic scalar loop] + G(x) [vector + fermion loops],  G(r n) = r^4 [a(n) + b(n) ln r^2].
#   radial stationary point on D5:   L_min = ln r^2 = -1/2 - (lamN/4 + A)/B          -> inside Lambda_b iff lamN > -4A - 2B
#   tangent (sphere) curvature of G along the unstable multiplet e:  r^2 [alpha + beta ln r^2]  -> negative for ln r^2 > L_c = alpha/|beta|
#   => D5 is a saddle iff L_min > L_c, i.e. lamN < lam_c = -4A - 2B - 4B L_c.
import numpy as np
import r4lib as R
from r4lib import rge, m
from scipy.optimize import brentq
log = lambda s: print(s, flush=True)
n5 = R.DIRS['D5']
e = rge.dirvec(HR=rge.delta_from(np.outer(R.ec(3), R.ec(0))+np.outer(R.ec(0), R.ec(3)), R.S_x))   # colour triplet, T3R = 0
log("e . n5 = %.1e" % (e @ n5))
def sphere_curv(P, r, lmu2=0.0, h=1e-4):
    x = r*n5
    gp = P.val_grad(x+h*r*e, lmu2)[1]; gm = P.val_grad(x-h*r*e, lmu2)[1]; g0 = P.val_grad(x, lmu2)[1]
    He = (gp-gm)/(2*h*r)
    res = np.linalg.norm(He-(e @ He)*e)/abs(e @ He)       # eigenvector test
    return (e @ He-(x @ g0)/r**2)/r**2, res
for Lb, pat, fm in [(1e16, 'D', 0.3), (1e16, 'D', 0.5681), (2.435e18, 'D', 0.3), (1e16, 'S', 1e-5), (1e16, 'D', 1.0)]:
    fl = R.Flow(Lb, 0.014, rge.pattern(pat, fm), t_lo=-0.5, up=0.5)
    u = fl.u(fl.tb); c0 = fl.c(fl.tb)
    PG = R.Point(c0, u, parts=(0, 1, 1))
    q1, res1 = sphere_curv(PG, 1.0); q2, res2 = sphere_curv(PG, np.exp(0.5))
    # subtract the tree part (isotropic: sphere curvature of lamN r^4/4 is zero) -> q is the G part already
    alpha = q1; beta = q2-q1; Lc = alpha/abs(beta)
    def AB(lam):
        P = R.Point(lam*rge.cN, u); tot, det = P.val(n5, 0.0, detail=True)
        return det['lS']+det['lV']+det['lF'], det['B']
    def Lmin(lam):
        A, B = AB(lam); return -0.5-(lam/4+A)/B
    lam_rad = brentq(Lmin, 0.004, 0.05, xtol=1e-9)                 # radial minimum exactly at Lambda_b
    lam_c = brentq(lambda l: Lmin(l)-Lc, 0.004, 0.05, xtol=1e-9)    # saddle onset
    A, B = AB(lam_c)
    log("(%.3e, %s %g): g4=%.4f g2=%.4f f3=%.4f | A=%.5e B=%.5e A/B=%.4f | 4B=%.5f  -4A-2B=%.5f  lamN(radial min at Lb)=%.5f" % (
        Lb, pat, fm, u[0], u[1], u[4], A, B, A/B, 4*B, -4*A-2*B, lam_rad))
    log("        unstable multiplet (colour triplet, T3R=0): alpha=%.4e beta=%.4e (eigvec residuals %.0e, %.0e)  L_c=%.4f  phi_c/Lb=%.4f  => saddle for lamN < lam_c = %.5f   (lam_c/4B = %.3f)" % (
        alpha, beta, res1, res2, Lc, np.exp(Lc/2), lam_c, lam_c/(4*B)))
    # direct check with the full fixed-order Hessian just above and just below lam_c
    for lam in (lam_c*1.03, lam_c*0.97):
        flx = R.Flow(Lb, lam, rge.pattern(pat, fm), t_lo=-0.5, up=0.5)
        V = R.VRG(flx, 1.0, fixed_t=flx.tb)
        mins, _, _ = V.radial_min(n5, 0.5, 2.5, ng=50)
        r0, v0 = mins[0]; H, _ = V.hessian(r0*n5); sm = R.summarize(np.linalg.eigvalsh(H), r0*r0)
        log("        check lamN=%.5f: D5 radial minimum at phi/Lb=%.4f ; Hessian %d negative, %d zero, min nonzero %.3e" % (lam, r0, sm['n_neg'], sm['n_zero'], sm['neg'][0] if sm['n_neg'] else sm['min_pos']))
log("DONE")
