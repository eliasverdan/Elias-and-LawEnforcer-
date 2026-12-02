# B1 + B2 at (Lambda_b = 1e16, lambda_N = 0.01, pattern D 0.3).
# usage: py -3.11 -u r1_b1b2.py <scheme> [lamN]    scheme in {c1, c05, c2, FO, c1_noS, FO_noS}
#   FO  = fixed order, couplings and mu frozen at Lambda_b (no running at all: the norm-only quartic itself)
#   noS = scalar loop switched off (tests whether ln|m^2| of negative/Goldstone scalar modes matters)
import sys, time, pickle, numpy as np
import r4lib as R
from r4lib import rge, m
from scipy.optimize import minimize
scheme = sys.argv[1]; lamN = float(sys.argv[2]) if len(sys.argv) > 2 else 0.01
log = lambda s: print(s, flush=True)
fl = R.Flow(1e16, lamN, rge.pattern('D', 0.3))
parts = (0, 1, 1) if scheme.endswith('noS') else (1, 1, 1)
base = scheme.split('_')[0]
if base == 'FO': V = R.VRG(fl, 1.0, parts, fixed_t=fl.tb)
else: V = R.VRG(fl, {'c1': 1.0, 'c05': 0.5, 'c2': 2.0}[base], parts)
log("=== scheme %s  lamN=%g  (Lb=1e16, D 0.3)   flow window t-tb in [%.2f, %.2f]" % (scheme, lamN, fl.t_bot-fl.tb, fl.t_top-fl.tb))
n5 = R.DIRS['D5']; nC = R.DIRS['R colour-rank1 x identity']
out = {}

def modes_report(w, U, r, nneg):
    for k in range(nneg):
        v = U[:, k]; HR, HL, Ph = m.fields(v)
        fr = (2*np.sum(np.abs(HR)**2), 2*np.sum(np.abs(HL)**2), 2*np.sum(np.abs(Ph)**2))
        tab = np.zeros((3, 3))
        for a in range(4):
            for b in range(4):
                ci = 0 if (a == 3 and b == 3) else (1 if (a == 3 or b == 3) else 2)
                for i in range(2):
                    for j in range(2):
                        si = 0 if (i == 0 and j == 0) else (2 if (i == 1 and j == 1) else 1)
                        tab[ci, si] += 2*abs(HR[a, i, b, j])**2
        log("      mode %d: eig/phi^2=%.4e  frac(R,L,Phi)=(%.3f,%.3f,%.3f)  R weights rows colour(ll,lq,qq) x cols su2(uu,ud,dd): %s" % (
            k, w[k]/r**2, *fr, np.array2string(tab, precision=3, suppress_small=True).replace('\n', ' ')))

def hess_at(x, label):
    t0 = time.time(); r = np.linalg.norm(x)
    v, g = V.grad(x)
    H, asym = V.hessian(x)
    w, U = np.linalg.eigh(H); sm = R.summarize(w, r*r)
    log("   %s: phi/Lb=%.5f V=%.6e |grad|/phi^3=%.2e ; Hessian/phi^2: %d negative, %d zero, smallest positive %.4e, max %.3e (asym %.1e) [%.0fs]" % (
        label, r, v, np.linalg.norm(g)/r**3, sm['n_neg'], sm['n_zero'], sm['min_pos'], sm['max'], asym/r**2, time.time()-t0))
    if sm['n_neg']: log("      negative eigenvalues/phi^2: %s" % np.array2string(sm['neg'], precision=4))
    log("      zero-mode eigenvalues/phi^2 (abs max): %.2e" % (np.max(np.abs(sm['zero'])) if sm['n_zero'] else 0))
    return H, w, U, sm

# ---------------- B1: D5
mins, rs, vv = V.radial_min(n5, 0.3, 3.0, ng=70)
log("   D5 radial profile minima (phi/Lb, V): %s" % mins)
if not mins:
    log("   no radial minimum along D5 in [0.3, 3] Lb"); sys.exit()
rD, VD = min(mins, key=lambda a: a[1]); xD = rD*n5
tD = V.fixed_t if V.fixed_t is not None else V.t_of(rD)
u = fl.u(tD); mv = R.vec_masses(xD, u)
tot, det = V.P(tD).val(xD, 2*(tD-fl.tb), detail=True)
log("   D5 radial minimum: phi/Lb=%.5f V=%.6e ; tree V4 part %.4e, loops S %.3e V %.3e F %.3e ; M_WR=%.4e GeV ; heaviest vector/Lb=%.4f" % (
    rD, VD, det['v4'], det['lS'], det['lV'], det['lF'], u[1]*rD*1e16/np.sqrt(2), np.sqrt(mv[-1])))
wS = V.P(tD).masses(xD)['wS']
log("   tree scalar masses^2/phi^2 at that point (couplings at mu): %d negative, min %.3e, |smallest| %.2e, max %.3e" % (np.sum(wS < -1e-12), wS[0]/rD**2, np.min(np.abs(wS))/rD**2, wS[-1]/rD**2))
H, w, U, sm = hess_at(xD, 'D5 radial minimum')
modes_report(w, U, rD, sm['n_neg'])
# curvature along the straight line towards the colour-rank-one x identity direction (ll x P_dn, real and imaginary part)
for nm, e in [('ll x P_dn (re)', rge.dirvec(HR=rge.delta_from(R.ll, R.P_dn))), ('ll x P_dn (im)', rge.dirvec(HR=1j*rge.delta_from(R.ll, R.P_dn))),
              ('lq x P_up (re)', rge.dirvec(HR=rge.delta_from(np.outer(R.ec(3), R.ec(0))+np.outer(R.ec(0), R.ec(3)), R.P_up))),
              ('lq x P_dn (re)', rge.dirvec(HR=rge.delta_from(np.outer(R.ec(3), R.ec(0))+np.outer(R.ec(0), R.ec(3)), R.P_dn))),
              ('lq x S_x (re)', rge.dirvec(HR=rge.delta_from(np.outer(R.ec(3), R.ec(0))+np.outer(R.ec(0), R.ec(3)), R.S_x))),
              ('qq x P_up (re)', rge.dirvec(HR=rge.delta_from(R.qq, R.P_up))), ('qq x P_dn (re)', rge.dirvec(HR=rge.delta_from(R.qq, R.P_dn))),
              ('Phi identity', R.DIRS['Phi unitary (identity)']), ('L: ll x P_up', rge.dirvec(HL=rge.delta_from(R.ll, R.P_up)))]:
    proj = np.sum((U[:, :sm['n_neg']].T @ e)**2) if sm['n_neg'] else 0.0
    log("      curvature e^T H e/phi^2 along %-16s = %+.4e   (weight of e in the negative subspace %.3f)" % (nm, e @ H @ e/rD**2, proj))
out['D5'] = dict(r=rD, V=VD, w=w, H=H)

# ---------------- B2: colour-rank-one x SU(2)_R identity
mins, rs, vv = V.radial_min(nC, 0.3, 3.0, ng=70)
log("   colour-rank-one x identity radial profile minima: %s" % mins)
if mins:
    rC, VC = min(mins, key=lambda a: a[1]); xC = rC*nC
    tC = V.fixed_t if V.fixed_t is not None else V.t_of(rC)
    mv = R.vec_masses(xC, fl.u(tC)); mv = mv[mv > 1e-10]
    log("   competitor: phi/Lb=%.5f V=%.6e  V/V_D5=%.4f ; %d massive vectors, masses/Lb %s" % (rC, VC, VC/VD, len(mv), np.round(np.sqrt(mv), 3)))
    Hc, wc, Uc, smc = hess_at(xC, 'colour-rank-one x identity')
    modes_report(wc, Uc, rC, smc['n_neg'])
    out['comp'] = dict(r=rC, V=VC, w=wc)

# ---------------- where does D5 roll to?  descent from D5 displaced along its most negative mode
if sm['n_neg']:
    v0 = abs(VD)
    def fg(x):
        r = np.linalg.norm(x)
        if r < 0.3 or r > 3.0: return 1e6, np.zeros(128)
        v, g = V.grad(x); return v/v0, g/v0
    t0 = time.time()
    res = minimize(fg, xD+0.05*rD*U[:, 0], jac=True, method='L-BFGS-B', options=dict(maxiter=400, gtol=1e-10, ftol=1e-15))
    x1 = res.x; r1 = np.linalg.norm(x1); v1, g1 = V.grad(x1)
    HR, HL, Ph = m.fields(x1/r1)
    log("   descent from D5 + 5%% most negative mode: phi/Lb=%.5f V=%.6e V/V_D5=%.4f |grad|/phi^3=%.1e nfev=%d ; frac(R,L,Phi)=(%.3f,%.3f,%.3f) ; sv(R)=%s  [%.0fs]" % (
        r1, v1, v1/VD, np.linalg.norm(g1)/r1**3, res.nfev, 2*np.sum(np.abs(HR)**2), 2*np.sum(np.abs(HL)**2), 2*np.sum(np.abs(Ph)**2),
        np.round(np.linalg.svd(HR.reshape(8, 8), compute_uv=False)[:5], 4), time.time()-t0))
    t1 = V.fixed_t if V.fixed_t is not None else V.t_of(r1)
    mv = R.vec_masses(x1, fl.u(t1)); log("      vectors: %d massless; massive masses/Lb %s" % (np.sum(mv < 1e-10), np.round(np.sqrt(mv[mv > 1e-10]), 3)))
    if scheme in ('c1', 'FO'):
        H1, w1, U1, sm1 = hess_at(x1, 'end point of the descent')
        out['roll'] = dict(r=r1, V=v1, w=w1, x=x1)
pickle.dump(out, open('r1_%s_%g.pkl' % (scheme, lamN), 'wb'))
log("DONE")
