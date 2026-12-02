# Validation of the engine for one content (SX_CONTENT).
import numpy as np, time, sys
import mx as m, rx
from generic_copy import beta_V_pieces
rng = np.random.default_rng(42)
C = m.CONTENT
print("CONTENT", C, "NX", m.NX, "NB", rx.NB)
print("gauge b:", rx.BG, " (B2: 14/3, -11/3, -11/3; each complex sextet adds -1/3 to b4)")
b = rx.beta_c(0.3*rx.cN, 0, 0, 0, np.zeros(3), np.zeros(3), 0.0)
print("O(N) check: beta(lamN)/lamN^2 = %.6f, expect 2(N+8) = %d ; off-norm part %.1e" % ((b @ rx.cN)/(rx.cN @ rx.cN)/0.09, 2*(m.NX+8), np.linalg.norm(b-(b @ rx.cN)/(rx.cN @ rx.cN)*rx.cN)))
for trial in range(2):
    c = rng.normal(size=rx.NB)*0.3
    g4, gL, gR = rng.uniform(0.3, 0.9, 3); fT = rng.uniform(0.1, 0.9, 3); y = rng.uniform(0.2, 0.9)
    fS = rng.uniform(0.1, 0.9, 3) if C == 'S2' else np.zeros(3)
    x = rng.normal(size=m.NX)
    bc = rx.beta_c(c, g4, gL, gR, fT, fS, y)
    lhs = (rx.ivals(x) @ bc)[0]
    gs = [g4]*15+[gL]*3+[gR]*3
    F = rx.FastV(rx.basis, c)
    p = beta_V_pieces(x, lambda x: rx.hessian(c, x), lambda x: F(x)[1][0], m.THETAS, gs, m.Ys_of(fT, fS, y))
    print("fresh point %d: projected beta_V = %.10f, direct functional = %.10f (S %.3f V %.3f F %.3f anom %.3f)" % (
        trial, lhs, p['total'], p['scalar'], p['vector'], p['fermion'], p['anom']))
AP = rx.ED['AP']; ACP = rx.ED['ACP']
print("norm-only vector P-even: %.1e" % np.linalg.norm(AP @ rx.cN-rx.cN))
modes = ['B2'] if C == 'B2' else (['S1'] if C == 'S1' else ['S2R', 'S2R0'])
import gx
for mode in modes:
    r = gx.make_run(1e17, 0.3, rx.pattern('D', 0.5681), mode, tmin=0.0)
    cs = np.array([r.c(t) for t in np.linspace(r.tb, r.tend, 60)])
    print("[%s] flow from norm-only: max |c.AP - c| = %.1e, max |c.ACP - c| = %.1e, rank of span c(t) = %d" % (
        mode, np.max(np.abs(cs @ AP.T-cs)), np.max(np.abs(cs @ ACP.T-cs)), np.linalg.matrix_rank(cs, tol=1e-10)))
    vecs = [rx.cN]
    for it in range(80):
        co = rng.normal(size=len(vecs)); c = sum(a*v for a, v in zip(co, vecs))
        fT = rng.uniform(0.1, 0.9, 3); g4, g2 = rng.uniform(0.3, 0.9, 2)
        fS = fT if mode == 'S2R' else np.zeros(3)
        v = rx.beta_c(c/np.linalg.norm(c), g4, g2, g2, fT, fS, rng.uniform(0.2, 0.9)); vecs.append(v/np.linalg.norm(v))
    print("[%s] dimension of coupling space generated from norm-only (g_L=g_R): %d of %d" % (mode, np.linalg.matrix_rank(np.array(vecs), tol=1e-9), rx.NB))
    for Lb in [1e16, 2.435e18]:
        r = gx.make_run(Lb, 0.1, rx.pattern('D', 0.5681), mode, tmin=0.0)
        print("[%s] Lb=%.3e: u(Lb) =" % (mode, Lb), np.round(r.u(r.tb), 5))
w = rx.vec_masses(rx.XD5, 1.0, 1.0)
print("D5 vector mass^2 (unit norm, g=1):", np.round(w[w > 1e-12], 6), " expect 6 x 0.5, 2 x 0.5, 1 x 2.5")
for nm, x in rx.LIB.items():
    print("  lib %-40s unbroken dim %2d  V(start norm-only)=%.4f  %s" % (nm, rx.unbroken_dim(x), (rx.ivals(x) @ rx.cN)[0], 'D5' if rx.is_D5(x) else ''))
