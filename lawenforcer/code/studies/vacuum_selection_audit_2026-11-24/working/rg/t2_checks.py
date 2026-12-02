import numpy as np, time
import model as m, rge
from generic import beta_V_pieces
rng = np.random.default_rng(42)
print("gauge b computed from generators:", rge.BG, " (expect 14/3=4.6667, -11/3=-3.6667)")
print("Yukawa beta coefficients: cf =", rge.YB['cf'], " cy =", rge.YB['cy'])
# 1. O(128) check
b = rge.beta_c(0.3*rge.cN, 0, 0, 0, np.zeros(3), 0.0)
print("O(128) check: beta(lamN) / lamN^2 =", (b @ rge.cN)/(rge.cN @ rge.cN)/0.09, " expect 272 ; off-norm part:", np.linalg.norm(b-(b @ rge.cN)/(rge.cN @ rge.cN)*rge.cN))
# 2. fresh-point check of the projected beta against the direct functional evaluation
for trial in range(3):
    c = rng.normal(size=rge.NB)*0.3
    g4, gL, gR = rng.uniform(0.3, 0.9, 3); f = rng.uniform(0.1, 0.9, 3); y = rng.uniform(0.2, 0.9)
    x = rng.normal(size=m.NX)
    bc = rge.beta_c(c, g4, gL, gR, f, y)
    lhs = (rge.ivals(x) @ bc)[0]
    gs = [g4]*15+[gL]*3+[gR]*3
    p = beta_V_pieces(x, lambda x: rge.hessian(c, x), lambda x: rge.V_and_grad(c, x)[1][0], m.THETAS, gs, m.Ys_of(f, y))
    print("fresh point %d: projected beta_V = %.10f, direct functional = %.10f  (pieces S %.4f V %.4f F %.4f anom %.4f)" % (
        trial, lhs, p['total'], p['scalar'], p['vector'], p['fermion'], p['anom']))
# 3. symmetry of the flow from norm-only
S = np.load('sym_actions.npz'); AP = S['AP']; ACP = S['ACP']
# coefficient vectors transform with the transpose-inverse; P-even potentials: c^T I(Px) = c^T AP I(x) -> c AP = c
def pq(I):
    q = {'R': -2, 'Rc': 2, 'L': 2, 'Lc': -2, 'F': 2, 'Fc': -2}
    return sum(q[l] for l in I.letters)
pqmask = np.array([pq(I) != 0 for I in rge.basis])
print("norm-only vector P-even:", np.linalg.norm(rge.cN @ AP-rge.cN), " PQ-charged components:", np.linalg.norm(rge.cN[pqmask]))
r = rge.Run(1e17, 0.1, rge.pattern('D', 0.3), tmin=0.0)
cs = np.array([r.c(t) for t in np.linspace(r.tb, r.tend, 60)])
print("flow from norm-only (Lb=1e17, lamN=0.1, D 0.3): max |c.AP - c| =", np.max(np.abs(cs @ AP-cs)), " max |c.ACP - c| =", np.max(np.abs(cs @ ACP-cs)),
      " max PQ-charged |c_k| =", np.max(np.abs(cs[:, pqmask])))
print("dimension of span of c(t) along this flow:", np.linalg.matrix_rank(cs, tol=1e-10), " singular values:", np.round(np.linalg.svd(cs, compute_uv=False)[:16], 12))
# dimension of the smallest closed subspace reached: collect beta vectors at random couplings within the generated span
vecs = [rge.cN]
for it in range(60):
    co = rng.normal(size=len(vecs)); c = sum(a*v for a, v in zip(co, vecs))
    f = rng.uniform(0.1, 0.9, 3); g4, g2 = rng.uniform(0.3, 0.9, 2)
    v = rge.beta_c(c/np.linalg.norm(c), g4, g2, g2, f, rng.uniform(0.2, 0.9)); vecs.append(v/np.linalg.norm(v))
print("dimension of the space generated from norm-only by repeated beta (g_L=g_R):", np.linalg.matrix_rank(np.array(vecs), tol=1e-9))
# couplings at Lambda_b
for Lb in [1e16, 1e17, 2.435e18]:
    r = rge.Run(Lb, 0.1, rge.pattern('D', 0.5681), tmin=0.0)
    print("Lb=%.3e: u(Lb) = (g4,g2,f1,f2,f3,y) =" % Lb, np.round(r.u(r.tb), 5))
# timing
x = rng.normal(size=m.NX); c = r.c(r.tb-1)
t0 = time.time()
for _ in range(50): rge.V_and_grad(c, x)
print("V_and_grad single point: %.2f ms; active invariants: %d" % ((time.time()-t0)/50*1e3, np.sum(c != 0)))
print("nonzero |c_k|>1e-12:", np.sum(np.abs(c) > 1e-12))
# D5 vector spectrum
w = rge.vec_masses(rge.XD5, 1.0, 1.0)
print("D5 vector mass^2 (unit field norm, g4=g2=1):", np.round(w[w > 1e-12], 6), " expect 6 x 0.5, 2 x 0.5, 1 x 2.5")
w = rge.vec_masses(rge.XD5, 2.0, 1.0); print(" with g4=2,g2=1:", np.round(w[w > 1e-12], 6), " expect 6 x 2, 2 x 0.5, (12+2)/2=7")
