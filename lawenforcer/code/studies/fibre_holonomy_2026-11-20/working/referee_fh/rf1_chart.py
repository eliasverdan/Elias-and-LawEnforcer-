# rf1_chart.py  (referee FH, item 1)
# EXPECTATION, written before the first run:
#  E1  chart Riemann at a random Lorentzian g equals the closed formula
#        R(h1,h2)h3 = -1/4 g[[A1,A2],A3] + kappa (G(h2^,h3^)h1^ - G(h1^,h3^)h2^), kappa = -s^2/(1+4 lam)
#      to FD accuracy (~1e-8 relative) for several (s, lam), both signs of 1+4 lam.  If the kappa-term needed the
#      densitised G or untraced h, the residual would be O(1).
#  E2  Ricci = (8 kappa - 1) G_lam on V_0, 0 on g; scalar (w.r.t. the densitised metric) 9(8kappa-1)/|det g|^s.
#  E3  homothety: nabla xi = 2s Id for xi = g;  R(.,.)g = 0;  (nabla_X R)(Y,Z) g = -2s R(Y,Z)X.
#  E4  Weyl tensor (1,3) nonzero and independent of s at fixed lam (conformal class of R x N).
#  E5  cone identity |det g|^s G_lam(h,h) = eps dr(h)^2 + r^2 g_N(h^,h^) (hand proof in the referee report;
#      numerical spot check here).
import numpy as np
from rfcommon import *

rng = np.random.default_rng(20261120)
print("rf1_chart: chart curvature vs closed formula")
g = random_lorentzian(rng)
x = vec(g)
print("random g eigenvalue signs:", np.sign(np.linalg.eigvalsh(g)), " det", np.linalg.det(g))
gi = np.linalg.inv(g)

for (s, lam) in [(0.0, -0.5), (0.5, -0.5), (8 ** -0.5, -0.5), (1.0, -0.5), (0.7, -1.3), (0.6, 0.3)]:
    R = riemann(x, s, lam)
    Rf = np.zeros_like(R)
    for c in range(10):
        for d in range(10):
            for b in range(10):
                Rf[:, b, c, d] = vec(formula_R(g, E[c], E[d], E[b], s, lam))
    res = np.abs(R - Rf).max() / max(np.abs(R).max(), 1e-30)
    kap = -s * s / (1 + 4 * lam)
    # variant formulas that should FAIL (controls)
    Rf2 = np.zeros_like(R)
    for c in range(10):
        for d in range(10):
            for b in range(10):
                h1, h2, h3 = E[c], E[d], E[b]
                first = formula_R(g, h1, h2, h3, 0.0, lam)
                Rf2[:, b, c, d] = vec(first + kap * (Gform(g, h2, h3, lam) * h1 - Gform(g, h1, h3, lam) * h2))
    res2 = np.abs(R - Rf2).max() / np.abs(R).max()
    # Ricci
    Ric = np.einsum('abad->bd', R)
    M, _ = metric_and_d(x, s, lam)
    G0 = np.array([[Gform(g, E[a], E[b], lam) for b in range(10)] for a in range(10)])
    xg = vec(g)
    # projector onto V_0 (G-orthogonal complement of g)
    P0 = np.eye(10) - np.outer(xg, G0 @ xg) / (xg @ G0 @ xg)
    Ricpred = (8 * kap - 1) * P0.T @ G0 @ P0
    resric = np.abs(Ric - Ricpred).max()
    scal = np.einsum('ab,ab->', np.linalg.inv(M), Ric)
    D = abs(np.linalg.det(g)) ** s
    # homothety
    Gm = gamma(x, s, lam)
    nab_xi = np.eye(10) + np.einsum('abc,c->ab', Gm, xg)
    res_h = np.abs(nab_xi - 2 * s * np.eye(10)).max()
    null = np.abs(np.einsum('abcd,b->acd', R, xg)).max()
    print(f"s={s:.4f} lam={lam:+.2f} kappa={kap:+.4f}: |R-formula|/|R| = {res:.1e}; control (untraced kappa-term) "
          f"{res2:.1e}; |Ric-(8k-1)G0|={resric:.1e}; scal*D={scal * D:+.6f} vs {9 * (8 * kap - 1):+.6f}; "
          f"|nabla xi-2s|={res_h:.1e}; |R(.,.)g|={null:.1e}")

print()
print("E3 derivative identity and E4 Weyl at lam=-1/2")
W_ref = None
for s in [0.0, 0.5, 1.0]:
    lam = -0.5
    R = riemann(x, s, lam)
    DR = nabla_riemann(x, s, lam)
    xg = vec(g)
    lhs = np.einsum('eabcd,b->eacd', DR, xg)          # (nabla_e R)(c,d) g
    rhs = -2 * s * np.einsum('aecd->eacd', R)           # -2s R(c,d) e_e
    print(f"  s={s}: |(nabla_X R)(Y,Z)g + 2s R(Y,Z)X| = {np.abs(lhs - rhs).max():.1e}   (|nabla R| max {np.abs(DR).max():.3f})")
    # Weyl (1,3) in dimension n=10
    M, _ = metric_and_d(x, s, lam)
    Mi = np.linalg.inv(M)
    n = 10
    Rl = np.einsum('ae,ebcd->abcd', M, R)               # R_abcd
    Ric = np.einsum('abad->bd', R)
    sc = np.einsum('ab,ab->', Mi, Ric)
    Wl = (Rl - (np.einsum('ac,bd->abcd', M, Ric) - np.einsum('ad,bc->abcd', M, Ric)
                - np.einsum('bc,ad->abcd', M, Ric) + np.einsum('bd,ac->abcd', M, Ric)) / (n - 2)
          + sc * (np.einsum('ac,bd->abcd', M, M) - np.einsum('ad,bc->abcd', M, M)) / ((n - 1) * (n - 2)))
    W = np.einsum('ae,ebcd->abcd', Mi, Wl)
    if W_ref is None:
        W_ref = W
    print(f"       max|Weyl(1,3)| = {np.abs(W).max():.4f};  |Weyl - Weyl(s=0)| = {np.abs(W - W_ref).max():.1e};"
          f"  trace check |W^a_bad| = {np.abs(np.einsum('abad->bd', W)).max():.1e}")

print()
print("E5 cone identity spot check (lam=-0.5, s=0.5 and lam=0.3, s=0.6)")
for (s, lam) in [(0.5, -0.5), (0.6, 0.3)]:
    eps = np.sign(1 + 4 * lam)
    tau = abs(np.linalg.det(g)) ** 0.25
    r = np.sqrt(abs(1 + 4 * lam)) / abs(s) * tau ** (2 * s)
    worst = 0
    for _ in range(5):
        h = rng.standard_normal((4, 4)); h = h + h.T
        A = gi @ h
        dr = r * 2 * s * np.trace(A) / 4
        Ah = A - np.trace(A) / 4 * np.eye(4)
        gN = s * s / abs(1 + 4 * lam) * np.trace(Ah @ Ah)
        lhs = abs(np.linalg.det(g)) ** s * Gform(g, h, h, lam)
        worst = max(worst, abs(lhs - (eps * dr * dr + r * r * gN)))
    print(f"  s={s} lam={lam}: max |lhs - (eps dr^2 + r^2 g_N)| = {worst:.1e}")
