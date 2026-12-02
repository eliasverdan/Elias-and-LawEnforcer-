# rc2_curved.py  (referee OC, 20 Nov 2026).  Run: py -3.11 rc2_curved.py > rc2_output.txt
# Curved jets, full nonlinear statements, with the referee's own code (rc_common.py).  Polynomial fields: first
# derivatives analytic, second derivatives by complex step; fibre Christoffels by Koszul with complex-step derivatives.
#
# PREDICTIONS (written before the first run):
#  C1 closed-form fibre Christoffel = Koszul at random Lorentzian g, every (s, lam) with 1 + 4 lam != 0: rel. err < 1e-12.
#  C2 closed formula of the pull-back = definition for EVERY c != 1 tried (2, 0.5, 1.5, 3, -1), not only c = 2;
#     nabla-bar g = c (w (.) nabla-bar w) and tr(g^-1 nabla-bar g) = 0 to rounding.
#  C3 (nabla + Omega) u = g^{ed}[(1 - c/2) w_mu A_d + (c-2)^2/(4(1-c)) K_mu d + c(2-c)/(4(1-c)) K_d mu]  (my hand formula;
#     A = acceleration, K = B - w (x) A), so it vanishes only at c = 2.
#  C4 D R_pol = 0 at c = 2 for all (s, lam) tried (lam < -1/4); O(1) at c = 0, 0.5, 1.5, 3, -1.
#  C5 c = 2, nonlinear curvature on three curved jets: [F, R_pol] = 0, F skew for G0, F inside
#     span{rho(rot), T, Jm} (9) with closure 9; at s = 0 F inside the rotation image (3).  D is G0-metric.
import itertools
import numpy as np
from rc_common import *

np.set_printoptions(precision=4, suppress=True, linewidth=150)
rng = np.random.default_rng(91120)
x0 = np.array([0.05, -0.03, 0.04, 0.02])
SL = [(0.0, -0.5), (0.5, -0.5), (1.0, -1.3), (0.3, -0.7)]

print("=== C1: fibre Christoffel, closed form vs Koszul (complex-step derivatives) ===")
for (s, lam) in SL + [(0.5, -0.2), (0.7, 0.4)]:
    M = rng.normal(size=(4, 4)) * 0.2
    g = ETA + 0.5 * (M + M.T)
    Gam = fibre_gamma_koszul(g, lam, s)
    err = 0.0
    for _ in range(4):
        h, k = [0.5 * (q + q.T) for q in rng.normal(size=(2, 4, 4))]
        err = max(err, rel(fibre_apply(Gam, h, k), fibre_gamma_closed(g, h, k, lam, s)))
    print(f"  s={s}, lam={lam}: det g = {np.linalg.det(g):+.3f}; max rel. err = {err:.1e}")

print("\n=== C2-C4: curved jets ===")
jets = [random_fields(rng, 0.25), random_fields(rng, 0.3, U0=(1.2, -0.3, 0.4, 0.1))]
for J, F in enumerate(jets):
    g, dg, u, du, w, dw = F.all(x0)
    print(f" jet {J}: eig g = {np.round(np.linalg.eigvalsh(g), 3)}; g(u,u) = {u @ g @ u:.14f}; |du| = {np.abs(du).max():.3f}")
    gi = np.linalg.inv(g)
    G = lc(g, dg)
    B = np.array([dw[m] - G[m].T @ w for m in range(4)])                 # B[mu, d] = nabla_mu w_d
    A = u @ B                                                            # A_d = u^mu B_mu d
    K = B - np.outer(w, A)
    print(f"   B u = 0: {np.abs(B @ u).max():.1e};  K is spatial: {max(np.abs(u @ K).max(), np.abs(K @ u).max()):.1e}")
    Rf = lambda y: Rpol(F.g(y), *F.u_du(y)[:1], F.g(y) @ F.u_du(y)[0])
    R0 = Rf(x0.astype(complex)).real
    dR = d_complex(Rf, x0)
    GMf = lambda y: Gram(F.g(y), -0.5, 0.0)
    dGM = d_complex(GMf, x0)
    for c in [2.0, 0.5, 1.5, 3.0, -1.0]:
        # C3
        gc = g - c * np.outer(w, w)
        dgc = np.array([dg[m] - c * (np.outer(dw[m], w) + np.outer(w, dw[m])) for m in range(4)])
        Gb = lc(gc, dgc)
        defect, pred = [], []
        for m in range(4):
            S = Gb[m] - G[m]
            Om = 0.5 * (S - gi @ S.T @ g)
            defect.append(du[m] + G[m] @ u + Om @ u)
            pred.append(gi @ ((1 - c / 2) * w[m] * A + (c - 2) ** 2 / (4 * (1 - c)) * K[m] + c * (2 - c) / (4 * (1 - c)) * K[:, m]))
        defect, pred = np.array(defect), np.array(pred)
        line = f"   c={c:+.1f}: |(nabla+Omega)u| = {np.abs(defect).max():.2e}, vs hand formula {rel(defect, pred) if np.abs(defect).max() > 1e-12 else np.abs(pred).max():.1e};"
        # C2 and C4
        worst_cl, worst_pp, worst_shift, worst_tr, worst_met = 0, 0, 0, 0, 0
        for (s, lam) in SL:
            Nd, nbg = N_definition(F, x0, lam, s, c)
            Nc = N_closed(F, x0.astype(complex), lam, s, c).real
            worst_cl = max(worst_cl, rel(Nd, Nc))
            for m in range(4):
                nbw = dw[m] - Gb[m].T @ w
                worst_shift = max(worst_shift, np.abs(nbg[m] - c * (np.outer(w, nbw) + np.outer(nbw, w))).max())
                worst_tr = max(worst_tr, abs(np.trace(gi @ nbg[m])))
            worst_pp = max(worst_pp, max(np.abs(dR[m] + Nd[m] @ R0 - R0 @ Nd[m]).max() for m in range(4)))
            if lam == -0.5:
                GM = GMf(x0.astype(complex)).real
                worst_met = max(worst_met, max(np.abs(dGM[m] - Nd[m].T @ GM - GM @ Nd[m]).max() for m in range(4)))
        print(line + f" |N_def - N_closed|/|N| = {worst_cl:.1e}; |nbg - c w(.)nbw| = {worst_shift:.1e};"
              f" |tr g^-1 nbg| = {worst_tr:.1e}; |D R_pol| = {worst_pp:.2e} (|dR_pol| {np.abs(dR).max():.2f});"
              f" D G0 = {worst_met:.1e}")

print("\n=== C5: nonlinear curvature at c = 2 on curved jets ===")
allvals = {0.5: [], 0.0: []}
for J in range(3):
    F = random_fields(rng, 0.3)
    g, dg, u, du, w, dw = F.all(x0)
    for (s, lam) in [(0.5, -0.5), (0.0, -0.5)]:
        Nfun = lambda y, s=s, lam=lam: N_closed(F, y, lam, s, 2.0)
        Fc = curvature(Nfun, x0)
        R0 = Rpol(g, u, w)
        GM = Gram(g, lam, 0.0)
        rot, T, Jm, B = generators(g, u, lam)
        Bi = np.linalg.inv(B)
        comm = max(np.abs(Fm @ R0 - R0 @ Fm).max() / np.abs(Fm).max() for Fm in Fc.values())
        skew = max(np.abs(GM @ Fm + Fm.T @ GM).max() / np.abs(Fm).max() for Fm in Fc.values())
        r9 = max(resid(Fm, rot + T + Jm)[0] for Fm in Fc.values())
        r3 = max(resid(Fm, rot)[0] for Fm in Fc.values())
        r6 = max(resid(Fm, rot + T)[0] for Fm in Fc.values())
        allvals[s] += [Bi @ Fm @ B for Fm in Fc.values()]
        print(f"  jet {J}, s={s}: |[F,R]|/|F| = {comm:.1e}; |G0 F + F^T G0|/|F| = {skew:.1e}; outside the 9 = {r9:.1e};"
              f" outside rho(rot)+T (6) = {r6:.1e}; outside rho(rot) (3) = {r3:.1e}; max|F| = {max(np.abs(Fm).max() for Fm in Fc.values()):.3f}")
for s in (0.5, 0.0):
    cl = lie_closure(allvals[s])
    print(f"  s={s}: span of curved values {len(span(allvals[s]))}; Lie closure {len(cl)}; V_+ rank "
          f"{len(span([q[:6, :6] for q in cl]))}, V_- rank {len(span([q[6:, 6:] for q in cl])) if len(cl) else 0},"
          f" mixed {max(np.abs(q[:6, 6:]).max() for q in cl):.1e}")
