# Referee A: global checks of candidate vacuum points of the inert-decuplet CW potential.
#  (a) fixed norm: minimise V over ALL H in Sym^2(C^8) with tr G = 1 (analytic gradient, multi-start, L-BFGS)
#  (b) the most negative portal eigenvalue at fixed norm (is D5 the first place where S turns tachyonic?)
#  (c) variable norm: along the ray of every fixed-norm minimiser found, min_u V(u rho) vs V(D5, u = 1)
#  (d) along D5: V(u) on [0, u_max), u_max = mS2/|E_min| (S condenses beyond), and V(1) < 0
#  (e) tree-level boundedness in the (H on D5, S along the DM state) plane: lambda_S > E_X^2 / (4 (b + gamma))
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from scipy.optimize import minimize
from refA_cw import *

B8, L8 = sym_basis(8)
B8 = [b.astype(complex) for b in B8]
B8_st = np.array(B8)                       # (36, 8, 8)
CPREF = 2.0 / (64 * np.pi ** 2)
XA_st = np.array(XA); XB_st = np.array(XB); XAB_st = np.array([XAB[a][i] for a in range(15) for i in range(3)])

def H_of(p):
    c = p[:36] + 1j * p[36:]
    return np.tensordot(c, B8_st, 1)

class Pot:
    def __init__(self, lam, floor, Lw, gamma, b=B_SPEC):
        self.lam = lam; self.Lam2 = Lw ** 2; self.gamma = gamma; self.b = b
        E, self.mS2 = setup(lam, floor)
        self.E = E
        c2, curv, _ = radial(lam, floor, self.Lam2, gamma, b)
        self.c2 = c2; self.curv = curv
        self.VS0 = CPREF * 30 * fcw(self.mS2, self.Lam2)

    def M(self, G):
        return M_of(G, self.lam)

    def V_and_grad(self, H, with_c2=True):
        G = H @ H.conj().T
        tg = np.trace(G).real
        M = self.M(G)
        mu, U = np.linalg.eigh(M)
        m2 = self.mS2 + mu
        if np.min(m2) <= 0:
            return np.inf, None, np.min(m2)
        VS = CPREF * np.sum(fcw(m2, self.Lam2)) - self.VS0
        fp = 2 * m2 * np.log(m2 / self.Lam2) - 2 * m2
        Fp = (U * fp) @ U.conj().T
        l0, lA, lB, lAB = self.lam
        Y = CPREF * (l0 * np.trace(Fp).real * np.eye(8)
                     + lA * np.tensordot(np.einsum("kij,ji->k", RA_st, Fp).real, XA_st, 1)
                     + lB * np.tensordot(np.einsum("kij,ji->k", RB_st, Fp).real, XB_st, 1)
                     + lAB * np.tensordot(np.einsum("kij,ji->k", RAB_st, Fp).real, XAB_st, 1))
        q = np.trace(G @ G).real
        V = self.b * q + self.gamma * tg ** 2 + VS
        Y = Y + 2 * self.b * G + 2 * self.gamma * tg * np.eye(8)
        if with_c2:
            V += -2 * self.c2 * tg
            Y = Y - 2 * self.c2 * np.eye(8)
        HY = H.conj().T @ Y
        t = np.einsum("ij,kji->k", HY, B8_st)     # tr(H^dag Y e_k)
        grad = np.concatenate([2 * t.real, -2 * t.imag])
        return V, grad, np.min(m2)

    def fixed_norm_obj(self, p):
        n = np.linalg.norm(p)
        H = H_of(p / n)
        V, g, _ = self.V_and_grad(H, with_c2=False)
        if not np.isfinite(V):
            return 1e3, np.zeros_like(p)
        u = p / n
        gt = (g - (g @ u) * u) / n
        return V, gt

    def V_fixed(self, H):
        H = H / np.sqrt(np.trace(H @ H.conj().T).real)
        return self.V_and_grad(H, with_c2=False)[0]

def p_of_H(H):
    c = np.array([np.sum(b.conj() * H) for b in B8])
    return np.concatenate([c.real, c.imag])

def check_gradient(P, rng):
    p = rng.normal(size=72); p /= np.linalg.norm(p)
    p = 0.2 * p + p_of_H(cfg_D5());
    V0, g = P.fixed_norm_obj(p)
    num = np.zeros(72); h = 1e-6
    for k in range(72):
        dp = np.zeros(72); dp[k] = h
        num[k] = (P.fixed_norm_obj(p + dp)[0] - P.fixed_norm_obj(p - dp)[0]) / (2 * h)
    return np.max(np.abs(num - g)) / max(1e-12, np.max(np.abs(g)))

def global_fixed_norm(P, rng, nstart=60, verbose=False):
    VD5 = P.V_fixed(cfg_D5())
    starts = []
    for _ in range(nstart // 2):
        starts.append(rng.normal(size=72))
    for _ in range(nstart // 2):   # near D5
        starts.append(p_of_H(cfg_D5()) + 0.15 * rng.normal(size=72))
    for f in (cfg_E, cfg_S8, cfg_Sinv, cfg_rank2colour):
        starts.append(p_of_H(f()) + 0.02 * rng.normal(size=72))
    best = (np.inf, None)
    for p0 in starts:
        res = minimize(P.fixed_norm_obj, p0, jac=True, method="L-BFGS-B", options={"maxiter": 3000, "gtol": 1e-10})
        if res.fun < best[0]:
            best = (res.fun, res.x / np.linalg.norm(res.x))
    return VD5, best

def min_eig_fixed_norm(P, rng, nstart=40):
    """most negative portal eigenvalue over unit-trace G (attained at rank-one G = z z^dag)"""
    def obj(x):
        z = x[:8] + 1j * x[8:]; z = z / np.linalg.norm(z)
        G = np.outer(z, z.conj())
        return np.linalg.eigvalsh(P.M(G))[0]
    best = np.inf
    for _ in range(nstart):
        res = minimize(obj, rng.normal(size=16), method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-9, "fatol": 1e-12})
        best = min(best, res.fun)
    return best, P.E.min()

def ray_min(P, Hshape, nu=400):
    """min over u of V(u rho) for the unit-trace shape Hshape, within the non-tachyonic domain"""
    G1 = Hshape @ Hshape.conj().T
    mu1 = np.linalg.eigvalsh(P.M(G1))
    umax = P.mS2 / abs(mu1.min()) if mu1.min() < 0 else 50.0
    us = np.linspace(1e-3, min(umax * 0.999999, 50.0), nu)
    vals = [P.V_and_grad(np.sqrt(u) * Hshape)[0] for u in us]
    k = int(np.nanargmin(vals))
    return us[k], vals[k], umax

def report_point(label, lam, floor, Lw, gamma, rng, nstart=60):
    P = Pot(lam, floor, Lw, gamma)
    print("--- %s: lam=%s floor=%.3f L/w=%.1f gamma=%.4f (=%.2fb); mS2=%.3f c2=%.4f d2V/du2=%.4f" % (
        label, np.round(lam, 3), floor, Lw, gamma, gamma / B_SPEC, P.mS2, P.c2, P.curv))
    mg = fixed_norm_margins(lam, floor, Lw ** 2, gamma)
    print("    note-style margins vs 4 rivals:", {k: round(v, 5) for k, v in mg.items()})
    VD5, (Vbest, pbest) = global_fixed_norm(P, rng, nstart)
    Hb = H_of(pbest)
    Gb = Hb @ Hb.conj().T
    n = hs_norms(Gb)
    sv = np.linalg.svd(Hb, compute_uv=False)
    print("    (a) fixed-norm global search: V(D5)=%.6f, min found=%.6f, difference=%+.6f; minimiser Takagi values %s; channel norms (15,1),(1,3),(15,3) = %.4f %.4f %.4f" % (
        VD5, Vbest, Vbest - VD5, np.round(sv[:4], 4), n[1], n[2], n[3]))
    mmin, mD5 = min_eig_fixed_norm(P, rng)
    print("    (b) most negative portal eigenvalue at fixed norm: %.5f (at D5: %.5f)" % (mmin, mD5))
    uD, vD, umaxD = ray_min(P, cfg_D5())
    V1 = P.V_and_grad(cfg_D5())[0]
    print("    (d) along D5: V(u=1)=%.6f; min on [0,u_max) at u=%.4f with V=%.6f; u_max=%.5f (S condenses beyond)" % (V1, uD, vD, umaxD))
    worst = (np.inf, None)
    for name, f in list(CONFIGS.items())[1:] + [("fixed-norm minimiser", lambda: Hb)]:
        u, v, um = ray_min(P, f())
        if v < worst[0]:
            worst = (v, name, u, um)
        print("    (c) ray %-22s: min V=%.6f at u=%.3f (u_max=%.3f); vs V(D5,1)=%.6f -> %s" % (
            name, v, u, um, V1, "D5 deeper" if v > V1 else "RIVAL DEEPER"))
    EX = P.E.min()
    print("    (e) S-direction: E_X=%.3f; tree boundedness needs lambda_S > E_X^2/(4(b+gamma)) = %.2f" % (EX, EX ** 2 / (4 * (B_SPEC + gamma))))
    return P

if __name__ == "__main__":
    rng = np.random.default_rng(3)
    P = Pot((0.0, -2.35, -1.175, -4.7), 0.05, 10.0, B_SPEC)
    print("gradient check (rel. error):", check_gradient(P, rng))
    # the note's windows (gamma = b), pattern (1, 0.5, 2), Lambda/w = 10, floor 0.05
    for s in (2.35, 2.55, 2.75):
        report_point("note window gamma=b, pattern (1,0.5,2), s=%.2f" % s, (0.0, -s, -0.5 * s, -2 * s), 0.05, 10.0, B_SPEC, rng)
    report_point("note window gamma=2b, uniform, s=2.9", (0.0, -2.9, -2.9, -2.9), 0.05, 10.0, 2 * B_SPEC, rng)
    report_point("note window gamma=b, pattern (1,0.7,0), s=3.1", (0.0, -3.1, -2.17, 0.0), 0.05, 10.0, B_SPEC, rng)
