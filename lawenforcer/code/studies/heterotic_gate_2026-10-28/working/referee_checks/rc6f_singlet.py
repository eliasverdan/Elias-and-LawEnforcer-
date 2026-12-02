"""Second referee, rc6f: robustness of rc6e's singlet result (claim 6) to the loop terms rc6e leaves out.

A massless singlet Y with W = y Y Delta.Delta-bar (per-component coupling; (C3)-allowed) gives on the light mode the
ORBIT-BLIND quartic kappa |chi|^4, kappa = |y|^2 cos^2 th sin^2 th = w g^2 (1 - x)/120, w = 30 |y/g|^2 (rc6e).
rc6e adds it at tree level only. Here, optionally:
  sF: the F-term in the light mode's one-loop scalar masses. With H_D the D-term Hessian (canonical fields) and
      H_F = kappa (2|psi|^2 1 + 4 psi psi^T) the singlet's, Tr (x g^2 H_D + H_F)^2 = x^2 g^4 Tr H_D^2
      + 2 x g^2 kappa (26 |psi|^4 + 24 V_D) + 272 kappa^2 |psi|^4   (Tr H_D = 13|psi|^2, psi.H_D.psi = 6 V_D; checked);
  sY: the singlet scalar's own loop (its fermion has c = +1 and is projected out): m_Y^2 = |y|^2 |chi|^2, two real
      degrees of freedom, so b -> b + 2 |y|^4/(64 pi^2) (orbit-blind).
Criterion as in rc6e: t_c = min_n lambda0/b; if t_c >= L the vacuum is the argmin of lambda(.; L), else argmin lambda0/b.
"""
import numpy as np
from scipy.optimize import minimize
import rc6_common as C

rng = np.random.default_rng(99)
LK = C.locked_rank2()
L_FULL = 2 * np.log(5e17 / 4.43e13)

# ---- check the two identities used for sF at a random point
p = C.random_psi(rng)
H = C.scalar_hessian(p)
VD = C.pieces(p, ("VD",))["VD"][0]
print(f"rc6f  checks: Tr H_D = {np.trace(H):.6f} (13); psi.H_D.psi = {p @ H @ p:.6f} vs 6 V_D = {6 * VD:.6f}")
HF = 2 * np.eye(60) + 4 * np.outer(p, p)
# H_F for kappa = 1 is the canonical Hessian of |psi|^4 = (Phi.Phi/2)^2: (1/2) d^2/dpsi^2 (psi.psi)^2 = 2|psi|^2 + 4 psi psi^T
print(f"      Tr H_F^2 = {np.sum(HF * HF):.1f} (272); Tr(H_D H_F) = {np.sum(H * HF):.6f} vs 26 + 24 V_D = {26 + 24 * VD:.6f}")


class Q:
    def __init__(self, x, t, s, w, sF=0, sY=0, g2=0.5, fg=1.0, nf=3):
        self.ind = C.Indicator(x, g2=g2, fg=fg, nf=nf, s=s, L=t)
        self.x, self.t, self.s, self.g2 = x, t, s, g2
        self.kap = w * g2 * (1 - x) / 120
        self.y4 = (w / 30 * g2) ** 2
        self.sF, self.sY = sF, sY

    def value_grad(self, psi):
        v, g = self.ind.value_grad(psi)
        n2 = psi @ psi
        k, x, g2, c = self.kap, self.x, self.g2, self.t / (64 * np.pi ** 2)
        v += k * n2 ** 2
        g = g + k * 4 * n2 * psi
        if self.sF and self.s:
            VDv, VDg = C.pieces(psi, ("VD",))["VD"]
            v -= c * (2 * x * g2 * k * (26 * n2 ** 2 + 24 * VDv) + 272 * k ** 2 * n2 ** 2)
            g = g - c * (2 * x * g2 * k * (26 * 4 * n2 * psi + 24 * VDg) + 272 * k ** 2 * 4 * n2 * psi)
        if self.sY:
            v -= c * 2 * self.y4 * n2 ** 2
            g = g - c * 2 * self.y4 * 4 * n2 * psi
        return v, g


def starts(n=30):
    out = []
    for q in list(C.ORB.values()) + [LK]:
        out.append(q.copy())
        for sc in (0.05, 0.3):
            z = q + sc * C.random_psi(rng)
            out.append(z / np.linalg.norm(z))
    return out + [C.random_psi(rng) for _ in range(n)]


def name_of(psi):
    t = C.table(psi)
    if t["VD"] > 1.25 - 1e-6:
        return "D5"
    for n, q in list(C.ORB.items()) + [("LK", LK)]:
        tq = C.table(q)
        if all(abs(t[k] - tq[k]) < 1e-5 for k in ("VD", "TV", "SF", "TS")):
            return n
    return f"other(V_D {t['VD']:.3f})"


def vacuum(x, s, w, sF, sY, L=L_FULL, **kw):
    q0, q1 = Q(x, 0.0, s, w, sF, sY, **kw), Q(x, 1.0, s, w, sF, sY, **kw)

    def ratio(psi):
        l0, g0 = q0.value_grad(psi)
        l1, g1 = q1.value_grad(psi)
        b, gb = l0 - l1, g0 - g1
        return l0 / b, (g0 * b - l0 * gb) / b ** 2

    best = (np.inf, None)
    for s0 in starts():
        r = minimize(ratio, s0, jac=True, method="L-BFGS-B", options={"maxiter": 4000, "gtol": 1e-12, "ftol": 1e-15})
        if r.fun < best[0]:
            best = (r.fun, r.x / np.linalg.norm(r.x))
    tc, pc = best
    if tc < L:
        return "GW", tc, name_of(pc)
    qL = Q(x, L, s, w, sF, sY, **kw)
    f = C.fixed_norm(qL.value_grad)
    bestL = (np.inf, None)
    for s0 in starts():
        r = minimize(f, s0, jac=True, method="L-BFGS-B", options={"maxiter": 4000, "gtol": 1e-10, "ftol": 1e-15})
        if r.fun < bestL[0]:
            bestL = (r.fun, r.x / np.linalg.norm(r.x))
    return "positive at m_R", L, name_of(bestL[1])


def need(x, s, sF, sY, **kw):
    lo, hi = 1.0, 3000.0
    if vacuum(x, s, hi, sF, sY, **kw)[2] != "D5":
        return None
    for _ in range(8):
        mid = np.sqrt(lo * hi)
        if vacuum(x, s, mid, sF, sY, **kw)[2] == "D5":
            hi = mid
        else:
            lo = mid
    reg, t, win = vacuum(x, s, hi, sF, sY, **kw)
    return hi, reg, t


print("\nrc6f  singlet weight w (|y|/g = sqrt(w/30)) above which D5 is the vacuum, s = 1 (light-mode scalar loops on)")
for x in (0.6, 0.3, 0.2, 0.1, 0.05):
    row = []
    for sF, sY, lab in ((0, 0, "tree F only (rc6e)"), (1, 0, "+F in scalar loops"), (1, 1, "+F loops +Y loop")):
        r = need(x, 1, sF, sY)
        row.append(f"{lab}: " + ("never (w <= 3000)" if r is None else
                                 f"w {r[0]:6.1f} (|y|/g {np.sqrt(r[0] / 30):.2f}, {r[1]}, t {r[2]:.1f})"))
    print(f"  x {x:4.2f} |B|/dm^2 {0.5 * np.sqrt(1 / x - 1):.2f}:  " + ";  ".join(row), flush=True)
print("\nrc6f  the same at the record's three-family coupling f/g = 1.633 (n_f 3), with all loop terms on")
for x in (0.3, 0.1, 0.05):
    r = need(x, 1, 1, 1, fg=1.633)
    print(f"  x {x:4.2f}: " + ("never (w <= 3000)" if r is None else
                              f"w {r[0]:6.1f} (|y|/g {np.sqrt(r[0] / 30):.2f}, {r[1]}, t {r[2]:.1f})"), flush=True)
print("\nrc6f DONE")
