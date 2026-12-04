# Referee A: the definitive vacuum check: minimise the full V(H) = -2 c2 trG + b trG^2 + gamma (trG)^2 + V_S(H)
# over ALL H in Sym^2(C^8) (72 real parameters, any norm), inside the non-condensing domain (all S masses^2 > 0),
# multi-start L-BFGS with analytic gradient. Compare with V(D5, u = 1).
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from scipy.optimize import minimize
from refA_global import Pot, H_of, p_of_H, B_SPEC
from refA_base import cfg_D5, cfg_E, cfg_S8, cfg_Sinv, cfg_rank2colour, kron, I4, hs_norms

def obj(P, p):
    V, g, mmin = P.V_and_grad(H_of(p))
    if not np.isfinite(V):
        return 1e3, np.zeros_like(p)
    return V, g

def varnorm(label, lam, floor, Lw, gamma, nstart=60, seed=7):
    rng = np.random.default_rng(seed)
    P = Pot(lam, floor, Lw, gamma)
    V1 = P.V_and_grad(cfg_D5())[0]
    starts = []
    for k in range(nstart):
        q = rng.normal(size=72); q /= np.linalg.norm(q)
        starts.append(q * np.sqrt(rng.uniform(0.3, 4.0)))
    u2 = np.zeros((2, 2)); u2[0, 0] = 1
    extra = [cfg_E(), cfg_S8(), cfg_Sinv(), cfg_rank2colour(), kron(I4 / 2, u2)]
    for H in extra:
        for sc in (0.8, 1.0, 1.5, 2.0):
            starts.append(p_of_H(H) * sc + 0.01 * rng.normal(size=72))
    best = (np.inf, None)
    for p0 in starts:
        if not np.isfinite(obj(P, p0)[0]) or obj(P, p0)[0] >= 1e3:
            continue
        res = minimize(lambda p: obj(P, p), p0, jac=True, method="L-BFGS-B", options={"maxiter": 4000, "gtol": 1e-11})
        if res.fun < best[0]:
            best = (res.fun, res.x)
    H = H_of(best[1]); G = H @ H.conj().T; tg = np.trace(G).real
    n = hs_norms(G / tg)
    sv = np.linalg.svd(H, compute_uv=False)
    mmin = P.V_and_grad(H)[2]
    print("%s: V(D5,u=1) = %.6f; global min found over all H = %.6f (diff %+.6f) at trG = %.4f, Takagi %s, "
          "channels (15,1),(1,3),(15,3) = %.3f %.3f %.3f, lightest S mass^2 there %.4f -> %s" % (
              label, V1, best[0], best[0] - V1, tg, np.round(sv[:4] / np.sqrt(tg), 3), n[1], n[2], n[3], mmin,
              "D5 IS THE GLOBAL MINIMUM (inert domain)" if best[0] >= V1 - 1e-7 else "NOT A VACUUM"), flush=True)

if __name__ == "__main__":
    pts = [
        ("note (1,.5,2) g=b s=2.35 L/w=10 fl=.05", (0.0, -2.35, -1.175, -4.7), 0.05, 10.0, B_SPEC),
        ("note (1,.5,2) g=b s=2.55 L/w=10 fl=.05", (0.0, -2.55, -1.275, -5.1), 0.05, 10.0, B_SPEC),
        ("note (1,1,1) g=2b s=2.9 L/w=10 fl=.05", (0.0, -2.9, -2.9, -2.9), 0.05, 10.0, 2 * B_SPEC),
        ("note (1,.7,0) g=b s=3.1 L/w=10 fl=.05", (0.0, -3.1, -2.17, 0.0), 0.05, 10.0, B_SPEC),
        ("S3 gamma=0 L/w=12 fl=1", (0.011, -2.147, 1.147, -4.837), 1.0, 12.0, 0.0),
        ("C1 gamma=0 L/w=12 fl=.5", (-0.01, -2.061, 1.062, -4.875), 0.5, 12.0, 0.0),
    ]
    for p in pts:
        varnorm(*p)
