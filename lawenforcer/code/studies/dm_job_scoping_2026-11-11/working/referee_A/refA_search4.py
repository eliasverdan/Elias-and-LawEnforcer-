# Referee A: gamma = 0 search in the full DM-compatible cone with an EXTENDED fast criterion:
#  fixed-norm margins against 11 rival shapes; c2 > 0; d2V/du2 > 0; u = 1 the minimum of the D5 ray on [0, u_max);
#  and every rival's ray (any norm, inside its own non-condensing domain) above V(D5, u = 1).
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from scipy.optimize import minimize
from refA_cw import *
from refA_search2 import dm_gap
from refA_search3 import ray_margin

def e(i, a):
    v = np.zeros(8, complex); v[2 * i + a] = 1; return v
def proj(idx):
    P = np.zeros((4, 4));
    for i in idx: P[i, i] = 1
    return P
u_up = np.zeros((2, 2)); u_up[0, 0] = 1
def unit(H):
    return H / np.sqrt(np.trace(H @ H.conj().T).real)
RIV = {"E": cfg_E(), "S8": cfg_S8(), "Sinv": cfg_Sinv(), "rank2col": cfg_rank2colour()}
for th in (np.pi / 8, np.pi / 6):
    z = np.cos(th) * e(3, 0) + np.sin(th) * e(0, 1)
    RIV["E_%.2f" % th] = np.outer(z, z)
RIV["rank3col"] = unit(kron(proj([3, 0, 1]), u_up))
RIV["rank4col"] = unit(kron(proj([0, 1, 2, 3]), u_up))
RIV["rank2col_x1"] = unit(kron(proj([3, 0]), np.eye(2)))
RIV["rank3col_x1"] = unit(kron(proj([3, 0, 1]), np.eye(2)))
RIV["mixed"] = unit(np.outer(e(3, 0), e(3, 0)) + 0.6 * np.outer(e(0, 1), e(0, 1)) + 0.3 * (np.outer(e(1, 0), e(2, 1)) + np.outer(e(2, 1), e(1, 0))))
RMATS = {k: basis_mats(G_of(H)) for k, H in RIV.items()}
RQ = {k: np.trace(G_of(H) @ G_of(H)).real for k, H in RIV.items()}
CPREF = 2.0 / (64 * np.pi ** 2)

def F4(p, gamma, floor, Lw, ret=False, w_ray=1000.0):
    lam = tuple(p)
    g = dm_gap(lam)
    if g <= 1e-6:
        return -10.0 + g
    Lam2 = Lw ** 2
    E, mS2 = setup(lam, floor)
    c2, curv, _ = radial(lam, floor, Lam2, gamma)
    VS0 = CPREF * 30 * fcw(mS2, Lam2)
    VS5 = VS_of_eigs(E, mS2, Lam2)
    vD5fix = B_SPEC + gamma + VS5
    V1 = -2 * c2 + vD5fix - VS0
    vals = [curv, c2]
    rays = []
    for k in RIV:
        mu = eig_portal(RMATS[k], lam)
        vfix = B_SPEC * RQ[k] + gamma + VS_of_eigs(mu, mS2, Lam2)
        if not np.isfinite(vfix):
            return -5.0
        vals.append(vfix - vD5fix)
        umax = mS2 / abs(mu.min()) if mu.min() < 0 else 20.0
        u = np.linspace(0.01, min(umax, 20.0) * (1 - 1e-9), 160)
        m2 = mS2 + np.outer(u, mu)
        VS = CPREF * np.sum(m2 ** 2 * (np.log(m2 / Lam2) - 1.5), axis=1)
        Vr = -2 * c2 * u + (B_SPEC * RQ[k] + gamma) * u ** 2 + VS - VS0
        rays.append(np.min(Vr) - V1)
    rm = ray_margin(lam, floor, Lw, gamma, c2)
    allv = vals + [w_ray * rm] + [10 * r for r in rays]
    if not all(np.isfinite(allv)):
        return -5.0
    if ret:
        return min(allv), vals, rm, rays, mS2, lam, g, c2, curv
    return min(allv)

rng = np.random.default_rng(41)
def best(gamma, floor, Lw, nrand=2500, nstart=5):
    pts = []
    for _ in range(nrand):
        p = rng.normal(size=4) * np.array([0.7, 3.0, 3.0, 4.0])
        pts.append((F4(p, gamma, floor, Lw), p))
    pts.sort(key=lambda x: -x[0])
    bestv = (-1e9, None)
    for v0, p0 in pts[:nstart]:
        res = minimize(lambda q: -F4(q, gamma, floor, Lw), p0, method="Nelder-Mead",
                       options={"maxiter": 3000, "xatol": 1e-7, "fatol": 1e-10})
        if -res.fun > bestv[0]:
            bestv = (-res.fun, res.x)
    return bestv

if __name__ == "__main__":
    gamma = float(sys.argv[1]) * B_SPEC if len(sys.argv) > 1 else 0.0
    Lws = [float(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [10.0, 12.0]
    print("gamma = %.3f b; full DM cone; extended criterion (11 rivals, their rays, D5 ray-global)" % (gamma / B_SPEC))
    for Lw in Lws:
        for fl in (0.05, 0.2, 0.5, 1.0, 2.0):
            v, q = best(gamma, fl, Lw)
            out = F4(q, gamma, fl, Lw, ret=True)
            if isinstance(out, tuple):
                F, vals, rm, rays, mS2, lam, g, c2, curv = out
                print("L/w=%4.1f floor=%.2f: best F=%+.5f lam=%s mS2=%.2f DMgap=%.3f min fixed-norm margin=%.4f c2=%.4f curv=%.4f "
                      "D5-ray=%+.2e min rival-ray=%+.4f" % (Lw, fl, F, np.round(lam, 3), mS2, g, min(vals[2:]), c2, curv, rm, min(rays)), flush=True)
            else:
                print("L/w=%4.1f floor=%.2f: best F=%+.5f (no admissible point)" % (Lw, fl, v), flush=True)
