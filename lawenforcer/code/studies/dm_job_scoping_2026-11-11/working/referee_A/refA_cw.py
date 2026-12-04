# Referee A: exact one-loop Coleman-Weinberg potential of the inert decuplet S = (10,1,3) (complex, 30 components)
# against the spectral quartic b tr G^2 (+ declared gamma (tr G)^2), MS-bar at mu = Lambda, units w = 1.
#   V(H) = -2 c2 tr G + b tr G^2 + gamma (tr G)^2 + (2/64 pi^2) sum_k f(mS2 + mu_k(H)),  f(x) = x^2 (ln(x/Lambda^2) - 3/2)
# DM signs: portals all <= 0; mS2 = floor - E_min(D5) so that the lightest odd state at D5 (w=1) has mass^2 = floor.
import numpy as np
from refA_base import *

B_SPEC = 0.4365
RA_st = np.array(RA); RB_st = np.array(RB)
RAB_st = np.array([RAB[a][i] for a in range(15) for i in range(3)])

def basis_mats(G):
    """the four portal structures (30x30) at G"""
    tg, gA, gB, gAB = channel_coeffs(G)
    return (tg * np.eye(30), np.tensordot(gA, RA_st, 1), np.tensordot(gB, RB_st, 1),
            np.tensordot(gAB.reshape(-1), RAB_st, 1))

def eig_portal(mats, lam):
    M = lam[0] * mats[0] + lam[1] * mats[1] + lam[2] * mats[2] + lam[3] * mats[3]
    return np.linalg.eigvalsh(M)

def fcw(x, Lam2):
    return x * x * (np.log(x / Lam2) - 1.5)

def VS_of_eigs(ev, mS2, Lam2):
    m2 = mS2 + ev
    if np.min(m2) <= 0:
        return np.nan
    return 2.0 / (64 * np.pi ** 2) * np.sum(fcw(m2, Lam2))

# D5 spectrum analytically
B_W = np.array([b for b in w10_bl for t in w3_t]); T_W = np.array([t for b in w10_bl for t in w3_t])
def E_D5(lam):
    l0, lA, lB, lAB = lam
    return l0 - 3 / 8 * lA * B_W + 0.5 * lB * T_W - 3 / 16 * lAB * B_W * T_W

CONF_MATS = {k: basis_mats(G_of(f())) for k, f in CONFIGS.items()}
Q_B = {k: np.trace(G_of(f()) @ G_of(f())).real for k, f in CONFIGS.items()}   # tr G^2 at unit trace

def setup(lam, floor):
    E = E_D5(lam)
    mS2 = floor - E.min()
    return E, mS2

def fixed_norm_margins(lam, floor, Lam2, gamma, b=B_SPEC, rivals=("E", "S8", "Sinv", "rank2col")):
    """V(rival) - V(D5) at tr G = 1 (the -2 c2 tr G term is common); nan if a rival has a tachyonic S mode."""
    E, mS2 = setup(lam, floor)
    v5 = b * 1.0 + gamma + VS_of_eigs(E, mS2, Lam2)
    out = {}
    for r in rivals:
        ev = eig_portal(CONF_MATS[r], lam)
        out[r] = b * Q_B[r] + gamma + VS_of_eigs(ev, mS2, Lam2) - v5
    return out

def radial(lam, floor, Lam2, gamma, b=B_SPEC):
    """along D5, u = tr G: c2 from dV/du = 0 at u = 1, and d2V/du2 there."""
    E, mS2 = setup(lam, floor)
    m2 = mS2 + E
    fp = 2 * m2 * np.log(m2 / Lam2) - 2 * m2
    fpp = 2 * np.log(m2 / Lam2)
    VSu = 2.0 / (64 * np.pi ** 2) * np.sum(E * fp)
    VSuu = 2.0 / (64 * np.pi ** 2) * np.sum(E * E * fpp)
    c2 = (b + gamma) + VSu / 2
    curv = 2 * (b + gamma) + VSuu
    return c2, curv, mS2

def VD5_ray(u, lam, floor, Lam2, gamma, c2, b=B_SPEC):
    E, mS2 = setup(lam, floor)
    return -2 * c2 * u + (b + gamma) * u * u + VS_of_eigs(E * u, mS2, Lam2) - VS_of_eigs(E * 0, mS2, Lam2)

if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    print("=== reproduction of P5 (first winning s, gamma = 0) and P6 (windows) ===")
    pats = [(1.0, 1.0, 1.0), (1.0, 0.5, 2.0), (1.0, 0.7, 0.0)]
    s_grid = np.round(np.arange(1.0, 6.0001, 0.05), 4)
    for Lw in (10.0, 12.0):
        Lam2 = Lw ** 2
        for pat in pats:
            for floor in (0.05, 0.5):
                first = None
                for s in s_grid:
                    lam = (0.0, -s * pat[0], -s * pat[1], -s * pat[2])
                    mg = fixed_norm_margins(lam, floor, Lam2, 0.0)
                    if all(np.isfinite(v) and v > 0 for v in mg.values()):
                        first = (s, mg, setup(lam, floor)[1]); break
                if first:
                    s, mg, mS2 = first
                    print("L/w=%.0f pat=%s floor=%.2f: first win s=%.2f mS2=%.2f margins %s" % (
                        Lw, pat, floor, s, mS2, {k: round(v, 4) for k, v in mg.items()}))
                else:
                    print("L/w=%.0f pat=%s floor=%.2f: no win up to s=6" % (Lw, pat, floor))
            for gfac in (0.0, 0.25, 0.5, 1.0, 2.0):
                gamma = gfac * B_SPEC
                win = []
                for s in s_grid:
                    lam = (0.0, -s * pat[0], -s * pat[1], -s * pat[2])
                    mg = fixed_norm_margins(lam, 0.05, Lam2, gamma)
                    c2, curv, mS2 = radial(lam, 0.05, Lam2, gamma)
                    if all(np.isfinite(v) and v > 0 for v in mg.values()) and c2 > 0 and curv > 0:
                        win.append(s)
                print("   L/w=%.0f pat=%s gamma=%.2fb floor 0.05: window %s" % (
                    Lw, pat, gfac, ("[%.2f, %.2f] (%d pts)" % (win[0], win[-1], len(win))) if win else "empty"))
