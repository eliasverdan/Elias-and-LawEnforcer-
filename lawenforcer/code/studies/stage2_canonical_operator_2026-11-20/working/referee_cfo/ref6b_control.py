# Referee CFO, script 6b: control for the second-order obstruction formula of script 6.
# Rarita-Schwinger with the composite parameter eps = gamma.nabla eta: delta psi_rho = sym part of nabla_rho gamma^nu nabla_nu eta.
# On a Ricci-flat background this is an exact invariance (the antisymmetric part is a Ricci term by the Bianchi identity),
# so EXPECTED: O1[Weyl] = 0 and O1[Ricci parts] != 0.  If O1[Weyl] != 0 here, the formula (coefficients 2 and 3) is wrong.
import numpy as np, itertools
from ref_common import *
rng = np.random.default_rng(62)
def riemann_random():
    A = rng.normal(size=(4, 4, 4, 4))
    R = A - A.transpose(1, 0, 2, 3); R = R - R.transpose(0, 1, 3, 2); R = R + R.transpose(2, 3, 0, 1)
    Rb = np.zeros_like(R)
    for p in itertools.permutations(range(4)):
        Rb += np.linalg.det(np.eye(4)[list(p)]) * R.transpose(p)
    return R - Rb / 24
def split(R):
    Ric = np.einsum('ab,manb->mn', etainv, R); Rs = np.einsum('mn,mn->', etainv, Ric)
    g = eta
    Sc = Rs / 12 * (np.einsum('mr,ns->mnrs', g, g) - np.einsum('ms,nr->mnrs', g, g))
    Z = Ric - Rs / 4 * g
    Ez = 0.5 * (np.einsum('mr,ns->mnrs', g, Z) - np.einsum('ms,nr->mnrs', g, Z) - np.einsum('nr,ms->mnrs', g, Z) + np.einsum('ns,mr->mnrs', g, Z))
    return R - Sc - Ez, Ez, Sc
def Omega(R, G):
    Rup = np.einsum('abcd,ce,df->abef', R, etainv, etainv)
    return [[sum(Rup[a, b, c, d] * G[i] for i, (c, d) in enumerate(PAIRS)) for b in range(4)] for a in range(4)]
def g3(m, n, r):
    idx = [m, n, r]; out = np.zeros((4, 4), dtype=complex)
    for p in itertools.permutations(range(3)):
        out += np.linalg.det(np.eye(3)[list(p)]) * gam_up[idx[p[0]]] @ gam_up[idx[p[1]]] @ gam_up[idx[p[2]]]
    return out / 6
beta = gam_up[0]
KRS = np.zeros((4, 16, 16), dtype=complex)
for nu in range(4):
    for mu in range(4):
        for rho in range(4):
            KRS[nu][4 * mu:4 * mu + 4, 4 * rho:4 * rho + 4] = beta @ g3(mu, nu, rho)
# psi_rho (lower index) = (1/2)(delta^mu_rho gamma^nu + delta^nu_rho gamma^mu) nabla_mu nabla_nu eta
PI = np.zeros((4, 4, 16, 4), dtype=complex)
for m in range(4):
    for n in range(4):
        PI[m, n][4 * m:4 * m + 4, :] += 0.5 * gam_up[n]
        PI[m, n][4 * n:4 * n + 4, :] += 0.5 * gam_up[m]
T = np.array([[[KRS[r] @ PI[m, n] for n in range(4)] for m in range(4)] for r in range(4)])
symT = max(np.abs(sum(T[p[0]][p[1]][p[2]] for p in itertools.permutations(tr))).max() for tr in itertools.product(range(4), repeat=3))
print("totally symmetric part of T:", symT)
# psi carries a covector index as part of the FIELD; that does not enter O1 (O1 acts on nabla_delta eta only)
def O1(R):
    Oc = Omega(R, COV); Ol = Omega(R, DIR)
    out = np.zeros((4, 16, 4), dtype=complex)
    for r in range(4):
        for m in range(4):
            for n in range(4):
                for d in range(4):
                    c = Oc[r][m][n, d]
                    if abs(c) > 1e-15: out[d] += (2.0 / 3) * c * T[r][m][n]
                out[n] += T[r][m][n] @ Ol[r][m]
    return out
for i, nm in enumerate(("Weyl", "traceless Ricci", "scalar")):
    vals = []
    for trial in range(4):
        part = split(riemann_random())[i]
        vals.append(np.abs(O1(part)).max() / np.abs(part).max())
    print("control |O1|/|R| on the %-16s part: %s" % (nm, np.round(vals, 8)))
# sensitivity: the same with wrong coefficients (2 -> 1) to show the test discriminates
def O1wrong(R):
    Oc = Omega(R, COV); Ol = Omega(R, DIR)
    out = np.zeros((4, 16, 4), dtype=complex)
    for r in range(4):
        for m in range(4):
            for n in range(4):
                for d in range(4):
                    out[d] += (1.0 / 3) * Oc[r][m][n, d] * T[r][m][n]
                out[n] += T[r][m][n] @ Ol[r][m]
    return out
part = split(riemann_random())[0]
print("with a deliberately wrong coefficient, Weyl part:", np.round(np.abs(O1wrong(part)).max() / np.abs(part).max(), 6))
