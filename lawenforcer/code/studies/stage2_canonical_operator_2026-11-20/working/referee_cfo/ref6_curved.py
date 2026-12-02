# Referee CFO, script 6: the gauge symmetry of the flat-space-positive member (b+c sector, t = 1.042758) and its fate
# on a curved background.
# Script 5b: the generic kernel inside b+c is 4-dimensional and NO first-order gauge symbol exists.  At xi = e^0 the
# kernel is one spin-3/2 multiplet, so the parameter is lambda = (0,3/2) with a SECOND-order gauge operator
#   delta psi = pi^{mu nu} nabla_mu nabla_nu eps      (Sym^2 T* x (0,3/2) -> b and -> c, one map each).
# On a curved background, with T^{rho mu nu} = K^rho pi^{mu nu} and T^{(rho mu nu)} = 0 (flat invariance), by hand:
#   K(nabla) pi(nabla,nabla) eps = O1^delta[Riem] nabla_delta eps + O2[nabla Riem] eps,
#   O1^delta = (1/3) T^{rho mu nu} ( 2 cov(Omega_{rho mu})_nu^delta + 3 delta_nu^delta rho_lambda(Omega_{rho mu}) ),
#   Omega_{ab} = sum_{c<d} R_{ab}^{cd} L_cd  (the same curvature operator in every representation).
# A curvature term in the gauge transformation, C[Riem] eps, can only use the traceless Ricci tensor
# ((2,0) x (0,3/2) and (0,2) x (0,3/2) contain neither b nor c), so on a Ricci-flat background nothing can cancel O1[Weyl].
# EXPECTATIONS (before running):
#  C0 control: massless Rarita-Schwinger, first-order symbol; obstruction K^mu pi^nu rho(Omega_{mu nu}) vanishes on the
#     Weyl part and not on the Ricci parts (supergravity's "Ricci-flat only").  If not, the machinery is wrong.
#  C1 the second-order symbol exists and K^(rho pi^{mu nu)} = 0.
#  C2 O1[Weyl] != 0 (expected from Aragone-Deser for helicity 5/2): gauge invariance is lost wherever Weyl != 0.
#     If O1[Weyl] = 0 I must also compute O2 and the Ricci terms, and the member becomes a serious candidate.
import numpy as np, itertools
from ref_common import *
np.set_printoptions(precision=5, suppress=True, linewidth=170)
rng = np.random.default_rng(61)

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
    """Omega[a][b] = sum_{c<d} R_{ab}^{cd} G(L_cd)"""
    Rup = np.einsum('abcd,ce,df->abef', R, etainv, etainv)
    return [[sum(Rup[a, b, c, d] * G[i] for i, (c, d) in enumerate(PAIRS)) for b in range(4)] for a in range(4)]
# sanity of the curvature operator: on the vector rep, Omega_{ab} should be the matrix R_{ab}^mu_nu
Rt = riemann_random()
Om = Omega(Rt, V)
Rmix = np.einsum('abcd,ce->abed', Rt, etainv)
print("curvature operator on vectors equals R_ab^mu_nu:", np.allclose(np.array(Om), Rmix))

print("C0 control: Rarita-Schwinger")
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
PIRS = np.zeros((4, 16, 4), dtype=complex)   # pi^nu: eps -> psi_rho = delta^nu_rho eps  (psi with lower index rho)
for nu in range(4):
    PIRS[nu][4 * nu:4 * nu + 4, :] = np.eye(4)
print("   flat invariance K^(mu pi^nu):", max(np.abs(KRS[m] @ PIRS[n] + KRS[n] @ PIRS[m]).max() for m in range(4) for n in range(4)))
# psi_rho is a covector-spinor: K^mu nabla_mu (nabla_rho eps); obstruction = (1/2) K^mu pi^nu rho(Omega_{mu nu}) eps
for i, nm in enumerate(("Weyl", "traceless Ricci", "scalar")):
    vals = []
    for trial in range(3):
        part = split(riemann_random())[i]
        Om = Omega(part, DIR)
        O = sum(0.5 * KRS[m] @ PIRS[n] @ Om[m][n] for m in range(4) for n in range(4))
        vals.append(np.abs(O).max() / np.abs(part).max())
    print("   RS obstruction on the %-16s part: %s" % (nm, np.round(vals, 6)))

print("C1 the candidate and its second-order gauge symbol")
E = np.load("edges.npy", allow_pickle=True).item()
E = {k: [np.array(m) for m in v] for k, v in E.items()}
rows = [np.kron(g.conj().T, np.eye(2)) + np.kron(np.eye(2), h.T) for g, h in zip(SP, SM)]
Nb, _ = null(np.vstack(rows)); Bw = Nb[:, 0].reshape(2, 2)
allg = [Qp.conj().T @ (0.5 * GAM[a] @ GAM[b]) @ Qp for a in range(10) for b in range(a + 1, 10)]
rows = [np.kron(g.conj().T, np.eye(16)) + np.kron(np.eye(16), g.T) for g in allg]
NS, _ = null(np.vstack(rows)); H0 = NS[:, 0].reshape(16, 16)
ph = H0[np.unravel_index(np.argmax(abs(H0)), H0.shape)]; H0 = H0 / ph * abs(ph); H0 = (H0 + H0.conj().T) / 2
B0 = np.kron(Bw, H0)
KE = {e: np.array([B0 @ E[e][mu] for mu in range(4)]) for e in E}
for e in KE: KE[e] = KE[e] / np.abs(KE[e]).max()
def pc(e, f):
    A_ = np.array([KE[f].flatten()]).T
    Kd = np.array([KE[e][mu].conj().T for mu in range(4)]).flatten()
    return np.linalg.lstsq(A_, Kd, rcond=None)[0][0]
Hbp = KE['bp'] + pc('bp', 'cs') * KE['cs']; Hbs = np.sqrt(pc('bs', 'bs')) * KE['bs']; Hcp = np.sqrt(pc('cp', 'cp')) * KE['cp']
CA_, CB_, CJ_, J_, K_ = casimirs(W)
evJ, VJ = np.linalg.eig(CJ_ + 0.37 * (1j * J_[2]))
Pb = proj(IRS, SRC['b']); Pc = proj(IRS, SRC['c'])
idx = [i for i in range(32) if abs(evJ[i] - (1.5 * 2.5 + 0.37 * 1.5)) < 1e-6]
u_, s_, vh_ = np.linalg.svd((Pb + Pc) @ VJ[:, idx], full_matrices=False)
Q32 = u_[:, s_ > 1e-8]
f = lambda t: np.linalg.det(Q32.conj().T @ (t * Hbp + Hbs + Hcp)[0] @ Q32).real
d0 = f(0.0); d2 = f(1.0) - d0; tstar = np.sqrt(-d0 / d2)
K = tstar * Hbp + Hbs + Hcp; K = K / np.abs(K).max()
print("   t* = %.9f ; spin-3/2 block determinant at t*: %.2e" % (tstar, f(tstar)))
# lambda = (0,3/2): realised by the source irrep d
_, Dc, Dr, Gl = find(IRS, SRC['d'])
def intertw(Gsrc, Gtgt):
    ds = Gsrc[0].shape[0]; dt = Gtgt[0].shape[0]
    Mx = np.vstack([np.kron(np.eye(dt), Gsrc[g].T) - np.kron(Gtgt[g], np.eye(ds)) for g in range(6)])
    N, _ = null(Mx)
    return [N[:, k].reshape(dt, ds) for k in range(N.shape[1])]
S2L = [np.kron(SYM[g], np.eye(4)) + np.kron(np.eye(10), Gl[g]) for g in range(6)]   # Sym^2 T* x lambda
pis = {}
for sn in ('b', 'c'):
    _, Vc, Vr, Gs = find(IRS, SRC[sn])
    sols = intertw(S2L, Gs)
    print("   second-order symbols Sym^2 T* x (0,3/2) ->", sn, ":", len(sols))
    Phi = (Vc @ sols[0]).reshape(32, 10, 4)
    P = np.zeros((4, 4, 32, 4), dtype=complex)
    for i, (m, n) in enumerate(IDX):
        if m == n: P[m, m] = Phi[:, i, :]
        else: P[m, n] = P[n, m] = 0.5 * Phi[:, i, :]
    pis[sn] = P
def pi_of(P, x):
    return sum(x[m] * x[n] * P[m, n] for m in range(4) for n in range(4))
rowsM = []
for trial in range(4):
    x = rng.normal(size=4); Kx = symbol(K, x)
    rowsM.append(np.array([(Kx @ pi_of(pis[s], x)).flatten() for s in ('b', 'c')]).T)
u_, s_, vh_ = np.linalg.svd(np.vstack(rowsM))
print("   singular values of the system for (u_b, u_c):", s_, " -> a second-order gauge symbol", "EXISTS" if s_[-1] < 1e-9 * s_[0] else "does NOT exist")
uv = vh_[-1].conj()
PI = uv[0] * pis['b'] + uv[1] * pis['c']
x = rng.normal(size=4)
print("   rank of pi(xi,xi): %d ; max|K(xi) pi(xi,xi)| = %.1e" % (np.linalg.matrix_rank(pi_of(PI, x), 1e-8), np.abs(symbol(K, x) @ pi_of(PI, x)).max()))
T = np.array([[[K[r] @ PI[m, n] for n in range(4)] for m in range(4)] for r in range(4)])   # T[rho][mu][nu]
symT = max(np.abs(sum(T[p[0]][p[1]][p[2]] for p in itertools.permutations(tr))).max() for tr in itertools.product(range(4), repeat=3))
print("   totally symmetric part of T^{rho mu nu}: %.1e" % symT)

print("C2 curved background: O1^delta[Riem] = (1/3) T^{rho mu nu}( 2 cov(Omega_{rho mu})_nu^delta + 3 delta_nu^delta rho_lambda(Omega_{rho mu}) )")
def O1(R):
    Oc = Omega(R, COV); Ol = Omega(R, Gl)
    out = np.zeros((4, 32, 4), dtype=complex)
    for r in range(4):
        for m in range(4):
            for n in range(4):
                for d in range(4):
                    c = Oc[r][m][n, d]
                    if abs(c) > 1e-15:
                        out[d] += (2.0 / 3) * c * T[r][m][n]
                out[n] += T[r][m][n] @ Ol[r][m]
    return out
for i, nm in enumerate(("Weyl", "traceless Ricci", "scalar")):
    vals = []
    for trial in range(4):
        part = split(riemann_random())[i]
        vals.append(np.abs(O1(part)).max() / np.abs(part).max())
    print("   |O1| / |R| on the %-16s part: %s" % (nm, np.round(vals, 6)))
# self-dual / anti-self-dual Weyl separately
def dual(Wt):
    eps = np.zeros((4, 4, 4, 4))
    for p in itertools.permutations(range(4)):
        eps[p] = np.linalg.det(np.eye(4)[list(p)])
    epsup = np.einsum('abcd,ce,df->abef', eps, etainv, etainv)
    return 0.5 * np.einsum('abef,efcd->abcd', epsup, Wt)
Wy = split(riemann_random())[0]
for sgn, nm in ((1j, "one chirality of Weyl"), (-1j, "the other chirality")):
    Wc = Wy + sgn * dual(Wy)       # (anti-)self-dual complex combination (Lorentzian: * squares to -1)
    print("   |O1| on %-22s: %.6f  (norm of the piece %.4f)" % (nm, np.abs(O1(Wc)).max(), np.abs(Wc).max()))
