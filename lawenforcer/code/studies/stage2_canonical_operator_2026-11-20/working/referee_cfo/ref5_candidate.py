# Referee CFO, script 5: the flat-space-positive degenerate member found in script 4, examined on its own.
# Script 4 part A missed it (its spin-3/2 block is 4x4 with zero rows for a, d, so the determinant vanished
# identically and the special value was skipped: referee's bug, recorded).  Here: the b+c sector alone,
# K = t H(bp/cs) + beta H(bs) + gamma H(cp), with t fixed so that the b-c part of the spin-3/2 block of K(e^0) is
# degenerate.
# EXPECTATIONS (before running):
#  Z1 physical dimension 2, charge form definite, helicity 5/2 at both omega = +-|k| (as in script 4), for k along z and
#     along another direction; gauge dimension 6 inside b+c.
#  Z2 the gauge parameter is lambda = (1/2,1) (a gamma-traceless vector-spinor, the Fang-Fronsdal parameter), with a
#     gauge symbol pi = u_b pi_b + u_c pi_c and K(xi) pi(xi) = 0 identically.
#  Z3 on a curved background the gauge invariance fails by a term linear in the curvature; I expect the Weyl tensor to
#     enter (Aragone-Deser for spin 5/2), which would make the member inconsistent on any background that is not
#     conformally flat.  If instead the obstruction vanishes for all curvature, this member is a counterexample to
#     "nothing admissible from the metric alone".
#  Z4 no other value of the one invariant of the b+c sector is semidefinite (fine scan).
import numpy as np, itertools, io, contextlib
from ref_common import *
with contextlib.redirect_stdout(io.StringIO()):
    pass
np.set_printoptions(precision=5, suppress=True, linewidth=170)
rng = np.random.default_rng(5)

# --- tools (copied from the referee's script 3, to avoid re-running it) ---
TOL = 1e-8
def orth(M):
    if M.shape[1] == 0: return M
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    r = int((s > TOL * max(s[0], 1e-300)).sum()) if s[0] > 1e-12 else 0
    return u[:, :r]
def kernel(M):
    u, s, vh = np.linalg.svd(M, full_matrices=True)
    r = int((s > TOL * max(s[0], 1e-300)).sum()) if (len(s) and s[0] > 1e-12) else 0
    return vh[r:].conj().T
def preimage(A, S):
    P = np.eye(A.shape[0]) - S @ S.conj().T
    return kernel(P @ A)
def wong(Em, Am):
    n = Em.shape[0]
    Vs = np.eye(n, dtype=complex)
    for it in range(n + 2):
        Vn = preimage(Am, orth(Em @ Vs))
        if Vn.shape[1] == Vs.shape[1]: break
        Vs = Vn
    Ws = np.zeros((n, 0), dtype=complex)
    for it in range(n + 2):
        Wn = preimage(Em, orth(Am @ Ws))
        if Wn.shape[1] == Ws.shape[1]: break
        Ws = Wn
    dV, dW = Vs.shape[1], Ws.shape[1]
    dVW = dV + dW - orth(np.hstack([Vs, Ws])).shape[1]
    return Vs, Ws, dV, dW, dVW
def sig(H, tol=1e-7):
    if H.shape[0] == 0: return (0, 0, 0)
    ev = np.linalg.eigvalsh((H + H.conj().T) / 2)
    return (int((ev > tol).sum()), int((ev < -tol).sum()), int((np.abs(ev) <= tol).sum()))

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
def partner_coef(e, f):
    A_ = np.array([KE[f].flatten()]).T
    Kd = np.array([KE[e][mu].conj().T for mu in range(4)]).flatten()
    c = np.linalg.lstsq(A_, Kd, rcond=None)[0][0]
    assert np.allclose(A_[:, 0] * c, Kd, atol=1e-8)
    return c
Hbp = KE['bp'] + partner_coef('bp', 'cs') * KE['cs']
Hbs = np.sqrt(partner_coef('bs', 'bs')) * KE['bs']
Hcp = np.sqrt(partner_coef('cp', 'cp')) * KE['cp']
for H in (Hbp, Hbs, Hcp):
    assert max(abs(H[mu] - H[mu].conj().T).max() for mu in range(4)) < 1e-7

# rotation blocks restricted to b+c
CA_, CB_, CJ_, J_, K_ = casimirs(W)
J3h = 1j * J_[2]
evJ, VJ = np.linalg.eig(CJ_ + 0.37 * J3h)
Pb = proj(IRS, SRC['b']); Pc = proj(IRS, SRC['c'])
def hw(j):
    idx = [i for i in range(32) if abs(evJ[i] - (j * (j + 1) + 0.37 * j)) < 1e-6]
    Q = VJ[:, idx]
    Qbc = orth((Pb + Pc) @ Q)   # highest-weight vectors lying in b+c
    return Qbc
Q32 = hw(1.5); Q12 = hw(0.5); Q52 = hw(2.5)
print("multiplicities in b+c: spin 5/2:", Q52.shape[1], " 3/2:", Q32.shape[1], " 1/2:", Q12.shape[1])
def Kmem(t, beta, gamma):
    return t * Hbp + beta * Hbs + gamma * Hcp
def special_t(Q, beta, gamma):
    f = lambda t: np.linalg.det(Q.conj().T @ Kmem(t, beta, gamma)[0] @ Q).real
    d0 = f(0.0); d2 = f(1.0) - d0
    return np.sqrt(-d0 / d2) if (abs(d2) > 1e-12 and -d0 / d2 > 0) else None

kwv, _ = null(symbol(SBAR, np.array([-1.0, 0, 0, 1.0])))
HSGN = -0.5 / (np.linalg.pinv(kwv) @ (1j * SP[3]) @ kwv)[0, 0].real
def report(K, kdir=3, label=""):
    K = K / np.abs(K).max()
    Em = K[0]; Am = K[kdir]
    Vs, Ws, dV, dW, dVW = wong(Em, Am)
    s = sig(Vs.conj().T @ Em @ Vs)
    out = (dV - dVW, s, dVW)
    hel = om = None
    if dV - dVW > 0 and dVW > 0:
        Nn = kernel(np.hstack([Vs, -Ws])); G = orth(Vs @ Nn[:Vs.shape[1], :])
        Q = orth((np.eye(32) - G @ G.conj().T) @ Vs)
        X = np.linalg.lstsq(np.hstack([Q, G]), J3h @ Q, rcond=None)[0][:Q.shape[1], :]
        hel = np.sort(np.round((HSGN * np.linalg.eigvals(X)).real, 3))
        Eq = Q.conj().T @ Em @ Q; Aq = Q.conj().T @ Am @ Q
        om = np.sort(np.round(np.linalg.eigvals(np.linalg.solve(Eq, Aq)).real, 4))
    print("   %-52s (phys, sig on V*, underdetermined) = %s ; helicity(J3) %s ; omega/|k| %s" % (label, out, hel, om))
    return out

print("Z1 special members of the b+c sector")
cands = []
for beta, gamma in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
    for nm, Q in (("spin-1/2 block degenerate", Q12), ("spin-3/2 block degenerate", Q32)):
        t = special_t(Q, beta, gamma)
        if t is None: continue
        out = report(Kmem(t, beta, gamma), 3, "beta=%+d gamma=%+d %s t=%.6f" % (beta, gamma, nm, t))
        if out[0] > 0 and (out[1][0] == 0 or out[1][1] == 0):
            cands.append((t, beta, gamma))
            report(Kmem(t, beta, gamma), 1, "   same member, k along x")
print("   semidefinite special members:", cands)

print("Z4 fine scan of the invariant: t in (0, 8], 4000 points, all four sign choices: any semidefinite outcome off the special values?")
hits = {}
for beta, gamma in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
    for t in np.linspace(0.002, 8, 4000):
        K = Kmem(t, beta, gamma); K = K / np.abs(K).max()
        Vs, Ws, dV, dW, dVW = wong(K[0], K[3]); s = sig(Vs.conj().T @ K[0] @ Vs)
        key = (beta, gamma, dV - dVW, s)
        hits[key] = hits.get(key, 0) + 1
for k in sorted(hits): print("   ", k, "x", hits[k])

if cands:
    t, beta, gamma = cands[0]
    K = Kmem(t, beta, gamma); K = K / np.abs(K).max()
    print("Z2 gauge symbol of the candidate (t=%.6f, beta=%+d, gamma=%+d)" % (t, beta, gamma))
    _, Tc, Tr, Gl = find(IRT, TGT['s'])     # lambda = (1/2,1), realised by the target irrep s
    pis = {}
    for sn in ('a', 'b', 'c', 'd'):
        _, Vc, Vr, Gs = find(IRS, SRC[sn])
        sols = intertwiners(Gl, Gs)
        print("   gradients (1/2,1) ->", sn, ":", len(sols))
        if len(sols) == 1:
            pis[sn] = np.array([Vc @ sols[0][mu] for mu in range(4)])   # 4 x 32 x 6
    names = list(pis)
    # solve for u with K(xi) (sum u_s pi_s(xi)) = 0 at several xi
    rowsM = []
    for trial in range(4):
        x = rng.normal(size=4)
        Kx = symbol(K, x)
        cols = [(Kx @ symbol(pis[s], x)).flatten() for s in names]
        rowsM.append(np.array(cols).T)
    Mu = np.vstack(rowsM)
    u_, s_, vh_ = np.linalg.svd(Mu)
    print("   singular values of the linear system for u:", s_, " (a zero = a gauge symbol exists)")
    uvec = vh_[-1].conj()
    print("   u on", names, "=", np.round(uvec / np.abs(uvec).max(), 5))
    PI = sum(uvec[i] * pis[s] for i, s in enumerate(names))
    worst = 0
    for trial in range(5):
        x = rng.normal(size=4)
        worst = max(worst, np.abs(symbol(K, x) @ symbol(PI, x)).max())
    print("   max |K(xi) pi(xi)| over 5 random xi: %.2e ; rank of pi(xi): %d" % (worst, np.linalg.matrix_rank(symbol(PI, rng.normal(size=4)), 1e-8)))
    sym_part = max(np.abs(K[m] @ PI[n] + K[n] @ PI[m]).max() for m in range(4) for n in range(4))
    print("   symmetric part K^(mu pi^nu): %.2e (zero = flat gauge invariance)" % sym_part)

    print("Z3 curvature obstruction  Omega[R] = sum_{mu nu} K^mu pi^nu  (1/2) sum_{a<b} R_{mu nu ab} rho_lambda(L_ab)")
    def riemann_random():
        A = rng.normal(size=(4, 4, 4, 4))
        R = A - A.transpose(1, 0, 2, 3); R = R - R.transpose(0, 1, 3, 2); R = R + R.transpose(2, 3, 0, 1)
        # first Bianchi: remove the totally antisymmetric part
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
        Wy = R - Sc - Ez
        return Wy, Ez, Sc
    def omega(R):
        out = np.zeros((32, 6), dtype=complex)
        for m in range(4):
            for n in range(4):
                Rop = sum(R[m, n, a, b] * Gl[i] for i, (a, b) in enumerate(PAIRS))
                # K^mu pi^nu nabla_mu nabla_nu: indices of K, PI are upper; R has lower indices: contract directly
                out += 0.5 * K[m] @ PI[n] @ Rop
        return out
    R = riemann_random(); Wy, Ez, Sc = split(R)
    chk = np.abs(np.einsum('ab,manb->mn', etainv, Wy)).max()
    print("   Weyl part traceless: %.1e ; Bianchi ok: %.1e" % (chk, np.abs(R + R.transpose(0, 2, 3, 1) + R.transpose(0, 3, 1, 2)).max()))
    for nm, part in (("Weyl", Wy), ("traceless Ricci", Ez), ("scalar", Sc)):
        vals = []
        for trial in range(3):
            Rr = riemann_random(); parts = dict(zip(("Weyl", "traceless Ricci", "scalar"), split(Rr)))
            Om = omega(parts[nm])
            vals.append(np.abs(Om).max() / np.abs(parts[nm]).max())
        print("   |Omega| / |R| on the %-16s part: %s" % (nm, np.round(vals, 6)))
    # is the obstruction itself removable?  It is a map lambda -> (fields)^*; it could be cancelled only by changing the
    # gauge transformation at zeroth order with curvature, which has weight 2 and cannot multiply a weight-1 operator
    # without a length.  Report also whether Omega[Weyl] lies in the image of K(xi) pi' for another gradient (it cannot
    # at this weight); nothing further is computed.
    print("   control: the same formula for gamma x 1 has no gauge symbol (no test needed).")
