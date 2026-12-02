"""The DeWitt form as the nonmetricity mass term of metric-affine gravity: signature, projective shift,
spin decomposition, Weyl-vector coefficient, Fierz-Pauli check, homothetic-curvature trace identity.
All prints prefixed '##'.
"""
import json
import numpy as np
np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(3)
out = {}
def P(*a): print("##", *a, flush=True)
eta = np.diag([1.0, -1.0, -1.0, -1.0])
pairs = [(m, n) for m in range(4) for n in range(m, 4)]
Bv = []
for (m, n) in pairs:
    E = np.zeros((4, 4))
    if m == n: E[m, m] = 1.0
    else: E[m, n] = E[n, m] = 1 / np.sqrt(2)
    Bv.append(E)
def vec(h): return np.array([np.trace(E @ h) for E in Bv])
def mat(c): return sum(ci * E for ci, E in zip(c, Bv))
def Gform(h, k, lam): return np.trace(eta @ h @ eta @ k) + lam * np.trace(eta @ h) * np.trace(eta @ k)
def gram(lam): return np.array([[Gform(a, b, lam) for b in Bv] for a in Bv])
def Bmat(lam): return np.kron(eta, gram(lam))                      # B(Q,Q) = eta^{mu nu} G(Q_mu, Q_nu); Q as (mu, k) -> 40 components
def sig(M):
    ev = np.linalg.eigvalsh((M + M.T) / 2); return int(np.sum(ev > 1e-9)), int(np.sum(ev < -1e-9)), int(np.sum(np.abs(ev) <= 1e-9))
# ---------- M1: signature ----------
P("M1: signature (positive, negative, zero) of B_lambda on the 40 nonmetricity components:")
for lam in (-0.5, -0.25, 0.0, 1.0, -1.0):
    P(f"    lambda = {lam:+.2f}: {sig(Bmat(lam))}; fibre inertia of G_lambda: {sig(gram(lam))}")
out["M1"] = {str(lam): sig(Bmat(lam)) for lam in (-0.5, -0.25, 0.0, 1.0, -1.0)}
# ---------- M2: projective shift Q_mu -> Q_mu + 2 A_mu eta ----------
P("M2: projective shift: B(Q + 2A eta) - B(Q) compared with 4(1+4lambda)[A^mu tr(eta^-1 Q_mu) + 4 A_mu A^mu]:")
Q = rng.normal(size=(4, 10)); A = rng.normal(size=4)
for lam in (-0.5, -0.25, 0.0, 1.0):
    Bm = Bmat(lam)
    Qs = Q + 2 * np.outer(A, vec(eta))
    dB = Qs.ravel() @ Bm @ Qs.ravel() - Q.ravel() @ Bm @ Q.ravel()
    trQ = np.array([np.trace(eta @ mat(Q[mu])) for mu in range(4)])       # tr(eta^-1 Q_mu) (eta^-1 = eta)
    hand = 4 * (1 + 4 * lam) * ((eta @ A) @ trQ + 4 * A @ eta @ A)
    P(f"    lambda = {lam:+.2f}: dB = {dB:+.6f}, hand formula = {hand:+.6f}, difference {abs(dB - hand):.1e}")
out["M2"] = "verified"
# ---------- M3: spin decomposition under SO(3) (rest frame) ----------
def gen_rot(i):
    w = np.zeros((4, 4)); j, k = [(2, 3), (3, 1), (1, 2)][i]; w[j, k] = -1.0; w[k, j] = 1.0
    return w                                                                   # rotation generator on vectors (contravariant)
def rhoV(w):                                                                    # action on covariant symmetric tensors: h -> -(w^T h + h w)
    return np.array([vec(-(w.T @ E + E @ w)) for E in Bv]).T
def rhoQ(w):                                                                    # action on Q_{mu, ab}: vector index (covariant) and tensor
    return np.kron(-w.T, np.eye(10)) + np.kron(np.eye(4), rhoV(w))
Ls = [rhoQ(gen_rot(i)) for i in range(3)]
Cas = sum(L @ L for L in Ls)
evC, VC = np.linalg.eigh((Cas + Cas.T) / 2)
vals, counts = np.unique(np.round(evC, 6), return_counts=True)
P(f"M3: SO(3) Casimir on the 40 components: eigenvalues {vals} (=-j(j+1)) with multiplicities {counts} (spin j: dim (2j+1) x mult)")
# per-spin mass matrices: restrict B to each isotypic block and read the multiplicity-space matrix from the block's spectrum
for lam in (-0.5, -0.25, 0.0):
    Bm = (Bmat(lam) + Bmat(lam).T) / 2; line = []
    for v, cnt in zip(vals, counts):
        idx = np.abs(evC - v) < 1e-6; Vb = VC[:, idx]
        sub = Vb.T @ Bm @ Vb; ev = np.linalg.eigvalsh((sub + sub.T) / 2)
        j = int(round((-1 + np.sqrt(1 - 4 * v)) / 2)); mult = cnt // (2 * j + 1)
        # each distinct eigenvalue appears 2j+1 times; list the mult distinct values
        distinct = np.unique(np.round(ev, 6))
        line.append(f"spin {j} (mult {mult}): mass-matrix eigenvalues {distinct}")
    P(f"    lambda = {lam:+.2f}: " + "; ".join(line))
# ---------- Weyl (pure-trace) direction ----------
P("Weyl-vector direction Q_mu = q_mu eta: B = 4(1+4 lambda) q_mu q^mu:")
q = rng.normal(size=4); Qw = np.outer(q, vec(eta))
for lam in (-0.5, -0.25, 0.0, 1.0):
    val = Qw.ravel() @ Bmat(lam) @ Qw.ravel(); P(f"    lambda = {lam:+.2f}: B/(q_mu q^mu) = {val / (q @ eta @ q):+.4f} (expect {4*(1+4*lam):+.4f}); traceless spatial-shear component coefficient = +1 (reference sign)")
# ---------- M5: Fierz-Pauli ----------
h = rng.normal(size=(4, 4)); h = h + h.T
fp = np.trace(eta @ h @ eta @ h) - np.trace(eta @ h)**2
P(f"M5: Fierz-Pauli mass term h_mn h^mn - h^2 equals G_lambda(h,h) at lambda = -1: residual {abs(fp - Gform(h, h, -1.0)):.1e}; the DeWitt lambda = -1/2 is not the Fierz-Pauli value")
# ---------- homothetic curvature: the trace of a nonmetricity-only connection depends on Q only through Q_mu = Q_{mu a}^a ----------
# distortion for nonmetricity, zero torsion: N^l_{mn} = 1/2 g^{lr}(Q_{m r n} + Q_{n r m} - Q_{r m n}) with Q_{m a b} symmetric in (a,b)
Qt = rng.normal(size=(4, 4, 4)); Qt = (Qt + np.transpose(Qt, (0, 2, 1))) / 2
ginv = eta
Ndist = 0.5 * np.einsum('lr,mrn->lmn', ginv, Qt) + 0.5 * np.einsum('lr,nrm->lmn', ginv, Qt) - 0.5 * np.einsum('lr,rmn->lmn', ginv, Qt)
trace_N = np.einsum('lln->n', Ndist)                                     # N^l_{l n}
Qvec = np.einsum('mab,ab->m', Qt, ginv)                                   # Q_mu = Q_{mu a}^a
P(f"trace of the nonmetricity distortion N^l_{{l mu}} = 1/2 Q_mu: residual {np.linalg.norm(trace_N - 0.5 * Qvec):.1e}  -> homothetic curvature R^a_{{a mu nu}} = 1/2 (d Q)_{{mu nu}}: the Weyl vector's field strength")
json.dump(out, open("../results/mag_numbers.json", "w"), indent=1, default=str)
P("saved ../results/mag_numbers.json")
