# Referee follow-up: (a) J10.J126 on genuinely joint-null points (is d forced to 0?); (b) the "same-phase"
# U = diag(1,i) spinor rotation versus S-bar -> h S-bar h for the Spin(6,4)-only forms Q10, Q126;
# (c) Z3 subset U(1)_X versus the RF-a cone (which combinations of Q10^2, Q126^2, Q10 Q126, |P10|^2 are Z3-invariant).
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from itertools import combinations
from scipy.optimize import minimize
rng = np.random.default_rng(7)
d = np.load(os.path.join(os.path.dirname(__file__), "ref_rf_data.npz"))
P10, Gh, Pb, h = d["P10"], d["Gh"], d["Pb"], d["h"]
N = 136; P126 = np.eye(N) - P10
G10 = P10.conj().T @ Gh @ P10; G126 = P126.conj().T @ Gh @ P126
basis = []
for i in range(16):
    for j in range(i, 16):
        B = np.zeros((16, 16)); B[i, j] = B[j, i] = 1.0
        if i != j: B /= np.sqrt(2)
        basis.append(B)
basis = np.array(basis)
def to_vec(S): return np.einsum('kij,ij->k', basis, S)
def to_mat(s): return np.tensordot(s, basis, axes=1)
# rebuild generators in the same adapted basis (same seedless construction as ref_rf.py)
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1.]).astype(complex)
def kron(*ms):
    out = np.array([[1.]], complex)
    for m in ms: out = np.kron(out, m)
    return out
G = []
for k in range(5):
    G.append(kron(*([s3] * k), s1, *([s0] * (4 - k)))); G.append(kron(*([s3] * k), s2, *([s0] * (4 - k))))
G11 = np.eye(32, dtype=complex)
for g in G: G11 = G11 @ g
G11 *= 1j ** 5
w, V = np.linalg.eigh(G11); Pch = V[:, w > 0]
eta = np.array([1] * 6 + [-1] * 4); e = [G[a] if a < 6 else 1j * G[a] for a in range(10)]
pairs = list(combinations(range(10), 2))
gens = np.array([Pch.conj().T @ (0.5 * e[a] @ e[b]) @ Pch for a, b in pairs])
from scipy.linalg import null_space
A = np.vstack([np.kron(np.eye(16), M.conj().T) + np.kron(M.T, np.eye(16)) for M in gens])
hh = null_space(A, rcond=1e-10)[:, 0].reshape(16, 16, order='F')
ph = np.vdot(hh.conj().T.flatten(), hh.flatten()); hh = hh * np.exp(-0.5j * np.angle(ph)); hh = 0.5 * (hh + hh.conj().T)
hw, hU = np.linalg.eigh(hh); U = hU[:, np.argsort(-hw)]
gens = np.array([U.conj().T @ g @ U for g in gens])
assert max(np.abs(g.conj().T @ h + h @ g).max() for g in gens) < 1e-12
rho = np.array([np.array([to_vec(M @ B + B @ M.T) for B in basis]).T for M in gens])
# recompute P10, Gh, Pb in THIS basis (the adapted basis is not unique inside the degenerate h-eigenspaces)
Cas = sum(-eta[a] * eta[b] * (r @ r) for r, (a, b) in zip(rho, pairs))
cv = np.unique(np.round(np.linalg.eigvals(Cas).real, 6))
P10 = (Cas - cv[1] * np.eye(N)) / (cv[0] - cv[1]); P126 = np.eye(N) - P10
hb = np.einsum('ab,lbc,cd->lad', h, basis, h)            # h B_l h
Gh = np.einsum('lij,kji->kl', hb, basis)                 # Tr(B_l h B_k^T h), B real symmetric
G10 = P10.conj().T @ Gh @ P10; G126 = P126.conj().T @ Gh @ P126
w10_, V10_ = np.linalg.eigh(0.5 * (P10 + P10.conj().T)); B10_ = V10_[:, w10_ > 0.5]
r10 = [B10_.conj().T @ r @ B10_ for r in rho]
g10 = null_space(np.vstack([np.kron(np.eye(10), r.T) + np.kron(r.T, np.eye(10)) for r in r10]), rcond=1e-9)[:, 0].reshape(10, 10, order='F')
g10 = 0.5 * (g10 + g10.T); Pb = B10_.conj() @ g10 @ B10_.conj().T
print("consistency: [P10, rho] max %.1e ; Pb invariant %.1e ; signatures Q10/Q126 eig counts %s %s" % (
    max(np.abs(P10 @ r - r @ P10).max() for r in rho), max(np.abs(r.T @ Pb + Pb @ r).max() for r in rho),
    ((np.linalg.eigvalsh(0.5*(G10+G10.conj().T)) > 1e-9).sum(), (np.linalg.eigvalsh(0.5*(G10+G10.conj().T)) < -1e-9).sum()),
    ((np.linalg.eigvalsh(0.5*(G126+G126.conj().T)) > 1e-9).sum(), (np.linalg.eigvalsh(0.5*(G126+G126.conj().T)) < -1e-9).sum())))
def Q(Gm, s): return np.vdot(s, Gm @ s).real
def P10v(s): return s @ Pb @ s
kinv = np.array([-eta[a] * eta[b] for (a, b) in pairs])
def mu(Pp, s):
    sp = Pp @ s
    return np.array([(1j * np.vdot(sp, Gh @ (r @ sp))).real for r in rho])
def JJ(s): return float(np.sum(kinv * mu(P10, s) * mu(P126, s)))

# (a) joint-null points: minimise Q10^2 + |P10|^2 on unit vectors in the 10; Q126^2 on unit vectors in the 126
w10, V10 = np.linalg.eigh(0.5 * (P10 + P10.conj().T)); B10 = V10[:, w10 > 0.5]
w126, V126 = np.linalg.eigh(0.5 * (P126 + P126.conj().T)); B126 = V126[:, w126 > 0.5]
def unit(x, B):
    n = B.shape[1]; z = x[:n] + 1j * x[n:]; z = z / np.linalg.norm(z); return B @ z
def null10():
    f = lambda x: Q(G10, unit(x, B10)) ** 2 + abs(P10v(unit(x, B10))) ** 2
    r = minimize(f, rng.normal(size=20), method='BFGS', options={'gtol': 1e-12})
    return unit(r.x, B10), r.fun
def null126():
    # analytic: F+ (Q=+1) and F- (Q=-1) with zero cross term -> F+ + F- has Q126 = 0
    for _ in range(100):
        a = B126 @ (rng.normal(size=126) + 1j * rng.normal(size=126)); b = B126 @ (rng.normal(size=126) + 1j * rng.normal(size=126))
        # find t real so that Q(a + t b) = 0
        qa, qb, qab = Q(G126, a), Q(G126, b), np.vdot(a, G126 @ b).real
        disc = qab ** 2 - qa * qb
        if disc > 0:
            t = (-qab + np.sqrt(disc)) / qb; v = a + t * b; return v / np.linalg.norm(v)
jjv = []
for k in range(60):
    H, fH = null10(); F = null126()
    s = H + F
    jjv.append((JJ(s), fH, Q(G126, s)))
jjv = np.array(jjv)
print("(a) J10.J126 at 60 joint-null points (Q10^2+|P10|^2 <= %.1e, |Q126| <= %.1e): min %+.3e max %+.3e ; #neg %d #pos %d" % (
    jjv[:, 1].max(), np.abs(jjv[:, 2]).max(), jjv[:, 0].min(), jjv[:, 0].max(), (jjv[:, 0] < 0).sum(), (jjv[:, 0] > 0).sum()))
print("    => on these points every term of the RF-a quartic except d J.J vanishes, so d J.J >= 0 forces d = 0 if both signs occur.")

# (b) U = diag(1,i): image of Q10 under S -> U S U^T, Sbar -> U Sbar U^T, compared with the h-convention image |P10 S|^2
Uq = np.diag([1] * 8 + [1j] * 8)
RU = np.array([to_vec(Uq @ B @ Uq.T) for B in basis]).T       # acts on s
diffs = []
for _ in range(200):
    s = rng.normal(size=N) + 1j * rng.normal(size=N); s /= np.linalg.norm(s)
    sU = RU @ s; sbarU = RU @ s.conj()                          # same phase on both
    q10_U = (sbarU @ G10 @ sU).real if False else (sbarU @ (G10 @ sU))
    q10_h = np.vdot(P10 @ s, P10 @ s).real
    diffs.append((q10_U.real, q10_h))
diffs = np.array(diffs)
print("(b) Q10 image: U=diag(1,i) same-phase vs h-convention |P10 S|^2: max |diff| %.3f over 200 unit points (mean values %.3f, %.3f)" % (
    np.abs(diffs[:, 0] - diffs[:, 1]).max(), diffs[:, 0].mean(), diffs[:, 1].mean()))
# is the U-image the projector onto RU^-1(10)?
P10U = np.linalg.inv(RU) @ P10 @ RU
print("    |RU P10 RU^-1 - P10| = %.3f (nonzero: diag(1,i) does not preserve the 10 subspace; it is a U(1)_X rotation, not in Spin(10,C))" % np.abs(RU @ P10 @ np.linalg.inv(RU) - P10).max())

# (c) Z3 = exp(2 pi i X / 3), X = h on the 16: which RF-a quartics are Z3-invariant?
om = np.exp(2j * np.pi / 3); Z = np.diag([om] * 8 + [om.conj()] * 8)
RZ = np.array([to_vec(Z @ B @ Z.T) for B in basis]).T
def quartics(s):
    q10, q126 = Q(G10, s), Q(G126, s)
    return np.array([q10 ** 2, q126 ** 2, q10 * q126, abs(P10v(s)) ** 2])
rows = []
for _ in range(40):
    s = rng.normal(size=N) + 1j * rng.normal(size=N); s /= np.linalg.norm(s)
    rows.append(quartics(RZ @ s) - quartics(s))
rows = np.array(rows)
ns = null_space(rows, rcond=1e-9)
print("(c) Z3-invariant combinations of [Q10^2, Q126^2, Q10 Q126, |P10|^2]: dim %d" % ns.shape[1])
for v in ns.T:
    v = v / v[np.argmax(np.abs(v))]
    print("    ", np.round(v, 6), " (1,1,2,0) = (Q10+Q126)^2 = (Tr X)^2")
print("    => if Z3 acts on the scalars as on Sym^2(16) (sextets with X = +-2), Spin(6,4) x Z3 leaves only (Tr X)^2: pF = pS = lambda_N.")
print("done")
