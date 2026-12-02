"""Referee check rc5: the K10 leading-log indicator on the D-flat branch, done consistently.

Indicator (the note's): V1 ~ -(L/64 pi^2) [3 Tr m_V^4 - 2 sum_Majorana m_F^4], L > 0; lower is preferred.
Two issues tested:
  (1) On the D-flat branch Delta-bar = conj(Delta), Delta-bar contributes to the vector masses exactly as Delta does,
      m_V^2 = 2 g^2 Delta^dag{T,T}Delta, so Tr m_V^4 is 4x the Delta-only value; the Majorana masses come from Delta
      alone. hg_checks' K10 uses Delta-only vector masses.
  (2) KB is not necessarily the binding competitor: all reference orbits, and a numerical minimisation of the indicator
      over the whole (10,1,3) sphere, are checked.
Convention for f: m_N(D5) = f |Delta| (hg_checks' effective convention, sum per family m_F^2 = f^2 |Delta|^2).
"""
import contextlib
import io
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import minimize
from rc_common import CONF, GEN, J3, ten_to_mat, random_unit
with contextlib.redirect_stdout(io.StringIO()):
    from rc3_fterms import f_dd          # Kostant test: hw = 1 iff on the D5 orbit

rng = np.random.default_rng(55)

# equivariant map triplet (spherical basis, generators J3) -> Sym^2(C^2), doublet generators s_k = sigma_k/2
s = [np.array([[0, 1], [1, 0]], complex) / 2, np.array([[0, -1j], [1j, 0]], complex) / 2,
     np.array([[1, 0], [0, -1]], complex) / 2]
# unknown phi: 3 -> 4 (vec of 2x2), condition phi(J_k e_m) = s_k phi(e_m) + phi(e_m) s_k^T for all k, m
rows = []
for k in range(3):
    Lk = np.kron(np.eye(2), s[k]) + np.kron(s[k], np.eye(2))     # acts on vec(X) (row-major) as s X + X s^T
    # phi as a 4x3 matrix P; condition: P J_k = Lk P  ->  (J_k^T (x) I4 - I3 (x) Lk) vec_col(P) = 0
    rows.append(np.kron(J3[k].T, np.eye(4)) - np.kron(np.eye(3), Lk))
ns = null_space(np.vstack(rows))
assert ns.shape[1] == 1
P = ns[:, 0].reshape(3, 4).T                                       # column-major vec -> 4x3
TAU = [P[:, m].reshape(2, 2) for m in range(3)]
for t in TAU:
    assert np.allclose(t, t.T)


BMAJ = np.array([np.kron(ten_to_mat(np.eye(10)[:, c]), TAU[m]) for c in range(10) for m in range(3)])  # (30, 8, 8)


def majorana(v):
    return np.einsum('k,kij->ij', v, BMAJ)


# normalise so that m_N(D5) = |Delta|
scale = np.linalg.svd(majorana(CONF["D5"]), compute_uv=False)[0]


def fermion_m4(v):
    sv = np.linalg.svd(majorana(v) / scale, compute_uv=False)
    return np.sum(sv ** 4), np.sum(sv ** 2)


AC = np.array([[GEN[a] @ GEN[b] + GEN[b] @ GEN[a] for b in range(len(GEN))] for a in range(len(GEN))])  # (18,18,30,30)


def vector_m4(v):
    M = np.einsum('i,abij,j->ab', v.conj(), AC, v, optimize=True).real
    return np.sum(M * M)          # Tr M^2 (M symmetric)


print("rc5  per-orbit data at |Delta| = 1 (Delta-only vector masses; sum m_F^2 = 1 per family in this convention)")
DATA = {}
for n, v in CONF.items():
    F4, F2 = fermion_m4(v)
    DATA[n] = (vector_m4(v), F4)
    print(f"     {n:4s} Tr m_V^4 = {DATA[n][0]:.4f}   sum m_F^4 = {F4:.4f} (sum m_F^2 = {F2:.4f})")


def threshold(cV, nfam, X):
    dT = DATA["D5"][0] - DATA[X][0]
    dF = DATA["D5"][1] - DATA[X][1]
    return (3 * cV * dT / (2 * nfam * dF)) ** 0.25 if dF > 0 else np.inf


print("\nrc5  thresholds f/g below which D5 beats each reference orbit in the indicator")
for cV, lab in ((1, "Delta-only vector masses (as in hg_checks K10)"),
                (4, "D-flat branch: Delta-bar = conj Delta doubles m_V^2 (Tr m_V^4 x 4)")):
    for nfam in (3, 1):
        th = {X: threshold(cV, nfam, X) for X in ("KB", "KBr", "CB", "R2")}
        b = min(th, key=th.get)
        print(f"     {lab}; {nfam} famil{'ies' if nfam == 3 else 'y'}: " +
              ", ".join(f"{X} {t:.3f}" for X, t in th.items()) + f"  -> binding: {b} ({th[b]:.3f})")


# numerical minimisation of the indicator over the whole (10,1,3) sphere, with ANALYTIC gradients
def indicator(v, cV, nfam, r):
    """-(3 cV Tr m_V^4 - 2 nfam r^4 sum m_F^4) at |v| = 1, with r = f/g (g = 1)."""
    v = v / np.linalg.norm(v)
    F4, _ = fermion_m4(v)
    return -(3 * cV * vector_m4(v) - 2 * nfam * r ** 4 * F4)


def q_and_grad(v, cV, nfam, r):
    """Q = -(3 cV Tr m_V^4 - 2 nfam r^4 sum m_F^4) (quartic), and dQ/dconj(v)."""
    M = np.einsum('i,abij,j->ab', v.conj(), AC, v, optimize=True).real
    T = np.sum(M * M)
    gT = 2 * np.einsum('ab,abij,j->i', M, AC, v, optimize=True)
    MF = majorana(v) / scale
    H = MF @ MF.conj().T @ MF
    Fv = np.real(np.trace(MF.conj().T @ MF @ MF.conj().T @ MF))
    gF = 2 * np.einsum('kij,ij->k', BMAJ.conj() / scale, H)
    return -(3 * cV * T - 2 * nfam * r ** 4 * Fv), -(3 * cV * gT - 2 * nfam * r ** 4 * gF)


v0 = random_unit(rng)
Q0, g0 = q_and_grad(v0, 4, 3, 1.7)
for k in (2, 11):
    d = np.zeros(30, complex); d[k] = 1e-6
    num = (q_and_grad(v0 + d, 4, 3, 1.7)[0] - q_and_grad(v0 - d, 4, 3, 1.7)[0]) / 2e-6
    assert abs(num - 2 * g0[k].real) < 1e-5 * max(1, abs(num)), (num, 2 * g0[k].real)
assert abs(Q0 - indicator(v0, 4, 3, 1.7)) < 1e-9
print("\nrc5  analytic gradient of the indicator: PASS")


def Fun(x, cV, nfam, r):
    v = x[:30] + 1j * x[30:]
    n2 = np.dot(x, x)
    Q, g = q_and_grad(v, cV, nfam, r)
    gr = np.concatenate([2 * g.real, 2 * g.imag])
    return Q / n2 ** 2, gr / n2 ** 2 - 4 * Q * x / n2 ** 3


print("\nrc5  global minimum of the indicator over the (10,1,3) sphere (16 random starts + the 6 reference orbits):")
for cV, nfam, rs in ((4, 3, (1.8, 2.2, 2.4, 2.5, 2.6)), (1, 3, (1.5, 1.7, 1.75, 1.8)), (4, 1, (2.8, 3.0, 3.3))):
    for r in rs:
        starts = [np.concatenate([u.real, u.imag]) for u in CONF.values()] + \
                 [np.concatenate([(u := random_unit(rng)).real, u.imag]) for _ in range(16)]
        best = min((minimize(Fun, x0, args=(cV, nfam, r), jac=True, method="L-BFGS-B",
                             options={"maxiter": 5000, "gtol": 1e-12}) for x0 in starts), key=lambda q: q.fun)
        u = best.x[:30] + 1j * best.x[30:]; u /= np.linalg.norm(u)
        d5 = indicator(CONF["D5"], cV, nfam, r)
        hw = f_dd('35', 2, u)
        print(f"     cV = {cV}, {nfam} famil{'ies' if nfam == 3 else 'y'}, f/g = {r}: indicator(D5) = {d5:.3f}, "
              f"global min = {best.fun:.3f}, minimiser hw = {hw:.4f} ({'D5' if hw > 1 - 1e-6 else 'NOT D5'})")
print("\nrc5  DONE")
