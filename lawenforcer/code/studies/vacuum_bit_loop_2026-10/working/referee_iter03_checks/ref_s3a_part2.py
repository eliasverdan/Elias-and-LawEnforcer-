"""Referee check (iteration 3), S3-a part 2: the Hessian at D5 (own basis, own K), the dual certificate, the compact
control and its 'exactly when', the holomorphic quartic I4 at D5, and the entangled cone point's stabiliser algebra.
Setup functions are re-implemented here (same as ref_s3a.py, which is independent of the loop's scripts).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import itertools
import math
import time
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import null_space

T0 = time.time()
N = 10
SUBS = list(itertools.combinations(range(N), 5))
POS = {s: i for i, s in enumerate(SUBS)}
GL = [(a, b) for a in range(N) for b in range(a + 1, N)]


def sort_sign(seq):
    seq = list(seq)
    sgn = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                sgn = -sgn
    return sgn


def wedge5(vecs):
    M = np.array(vecs)
    return np.array([np.linalg.det(M[:, list(s)]) for s in SUBS])


def e(i):
    v = np.zeros(N, complex); v[i] = 1
    return v


def setup(eta):
    eta = np.array(eta, float)
    etaI = np.array([np.prod(eta[list(s)]) for s in SUBS])
    STAR = np.zeros((252, 252))
    for s in SUBS:
        c = tuple(x for x in range(N) if x not in s)
        STAR[POS[c], POS[s]] = sort_sign(s + c) * etaI[POS[s]]
    gens, wts, A = [], [], []
    for a, b in GL:
        X = np.zeros((N, N)); X[a, b] = eta[b]; X[b, a] = -eta[a]
        gens.append(X); wts.append(eta[a] * eta[b])
        M = np.zeros((252, 252))
        for s in SUBS:
            for k, i in enumerate(s):
                for j in range(N):
                    if X[j, i] == 0 or (j in s and j != i):
                        continue
                    new = list(s); new[k] = j
                    M[POS[tuple(sorted(new))], POS[s]] += sort_sign(new) * X[j, i]
        A.append(M)
    return dict(eta=eta, etaI=etaI, STAR=STAR, gens=gens, wts=np.array(wts), A=A)


dz = [e(0) + 1j * e(1), e(2) + 1j * e(3), e(4) + 1j * e(5)]
dw = [e(6) + 1j * e(7), e(8) + 1j * e(9)]
D5f = wedge5(dz + dw)


def build(eta, seed=5):
    Sx = setup(eta)
    lam = (D5f.conj() @ Sx['STAR'] @ D5f) / (D5f.conj() @ D5f)
    lam = 1j if lam.imag > 0 else -1j
    P = (np.eye(252) + Sx['STAR'] / lam) / 2
    assert np.allclose(P @ D5f, D5f)
    rng = np.random.default_rng(seed)
    Qm, _ = np.linalg.qr(P @ (rng.normal(size=(252, 126)) + 1j * rng.normal(size=(252, 126))))
    B = Qm[:, :126]
    QF = B.conj().T @ np.diag(Sx['etaI']) @ B
    X126 = np.array([B.conj().T @ M @ B for M in Sx['A']])
    C10 = sum(w * X @ X for w, X in zip(Sx['wts'], Sx['gens']))[0, 0]
    C126 = sum(w * X @ X for w, X in zip(Sx['wts'], X126))[0, 0].real
    CR = {'54': 20, '1050': 36, '4125': 48, '2772': 60}
    KAP = {R: (C10 * v / 9 - 2 * C126) / 2 for R, v in CR.items()}
    RS = ['54', '1050', '4125', '2772']
    LAG = {}
    for R in RS:
        poly = np.array([1.0])
        for R2 in RS:
            if R2 != R:
                poly = np.convolve(poly, np.array([1.0, -KAP[R2]])) / (KAP[R] - KAP[R2])
        LAG[R] = poly[::-1]
    return dict(Sx=Sx, lam=lam, B=B, QF=QF, X=X126, KAP=KAP, LAG=LAG, RS=RS, W=Sx['wts'])


def hessians(D):
    """h_R[j,k] = <L e_j, P_R L e_k>, L x = c0 x^T + x c0^T, via K-moments on Sym^2 (matrices in D's basis)."""
    B, QF, X, W = D['B'], D['QF'], D['X'], D['W']
    c0 = B.conj().T @ D5f
    I = np.eye(126)
    L = [np.outer(c0, I[j]) + np.outer(I[j], c0) for j in range(126)]

    def K(V):
        return np.einsum('g,gij,jk,glk->il', W, X, V, X, optimize=True)

    KL = [K(V) for V in L]
    K2L = [K(V) for V in KL]

    def gram(As, Bs):
        Bq = np.array([QF @ b @ QF.T for b in Bs]).reshape(126, -1)
        Aa = np.array(As).reshape(126, -1).conj()
        return Aa @ Bq.T

    Hn = [gram(L, L), gram(L, KL), gram(KL, KL), gram(KL, K2L)]
    hR = {}
    for R in D['RS'][:3]:
        Hr = sum(D['LAG'][R][k] * Hn[k] for k in range(4))
        hR[R] = (Hr + Hr.conj().T) / 2
        hR[R + '_herr'] = np.abs(Hr - Hr.conj().T).max() / np.abs(Hr).max()
    return hR, c0


def analyse_h(hR, label):
    Hs = [hR[R] for R in ('54', '1050', '4125')]
    for R, H_ in zip(('54', '1050', '4125'), Hs):
        ev = np.linalg.eigvalsh(H_)
        tol = 1e-9 * np.abs(ev).max()
        print(f"   {label} h_{R:4s}: Hermitian to {hR[R + '_herr']:.1e}; eigenvalues [{ev.min():+.4g}, {ev.max():+.4g}]; "
              f"#neg {(ev < -tol).sum()}, #zero {(abs(ev) <= tol).sum()}, #pos {(ev > tol).sum()}")
    scale = max(np.abs(H_).max() for H_ in Hs)

    def lmin(p):
        mu = (math.sin(p[0]) * math.cos(p[1]), math.sin(p[0]) * math.sin(p[1]), math.cos(p[0]))
        return np.linalg.eigvalsh(sum(m * H_ for m, H_ in zip(mu, Hs)))[0] / scale
    best = max(((lmin((th, ph)), (th, ph)) for th in np.linspace(0, math.pi, 31) for ph in np.linspace(0, 2 * math.pi, 61)))
    r = minimize(lambda p: -lmin(p), best[1], method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-14})
    print(f"   {label} max over |mu| = 1 of lambda_min(sum mu h)/max|h| = {lmin(r.x):+.5f}")
    tr = np.array([np.trace(H_).real for H_ in Hs])
    Gm = np.array([[np.trace(a @ b).real for b in Hs] for a in Hs])
    alpha = np.linalg.solve(Gm, -tr)
    Z = np.eye(126) + sum(a * H_ for a, H_ in zip(alpha, Hs))
    print(f"   {label} dual certificate Z = 1 + sum alpha h: alpha {np.array2string(alpha, precision=4)}, "
          f"lambda_min(Z) = {np.linalg.eigvalsh(Z)[0]:+.4f}, max |tr(Z h_R)| = "
          f"{max(abs(np.trace(Z @ H_)) for H_ in Hs):.1e}; Gram cond {np.linalg.cond(Gm):.3g}")
    return Hs


# ---------------------------------------------------------------- SO(6,4)
D64 = build([1] * 6 + [-1] * 4)
t1 = time.time()
h64, c0 = hessians(D64)
print(f"SO(6,4) Hessian blocks built ({time.time() - t1:.0f} s)")
H64 = analyse_h(h64, "SO(6,4)")
# ---------------------------------------------------------------- compact control
D10 = build([1] * 10)
h10, _ = hessians(D10)
H10 = analyse_h(h10, "SO(10) ")
# 'exactly when': for each R, is h_R nonzero on the common kernel of the other two (compact)?
print("   compact control, necessity of 'lambda_2772 < min others' (local): h_R on ker of the other two h's")
for i, R in enumerate(('54', '1050', '4125')):
    others = [H10[j] for j in range(3) if j != i]
    Kmat = null_space(np.vstack(others), rcond=1e-9)
    if Kmat.shape[1] == 0:
        print(f"      {R}: common kernel of the other two is trivial")
        continue
    hr = Kmat.conj().T @ H10[i] @ Kmat
    evr = np.linalg.eigvalsh((hr + hr.conj().T) / 2)
    print(f"      {R}: common kernel of the others dim {Kmat.shape[1]}; h_{R} there: max eigenvalue {evr.max():+.4g}"
          f" -> lambda_{R} < lambda_2772 alone destabilises D5: {evr.max() > 1e-8}")

# ---------------------------------------------------------------- holomorphic quartic I4 = tr(Phi eta Phi eta)
eta = D64['Sx']['eta']
SUB4 = list(itertools.combinations(range(N), 4))


def Phi(u, v):
    """Phi_ab = sum_J u_{aJ} v_{bJ} eta^J over 4-subsets J (polarised, symmetric in u, v up to the index swap)."""
    F = np.zeros((N, N), complex)
    for J in SUB4:
        etaJ = np.prod(eta[list(J)])
        for a in range(N):
            if a in J:
                continue
            sa = sort_sign((a,) + J)
            ua = u[POS[tuple(sorted((a,) + J))]]
            for b in range(N):
                if b in J:
                    continue
                sb = sort_sign((b,) + J)
                F[a, b] += sa * sb * ua * v[POS[tuple(sorted((b,) + J))]] * etaJ
    return F


ETA = np.diag(eta)


def I4(u):
    F = Phi(u, u)
    return np.trace(F @ ETA @ F @ ETA)


B64 = D64['B']
rng = np.random.default_rng(3)
x = B64 @ (rng.normal(size=126) + 1j * rng.normal(size=126))
eps = 1e-6
Xg = D64['Sx']['A'][7]
dI = (I4(x + eps * Xg @ x) - I4(x - eps * Xg @ x)) / (2 * eps)
print(f"\nI4 invariance: dI4 along a generator / |I4| = {abs(dI) / abs(I4(x)):.1e}")
plane = wedge5([e(1), e(2), e(3), e(4), e(5)]); vvol = wedge5([e(0), e(6), e(7), e(8), e(9)])
lam = D64['lam']
sext = [w for w in (plane + 1j * vvol, plane - 1j * vvol) if np.allclose(D64['Sx']['STAR'] @ w, lam * w)][0]
dec = wedge5(dz + [e(6), e(7)]) + wedge5(dz + [e(8), e(9)])
ent = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref_s3a_entangled.npy'))
for nm, f in (('D5', D5f), ('real sextet', sext), ('decuplet S inv.', dec), ('entangled cone pt', ent)):
    q2 = np.real(f.conj() @ (D64['Sx']['etaI'] * f))
    print(f"   I4/Q2^2 at {nm:18s}: {I4(f) / q2 ** 2:+.5f}")
# expansion at D5: I4(D5 + t x) = t^2 q2(x) + t^3 q3(x) + t^4 I4(x)
q2s, q3s = [], []
for _ in range(5):
    x = B64 @ (rng.normal(size=126) + 1j * rng.normal(size=126))
    P1 = Phi(D5f, x) + Phi(x, D5f)
    P2 = Phi(x, x)
    q2s.append(abs(np.trace(P1 @ ETA @ P1 @ ETA)))
    q3s.append(abs(2 * np.trace(P1 @ ETA @ P2 @ ETA)))
print(f"   at D5 + t x: |t^2 coefficient| max {max(q2s):.2e}; |t^3 coefficient| range [{min(q3s):.3g}, {max(q3s):.3g}]"
      f"  (Phi(D5) = 0: {np.abs(Phi(D5f, D5f)).max():.1e})")

# ---------------------------------------------------------------- the entangled cone point's stabiliser algebra
Sx = D64['Sx']


def stab_basis(form, Sx_):
    cols = [M @ form for M in Sx_['A']]
    Mt = np.array([np.concatenate([c.real, c.imag]) for c in cols]).T
    ns = null_space(Mt, rcond=1e-10)
    return ns                                            # 45 x d


def algebra_report(form, Sx_, label):
    ns = stab_basis(form, Sx_)
    d = ns.shape[1]
    mats = [sum(ns[i, k] * Sx_['gens'][i] for i in range(45)) for k in range(d)]
    flat = np.array([m.reshape(-1) for m in mats]).T        # 100 x d
    def coords_(m):
        cc, *_ = np.linalg.lstsq(flat, m.reshape(-1), rcond=None)
        assert np.allclose(flat @ cc, m.reshape(-1), atol=1e-9)
        return cc
    ad = np.zeros((d, d, d))
    for i in range(d):
        for j in range(d):
            ad[i][:, j] = coords_(mats[i] @ mats[j] - mats[j] @ mats[i])
    Kill = np.array([[np.trace(ad[i] @ ad[j]) for j in range(d)] for i in range(d)])
    evk = np.linalg.eigvalsh((Kill + Kill.T) / 2)
    comm = np.array([ad[i][:, j] for i in range(d) for j in range(d)]).T
    der = np.linalg.matrix_rank(comm, tol=1e-8)
    # commutant of ad(h) in End(h (x) C)
    rows = []
    for i in range(d):
        rows.append(np.kron(ad[i], np.eye(d)) - np.kron(np.eye(d), ad[i].T))
    cdim = null_space(np.vstack(rows), rcond=1e-9).shape[1]
    # action on R^10: fixed vectors and commutant
    fix = null_space(np.vstack(mats), rcond=1e-9).shape[1]
    rows10 = [np.kron(m, np.eye(10)) - np.kron(np.eye(10), m.T) for m in mats]
    c10 = null_space(np.vstack(rows10), rcond=1e-9).shape[1]
    # compact part = h cap k (rotations inside the blocks)
    kidx = [i for i, (a, b) in enumerate(GL) if (a < 6) == (b < 6)]
    nk = np.linalg.matrix_rank(ns[kidx, :], tol=1e-9) if Sx_['eta'].min() < 0 else d
    hk = d - np.linalg.matrix_rank(ns[[i for i in range(45) if i not in kidx], :], tol=1e-9)
    print(f"   {label}: dim {d}; Killing form signature (+{(evk > 1e-8).sum()}, -{(evk < -1e-8).sum()}, 0:{(abs(evk) <= 1e-8).sum()});"
          f" [h,h] dim {der}; commutant of ad h in End(h_C) dim {cdim}; on R^10: fixed vectors {fix}, commutant dim {c10};"
          f" dim(h cap k) {hk}")
    return d


print("\nstabiliser algebras")
algebra_report(ent, Sx, "SO(6,4), entangled cone point")
algebra_report(D5f, Sx, "SO(6,4), D5 (control: su(3,2))")
Sx10 = D10['Sx']
lam10 = D10['lam']
# compact analogue: the same weight-vector construction with Euclidean gammas
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0]); I2 = np.eye(2)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m_ in ms:
        out = np.kron(out, m_)
    return out


GE = []
for k in range(5):
    GE.append(kron(*([s3] * k + [s1] + [I2] * (4 - k))))
    GE.append(kron(*([s3] * k + [s2] + [I2] * (4 - k))))
Hd = [np.real(np.diag(kron(*([I2] * k + [s3] + [I2] * (4 - k))))) / 2 for k in range(5)]
chir = np.prod(np.array([2 * hh for hh in Hd]), axis=0)
found = None
for epsc in (1, -1):
    M = np.vstack([np.kron(GE[a].T, np.eye(32)) - epsc * np.kron(np.eye(32), GE[a].T) for a in range(N)])
    u, sv, vh = np.linalg.svd(M)
    if sv[-1] < 1e-9:
        Cm = vh[-1].conj().reshape(32, 32, order='F')
        for ch in (1, -1):
            idx = [n for n in range(32) if chir[n] == ch]
            def bilE(psi):
                out = np.zeros(252, complex)
                for s in SUBS:
                    MM = np.eye(32, dtype=complex)
                    for a in s:
                        MM = MM @ GE[a]
                    out[POS[s]] = psi @ Cm @ MM @ psi
                return out
            wts = {n: tuple(Hd[k][n] for k in range(5)) for n in idx}
            for n1, n2 in itertools.combinations(idx, 2):
                x1, x2 = wts[n1], wts[n2]
                if abs(x1[3] + x1[4]) > 1e-9 or abs(x2[3] + x2[4]) > 1e-9:
                    continue
                if np.allclose(x1[3:], x2[3:]) or np.allclose(x1[:3], x2[:3]):
                    continue
                v = np.zeros(32, complex); v[n1] = 1; v[n2] = 1
                F = bilE(v)
                if np.abs(F).max() > 1e-9 and np.allclose(Sx10['STAR'] @ F, lam10 * F):
                    found = F
                    break
            if found is not None:
                break
    if found is not None:
        break
if found is not None:
    algebra_report(found, Sx10, "SO(10), the analogous entangled point")
print(f"\n(done in {time.time() - T0:.0f} s)")
