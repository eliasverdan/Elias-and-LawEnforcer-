"""[ref5_kk_converge.py: the same machinery as ref5_kk_general.py, with margin m = 0, cutting planes run to VERIFIED
convergence (no early exit at W(D5) >= 1), row labels recorded at LP build time, and the least W(D5) reported; this
gives the least declared double trace gamma_min = W(D5) - 1 for general copies without the (1,1,3).]
Referee check for ITER_05 I5-02 and sec. 4's "necessary conditions": does a gamma = 0 D5 window need a (1,1,3) when
the heavy fields couple to ANY PS-invariant copy of their representation, not only to the su(8)-adjoint (H H^dagger)
copy?

Arena: H in Sym^2(C^8) = Delta (10,3) + S (6,1). The Hermitian bilinears of H that a heavy REAL field can couple to:
  (15,1,1) x2 : v1 = P151(Delta Delta^+), v2 = P151(S S^+)                      [K1, 2x2 PSD]
  (15,1,3) x3 : u1 = P153(Delta Delta^+), u2 = P153(Delta S^+ + S Delta^+), u3 = P153(i(Delta S^+ - S Delta^+))  [K13, 3x3]
  (1,1,1)  x2 : s1 = |Delta|^2, s2 = |S|^2                                         [Ks, 2x2]
  (1,1,3) x1  : w1 = P13(Delta Delta^+)                                            [c3 >= 0]
The H H^dagger copies are G151 = v1 + v2, G153 = u1 + u2, G13 = w1, t = s1 + s2. Tree exchange of heavy fields gives
W = sum_blocks tr(K M(H)) with K >= 0. Potential at gamma = 0 (b = 2c4 = 1, c2 = 1): V = -2t + q - W; the fixed-norm
function is Qhat = (q - W)/t^2 and a D5 window means: D5 the strict global minimum of Qhat and Qhat(D5) > 0, i.e.
W(D5) < 1.

LP by cutting planes (every cut is a valid necessary condition, so any LP optimum >= 1 certifies "no window"):
  minimise W(D5) subject to W(D5) - W(H) - (1 - q(H)) >= m mu(H) at test points H (|H| = 1), mu = 3 - q - pA - pB;
  the exact second-order condition at D5 on the 62-dim normal space (LMI, by eigenvector cuts); PSD cuts on K;
  test points added from global minimisations of Qhat at the current K.
Cases: A (control) H H^dagger copies with c3: expect a window (<= 7/8 + margin); B H H^dagger copies without c3: expect
none (the draft's theorem); C general copies with c3; D general copies WITHOUT c3, with and without the singlets.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import time

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np  # noqa: E402
from scipy.optimize import minimize, linprog  # noqa: E402

rng = np.random.default_rng(5171019)
T0 = time.time()
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


def t4(A):
    return A.reshape(4, 2, 4, 2)


def swapIJ(A):
    return t4(A).transpose(2, 1, 0, 3).reshape(8, 8)


def swapab(A):
    return t4(A).transpose(0, 3, 2, 1).reshape(8, 8)


def P_D(A):
    return 0.25 * (A + swapIJ(A) + swapab(A) + A.T)


def P_S(A):
    return 0.25 * (A - swapIJ(A) - swapab(A) + A.T)


def pieces(G):
    G4 = t4(G)
    t = np.trace(G).real
    A = np.einsum('iaja->ij', G4)
    B = np.einsum('iaib->ab', G4)
    g11 = t / 8 * np.eye(8)
    g151 = np.kron(A - t / 4 * np.eye(4), np.eye(2)) / 2
    g13 = np.kron(np.eye(4), B - t / 2 * np.eye(2)) / 4
    g153 = G - g11 - g151 - g13
    return g11, g151, g13, g153


P151 = lambda G: pieces(G)[1]
P13 = lambda G: pieces(G)[2]
P153 = lambda G: pieces(G)[3]
ip = lambda X, Y: float(np.real(np.vdot(X, Y)))

# variable layout
VARS = ['a11', 'a12', 'a22', 'b11', 'b12', 'b13', 'b22', 'b23', 'b33', 's11', 's12', 's22', 'c3']
NV = len(VARS)


def bilinears(D, S):
    DD, SS, DS = D @ D.conj().T, S @ S.conj().T, D @ S.conj().T
    v = [P151(DD), P151(SS)]
    u = [P153(DD), P153(DS + DS.conj().T), P153(1j * (DS - DS.conj().T))]
    s = [ip(D, D), ip(S, S)]
    w = P13(DD)
    return v, u, s, w


def features(H):
    """phi_v(H) such that W = sum k_v phi_v; plus q, t and the purity-distance mu (unnormalised, degree 4)."""
    D, S = P_D(H), P_S(H)
    v, u, s, w = bilinears(D, S)
    f = np.array([ip(v[0], v[0]), 2 * ip(v[0], v[1]), ip(v[1], v[1]),
                  ip(u[0], u[0]), 2 * ip(u[0], u[1]), 2 * ip(u[0], u[2]), ip(u[1], u[1]), 2 * ip(u[1], u[2]),
                  ip(u[2], u[2]),
                  s[0] ** 2, 2 * s[0] * s[1], s[1] ** 2, ip(w, w)])
    G = H @ H.conj().T
    t = np.trace(G).real
    q = np.trace(G @ G).real
    G4 = t4(G)
    A = np.einsum('iaja->ij', G4)
    B = np.einsum('iaib->ab', G4)
    mu = 3 * t ** 2 - q - np.trace(A @ A).real - np.trace(B @ B).real
    return f, q, t, mu


def Kmats(k):
    a11, a12, a22, b11, b12, b13, b22, b23, b33, s11, s12, s22, c3 = k
    K1 = np.array([[a11, a12], [a12, a22]])
    K13 = np.array([[b11, b12, b13], [b12, b22, b23], [b13, b23, b33]])
    Ks = np.array([[s11, s12], [s12, s22]])
    return K1, K13, Ks, c3


def Qhat_grad(z, k):
    """Qhat = (q - W)/t^2 and its gradient with respect to z (Z = z_re + i z_im, Delta = P_D(Z), S = P_S(Z))."""
    Z = (z[:64] + 1j * z[64:]).reshape(8, 8)
    D, S = P_D(Z), P_S(Z)
    H = D + S
    v, u, s, w = bilinears(D, S)
    K1, K13, Ks, c3 = Kmats(k)
    W = (sum(K1[i, j] * ip(v[i], v[j]) for i in range(2) for j in range(2)) +
         sum(K13[i, j] * ip(u[i], u[j]) for i in range(3) for j in range(3)) +
         sum(Ks[i, j] * s[i] * s[j] for i in range(2) for j in range(2)) + c3 * ip(w, w))
    G = H @ H.conj().T
    t = np.trace(G).real
    q = np.trace(G @ G).real
    Y1 = [K1[i, 0] * v[0] + K1[i, 1] * v[1] for i in range(2)]
    Y13 = [K13[i, 0] * u[0] + K13[i, 1] * u[1] + K13[i, 2] * u[2] for i in range(3)]
    sig = [Ks[i, 0] * s[0] + Ks[i, 1] * s[1] for i in range(2)]
    gD = 4 * (Y1[0] @ D) + 4 * (Y13[0] @ D + Y13[1] @ S - 1j * (Y13[2] @ S)) + 4 * sig[0] * D + 4 * c3 * (w @ D)
    gS = 4 * (Y1[1] @ S) + 4 * (Y13[1] @ D + 1j * (Y13[2] @ D)) + 4 * sig[1] * S
    gq = 4 * (G @ H)
    gt = 2 * H
    num = q - W
    gD_tot = (gq - gD) / t ** 2 - 2 * num * gt / t ** 3
    gS_tot = (gq - gS) / t ** 2 - 2 * num * gt / t ** 3
    g = P_D(gD_tot) + P_S(gS_tot)
    return num / t ** 2, np.concatenate([g.real.reshape(64), g.imag.reshape(64)])


# ------------------------------------------------------------------------------------------------- reference points
e4, e2 = np.eye(4), np.eye(2)
LEP, UP, DN = 3, 0, 1
eps = np.array([[0, 1], [-1, 0]], complex)
nv = lambda I, a: np.kron(e4[I], e2[a]).astype(complex)


def normH(H):
    return H / np.sqrt(np.trace(H @ H.conj().T).real)


hE = (nv(LEP, UP) + nv(0, DN)) / np.sqrt(2)
v1e, v2e = (nv(LEP, UP) + nv(0, DN)) / np.sqrt(2), (nv(1, UP) + nv(2, DN)) / np.sqrt(2)
REFH = {
    'D5': np.outer(nv(LEP, UP), nv(LEP, UP)),
    'E': np.outer(hE, hE),
    'Sinv': np.kron(np.outer(e4[LEP], e4[LEP]), np.eye(2)).astype(complex),
    'T2': np.kron(np.outer(e4[LEP], e4[LEP]) + np.outer(e4[0], e4[0]), np.outer(e2[UP], e2[UP])).astype(complex),
    'C4': np.kron(np.eye(4), np.outer(e2[UP], e2[UP])).astype(complex),
    'E2': np.outer(v1e, v1e) + np.outer(v2e, v2e),
    'I8': np.eye(8, dtype=complex),
    'colour sextet': np.kron(np.outer(e4[0], e4[1]) - np.outer(e4[1], e4[0]), eps),
    'real sextet': np.kron(np.outer(e4[LEP], e4[0]) - np.outer(e4[0], e4[LEP]), eps),
}
REFH = {k_: normH(h) for k_, h in REFH.items()}
for k_, h in REFH.items():
    assert np.allclose(h, h.T)
D5 = REFH['D5']
fD5, qD5, tD5, muD5 = features(D5)

# checks on the decomposition
worst = 0.0
for _ in range(20):
    Zr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    H = Zr + Zr.T
    D, S = P_D(H), P_S(H)
    G = H @ H.conj().T
    _, g151, g13, g153 = pieces(G)
    v, u, s, w = bilinears(D, S)
    DS = D @ S.conj().T
    worst = max(worst, np.abs(D + S - H).max(), abs(ip(D, S)), np.abs(g151 - v[0] - v[1]).max(),
                np.abs(g153 - u[0] - u[1]).max(), np.abs(g13 - w).max(), np.abs(P13(S @ S.conj().T)).max(),
                np.abs(P153(S @ S.conj().T)).max(), np.abs(P151(DS + DS.conj().T)).max(),
                np.abs(P13(DS + DS.conj().T)).max(), abs(np.trace(DS)))
check("K0 H = Delta + S orthogonally; G151 = v1 + v2, G153 = u1 + u2, G13 = w1; SS^+ has no (1,3)/(15,3) part; the "
      "cross terms have only a (15,3) part", worst < 1e-10, f"{worst:.1e}")
# gradient check
kt = rng.normal(size=NV)
z0 = rng.normal(size=128)
f0, g0 = Qhat_grad(z0, kt)
dz = rng.normal(size=128)
fd = (Qhat_grad(z0 + 1e-6 * dz, kt)[0] - Qhat_grad(z0 - 1e-6 * dz, kt)[0]) / 2e-6
check("K1 analytic gradient of Qhat against central differences", abs(fd - g0 @ dz) < 1e-6 * max(1, abs(fd)),
      f"{fd:.10f} vs {g0 @ dz:.10f}")
# Qhat_grad agrees with features()
Hs = normH(rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)))
Hs = normH(Hs + Hs.T)
f_, q_, t_, _ = features(Hs)
zH = np.concatenate([Hs.real.reshape(64), Hs.imag.reshape(64)])
check("K1b Qhat from the gradient routine equals (q - k.phi)/t^2 from the feature routine",
      abs(Qhat_grad(zH, kt)[0] - (q_ - kt @ f_) / t_ ** 2) < 1e-12)

# --------------------------------------------------------------------------- tangent geometry at D5 and Hessians
# orthonormal real basis of Sym^2(C^8) (72 real dims)
cols = []
for p in range(8):
    for qq in range(p, 8):
        for ph in (1.0, 1j):
            Bm = np.zeros((8, 8), complex)
            Bm[p, qq] += ph
            Bm[qq, p] += ph
            cols.append(Bm)
Vm = np.array([np.concatenate([b.real.reshape(64), b.imag.reshape(64)]) for b in cols]).T
Uq, sv, _ = np.linalg.svd(Vm, full_matrices=False)
SYM = Uq[:, sv > 1e-9]
check("K2 Sym^2(C^8) has real dimension 72", SYM.shape[1] == 72)
toM = lambda x: (x[:64] + 1j * x[64:]).reshape(8, 8)
xD5 = np.concatenate([D5.real.reshape(64), D5.imag.reshape(64)])
# orbit tangent: X H + H X^T, X in u(4) (x) 1 + 1 (x) u(2)
gens = []
for A in [np.eye(4)[:, [i]] @ np.eye(4)[[j], :] for i in range(4) for j in range(4)]:
    for ph in (1, 1j):
        X = ph * A - np.conj(ph) * A.T
        if np.abs(X).max() > 0:
            gens.append(np.kron(X, np.eye(2)))
for A in [np.eye(2)[:, [i]] @ np.eye(2)[[j], :] for i in range(2) for j in range(2)]:
    for ph in (1, 1j):
        X = ph * A - np.conj(ph) * A.T
        if np.abs(X).max() > 0:
            gens.append(np.kron(np.eye(4), X))
tang = []
for X in gens:
    dH = X @ D5 + D5 @ X.T
    tang.append(np.concatenate([dH.real.reshape(64), dH.imag.reshape(64)]))
Tm = np.array(tang).T
Ut, st, _ = np.linalg.svd(Tm, full_matrices=False)
ORB = Ut[:, st > 1e-9 * st[0]]
print(f"   orbit tangent dimension at D5: {ORB.shape[1]}")
excl = np.concatenate([ORB, xD5[:, None]], axis=1)
Pex = excl @ np.linalg.pinv(excl)
NB = SYM - Pex @ SYM
Un, sn, _ = np.linalg.svd(NB, full_matrices=False)
NORM = Un[:, sn > 1e-8]
check("K3 the normal space at D5 (Sym^2 minus radial minus orbit tangent) has dimension 62", NORM.shape[1] == 62,
      f"orbit {ORB.shape[1]}, normal {NORM.shape[1]}")


def feat_hat_along(z, epsvals=(-2.0, -1.0, 0.0, 1.0, 2.0), scale=0.5):
    """Quartic-polynomial coefficients of phi(D5 + e z), q, t^2, mu along a unit normal z (real 128-vector)."""
    ys = []
    for e in epsvals:
        H = toM(xD5 + scale * e * z)
        f, q, t, mu = features(H)
        ys.append(np.concatenate([f, [q, t ** 2, mu]]))
    ys = np.array(ys)
    Vd = np.vander(np.array(epsvals) * scale, 5, increasing=True)
    return np.linalg.solve(Vd, ys)      # rows: coefficients p0..p4


def second_derivs(z):
    """d^2/de^2 at 0 of f/t^2 for every feature f, and of q/t^2 and mu/t^2; plus first-order coefficients."""
    C = feat_hat_along(z)
    p0, p1, p2 = C[0], C[1], C[2]
    T0_, T1_, T2_ = C[0, NV + 1], C[1, NV + 1], C[2, NV + 1]       # t^2 = 1 + O(e^2) along normal z
    # f/t^2 to second order: (p0 + p1 e + p2 e^2)(1 - T2 e^2 ...) with T0 = 1, T1 = 0
    sec = 2 * (p2 - p0 * T2_)
    return sec, p1, (T0_, T1_)


# criticality and the Hessians on the normal space
worst_p1 = 0.0
for i in range(NORM.shape[1]):
    _, p1, (T0_, T1_) = second_derivs(NORM[:, i])
    worst_p1 = max(worst_p1, np.abs(p1).max(), abs(T0_ - 1), abs(T1_))
check("K4 D5 is a critical point of every feature (first-order coefficients vanish on all 62 normal directions)",
      worst_p1 < 1e-8, f"{worst_p1:.1e}")
nN = NORM.shape[1]
Hdiag = np.zeros((nN, NV + 3))
for i in range(nN):
    Hdiag[i] = second_derivs(NORM[:, i])[0]
HESS = np.zeros((NV + 3, nN, nN))
for i in range(nN):
    HESS[:, i, i] = Hdiag[i]
    for j in range(i + 1, nN):
        sp = second_derivs((NORM[:, i] + NORM[:, j]) / np.sqrt(2))[0]
        sm_ = second_derivs((NORM[:, i] - NORM[:, j]) / np.sqrt(2))[0]
        HESS[:, i, j] = HESS[:, j, i] = (sp - sm_) / 2
Hq, Hmu = HESS[NV], HESS[NV + 2]
Hfeat = HESS[:NV]
print(f"   Hessians on the normal space computed ({time.time() - T0:.0f} s); spectral single trace q/t^2 at D5: "
      f"eigenvalues {np.round(np.unique(np.round(np.linalg.eigvalsh(Hq), 6)), 4)}")


def hess_Q(k):
    return Hq - np.tensordot(k, Hfeat, axes=1)


# ------------------------------------------------------------------------------------------------ the LP machinery
def test_point_row(H, m):
    f, q, t, mu = features(H)
    f, q, mu = f / t ** 2, q / t ** 2, mu / t ** 2
    # k.(fD5 - f) >= (1 - q) + m mu   ->   -k.(fD5 - f) <= -(1 - q) - m mu
    return -(fD5 - f), -(1 - q) - m * mu


def global_min(k, nrand=40, extra_starts=()):
    starts = [rng.normal(size=128) for _ in range(nrand)]
    for h in list(REFH.values()) + list(extra_starts):
        for _ in range(2):
            pert = h + 0.03 * (rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)))
            starts.append(np.concatenate([pert.real.reshape(64), pert.imag.reshape(64)]))
    out = []
    for z0 in starts:
        r = minimize(Qhat_grad, z0, args=(k,), jac=True, method='L-BFGS-B',
                     options={'maxiter': 4000, 'gtol': 1e-11, 'ftol': 1e-14})
        Z = toM(r.x)
        H = normH(P_D(Z) + P_S(Z))
        out.append((r.fun, H))
    out.sort(key=lambda x: x[0])
    return out


def verify(name, k, nrand=150):
    K1, K13, Ks, c3 = Kmats(k)
    print(f"   verification of case {name}: k = " + ", ".join(f"{VARS[i]} {k[i]:+.4f}" for i in range(NV) if abs(k[i]) > 1e-9))
    eigs = [np.linalg.eigvalsh(K1).min(), np.linalg.eigvalsh(K13).min(), np.linalg.eigvalsh(Ks).min()]
    qd5 = 1 - k @ fD5
    gm = global_min(k, nrand=nrand)
    lowest = gm[0]
    f_, q_, t_, mu_ = features(lowest[1])
    Hk = hess_Q(k)
    lamN = np.linalg.eigvalsh(Hk)
    fl, ql, tl, mul = features(lowest[1])
    print(f"      K eigenvalue minima {np.round(eigs, 6)}; Qhat(D5) = {qd5:.6f} (W(D5) = {k @ fD5:.6f}); "
          f"global min over {nrand + 2 * len(REFH)} starts {lowest[0]:.6f}; its distance from the D5 orbit mu = "
          f"{mul / tl ** 2:.2e}; normal-space Hessian min eigenvalue {lamN.min():.5f}")
    return min(eigs), qd5, lowest[0], mul / tl ** 2, lamN.min()




# =====================================================================================================================
# ref5_kk_gamma.py: at a fixed cap W(D5) <= 1 + eps, MAXIMISE a strictness margin tau:
#   Qhat(H) - Qhat(D5) >= tau mu(H) at test points; Hess_N(Qhat) >= tau Hess_N(mu) at D5; K PSD.
# tau* > 0 (verified by global search) means a strict D5 fixed-norm minimum with W(D5) <= 1 + eps, hence a window for
# every gamma > eps (gamma only enters boundedness). Units b = 2 c4 = 1, so gamma = eps b = 2 eps c4.
# =====================================================================================================================
def max_margin(name, active, eps, bound=30.0, max_iter=120, tau_cap=0.05, gm_rand=24, verbose=False, tied=None):
    idx = [VARS.index(a) for a in active] if tied is None else None
    T = tied
    if tied is not None:
        nk = T.shape[1]
    else:
        nk = len(idx)

    def lift(xk):
        k = np.zeros(NV)
        if tied is None:
            k[idx] = xk
        else:
            k = T @ xk
        return k

    def proj_row(row13):
        return row13[idx] if tied is None else row13 @ T

    rowsA, rowsb = [], []
    pts = [h for h in list(REFH.values())[1:]]
    for _ in range(300):
        Zr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
        pts.append(normH(Zr + Zr.T))
    for _ in range(200):
        z = NORM @ rng.normal(size=nN)
        z /= np.linalg.norm(z)
        pts.append(normH(toM(xD5 + rng.uniform(0.05, 0.6) * z)))

    def add_point(H):
        f, q, t, mu = features(H)
        f, q, mu = f / t ** 2, q / t ** 2, mu / t ** 2
        # -k.(fD5 - f) + tau mu <= -(1 - q)
        rowsA.append(np.concatenate([-proj_row(fD5 - f), [mu]]))
        rowsb.append(-(1 - q))

    for H in pts:
        add_point(H)
    psd_cuts = []
    if tied is None:
        for blk in (['a11', 'a12', 'a22'], ['s11', 's12', 's22']):
            if all(x in active for x in blk):
                for th in np.linspace(0, np.pi, 13, endpoint=False):
                    psd_cuts.append((blk, np.array([np.cos(th), np.sin(th)])))
        blk13 = ['b11', 'b12', 'b13', 'b22', 'b23', 'b33']
        if all(x in active for x in blk13):
            for vv in list(np.eye(3)) + [np.array(u_) / np.linalg.norm(u_) for u_ in
                                         ([1, 1, 0], [1, -1, 0], [1, 0, 1], [1, 0, -1], [0, 1, 1], [0, 1, -1])]:
                psd_cuts.append((blk13, vv))
    loc_cuts = []
    diag_like = {'a11', 'a22', 'b11', 'b22', 'b33', 's11', 's22', 'c3'}
    if tied is None:
        bnds = [((0.0, bound) if VARS[i] in diag_like else (-bound, bound)) for i in idx]
    else:
        bnds = [(0.0, bound)] * nk
    bnds = bnds + [(-1.0, tau_cap)]
    converged, tau, k = False, None, None
    for it in range(max_iter):
        A = [r for r in rowsA]
        bvec = list(rowsb)
        for (blk, vv) in psd_cuts:
            row = np.zeros(NV)
            if len(blk) == 3:
                row[VARS.index(blk[0])] = -vv[0] ** 2
                row[VARS.index(blk[1])] = -2 * vv[0] * vv[1]
                row[VARS.index(blk[2])] = -vv[1] ** 2
            else:
                M3 = np.outer(vv, vv)
                pairs = {'b11': (0, 0), 'b12': (0, 1), 'b13': (0, 2), 'b22': (1, 1), 'b23': (1, 2), 'b33': (2, 2)}
                for nm, (i, j) in pairs.items():
                    row[VARS.index(nm)] = -(M3[i, j] * (1 if i == j else 2))
            A.append(np.concatenate([proj_row(row), [0.0]]))
            bvec.append(0.0)
        for zc in loc_cuts:
            row = np.array([zc @ Hfeat[v] @ zc for v in range(NV)])
            A.append(np.concatenate([proj_row(row), [zc @ Hmu @ zc]]))
            bvec.append(zc @ Hq @ zc)
        A.append(np.concatenate([proj_row(fD5), [0.0]]))       # cap
        bvec.append(1.0 + eps)
        cobj = np.zeros(nk + 1)
        cobj[-1] = -1.0
        res = linprog(cobj, A_ub=np.array(A), b_ub=np.array(bvec), bounds=bnds, method='highs')
        if res.status != 0:
            return dict(status=f'lp-{res.status}', tau=None)
        xk, tau = res.x[:-1], res.x[-1]
        k = lift(xk)
        new = 0
        if tau <= 1e-9:            # the margin LP (a relaxation) already says no strict window at this cap
            return dict(status='no-strict', tau=tau, k=k, it=it)
        K1, K13, Ks, c3 = Kmats(k)
        if tied is None:
            for blk, Km in ((['a11', 'a12', 'a22'], K1), (['s11', 's12', 's22'], Ks)):
                if all(x in active for x in blk):
                    lam, U = np.linalg.eigh(Km)
                    if lam[0] < -1e-10:
                        psd_cuts.append((blk, U[:, 0]))
                        new += 1
            if all(x in active for x in ['b11', 'b12', 'b13', 'b22', 'b23', 'b33']):
                lam, U = np.linalg.eigh(K13)
                if lam[0] < -1e-10:
                    psd_cuts.append((['b11', 'b12', 'b13', 'b22', 'b23', 'b33'], U[:, 0]))
                    new += 1
        lam, U = np.linalg.eigh(hess_Q(k) - tau * Hmu)
        for jj in range(3):
            if lam[jj] < -1e-10:
                loc_cuts.append(U[:, jj])
                new += 1
        if new == 0:
            gm = global_min(k, nrand=gm_rand)
            qd5 = 1 - k @ fD5
            for fv, H in gm[:12]:
                f_, q_, t_, mu_ = features(H)
                if fv - qd5 < tau * mu_ / t_ ** 2 - 1e-10:
                    add_point(H)
                    new += 1
        if verbose:
            print(f"      it {it}: tau {tau:.6f}, {new} new cuts", flush=True)
        if new == 0:
            converged = True
            break
    return dict(status='converged' if converged else 'unconverged', tau=tau, k=k, it=it)




# =====================================================================================================================
# ref5_kk_gamma_verify.py: upper bounds on the least W(D5) without the (1,1,3), by VERIFIED feasible couplings.
# The feasible set {K >= 0 : D5 the global fixed-norm minimum of Qhat_K} is convex (every condition is linear in K or a
# PSD condition). So if K_b (from the margin LP at the cap 1 + eps) is slightly infeasible, a convex combination
# K(lam) = (1 - lam) K_b + lam K_a with a strictly feasible K_a is feasible for lam large enough, at
# W(D5) = (1 - lam) W_b + lam W_a. K_a: the H H^dagger-aligned strict point c1 = 2.1, c13 = 1.3667 (W = 1.3, verified in
# ref5_kk_gamma run 1). Feasibility is tested by: K blocks PSD, the exact normal-space Hessian at D5 >= 0, and the
# global minimum of Qhat over 150 + 18 starts >= Qhat(D5) - 1e-9.
# =====================================================================================================================
def feasible(k, nrand=150, tol=1e-9):
    K1, K13, Ks, c3 = Kmats(k)
    mK = min(np.linalg.eigvalsh(K1).min(), np.linalg.eigvalsh(K13).min(), np.linalg.eigvalsh(Ks).min())
    hmin = np.linalg.eigvalsh(hess_Q(k)).min()
    if mK < -tol or hmin < -tol:
        return False, mK, hmin, None
    qd5 = 1 - k @ fD5
    gm = global_min(k, nrand=nrand)
    gap = gm[0][0] - qd5
    return gap > -tol, mK, hmin, gap


Ka = np.zeros(NV)
for nm in ('a11', 'a12', 'a22'):
    Ka[VARS.index(nm)] = 2.1
for nm in ('b11', 'b12', 'b22'):
    Ka[VARS.index(nm)] = 1.3666666666666667
okA, mKa, hA, gA = feasible(Ka)
print(f"\nK_a (H H^dagger-aligned, W(D5) = {Ka @ fD5:.4f}): feasible {okA}; min eig K {mKa:.1e}, Hessian min {hA:.4f}, "
      f"global gap {gA}", flush=True)
check("K12 the anchor K_a is strictly feasible (W(D5) = 1.3)", okA and hA > 1e-3)
allK = ['a11', 'a12', 'a22', 'b11', 'b12', 'b13', 'b22', 'b23', 'b33', 's11', 's12', 's22']
noS = ['a11', 'a12', 'a22', 'b11', 'b12', 'b13', 'b22', 'b23', 'b33']
best = {}
for label, act in (("general (15,1,1)x2 + (15,1,3)x3, no (1,1,3)", noS),
                   ("general (15,1,1)x2 + (15,1,3)x3 + singlets x2, no (1,1,3)", allK)):
    print(f"\n--- {label}", flush=True)
    for eps in (0.1, 0.03, 0.01):
        out = max_margin(label, act, eps, max_iter=200)
        kb = out['k']
        Wb = kb @ fD5
        okb, mKb, hb, gb = feasible(kb)
        print(f"   eps {eps}: margin LP {out['status']} after {out.get('it', 0) + 1} its, tau* {out['tau']:.5f}; K_b at "
              f"W(D5) = {Wb:.5f}: feasible {okb} (min eig K {mKb:.1e}, Hessian min {hb:.2e}, gap {gb})", flush=True)
        if okb:
            lam_ok = 0.0
        else:
            lo, hi = 0.0, 1.0
            for _ in range(14):
                mid = 0.5 * (lo + hi)
                okm, _, _, _ = feasible((1 - mid) * kb + mid * Ka, nrand=60)
                if okm:
                    hi = mid
                else:
                    lo = mid
            lam_ok = hi
        kf = (1 - lam_ok) * kb + lam_ok * Ka
        okf, mKf, hf, gf = feasible(kf, nrand=250)
        Wf = kf @ fD5
        print(f"   eps {eps}: lambda = {lam_ok:.5f} -> K at W(D5) = {Wf:.5f}: feasible {okf} over 268 starts (min eig K "
              f"{mKf:.1e}, Hessian min {hf:.2e}, global gap {gf})", flush=True)
        if okf:
            best[label] = min(best.get(label, np.inf), Wf)
            print("      couplings: " + ", ".join(f"{VARS[i]} {kf[i]:+.4f}" for i in range(NV) if abs(kf[i]) > 1e-6))
print("\nSUMMARY: verified upper bounds on the least W(D5) without the (1,1,3) (LP lower bound: 1.000)")
for label, W in best.items():
    print(f"   {label}: W(D5) <= {W:.5f}  ->  a window for every gamma > {W - 1:.5f} b = {2 * (W - 1):.5f} c4 "
          f"(H H^dagger-aligned copies need gamma > 0.25 b = c4/2)")
check("K13 with general copies and no (1,1,3), a verified window exists for some gamma < c4/2 (below the H H^dagger "
      "value)", any(W < 1.25 - 1e-6 for W in best.values()), str({k_: round(v_, 5) for k_, v_ in best.items()}))
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
