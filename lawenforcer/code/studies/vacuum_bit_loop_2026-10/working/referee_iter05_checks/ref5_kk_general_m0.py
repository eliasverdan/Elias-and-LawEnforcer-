"""Referee check for ITER_05 I5-02 and sec. 4's "necessary conditions": does a gamma = 0 D5 window need a (1,1,3) when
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


def run_case(name, active, m=0.01, bound=30.0, max_iter=60, verbose=True):
    """active: list of variable names allowed to be nonzero (others fixed to 0); linear ties via 'tie'."""
    print(f"\n--- case {name}: variables {active}", flush=True)
    idx = [VARS.index(a) for a in active]
    rowsA, rowsb = [], []
    # initial test points
    pts = list(REFH.values())[1:]
    for _ in range(300):
        Zr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
        pts.append(normH(Zr + Zr.T))
    for _ in range(200):
        z = NORM @ rng.normal(size=nN)
        z /= np.linalg.norm(z)
        pts.append(normH(toM(xD5 + rng.uniform(0.05, 0.6) * z)))
    for H in pts:
        a_, b_ = test_point_row(H, m)
        rowsA.append(a_)
        rowsb.append(b_)
    psd_cuts = []
    for blk in (['a11', 'a12', 'a22'], ['s11', 's12', 's22']):
        if all(x in active for x in blk):
            for th in np.linspace(0, np.pi, 13, endpoint=False):
                psd_cuts.append((blk, np.array([np.cos(th), np.sin(th)])))
    blk13 = ['b11', 'b12', 'b13', 'b22', 'b23', 'b33']
    if all(x in active for x in blk13):
        for vv in list(np.eye(3)) + [np.array([1, 1, 0]) / np.sqrt(2), np.array([1, -1, 0]) / np.sqrt(2),
                                     np.array([1, 0, 1]) / np.sqrt(2), np.array([1, 0, -1]) / np.sqrt(2),
                                     np.array([0, 1, 1]) / np.sqrt(2), np.array([0, 1, -1]) / np.sqrt(2)]:
            psd_cuts.append((blk13, vv))
        for _ in range(40):
            vv = rng.normal(size=3)
            psd_cuts.append((blk13, vv / np.linalg.norm(vv)))
    loc_cuts = []
    best_val, best_k = None, None
    history = []
    for it in range(max_iter):
        A = [np.array(r)[idx] for r in rowsA]
        bvec = list(rowsb)
        for (blk, vv) in psd_cuts:
            row = np.zeros(NV)
            if len(blk) == 3 and blk[0] in ('a11', 's11'):
                row[VARS.index(blk[0])] = -vv[0] ** 2
                row[VARS.index(blk[1])] = -2 * vv[0] * vv[1]
                row[VARS.index(blk[2])] = -vv[1] ** 2
            else:
                M3 = np.outer(vv, vv)
                pairs = {'b11': (0, 0), 'b12': (0, 1), 'b13': (0, 2), 'b22': (1, 1), 'b23': (1, 2), 'b33': (2, 2)}
                for nm, (i, j) in pairs.items():
                    row[VARS.index(nm)] = -(M3[i, j] * (1 if i == j else 2))
            A.append(row[idx])
            bvec.append(0.0)
        for zc in loc_cuts:
            # z^T (Hq - sum k Hv) z >= m z^T Hmu z   ->   sum_v k_v z^T Hv z <= z^T Hq z - m z^T Hmu z
            row = np.array([zc @ Hfeat[v] @ zc for v in range(NV)])
            A.append(row[idx])
            bvec.append(zc @ Hq @ zc - m * (zc @ Hmu @ zc))
        cobj = fD5[idx]
        diag_like = {'a11', 'a22', 'b11', 'b22', 'b33', 's11', 's22', 'c3'}
        bnds = [((0.0, bound) if VARS[i] in diag_like else (-bound, bound)) for i in idx]
        res = linprog(cobj, A_ub=np.array(A), b_ub=np.array(bvec), bounds=bnds, method='highs')
        if res.status == 2:
            print(f"   iter {it}: LP INFEASIBLE -> no window (certificate)")
            return 'infeasible', None, None
        if res.status != 0:
            print(f"   iter {it}: LP status {res.status} {res.message}")
            return 'lp-error', None, None
        k = np.zeros(NV)
        k[idx] = res.x
        val = res.fun
        history.append(val)
        # cut generation
        new = 0
        K1, K13, Ks, c3 = Kmats(k)
        for blk, Km in ((['a11', 'a12', 'a22'], K1), (['s11', 's12', 's22'], Ks)):
            if all(x in active for x in blk):
                lam, U = np.linalg.eigh(Km)
                if lam[0] < -1e-9:
                    psd_cuts.append((blk, U[:, 0]))
                    new += 1
        if all(x in active for x in blk13):
            lam, U = np.linalg.eigh(K13)
            if lam[0] < -1e-9:
                psd_cuts.append((blk13, U[:, 0]))
                new += 1
        if 'c3' in active and k[VARS.index('c3')] < -1e-12:
            pass   # c3 bounded below by its own bound row
        Hk = hess_Q(k) - m * Hmu
        lam, U = np.linalg.eigh(Hk)
        if lam[0] < -1e-9:
            loc_cuts.append(U[:, 0])
            new += 1
        if new == 0:
            gm = global_min(k, nrand=24)
            qd5 = 1 - k @ fD5
            viol = [(fv, H) for fv, H in gm if fv < qd5 - 1e-9 + 0 * fv]
            # also enforce the margin: test the found low points as rows
            added = 0
            for fv, H in gm[:12]:
                a_, b_ = test_point_row(H, m)
                if a_[idx] @ res.x > b_ + 1e-10:
                    rowsA.append(a_)
                    rowsb.append(b_)
                    added += 1
            new += added
            if verbose:
                print(f"   iter {it}: LP W(D5) = {val:.6f}; local/PSD ok; global search: min Qhat {gm[0][0]:+.6f} vs "
                      f"Qhat(D5) {qd5:+.6f}; {added} new test points", flush=True)
        elif verbose:
            print(f"   iter {it}: LP W(D5) = {val:.6f}; {new} new local/PSD cuts", flush=True)
        if val >= 1 - 1e-9:
            print(f"   LP optimum {val:.6f} >= 1: no window (certificate: every cut is a necessary condition)")
            # binding constraints (dual values) of the final LP
            mg = -np.asarray(res.ineqlin.marginals)
            nT, nP = len(rowsA), len(psd_cuts)
            labels = ([f"test point {list(REFH.keys())[1:][i]}" if i < len(REFH) - 1 else
                       ("random test point" if i < len(REFH) - 1 + 300 else
                        ("near-D5 test point" if i < len(REFH) - 1 + 500 else "found test point"))
                       for i in range(nT)] + [f"PSD cut {psd_cuts[i][0][0][0]}-block" for i in range(nP)] +
                      [f"local cut {i}" for i in range(len(loc_cuts))])
            order = np.argsort(-mg)
            print("   binding constraints (dual value > 1e-9):")
            for j in order[:12]:
                if mg[j] <= 1e-9:
                    break
                extra = ""
                if j >= nT + nP:
                    zc = NORM @ loc_cuts[j - nT - nP]
                    Zc = toM(zc)
                    fS = np.linalg.norm(P_S(Zc)) ** 2 / np.linalg.norm(Zc) ** 2
                    # weight on the charge direction e_R e_R ~ D5 with SU(2) index flipped, and on colour directions
                    Dz = P_D(Zc)
                    t4z = t4(Dz)
                    lep_dn = np.linalg.norm(t4z[LEP, DN, LEP, DN]) ** 2 + 2 * np.linalg.norm(t4z[LEP, UP, LEP, DN]) ** 2
                    col = sum(np.linalg.norm(t4z[I, :, LEP, :]) ** 2 + np.linalg.norm(t4z[LEP, :, I, :]) ** 2
                              for I in range(3))
                    extra = (f"  [z: S-fraction {fS:.3f}; lepton-down (charge) weight {lep_dn / np.linalg.norm(Zc) ** 2:.3f};"
                             f" colour-lepton weight {col / np.linalg.norm(Zc) ** 2:.3f}]")
                print(f"      {labels[j]:28s} dual {mg[j]:.4f}{extra}")
            print("   k at the LP optimum: " + ", ".join(f"{VARS[i]} {k[i]:+.4f}" for i in range(NV) if abs(k[i]) > 1e-7))
            return 'no-window', val, k
        if new == 0:
            best_val, best_k = val, k
            break
    if best_k is None:
        print(f"   stopped after {max_iter} iterations without convergence; last LP value {history[-1]:.6f}")
        return 'unconverged', history[-1], k
    return 'window', best_val, best_k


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


results = {}
# Case A: H H^dagger copies with c3 (ties: a11 = a12 = a22 = c1, b11 = b12 = b22 = c13, s11 = s12 = s22 = d)
# implemented by restricting to tied variables through a change of variables: use a wrapper LP over (c1, c13, d, c3)


def run_tied(name, use_c3, m=0.01, max_iter=40):
    print(f"\n--- case {name}: H H^dagger copies (c1, c13, d{', c3' if use_c3 else ''})", flush=True)
    T = np.zeros((NV, 4))
    for nm in ('a11', 'a12', 'a22'):
        T[VARS.index(nm), 0] = 1
    for nm in ('b11', 'b12', 'b22'):
        T[VARS.index(nm), 1] = 1
    for nm in ('s11', 's12', 's22'):
        T[VARS.index(nm), 2] = 1
    T[VARS.index('c3'), 3] = 1
    nvar = 4 if use_c3 else 3
    T = T[:, :nvar]
    rowsA, rowsb = [], []
    pts = list(REFH.values())[1:]
    for _ in range(300):
        Zr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
        pts.append(normH(Zr + Zr.T))
    for _ in range(200):
        z = NORM @ rng.normal(size=nN)
        z /= np.linalg.norm(z)
        pts.append(normH(toM(xD5 + rng.uniform(0.05, 0.6) * z)))
    for H in pts:
        a_, b_ = test_point_row(H, m)
        rowsA.append(a_ @ T)
        rowsb.append(b_)
    loc = []
    for it in range(max_iter):
        A = list(rowsA)
        bvec = list(rowsb)
        for zc in loc:
            row = np.array([zc @ Hfeat[v] @ zc for v in range(NV)]) @ T
            A.append(row)
            bvec.append(zc @ Hq @ zc - m * (zc @ Hmu @ zc))
        res = linprog(fD5 @ T, A_ub=np.array(A), b_ub=np.array(bvec), bounds=[(0, 30)] * nvar, method='highs')
        if res.status == 2:
            print(f"   iter {it}: LP INFEASIBLE -> no window")
            return 'infeasible', None, None
        k = T @ res.x
        Hk = hess_Q(k) - m * Hmu
        lam, U = np.linalg.eigh(Hk)
        new = 0
        if lam[0] < -1e-9:
            loc.append(U[:, 0])
            new += 1
        else:
            gm = global_min(k, nrand=20)
            for fv, H in gm[:10]:
                a_, b_ = test_point_row(H, m)
                if (a_ @ T) @ res.x > b_ + 1e-10:
                    rowsA.append(a_ @ T)
                    rowsb.append(b_)
                    new += 1
        print(f"   iter {it}: LP W(D5) = {res.fun:.6f}  (c1, c13, d{', c3' if use_c3 else ''}) = {np.round(res.x, 5)};"
              f" {new} new cuts", flush=True)
        if res.fun >= 1 - 1e-9:
            print(f"   LP optimum {res.fun:.6f} >= 1: no window")
            return 'no-window', res.fun, k
        if new == 0:
            return 'window', res.fun, k
    return 'unconverged', res.fun, k


print("\n=== margin m = 0 (non-strict): an LP optimum >= 1 then excludes every window, strict or marginal ===")
stA = run_tied('A0 (control: H H^dagger copies with the (1,1,3))', True, m=0.0)
results['A0'] = stA
check("K5' control A0 (m = 0): with the (1,1,3) the H H^dagger optimum is the U(8) value 7/8",
      stA[0] == 'window' and abs(stA[1] - 0.875) < 1e-6, f"{stA[0]}, {stA[1]}")
stB = run_tied('B0 (H H^dagger copies, no (1,1,3))', False, m=0.0)
results['B0'] = stB
check("K6' control B0 (m = 0): without the (1,1,3) the H H^dagger copies give no window", stB[0] in ('no-window', 'infeasible'),
      f"{stB[0]}, {stB[1]}")
allK = ['a11', 'a12', 'a22', 'b11', 'b12', 'b13', 'b22', 'b23', 'b33', 's11', 's12', 's22']
stD = run_case('D0 (general (15,1,1) x2 + (15,1,3) x3 + singlets x2, NO (1,1,3))', allK, m=0.0)
results['D0'] = stD
stD2 = run_case('D0 with variable bounds 100 (bound-insensitivity)', allK, m=0.0, bound=100.0)
results['D0b'] = stD2
stE = run_case('E0 (general (15,1,1) x2 + (15,1,3) x3, no singlets, NO (1,1,3))',
               ['a11', 'a12', 'a22', 'b11', 'b12', 'b13', 'b22', 'b23', 'b33'], m=0.0)
results['E0'] = stE
stF = run_case('F0 (the (15,1,3) x3 with singlets, no (15,1,1), NO (1,1,3))',
               ['b11', 'b12', 'b13', 'b22', 'b23', 'b33', 's11', 's12', 's22'], m=0.0)
results['F0'] = stF
stG = run_case('G0 (general (15,1,1) x2 + singlets, no (15,1,3), WITH the (1,1,3))',
               ['a11', 'a12', 'a22', 's11', 's12', 's22', 'c3'], m=0.0)
results['G0'] = stG
check("K7 general copies of (15,1,1) x2, (15,1,3) x3 and two singlets without a (1,1,3): no gamma = 0 window "
      "(LP certificate at m = 0, insensitive to the variable bound)",
      all(results[k_][0] in ('no-window', 'infeasible') for k_ in ('D0', 'D0b', 'E0', 'F0')))
print("\nSUMMARY (LP optimum of W(D5) in units of b; a window at gamma = 0 iff < 1; margin m = 0):")
for kk, vv in results.items():
    print(f"   case {kk}: {vv[0]}, value {vv[1]}")
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
