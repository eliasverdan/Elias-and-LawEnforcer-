"""S3-a (vacuum-bit loop, iteration 3), part 2: the four Hermitian quartic invariants of the 126 as projector norms,
boundedness on the null quadric, and the Hessian test at D5; for SO(6,4), with compact SO(10) as the control.

Post-hoc scoping computation, not pre-registered. Companion of s3a_quartics.py, whose run 2 counts the components of
Sym^2(126) by the Casimir: 54 + 1050 + 2772 + 4125, eigenvalues -20, -36, -48, -60 in units where C(10) = -9.

Invariants. With V = c c^T in Sym^2(126) and P_R the Casimir projectors (Lagrange polynomials in C, the eigenvalues
being distinct), J_R(c) = <V, P_R V>_eta, with <U, V>_eta = sum_ij QD_i QD_j conj(U_ij) V_ij the invariant Hermitian
form induced by Q2. Computed from the moments m_k = <V, C^k V> (k = 0..3; C self-adjoint, so two applications of C).
Every invariant Hermitian (2,2) quartic is sum_R lambda_R J_R (End_G(Sym^2) is 4-dimensional), and sum_R J_R = Q2^2.
D5 is pure, so J_R(D5) = 0 for R != 2772. G = mu_54 J_54 + mu_1050 J_1050 + mu_4125 J_4125.

Tests.
 B (boundedness, SO(6,4) only): on the null quadric {Q2 = 0} a quartic F = lambda Q2^2 + G equals G. If 0 is a
   strictly positive combination of the J-vectors (J_54, J_1050, J_4125) of null-quadric points (full rank; Stiemke),
   no G != 0 is >= 0 there: every bounded (2,2) quartic is lambda Q2^2. Holomorphic terms need G >= |kappa I| on the
   null quadric and cannot rescue it.
 H (local, at D5): G(D5 + t x) = t^2 sum_R mu_R h_R(x) + O(t^3), with h_R(x) = <P_R L x, L x>_eta, L x = c0 x^T + x c0^T.
   D5 is a local minimum of F/Q2^2 only if sum_R mu_R h_R is positive semidefinite. The best mu maximises lambda_min
   over the unit sphere (grid plus Nelder-Mead).
 S (selection, global): as B, for sampled points with Q2 > 0.
Control: the same code with eta = (+1)^10 (compact SO(10)), where every J_R >= 0, so H must find a PSD combination and S
must find no certificate.
Run log: run 1 (direct projectors, 12 Casimir applications per point) passed A1-A5 and was stopped for speed. Run 2
passed 13/13. Run 3 adds the exact dual certificate for H (a positive-definite Z with tr(Z h_R) = 0), since the grid
plus Nelder-Mead bound of run 2 is not by itself a proof.
"""
import os
import sys
import itertools
import math
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
import numpy as np                      # noqa: E402
from scipy.optimize import linprog, minimize   # noqa: E402

checks = []
T0 = time.time()
N = 10
CV = {'54': -20.0, '1050': -36.0, '4125': -48.0, '2772': -60.0}
RS = ['54', '1050', '4125']
# Lagrange coefficients: P_R(x) = sum_k LAG[R][k] x^k
LAG = {}
for R in CV:
    poly = np.array([1.0])
    for R2, c2 in CV.items():
        if R2 != R:
            poly = np.convolve(poly, np.array([1.0, -c2])) / (CV[R] - c2)      # highest power first
    LAG[R] = poly[::-1]                                                        # coefficient of x^k at index k


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


def psign(seq):
    a = list(seq)
    s = 1
    for i in range(len(a)):
        for j in range(len(a) - 1 - i):
            if a[j] > a[j + 1]:
                a[j], a[j + 1] = a[j + 1], a[j]
                s = -s
    return s


SUB5 = list(itertools.combinations(range(N), 5))
IDX5 = {s: i for i, s in enumerate(SUB5)}


def e(i):
    v = np.zeros(N, complex)
    v[i] = 1
    return v


def form_from_vectors(vecs):
    out = np.zeros(252, complex)
    for I in SUB5:
        out[IDX5[I]] = np.linalg.det(np.array([[v[i] for i in I] for v in vecs]))
    return out


def act5(X):
    M = np.zeros((252, 252))
    for I in SUB5:
        col = IDX5[I]
        for pos, i in enumerate(I):
            for j in range(N):
                if X[j, i] == 0:
                    continue
                new = list(I)
                new[pos] = j
                if len(set(new)) < 5:
                    continue
                M[IDX5[tuple(sorted(new))], col] += psign(new) * X[j, i]
    return M


def stiemke(S):
    """is 0 a strictly positive combination of rows of S, with full rank? (found, support rank, smallest weight)"""
    res = linprog(np.zeros(len(S)), A_eq=np.vstack([S.T, np.ones((1, len(S)))]),
                  b_eq=np.concatenate([np.zeros(S.shape[1]), [1.0]]), bounds=[(0, None)] * len(S), method='highs')
    if res.status != 0:
        return False, 0, 0.0, None
    sup = np.where(res.x > 1e-10)[0]
    rk = np.linalg.matrix_rank(S[sup], tol=1e-9 * np.abs(S[sup]).max())
    n = len(sup)
    res2 = linprog(np.concatenate([np.zeros(n), [-1.0]]),
                   A_eq=np.hstack([np.vstack([S[sup].T, np.ones((1, n))]), np.zeros((S.shape[1] + 1, 1))]),
                   b_eq=np.concatenate([np.zeros(S.shape[1]), [1.0]]),
                   A_ub=np.hstack([-np.eye(n), np.ones((n, 1))]), b_ub=np.zeros(n),
                   bounds=[(0, None)] * n + [(None, None)], method='highs')
    return True, rk, (-res2.fun if res2.status == 0 else 0.0), sup


def analyse(ETA, label, seed):
    rng = np.random.default_rng(seed)
    print(f"\n==================== {label}: eta = diag{tuple(int(x) for x in ETA)} ====================")
    ETA5 = np.array([int(np.prod(ETA[list(s)])) for s in SUB5])
    STAR = np.zeros((252, 252))
    for I in SUB5:
        Ic = tuple(sorted(set(range(N)) - set(I)))
        STAR[IDX5[Ic], IDX5[I]] = psign(I + Ic) * ETA5[IDX5[I]]
    nneg = int((ETA < 0).sum())
    dz = [e(0) + 1j * e(1), e(2) + 1j * e(3), e(4) + 1j * e(5)]
    dw = [e(6) + 1j * e(7), e(8) + 1j * e(9)]
    D5 = form_from_vectors(dz + dw)
    lam = -1j if ((D5.conj() @ STAR @ D5) / (D5.conj() @ D5)).imag < 0 else 1j
    reps0 = [I for I in SUB5 if 0 in I]
    B = np.zeros((252, 126), complex)
    QD = np.zeros(126)
    for j, I in enumerate(reps0):
        Ic = tuple(sorted(set(range(N)) - set(I)))
        s = STAR[IDX5[Ic], IDX5[I]]
        B[IDX5[I], j] = 1 / math.sqrt(2)
        B[IDX5[Ic], j] = -lam * s / math.sqrt(2)
        QD[j] = ETA5[IDX5[I]]
    check(f"{label} A1 the 126 basis: star eigenspace containing D5, orthonormal, Q2 diagonal",
          np.allclose(STAR @ B, lam * B) and np.allclose(B.conj().T @ B, np.eye(126))
          and np.allclose(B.conj().T @ np.diag(ETA5) @ B, np.diag(QD)), f"Q2 signature ({(QD > 0).sum()}, {(QD < 0).sum()})")
    POS = QD > 0
    GENS = [(a, b) for a in range(N) for b in range(a + 1, N)]
    X126 = {}
    for (a, b) in GENS:
        X = np.zeros((N, N))
        X[a, b] = ETA[b]
        X[b, a] = -ETA[a]
        X126[(a, b)] = B.conj().T @ act5(X) @ B
    WG = {g: ETA[g[0]] * ETA[g[1]] for g in GENS}
    W2 = np.outer(QD, QD)

    def cas(V):
        out = np.zeros_like(V)
        for g in GENS:
            Xg = X126[g]
            W = Xg @ V + V @ Xg.T
            out += WG[g] * (Xg @ W + W @ Xg.T)
        return out

    def herm(U, V):
        return np.sum(W2 * U.conj() * V)

    U = rng.normal(size=(126, 126)) + 1j * rng.normal(size=(126, 126))
    U = U + U.T
    Vt = rng.normal(size=(126, 126)) + 1j * rng.normal(size=(126, 126))
    Vt = Vt + Vt.T
    a1, a2 = herm(U, cas(Vt)), herm(cas(U), Vt)
    check(f"{label} A2 the Casimir is self-adjoint for the induced form on Sym^2", abs(a1 - a2) < 1e-9 * abs(a1))

    def Jvec(c):
        V = np.outer(c, c)
        CV1 = cas(V)
        CV2 = cas(CV1)
        m = [herm(V, V), herm(V, CV1), herm(CV1, CV1), herm(CV1, CV2)]
        return {R: float(np.real(sum(LAG[R][k] * m[k] for k in range(4)))) for R in CV}, \
            float(np.real(c.conj() @ (QD * c)))

    # cross-check of the moment formula against explicit projectors at one point
    c = rng.normal(size=126) + 1j * rng.normal(size=126)
    jj, qq = Jvec(c)
    V = np.outer(c, c)
    P = {}
    for R in CV:
        out = V
        for R2, c2 in CV.items():
            if R2 != R:
                out = (cas(out) - c2 * out) / (CV[R] - c2)
        P[R] = out
    direct = {R: float(np.real(herm(V, P[R]))) for R in CV}
    check(f"{label} A3 moment formula = explicit projectors; sum_R J_R = Q2^2; projectors sum to 1",
          all(abs(jj[R] - direct[R]) < 1e-8 * max(1, abs(direct[R])) for R in CV)
          and abs(sum(jj.values()) - qq ** 2) < 1e-8 * max(1, qq ** 2) and np.allclose(sum(P.values()), V))
    c0 = B.conj().T @ D5
    jD5, q2D5 = Jvec(c0)
    check(f"{label} A4 D5 is pure: J_2772 = Q2^2, the other three vanish",
          abs(jD5['2772'] / q2D5 ** 2 - 1) < 1e-9 and all(abs(jD5[R]) < 1e-9 * q2D5 ** 2 for R in RS),
          f"Q2(D5) = {q2D5:.4g}")
    plane = form_from_vectors([e(1), e(2), e(3), e(4), e(5)])
    vvol = form_from_vectors([e(0), e(6), e(7), e(8), e(9)])
    sext = [w for w in (plane + 1j * vvol, plane - 1j * vvol, plane + vvol, plane - vvol)
            if np.allclose(STAR @ w, lam * w)][0]
    dec = form_from_vectors(dz + [e(6), e(7)]) + form_from_vectors(dz + [e(8), e(9)])
    print("   J_R/Q2^2 at the competitors (54, 1050, 4125 | 2772):")
    for nm, w in (('real sextet', sext), ('decuplet, S invertible', dec)):
        jj, qq = Jvec(B.conj().T @ w)
        print(f"      {nm:24s} Q2 {qq:+8.3f}:  " + ", ".join(f"{jj[R] / qq ** 2:+.4f}" for R in RS)
              + f" | {jj['2772'] / qq ** 2:+.4f}")
    out = {}
    # ---- B: the null quadric
    if nneg:
        t1 = time.time()
        NS = []
        while len(NS) < 500:
            c = rng.normal(size=126) + 1j * rng.normal(size=126)
            mode = rng.integers(4)
            if mode == 1:
                c = c * np.where(POS, rng.uniform(0.2, 3.0), 1.0)
            elif mode == 2:
                c = c * (rng.uniform(size=126) < rng.uniform(0.05, 0.4))
            elif mode == 3:
                c = c0 / np.linalg.norm(c0) + rng.uniform(0.0, 1.0) * c / np.linalg.norm(c)
            cp, cm = c * POS, c * (~POS)
            if np.linalg.norm(cp) < 1e-12 or np.linalg.norm(cm) < 1e-12:
                continue
            c = math.sqrt(abs(np.real(cm.conj() @ (QD * cm)) / np.real(cp.conj() @ (QD * cp)))) * cp + cm
            c = c / np.linalg.norm(c)
            jj, qq = Jvec(c)
            NS.append([jj[R] for R in RS])
        NS = np.array(NS)
        found, rk, wmin, sup = stiemke(NS)
        print(f"   B: {len(NS)} null-quadric points ({time.time() - t1:.0f} s): 0 a strictly positive combination of "
              f"their (J_54, J_1050, J_4125): {found}; support {0 if sup is None else len(sup)} points, rank {rk}, "
              f"smallest weight {wmin:.3g}")
        if found:
            for i in sup[:6]:
                print("      certificate point:", np.array2string(NS[i], precision=5))
        frac = {R: float(np.mean(NS[:, k] < 0)) for k, R in enumerate(RS)}
        print("      fraction of null-quadric points with J_R < 0:", ", ".join(f"{R} {v:.2f}" for R, v in frac.items()))
        out['B'] = found and rk == 3 and wmin > 1e-9
    # ---- H: the Hessian at D5
    t1 = time.time()
    Ls, CLs, C2Ls = [], [], []
    for j in range(126):
        x = np.zeros(126, complex)
        x[j] = 1
        Lj = np.outer(c0, x) + np.outer(x, c0)
        C1 = cas(Lj)
        Ls.append(Lj)
        CLs.append(C1)
        C2Ls.append(cas(C1))
    w = W2.reshape(-1)
    A0 = np.array([M.reshape(-1) for M in Ls])
    A1 = np.array([M.reshape(-1) for M in CLs])
    A2 = np.array([M.reshape(-1) for M in C2Ls])
    G0 = (A0.conj() * w) @ A0.T
    G1 = (A0.conj() * w) @ A1.T
    G2 = (A1.conj() * w) @ A1.T
    G3 = (A1.conj() * w) @ A2.T
    Gk = [G0, G1, G2, G3]
    Hm = {}
    for R in RS:
        Hraw = sum(LAG[R][k] * Gk[k] for k in range(4))
        Hm[R] = (Hraw + Hraw.conj().T) / 2
        herr = np.abs(Hraw - Hraw.conj().T).max() / np.abs(Hraw).max()
        ev = np.linalg.eigvalsh(Hm[R])
        tol = 1e-9 * np.abs(ev).max()
        print(f"   H: h_{R:4s} (Hermitian to {herr:.1e}): eigenvalues min {ev.min():+.4g}, max {ev.max():+.4g}; "
              f"#neg {int((ev < -tol).sum())}, #zero {int((abs(ev) <= tol).sum())}, #pos {int((ev > tol).sum())}")
    print(f"      (built in {time.time() - t1:.0f} s)")
    Hs = [Hm[R] for R in RS]
    scale = max(np.abs(h).max() for h in Hs)

    def lmin_angles(p):
        mu = (math.sin(p[0]) * math.cos(p[1]), math.sin(p[0]) * math.sin(p[1]), math.cos(p[0]))
        return np.linalg.eigvalsh(sum(m * h for m, h in zip(mu, Hs)))[0] / scale

    best = (-np.inf, None)
    for th in np.linspace(0, math.pi, 41):
        for ph in np.linspace(0, 2 * math.pi, 81):
            v = lmin_angles((th, ph))
            if v > best[0]:
                best = (v, (th, ph))
    r = minimize(lambda p: -lmin_angles(p), best[1], method='Nelder-Mead',
                 options={'xatol': 1e-10, 'fatol': 1e-15, 'maxiter': 4000})
    p = r.x
    mu_best = np.array((math.sin(p[0]) * math.cos(p[1]), math.sin(p[0]) * math.sin(p[1]), math.cos(p[0])))
    lbest = lmin_angles(p)
    print(f"   H: max over |mu| = 1 of lambda_min(sum mu_R h_R)/max|h| = {lbest:+.4g} at mu (54, 1050, 4125) = "
          f"{np.array2string(mu_best, precision=4)}")
    out['H'] = lbest
    # dual certificate (run 3): Z positive definite with tr(Z h_R) = 0 for all R excludes every nonzero PSD
    # combination (tr(Z sum mu h) = 0 with Z > 0 forces sum mu h = 0, hence mu = 0 when the h_R are independent)
    trh = np.array([np.trace(hh).real for hh in Hs])
    Gram = np.array([[np.trace(a @ b).real for b in Hs] for a in Hs])
    alpha = np.linalg.solve(Gram, -trh)
    Z = np.eye(126) + sum(a_ * hh for a_, hh in zip(alpha, Hs))
    zmin = np.linalg.eigvalsh(Z)[0]
    resid = max(abs(np.trace(Z @ hh).real) for hh in Hs) / max(np.abs(np.trace(hh)) + np.linalg.norm(hh) for hh in Hs)
    print(f"   H dual: tr h_R = {np.array2string(trh, precision=4)}; Gram condition {np.linalg.cond(Gram):.3g}; "
          f"Z = 1 + sum alpha_R h_R with alpha = {np.array2string(alpha, precision=4)}: lambda_min(Z) = {zmin:+.4g}, "
          f"max |tr(Z h_R)| (relative) = {resid:.1e}")
    out['Hdual'] = zmin > 1e-6 and resid < 1e-10 and np.linalg.cond(Gram) < 1e8
    # ---- S: points with Q2 > 0
    t1 = time.time()
    SP = []
    while len(SP) < 500:
        c = rng.normal(size=126) + 1j * rng.normal(size=126)
        if rng.uniform() < 0.5:
            c = c0 / np.linalg.norm(c0) + rng.uniform(0.02, 1.0) * c / np.linalg.norm(c)
        jj, qq = Jvec(c)
        if qq > 0:
            SP.append(np.array([jj[R] for R in RS]) / np.linalg.norm(c) ** 4)
    SP = np.array(SP)
    found2, rk2, wmin2, sup2 = stiemke(SP)
    print(f"   S: {len(SP)} points with Q2 > 0 ({time.time() - t1:.0f} s): 0 a strictly positive combination of their "
          f"J-vectors: {found2}; rank {rk2}, smallest weight {wmin2:.3g}; min J_R over them: "
          + ", ".join(f"{R} {SP[:, k].min():+.3g}" for k, R in enumerate(RS)))
    out['S'] = found2 and rk2 == 3 and wmin2 > 1e-9
    return out


res64 = analyse(np.array([1] * 6 + [-1] * 4), "SO(6,4)", 171026)
res10 = analyse(np.ones(10), "SO(10) control", 171027)
print("\n==================== verdicts ====================")
check("C1 control (compact SO(10)): a positive-semidefinite Hessian combination exists at the SU(5) singlet",
      res10['H'] > -1e-9, f"max lambda_min = {res10['H']:+.3g}")
check("C2 control (compact SO(10)): no certificate on Q2 > 0 (the J_R are all >= 0 there)", not res10['S'])
check("B1 SO(6,4): no nonzero D5-vanishing quartic is >= 0 on the null quadric, so every bounded (2,2) quartic is "
      "lambda Q2^2", res64.get('B', False))
check("H1 SO(6,4): no combination has a positive-semidefinite Hessian at D5", res64['H'] < -1e-6,
      f"max lambda_min = {res64['H']:+.3g}")
check("H2 SO(6,4): exact dual certificate for H1 (a positive-definite Z with tr(Z h_R) = 0 for every R)",
      res64['Hdual'])
check("C3 control (compact SO(10)): no such dual certificate (the h_R are PSD and nonzero)", not res10['Hdual'])
check("S1 SO(6,4): no nonzero D5-vanishing quartic is >= 0 on the sampled points with Q2 > 0", res64['S'])
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
