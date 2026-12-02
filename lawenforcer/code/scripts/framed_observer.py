# Framed observers and the complex structure: does the positive-helicity complex structure of the rotation about a frame axis
# supply the nu_R complex structure J_l?  Concrete metric modes in the observer frame, transported to the Clifford basis of
# fst_check2 by an orientation-preserving isometry on each block.  All prints prefixed '##'.
import json, itertools
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
import fst_check2 as F
from fst_check2 import Gam, chi_p, chi_m, close
import fst_check3 as F3
np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(21)
out = {}
def P(*a): print("##", *a, flush=True)
# ---------- concrete metric modes, observer n = e0 ----------
eta = np.diag([1.0, -1.0, -1.0, -1.0]); LAM = -0.5
pairs = [(m, n) for m in range(4) for n in range(m, 4)]
Bv = []
for (m, n) in pairs:
    E = np.zeros((4, 4))
    if m == n: E[m, m] = 1.0
    else: E[m, n] = E[n, m] = 1 / np.sqrt(2)
    Bv.append(E)
def vec(h): return np.array([np.trace(E @ h) for E in Bv])
def Gform(h, k): return np.trace(eta @ h @ eta @ k) + LAM * np.trace(eta @ h) * np.trace(eta @ k)
Geta = np.array([[Gform(a, b) for b in Bv] for a in Bv])
def genL(a, b):
    w = np.zeros((4, 4))
    for mu in range(4):
        for nu in range(4):
            w[mu, nu] = (1.0 if mu == a else 0.0) * eta[b, nu] - (1.0 if mu == b else 0.0) * eta[a, nu]
    return w
def rhoV(w): return np.array([vec(-(w.T @ E + E @ w)) for E in Bv]).T
Lrot = [rhoV(genL(2, 3)), rhoV(genL(3, 1)), rhoV(genL(1, 2))]           # rotations about e1, e2, e3
def hdiag(d): return np.diag(np.array(d, float))
lap = hdiag([1, 1 / 3, 1 / 3, 1 / 3])
basis = [Bv[pairs.index((1, 2))], Bv[pairs.index((1, 3))], Bv[pairs.index((2, 3))], hdiag([0, 1, -1, 0]) / np.sqrt(2), hdiag([0, 1, 1, -2]) / np.sqrt(6),
         lap / np.sqrt(Gform(lap, lap)), Bv[pairs.index((0, 1))], Bv[pairs.index((0, 2))], Bv[pairs.index((0, 3))], eta / 2]
Bc = np.array([vec(x) for x in basis]).T
Gabs = np.diag([1.0] * 6 + [-1.0] * 4)
assert np.allclose(Bc.T @ Geta @ Bc, Gabs, atol=1e-12)
Phi = np.linalg.inv(Bc)
def to_abs(X): return Phi @ X @ Bc
L_abs = [to_abs(L) for L in Lrot]
ok_so = all(np.allclose(L.T @ Gabs + Gabs @ L, 0, atol=1e-12) for L in L_abs)
ok_blk = all(np.allclose(L[:6, 6:], 0, atol=1e-12) and np.allclose(L[6:, :6], 0, atol=1e-12) for L in L_abs)
P(f"setup: rotation generators are G-antisymmetric {ok_so} and preserve V+ (+) V- {ok_blk}; basis b_0..b_4 traceless spatial (h12, h13, h23, (h11-h22)/sqrt2, (h11+h22-2h33)/sqrt6), b_5 lapse-like, b_6..b_8 shifts, b_9 conformal")
Lu = L_abs[2]                                                            # rotation about e3
evp = np.sort(np.linalg.eigvals(Lu[:6, :6]).imag); evm = np.sort(np.linalg.eigvals(Lu[6:, 6:]).imag)
P(f"       helicities of the rotation about e3 on V+: {np.round(evp, 6)}; on V-: {np.round(evm, 6)}")
# ---------- abstract Clifford data ----------
def Gamma(v): return sum(v[a] * Gam[a] for a in range(10))
def rho(X):
    A = X @ Gabs
    return 0.25 * sum(A[a, b] * Gam[a] @ Gam[b] for a in range(10) for b in range(10))
Xr = rng.normal(size=(10, 10)); Xr = (Xr - Xr.T) @ Gabs; vr = rng.normal(size=10)
P(f"       spin representation check [rho(X), Gamma(v)] = Gamma(Xv): residual {np.linalg.norm(rho(Xr) @ Gamma(vr) - Gamma(vr) @ rho(Xr) - Gamma(Xr @ vr)):.1e}")
def null_space(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M); r = int(np.sum(s > tol * s[0])); return vt[r:].conj().T
def pfaffian(A):
    n = A.shape[0]
    if n == 0: return 1.0
    tot = 0.0
    for j in range(1, n):
        idx = [k for k in range(n) if k not in (0, j)]
        tot += (-1) ** (j + 1) * A[0, j] * pfaffian(A[np.ix_(idx, idx)])
    return tot
def J_of_spinor(l):
    Mann = np.array([Gam[a] @ l for a in range(10)]).T
    Lb = null_space(Mann); assert Lb.shape[1] == 5, Lb.shape
    iso = np.linalg.norm(Lb.T @ Gabs @ Lb)
    Bf = np.hstack([Lb, Lb.conj()]); J = Bf @ np.diag([1j] * 5 + [-1j] * 5) @ np.linalg.inv(Bf)
    return J.real, np.linalg.norm(J.imag), iso
def compat(J):
    return close(J @ J, -np.eye(10)) and close(J.T @ Gabs @ J, Gabs) and np.allclose(J[:6, 6:], 0, atol=1e-9) and np.allclose(J[6:, :6], 0, atol=1e-9)
def sector(l): return int(np.round(np.real(l.conj() @ chi_p @ l))), int(np.round(np.real(l.conj() @ chi_m @ l)))
ell = F3.l_segre
Jl, imJ, iso = J_of_spinor(ell)
P(f"J_l from the nu_R line: imaginary residual {imJ:.1e}, isotropy of L {iso:.1e}, compatible and block-diagonal {compat(Jl)}, Pf(J+) = {pfaffian(Jl[:6, :6]):+.3f}, Pf(J-) = {pfaffian(Jl[6:, 6:]):+.3f}, sector (chi_+, chi_-) of l = {sector(ell)}")
ell_e = np.kron(F3.e4[3], F3.e2R[1]); Je, _, _ = J_of_spinor(ell_e)
P(f"       the e_R line (other weight of the 2_R): J+ equal {close(Je[:6, :6], Jl[:6, :6])}, J- opposite {close(Je[6:, 6:], -Jl[6:, 6:])}")
# ---------- helicity planes and the polar structures ----------
def polar_planes(L):
    d = L.shape[0]; w, U = np.linalg.eig(L); planes = []; used = np.zeros(d, bool)
    for k in np.argsort(-w.imag):
        m = w[k].imag
        if m > 1e-9:
            z = U[:, k]; x, y = z.real.copy(), z.imag.copy()
            x /= np.linalg.norm(x); y -= (y @ x) * x; y /= np.linalg.norm(y)
            R = np.outer(x, y) - np.outer(y, x)                            # R y = x, R x = -y ; L = m R on the plane
            planes.append((m, R, x, y))
    # zero plane
    Z = null_space(L); Q, _ = np.linalg.qr(Z.real if np.linalg.norm(Z.imag) < 1e-9 else np.hstack([Z.real, Z.imag]))
    Q = Q[:, :Z.shape[1]] if np.linalg.norm(Z.imag) < 1e-9 else Q[:, :2]
    R0 = np.outer(Q[:, 0], Q[:, 1]) - np.outer(Q[:, 1], Q[:, 0])
    return planes, R0, Q
Lp, Lm = Lu[:6, :6], Lu[6:, 6:]
planes_p, R0p, Q0p = polar_planes(Lp); planes_m, R0m, Q0m = polar_planes(Lm)
P(f"       V+ planes: helicities {[round(m, 6) for m, *_ in planes_p]}, zero plane spanned by {np.round(Q0p[:, 0], 3)} and {np.round(Q0p[:, 1], 3)} (b_4 = m=0 shear, b_5 = lapse-like expected)")
P(f"       V- planes: helicities {[round(m, 6) for m, *_ in planes_m]}, zero plane spanned by {np.round(Q0m[:, 0], 3)} and {np.round(Q0m[:, 1], 3)} (b_8 = longitudinal shift, b_9 = conformal expected)")
chk = close(Lp, sum(m * R for m, R, *_ in planes_p)) and close(Lm, sum(m * R for m, R, *_ in planes_m))
P(f"       L = sum_k m_k R_k on both blocks: {chk}")
def Jplus(s2, s1, s0): return s2 * planes_p[0][1] + s1 * planes_p[1][1] + s0 * R0p
def Jminus(s1, s0): return s1 * planes_m[0][1] + s0 * R0m
# ---------- FO1 ----------
res1 = []
Rref = Jminus(1, 1)
for _ in range(10):
    A = rng.normal(size=(4, 4)); A = A - A.T; Q = expm(A); Jm = Q @ Rref @ Q.T
    u = Jm @ np.eye(4)[3]                                                  # image of the conformal mode
    Ls = [L[6:, 6:] for L in L_abs]
    M = np.array([(L @ Jm - Jm @ L).ravel() for L in Ls]).T; ns = null_space(M)
    c = ns[:, 0].real if ns.shape[1] else np.zeros(3)
    cn = c / np.linalg.norm(c) if np.linalg.norm(c) else c
    res1.append((abs(u[3]), abs(np.linalg.norm(u[:3]) - 1), ns.shape[1], min(np.linalg.norm(cn - u[:3]), np.linalg.norm(cn + u[:3]))))
res1 = np.array(res1)
P(f"FO1 ten random J-: |conformal component of J-(conf)| max {res1[:, 0].max():.1e}; | |shift part| - 1 | max {res1[:, 1].max():.1e}; stabiliser dimension in so(3) {sorted(set(res1[:, 2].astype(int)))}; generator = rotation about u = J-(conf) (residual max {res1[:, 3].max():.1e})")
# ---------- FO2 ----------
cands = {}
for s2, s1, s0 in itertools.product((1, -1), repeat=3):
    J = Jplus(s2, s1, s0)
    # invariant tangent space: dJ antisymmetric with dJ J + J dJ = 0 and [dJ, Lp] = 0
    idx = [(a, b) for a in range(6) for b in range(a + 1, 6)]
    cols = []
    for (a, b) in idx:
        dJ = np.zeros((6, 6)); dJ[a, b] = 1; dJ[b, a] = -1
        cols.append(np.concatenate([(dJ @ J + J @ dJ).ravel(), (dJ @ Lp - Lp @ dJ).ravel()]))
    tdim = null_space(np.array(cols).T).shape[1]
    cands[(s2, s1, s0)] = dict(J=J, ok=bool(close(J @ J, -np.eye(6)) and close(J.T @ J, np.eye(6)) and close(J @ Lp, Lp @ J)), pf=pfaffian(J), tdim=int(tdim))
P(f"FO2 eight sign patterns (s2, s1, s0) on V+: all compatible and L_u-invariant {all(c['ok'] for c in cands.values())}; Pfaffians {[(k, round(c['pf'], 3)) for k, c in cands.items()]}; invariant tangent dimensions {sorted(set(c['tdim'] for c in cands.values()))}")
def f_obj(a, Jref):
    A = np.zeros((6, 6)); A[np.triu_indices(6, 1)] = a; A = A - A.T; Q = expm(A); J = Q @ Jref @ Q.T
    return np.linalg.norm(J @ Lp - Lp @ J) ** 2
hits = {k: 0 for k in cands}; fails = 0
for trial in range(40):
    Jref = Jplus(1, 1, 1) if trial % 2 == 0 else Jplus(1, 1, -1)
    r = minimize(f_obj, rng.normal(size=15), args=(Jref,), method="BFGS", options=dict(gtol=1e-12, maxiter=2000))
    A = np.zeros((6, 6)); A[np.triu_indices(6, 1)] = r.x; A = A - A.T; J = expm(A) @ Jref @ expm(A).T
    if r.fun < 1e-10:
        k = min(cands, key=lambda k: np.linalg.norm(J - cands[k]["J"])); hits[k] += 1 if np.linalg.norm(J - cands[k]["J"]) < 1e-4 else 0
    else: fails += 1
P(f"       forty random-start minimisations of ||[J+, L_u]||^2: converged to a candidate {sum(hits.values())}, not converged {fails}; hits per pattern {hits}")
# ---------- FO3 ----------
psgens = []
for a in range(6):
    for b in range(a + 1, 6):
        X = np.zeros((10, 10)); X[a, b] = 1; X[b, a] = -1; psgens.append(X)
for a in range(6, 10):
    for b in range(a + 1, 10):
        X = np.zeros((10, 10)); X[a, b] = 1; X[b, a] = -1; psgens.append(X)
assert all(np.allclose(X.T @ Gabs + Gabs @ X, 0) for X in psgens)
rhops = [rho(X) for X in psgens]
def stab_dims(l):
    Pl = np.eye(32) - np.outer(l, l.conj())
    A = np.array([(Pl @ r @ l) for r in rhops]).T; B = np.array([(r @ l) for r in rhops]).T
    return null_space(np.vstack([A.real, A.imag]), 1e-8).shape[1], null_space(np.vstack([B.real, B.imag]), 1e-8).shape[1]
d13, d12 = stab_dims(ell)
P(f"FO3 reference: stabiliser dimensions of the nu_R line in ps: {{X : rho(X) l in C l}} = {d13}, {{X : rho(X) l = 0}} = {d12}")
selected = None
for s0, s0m in itertools.product((1, -1), repeat=2):
    J = np.zeros((10, 10)); J[:6, :6] = Jplus(1, 1, s0); J[6:, 6:] = Jminus(1, s0m)
    Lb = null_space(J - 1j * np.eye(10)); assert Lb.shape[1] == 5
    stack = np.vstack([Gamma(Lb[:, k]) for k in range(5)]); lJ = null_space(stack, 1e-8)
    nl = lJ.shape[1]; lJv = lJ[:, 0] if nl else None
    sec = sector(lJv) if nl == 1 else None; dims = stab_dims(lJv) if nl == 1 else None
    same = (sec == sector(ell)) if nl == 1 else False
    P(f"    helicity structure (s0+, s0-) = ({s0:+d},{s0m:+d}): compatible {compat(J)}, [J, L_u] = 0 {close(J @ Lu, Lu @ J)}, Pf(J+) {pfaffian(J[:6, :6]):+.2f}, Pf(J-) {pfaffian(J[6:, 6:]):+.2f}; pure spinor line dimension {nl}, sector {sec}, stabiliser dims {dims}, same sector as nu_R: {same}")
    if same and nl == 1: selected = (s0, s0m, J, lJv)
P(f"FO3 verdict: candidates in the nu_R sector: {'exactly one, (s0+, s0-) = (%+d,%+d)' % (selected[0], selected[1]) if selected else 'none or several'}")
# ---------- FO4: the dictionary ----------
if selected:
    s0, s0m, J, lJv = selected; Jp, Jm = J[:6, :6], J[6:, 6:]
    Ru = Jm; Lquat = -planes_m[0][1] + s0m * R0m                            # same as R_u on the (longitudinal, conformal) plane, opposite on the transverse plane
    T3R = 0.5 * Ru; T3L = -0.5 * Lquat
    ok_w = close(T3L + T3R, Lm)
    TBL = (2.0 / 3.0) * Jp; Cc = Lp - 1.5 * TBL
    tr_c = np.trace(Jp @ Cc); comm = np.linalg.norm(Cc @ Jp - Jp @ Cc)
    Qem = np.zeros((10, 10)); Qem[6:, 6:] = T3L + T3R; Qem[:6, :6] = TBL
    qm = np.sort(np.linalg.eigvals(Qem[6:, 6:]).imag); qp = np.sort(np.linalg.eigvals(Qem[:6, :6]).imag)
    alt = np.trace(Jp @ (Lp - TBL))
    P(f"FO4 on V-: T_3L + T_3R = L_u|V- {ok_w} (T_3R = +R_u/2, T_3L = -L^quat_u/2 with this sign convention); on V+: C = L_u - (3/2) T_BL commutes with J+ ({comm:.1e}) and is complex-traceless (tr(J+ C) = {tr_c:.1e}); "
      f"with T_BL alone the remainder has u(1) part tr(J+ (L_u - T_BL)) = {alt:+.3f} (not traceless): L_u = T_3L + T_3R + (3/2) T_BL + C = Q_em + (1/2)(B-L) + C")
    P(f"       charges Q_em/i on V-: {np.round(qm, 4)} (transverse shifts +-1, longitudinal shift and conformal 0); on V+: {np.round(qp, 4)} (+-2/3 = B-L of the six)")
    P(f"       C on V+ in the J+-complex basis has eigenvalues/i {np.round(np.sort(np.linalg.eigvals(Cc).imag), 4)} (expected +-1, 0, 0, -+1: the Cartan element diag(1, 0, -1))")
    # neutral plane: fixed by T_3L + T_3R
    ker = null_space(T3L + T3R); P(f"       kernel of T_3L + T_3R on V- (the neutral Higgs plane): {np.round(ker.real.T, 3)} (longitudinal shift b_8 and conformal b_9 expected)")
    out.update(selected=(s0, s0m), stab=list(stab_dims(lJv)), pf=(float(pfaffian(Jp)), float(pfaffian(Jm))))
out.update(FO1=res1.tolist(), FO2=dict(tdims=[c["tdim"] for c in cands.values()], hits={str(k): v for k, v in hits.items()}, fails=fails), ref_dims=(d13, d12))
json.dump(out, open("../results/framed_observer_numbers.json", "w"), indent=1, default=str)
P("saved ../results/framed_observer_numbers.json")
