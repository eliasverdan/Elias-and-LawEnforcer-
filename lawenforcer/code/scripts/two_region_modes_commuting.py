"""Two-region (tag modes): the commuting reduction.

[D_in, P] = 0 is the condition in both variants (O1: D_out = D_in + M P; O2: D_out = M P).
  * P_a = D_E(0, 1_8):  [D_E(0,H), P_a] = 0  <=>  H real symmetric.  Joint modes (T v, +-T v)/sqrt2 per eigenvector
    H v = h v:  (m_in, m_out) = (h, h+M) [O1] or (h, M) [O2] and the mirror (-h, -h-M) / (-h, -M).  L sector: 0 both sides.
  * P_a(U) = D_E(0, U U^T):  commutes <=> H = U K U^T with K real symmetric;  exact U(8) covariance
    W_{P_a(U)}(H) = W_{P_a}(U^dag H U^*)  (unitary on H_F commuting with J_F, constant in x).
  * P_b, P_c:  [P_b, D_E(0,H)] = 0 only for H = 0 (P_b maps L<->R, D_in lives on R x R) -> no commuting reduction.
W_1D(H) = sum over the 32 finite modes of the exact per-mode interface moment (per unit area multiply by
Lambda^3 (4 pi)^-3/2 * 2).  Fixed norm N = Tr D_in^2 = 2 sum_k h_k^2 = 2.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import time, functools, warnings
import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline
import two_region_modes_lib as ml

warnings.filterwarnings('ignore', category=RuntimeWarning)
TS = (0.3, 1.0, 3.0)
MS = (3.0, 10.0, 30.0, np.inf)
NORM = 2.0

@functools.lru_cache(maxsize=None)
def g_pair(cut, t, h, M, variant):
    """contribution of one eigenvalue h of real symmetric H: modes (h, +) and (-h, -) -> 2 x per-mode moment."""
    if h == 0.0 and np.isinf(M):
        return 0.0
    if np.isinf(M):
        if cut == 'heat':
            return 2*ml.h_inf_mode(t, h, +1)
        return 2*ml.W_inf_mode(lambda E: float(ml.B_step(t*E)), h, +1, t)
    m2 = h + M if variant == 'O1' else M
    if cut == 'heat':
        return 2*ml.h_mode(t, h, m2)
    return 2*ml.W_mode(lambda E: float(ml.B_step(t*E)), h, m2, t)

def W_real(hs, cut, t, M, variant):
    return sum(g_pair(cut, t, float(np.round(h, 13)), M, variant) for h in hs)

def eig_real(H):
    assert np.abs(H.imag).max() < 1e-12 and np.abs(H - H.T).max() < 1e-12
    return np.linalg.eigvalsh(H.real)

def cone_H(theta, sign=+1, N=NORM):
    x, y = np.cos(theta), np.sin(theta)
    H = ml.bc.composite(ml.bc.cone_X(x, y))
    return sign*ml.normalise(H, N)

def arena():
    e = np.eye(8)
    nuR = np.outer(e[6], e[6])
    # real PS rotation (SO(4)_colour x SO(2)_R): rotate colour 3 -> (3,0) mix, R1 -> (R1,R2) mix
    c4 = np.eye(4); a = 0.7; c4[[3, 3, 0, 0], [3, 0, 3, 0]] = [np.cos(a), -np.sin(a), np.sin(a), np.cos(a)]
    c2 = np.array([[np.cos(0.4), -np.sin(0.4)], [np.sin(0.4), np.cos(0.4)]])
    O = np.kron(c4, c2)
    w = (e[6] + e[1])/np.sqrt(2)          # nu_R (colour 3, R1) + d_R^(colour 0) (colour 0, R2): Schmidt rank 2
    rng = np.random.default_rng(11)
    Ar = rng.normal(size=(8, 8)); Hr = Ar + Ar.T
    Ar2 = rng.normal(size=(8, 8)); Hr2 = Ar2 + Ar2.T
    cfg = {
        'rank-one product nu_R nu_R (aligned, +)': nuR,
        'rank-one product nu_R nu_R (anti-aligned, -)': -nuR,
        'nu_R line rotated by a real PS element': O @ nuR @ O.T,
        'rank-one entangled w w^T (w real, Schmidt 2)': np.outer(w, w),
        'maximally spread +1_8/sqrt8 (aligned with P_a)': np.eye(8),
        'maximally spread -1_8/sqrt8 (anti-aligned)': -np.eye(8),
        'random real symmetric #1': Hr,
        'random real symmetric #2': Hr2,
    }
    return {k: ml.normalise(v.astype(complex), NORM) for k, v in cfg.items()}

def minimise_spectrum(cut, t, M, variant, n_starts=60, seed=0):
    """min over real symmetric H at fixed norm of W = sum_k g(h_k), sum h_k^2 = NORM/2."""
    r = np.sqrt(NORM/2)
    hs = np.linspace(-r, r, 241)
    gv = np.array([g_pair(cut, t, float(np.round(h, 13)), M, variant) for h in hs])
    sp = CubicSpline(hs, gv)
    F = lambda u: np.sum(sp(r*u/np.linalg.norm(u)))
    rng = np.random.default_rng(seed)
    best = None
    for k in range(n_starts):
        u0 = rng.normal(size=8)
        res = minimize(F, u0, method='Nelder-Mead', options={'maxiter': 6000, 'xatol': 1e-9, 'fatol': 1e-12})
        if best is None or res.fun < best.fun:
            best = res
    hstar = np.sort(r*best.x/np.linalg.norm(best.x))
    # structured candidates: k equal entries of sign s
    cands = []
    for kk in range(1, 9):
        for npos in range(kk + 1):
            c = r/np.sqrt(kk)
            h = [c]*npos + [-c]*(kk - npos) + [0.0]*(8 - kk)
            cands.append((W_real(h, cut, t, M, variant), kk, npos))
    cands.sort()
    return hstar, W_real(hstar, cut, t, M, variant), cands[:3]

if __name__ == "__main__":
    t0 = time.time()
    np.set_printoptions(linewidth=220, suppress=True)
    print(ml.provenance(__file__))
    print("Commuting reduction for P_a; N = Tr D_in^2 = %.1f; W_1D = sum over the 32 finite modes (x Lambda^3 (4pi)^-3/2 * 2 per area)\n" % NORM)

    print("=== 1. cross-check of the commuting reduction against the general-matrix exact engine (32-dim, no mode reduction) ===")
    Hc = cone_H(0.5)
    for (M, var) in ((3.0, 'O1'), (10.0, 'O2')):
        for cut in ('heat', 'step'):
            t = 1.0
            D1 = ml.D_in_of(Hc); D2 = D1 + M*ml.P_a if var == 'O1' else M*ml.P_a
            full = np.trace(ml.interface_moments(D1, D2, t, cut)[0]).real
            red = W_real(eig_real(Hc), cut, t, M, var)
            print(f"  cone theta=0.5, M={M}, {var}, {cut}, t=1: matrix engine {full:+.9f}  mode reduction {red:+.9f}  diff {full - red:+.1e}")
    # M = inf: bag engine restricted to the R sector (P_a invertible there; L sector decoupled and massless)
    R = ml.R_IDX32
    for cut in ('heat', 'step'):
        D1 = ml.D_in_of(Hc)[np.ix_(R, R)]; Pr = ml.P_a[np.ix_(R, R)]
        full = np.trace(ml.interface_moments(D1, None, 1.0, cut, bag_P=Pr)[0]).real
        red = W_real(eig_real(Hc), cut, 1.0, np.inf, 'O1')
        print(f"  cone theta=0.5, M=inf, {cut}, t=1: bag engine {full:+.9f}  mode reduction {red:+.9f}  diff {full - red:+.1e}")

    print("\n=== 2. P_a(U) covariance: W_{P_a(U)}(U K U^T) = W_{P_a}(K), K real (matrix engine, non-real H and P) ===")
    rng = np.random.default_rng(3)
    U = np.linalg.qr(rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)))[0]
    K = cone_H(0.3)
    HU = U @ K @ U.T
    for (M, var) in ((10.0, 'O1'), (10.0, 'O2')):
        D1 = ml.D_in_of(HU); PU = ml.P_aU(U); D2 = D1 + M*PU if var == 'O1' else M*PU
        full = np.trace(ml.interface_moments(D1, D2, 1.0, 'heat')[0]).real
        print(f"  M={M} {var}: W_{{P_a(U)}}(U K U^T) = {full:+.9f}   W_{{P_a}}(K) = {W_real(eig_real(K), 'heat', 1.0, M, var):+.9f}")
    print("  => the whole W landscape for P_a(U) is the P_a landscape transported by H -> U H U^T.")
    print("  SM line nu_R nu_R under P_a(U) for random U (matrix engine, M=10, O1, heat, t=1) vs the best rank-one line U e e^T U^T (e real):")
    nuR = ml.normalise(np.outer(np.eye(8)[6], np.eye(8)[6]).astype(complex), NORM)
    best_r1 = W_real(eig_real(nuR), 'heat', 1.0, 10.0, 'O1')
    for trial in range(4):
        U = np.linalg.qr(rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)))[0]
        D1 = ml.D_in_of(nuR); PU = ml.P_aU(U)
        val = np.trace(ml.interface_moments(D1, D1 + 10.0*PU, 1.0, 'heat')[0]).real
        print(f"    U #{trial}: W(nu_R nu_R; P_a(U)) = {val:+.8f}   W(U e6 e6^T U^T; P_a(U)) = {best_r1:+.8f}   excess of the SM line = {val - best_r1:+.2e}")

    print("\n=== 3. Josephson phase: W(e^{i alpha} nu_R nu_R ; P_a) (matrix engine; commuting only at alpha = 0, pi) ===")
    for M, var in ((10.0, 'O1'), (np.inf, '-')):
        row = []
        for al in np.linspace(0, np.pi, 7):
            H = np.exp(1j*al)*nuR
            if np.isinf(M):
                D1 = ml.D_in_of(H)[np.ix_(R, R)]
                v = np.trace(ml.interface_moments(D1, None, 1.0, 'heat', bag_P=ml.P_a[np.ix_(R, R)])[0]).real
            else:
                D1 = ml.D_in_of(H); v = np.trace(ml.interface_moments(D1, D1 + M*ml.P_a, 1.0, 'heat')[0]).real
            row.append(v)
        print(f"  M={M} {var} heat t=1: alpha = 0..pi (7 pts): {np.round(row, 6)}")

    print("\n=== 4. cone family X = x e4 e0^T + y e1 e1^T, natural phases: commuting only for H = +H0 (aligned) or -H0 (anti-aligned)")
    print("       eigenvalues of H0 = {x^2, y^2, xy, -xy, 0^4}; delta = x^2 y^2; theta = atan(y/x), theta=0 rank one (SM), pi/4 max spread")
    thetas = np.linspace(0, np.pi/4, 9)
    summary = {}
    for cut in ('heat', 'step'):
        for sign in (+1, -1):
            for M in MS:
                for var in (('O1', 'O2') if not np.isinf(M) else ('inf',)):
                    for t in TS:
                        Ws = np.array([W_real(eig_real(cone_H(th, sign)), cut, t, M, var if var != 'inf' else 'O1') for th in thetas])
                        imin = int(np.argmin(Ws))
                        summary[(cut, sign, M, var, t)] = (Ws, imin)
                        print(f"  {cut:4s} {'+H0' if sign > 0 else '-H0'} M={M:5} {var:3s} t={t:3.1f}: W(theta) = {np.round(Ws, 6)}  argmin theta = {thetas[imin]:.3f} "
                              f"({'RANK ONE' if imin == 0 else ('max spread' if imin == len(thetas) - 1 else 'interior')}); W(0)-W(pi/4) = {Ws[0] - Ws[-1]:+.3e}")
    print("\n  T1 on the cone (commuting sector), per (cutoff, M, variant, t): the lower of the +H0 / -H0 branches decides")
    for cut in ('heat', 'step'):
        for M in MS:
            for var in (('O1', 'O2') if not np.isinf(M) else ('inf',)):
                row = []
                for t in TS:
                    Wp, ip = summary[(cut, +1, M, var, t)]; Wm, im = summary[(cut, -1, M, var, t)]
                    allW = np.concatenate([Wp, Wm]); j = int(np.argmin(allW))
                    br = '+H0' if j < len(thetas) else '-H0'; th = thetas[j % len(thetas)]
                    row.append(f"t={t}: min on {br} theta={th:.3f} [{'T1 PASS' if th == 0 else 'T1 FAIL'}]")
                print(f"  {cut:4s} M={M:5} {var:3s}: " + " | ".join(row))

    print("\n=== 4b. cone beyond the commuting sector (matrix engine): relative phase beta of the y-term, and random X ===")
    print("       X = x e4 e0^T + y e^{i beta} e1 e1^T ; beta = 0 is the commuting +H0 branch")
    for M in (10.0, np.inf):
        for cut in ('heat', 'step'):
            for t in TS:
                for beta in (0.0, np.pi/4, np.pi/2):
                    Ws = []
                    for th in thetas[::2]:
                        H = ml.normalise(ml.bc.composite(ml.bc.cone_X(np.cos(th), np.sin(th)*np.exp(1j*beta))), NORM)
                        D1 = ml.D_in_of(H)
                        if np.isinf(M):
                            Ws.append(np.trace(ml.interface_moments(D1[np.ix_(R, R)], None, t, cut, bag_P=ml.P_a[np.ix_(R, R)])[0]).real)
                        else:
                            Ws.append(np.trace(ml.interface_moments(D1, D1 + M*ml.P_a, t, cut)[0]).real)
                    Ws = np.array(Ws); im = int(np.argmin(Ws))
                    print(f"  P_a M={M:5} O1 {cut:4s} t={t}: beta={beta:.3f}: W(theta = 0, pi/16, .., pi/4) = {np.round(Ws, 6)}  argmin theta = {thetas[::2][im]:.3f}")
    rngX = np.random.default_rng(99)
    print("  random X (fixed norm), M = 10 O1, t = 1; rank-one (theta=0, +H0) value for reference")
    for cut in ('heat', 'step'):
        ref = W_real(eig_real(cone_H(0.0, +1)), cut, 1.0, 10.0, 'O1')
        vals_r = []; vals_c = []
        for k in range(5):
            Xr = rngX.normal(size=(4, 2)); Hr_ = ml.normalise(ml.bc.composite(Xr).astype(complex), NORM)
            vals_r.append(W_real(eig_real(Hr_), cut, 1.0, 10.0, 'O1'))
            Xc = rngX.normal(size=(4, 2)) + 1j*rngX.normal(size=(4, 2)); Hc_ = ml.normalise(ml.bc.composite(Xc), NORM)
            D1 = ml.D_in_of(Hc_); vals_c.append(np.trace(ml.interface_moments(D1, D1 + 10.0*ml.P_a, 1.0, cut)[0]).real)
        print(f"   {cut}: rank-one +H0 {ref:+.6f} | random real X {np.round(vals_r, 6)} | random complex X {np.round(vals_c, 6)}")

    print("\n=== 5. linear arena, commuting (real) configurations, fixed norm ===")
    cfg = arena()
    for cut in ('heat', 'step'):
        for M in MS:
            for var in (('O1', 'O2') if not np.isinf(M) else ('inf',)):
                for t in TS:
                    vals = {k: W_real(eig_real(H), cut, t, M, var if var != 'inf' else 'O1') for k, H in cfg.items()}
                    s = "  ".join(f"{v:+.5f}" for v in vals.values())
                    print(f"  {cut:4s} M={M:5} {var:3s} t={t:3.1f}: {s}")
    print("  columns: " + " | ".join(cfg.keys()))

    print("\n=== 6. global minimum over REAL symmetric H at fixed norm (W is a symmetric function of the 8 signed eigenvalues) ===")
    for cut in ('heat', 'step'):
        for M in MS:
            for var in (('O1', 'O2') if not np.isinf(M) else ('inf',)):
                for t in TS:
                    hstar, Wstar, cands = minimise_spectrum(cut, t, M, var if var != 'inf' else 'O1', n_starts=25)
                    Wr1 = W_real([np.sqrt(NORM/2)] + [0]*7, cut, t, M, var if var != 'inf' else 'O1')
                    print(f"  {cut:4s} M={M:5} {var:3s} t={t:3.1f}: minimiser eigenvalues {np.round(hstar, 4)}  W* = {Wstar:+.6f};"
                          f" best structured (W, #nonzero, #positive) = {[(round(c[0], 6), c[1], c[2]) for c in cands]};  W(rank-one aligned) = {Wr1:+.6f}")
    print(f"\ntotal time {time.time() - t0:.1f} s")
