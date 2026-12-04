"""Referee r2 scratch (synthetic inputs only; no T0 point): (A) c_band / pf_decide against the sec. 1.4 formulas,
edge cases; (B) m_1* against OSC['NO']; (C) existence of the quartic eps_ijk Delta_L^i Delta_L^j Delta_L^dag k S^dag
(SU(4) contraction D^{ab} D^{cd} D*_{ac} S*_{bd}); (D) synthetic frequency of c_eff(Lambda) < 2d (the vt < 0
sign-consistency threshold under the additive allowance) on capped reconstructed synthetic points."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math, pathlib, time
SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import bau_sign_common as S
import bau_sign_controls as C
B = S.B
np = B.np
d = S.DELTA_ADD
w = B.IN['w']
mR = B.IN['mR']
t0 = time.time()

# ---- (A) band and windows ------------------------------------------------------------------------------------
def band_text(a, b):
    lo = (a / 2 - d) if a >= 0 else (2 * a - d)
    hi = (2 * b + d) if b >= 0 else (b / 2 + d)
    return lo, hi

def win_text(vt, Tb, lo, hi):
    if vt > 0:
        if not hi > 0:
            return False, None
        cmin, cmax = max(lo, 0.0), hi
    elif vt < 0:
        if not lo < 0:
            return False, None
        cmin, cmax = max(-hi, 0.0), -lo
    else:
        return False, None
    return True, (4 * cmin * w * Tb / (3 * mR) ** 2, 4 * cmax * w * Tb / (mR / 3) ** 2)

gap = 2 * math.log(S.MBAR_PL / S.LAMBDA_U) / (32 * math.pi ** 2)
cases = [0.01, 0.004, 2 * d, 0.0, -0.01, -0.06, -0.1, 0.03]
worst, nchk, bad = 0.0, 0, []
for a in cases:
    b = a + gap
    lo, hi = S.c_band(a, b)
    lt, ht = band_text(a, b)
    worst = max(worst, abs(float(lo) - lt), abs(float(hi) - ht))
    for Tb in (1e4, 1e-30):
        for sgn in (1, -1):
            for x in np.logspace(-16, -7, 37):
                vt = sgn * x
                sok, pok, wlo, whi = S.pf_decide(np.array([vt]), np.array([Tb]), np.array([float(lo)]), np.array([float(hi)]))
                st, wt = win_text(vt, Tb, lt, ht)
                pt = st and (wt[0] <= abs(vt) <= wt[1])
                nchk += 1
                if bool(sok[0]) != st or bool(pok[0]) != pt:
                    bad.append((a, Tb, vt, bool(sok[0]), st, bool(pok[0]), pt))
print('(A) band: gap b - a = %.5f ; 2d = %.5f ; max |c_band - text| %.1e over %d (a, b) cases' % (gap, 2 * d, worst, len(cases)))
print('(A) pf_decide vs text on %d (a, T_b, vt) cases: %d disagreements %s' % (nchk, len(bad), bad[:3]))
for a in cases:
    lo, hi = band_text(a, a + gap)
    print('    a = %+.4f b = %+.4f: lo %+.5f hi %+.5f -> vt>0 sign-ok %s, vt<0 sign-ok %s' % (a, a + gap, lo, hi, hi > 0, lo < 0))
sok, pok, wlo, whi = S.pf_decide(np.array([0.0]), np.array([1e4]), np.array([-0.01]), np.array([0.1]))
print('(A) vt = 0: sign_ok %s pf_ok %s' % (bool(sok[0]), bool(pok[0])))
for Tb in (0.0, -1.0, float('nan'), float('inf')):
    sok, pok, wlo, whi = S.pf_decide(np.array([1e-12]), np.array([Tb]), np.array([-0.01]), np.array([0.1]))
    print('(A) T_b = %s: sign_ok %s pf_ok %s window (%.3g, %.3g)' % (Tb, bool(sok[0]), bool(pok[0]), wlo[0], whi[0]))
lo, hi = S.c_band(np.nan, np.nan)
sok, pok, _, _ = S.pf_decide(np.array([1e-12, -1e-12]), np.array([1e4, 1e4]), np.array([float(lo)] * 2), np.array([float(hi)] * 2))
print('(A) c_eff NaN: sign_ok %s pf_ok %s' % (sok.tolist(), pok.tolist()))

# ---- (B) m_1* ------------------------------------------------------------------------------------------------------
m = B.light_masses('NO', np.array([S.M1_STAR]), B.OSC['NO'])[0]
print('(B) Sigma(m_1* = %.4g eV) = %.6f eV (D2 %.4f); bin 4 = %s' % (S.M1_STAR, m.sum(), S.SIGMA_D2, S.BINS[4]))

# ---- (C) the quartic eps Delta_L Delta_L Delta_L^dag S^dag ---------------------------------------------------------
r = np.random.default_rng(20261001)
vals = []
for t in range(3):
    X = r.normal(size=(4, 4, 3)) + 1j * r.normal(size=(4, 4, 3))
    Dl = (X + X.transpose(1, 0, 2)) / 2                     # (10, 3): symmetric in SU(4), SU(2)_L adjoint index
    Y = r.normal(size=(4, 4)) + 1j * r.normal(size=(4, 4))
    Sx = (Y - Y.T) / 2                                      # 6: antisymmetric
    eps = np.zeros((3, 3, 3))
    for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
        eps[i, j, k] = s
    I = np.einsum('ijk,abi,cdj,ack,bd->', eps, Dl, Dl, Dl.conj(), Sx.conj())
    # invariance: random U(4) on the upper indices, SO(3) on the adjoint index
    Q, _ = np.linalg.qr(r.normal(size=(4, 4)) + 1j * r.normal(size=(4, 4)))
    O, _ = np.linalg.qr(r.normal(size=(3, 3)))
    Dl2 = np.einsum('ax,by,ij,xyj->abi', Q, Q, O, Dl)
    S2 = np.einsum('ax,by,xy->ab', Q, Q, Sx)
    I2 = np.einsum('ijk,abi,cdj,ack,bd->', eps * np.linalg.det(O), Dl2, Dl2, Dl2.conj(), S2.conj())
    vals.append((abs(I), abs(I2 - I) / abs(I)))
print('(C) |I| and invariance deviation for 3 random configurations: %s' % ['%.3g / %.1e' % v for v in vals])

# ---- (D) synthetic frequency of c_eff(Lambda) < 2d -------------------------------------------------------------
rng = np.random.default_rng(20261001001)
n = dict(pos=0, neg=0)
n_lt2d = dict(pos=0, neg=0)
n_le0 = dict(pos=0, neg=0)
n_pf = dict(pos=0, neg=0)
amin = 1.0
for t in range(40000):
    q = C.synth_point(rng)
    if q is None:
        continue
    G, V, D, mD, vt = q
    Tb, s, Ls, M = S.closed_shares(G[None], mD[None], w)
    a = float(S.c_eff(Ls[0], S.LAMBDA_U))
    bP = float(S.c_eff(Ls[0], S.MBAR_PL))
    lo, hi = S.c_band(a, bP)
    sok, pok, _, _ = S.pf_decide(np.array([vt]), Tb, lo, hi)
    k = 'pos' if vt > 0 else 'neg'
    n[k] += 1
    n_lt2d[k] += a < 2 * d
    n_le0[k] += a <= 0
    n_pf[k] += bool(pok[0])
    amin = min(amin, a)
print('(D) capped synthetic points: %s ; c_eff(Lambda) < 2d: %s ; <= 0: %s ; P_F-consistent: %s ; min c_eff(Lambda) %.4f'
      % (n, n_lt2d, n_le0, n_pf, amin))
print('elapsed %.0f s' % (time.time() - t0))
