"""Referee W4, item 1 (tree part). Own linearisation of the class-N action (sympy, exact rationals), in the referee's
field parametrisation (r_common.py), with the Palatini sign fixed by a healthy graviton.

L = s (1/2) [ |e| e^mu_a e^nu_b F^ab_mu nu ]^(2) + t1 I1 + t2 I2 + t3 I3 + tV IV + f^2 L_sig      (M = 1)
  F^A_B = d omega^A_B + omega^A_C ^ omega^C_B (D = d + omega); |e| e e expanded to first order (only first order multiplies F1);
  T^A_mu nu = d_mu e^A_nu - d_nu e^A_mu + omega^A_B mu e^B_nu - omega^A_B nu e^B_mu (unitary gauge e^I = 0);
  I1 = T_amn T^amn, I2 = T_lmn T^mln, I3 = T^l_lm T_n^nm (plane part), IV = G_II T^I_mn T^Imn;
  L_sig = -(1/16) eta^mm tr([omega_m, theta][omega_m, theta]), theta = diag(0 (plane), +1 (V+), -1 (V-)).
Outputs: s; graviton TT form; the axial-torsion algebraic form and its cross terms with h; the mixed algebraic forms per
internal direction projected on trace / antisymmetric / symmetric-traceless modes, as closed forms in (t, tV, f^2)."""
import sys, json, math, itertools, time
import numpy as np
import sympy as sp
sys.path.insert(0, '.')
from r_common import *
sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time()
etaS = [sp.Integer(int(x)) for x in ETA]
theta = [0] * 4 + [1] * 6 + [-1] * 4


def build_W(ws):
    """ws: list over mu of sympy 14x14 matrices (omega^A_B mu)"""
    return ws


def lagrangian(Hm, dH, W, dW, I_list):
    """Hm[a][mu] = h^a_mu; dH[nu][a][mu] = d_nu h^a_mu; W[mu] 14x14 sympy; dW[nu][mu] = d_nu W[mu].
    Returns dict of quadratic pieces (sympy expressions)."""
    # curvature pieces
    F1 = [[dW[m][n] - dW[n][m] for n in range(4)] for m in range(4)]        # F1[m][n] = d_m W_n - d_n W_m
    F2 = [[W[m] * W[n] - W[n] * W[m] for n in range(4)] for m in range(4)]
    def up(Fmn, a, b):                                                       # F^{ab} = F^a_c eta^{cb}
        return Fmn[a, b] * etaS[b]
    trH = sum(Hm[a][a] for a in range(4))
    pal = 0
    for m in range(4):
        for n in range(4):
            if m == n:
                continue
            pal += up(F2[m][n], m, n)                                        # delta^m_a delta^n_b F2^{ab}_{mn}
            pal += trH * up(F1[m][n], m, n)
            # - H[m][a] F1^{a n}_{m n} - H[n][b] F1^{m b}_{m n}   (e^mu_a = delta - H[mu][a])
            for a in range(4):
                pal += -Hm[m][a] * up(F1[m][n], a, n)
                pal += -Hm[n][a] * up(F1[m][n], m, a)
    pal = sp.Rational(1, 2) * pal
    # torsion (first order)
    T = {}
    for A in range(14):
        for m in range(4):
            for n in range(4):
                v = W[m][A, n] - W[n][A, m]
                if A < 4:
                    v += dH[m][A][n] - dH[n][A][m]
                T[A, m, n] = v
    I1 = sum(etaS[a] * etaS[m] * etaS[n] * T[a, m, n] ** 2 for a in range(4) for m in range(4) for n in range(4))
    I2 = sum(etaS[n] * T[l, m, n] * T[m, l, n] for l in range(4) for m in range(4) for n in range(4))
    I3 = sum(etaS[n] * sum(T[l, l, n] for l in range(4)) ** 2 for n in range(4))
    IV = sum(etaS[I] * etaS[m] * etaS[n] * T[I, m, n] ** 2 for I in I_list for m in range(4) for n in range(4))
    th = sp.diag(*theta)
    sig = 0
    for m in range(4):
        C = W[m] * th - th * W[m]
        sig += -sp.Rational(1, 16) * etaS[m] * (C * C).trace()
    return dict(pal=sp.expand(pal), t1=sp.expand(I1), t2=sp.expand(I2), t3=sp.expand(I3), tV=sp.expand(IV), sig=sp.expand(sig))


def hessian(expr, syms):
    idx = {s_: i for i, s_ in enumerate(syms)}
    Q = np.zeros((len(syms), len(syms)))
    if expr == 0:
        return Q
    poly = sp.Poly(expr, *syms)
    for mon, coef in poly.terms():
        nz = [(i, e) for i, e in enumerate(mon) if e]
        c = float(coef)
        if len(nz) == 1 and nz[0][1] == 2:
            i = nz[0][0]; Q[i, i] += 2 * c
        elif len(nz) == 2:
            (i, _), (j, _) = nz; Q[i, j] += c; Q[j, i] += c
        else:
            raise ValueError('not quadratic: %s' % (mon,))
    return Q


# ================================================================ sector 1: h + Lorentz connection
hs = sp.symbols('h0:16'); dhs = sp.symbols('dh0:64')
os_ = sp.symbols('o0:24'); dos = sp.symbols('do0:96')
Hm = [[hs[a * 4 + m] for m in range(4)] for a in range(4)]
dH = [[[dhs[nu * 16 + a * 4 + m] for m in range(4)] for a in range(4)] for nu in range(4)]


def W_lorentz_sym(vals):
    Wl = [sp.zeros(14, 14) for _ in range(4)]
    for n, (a, b, mu) in enumerate(lorentz_components()):
        Wl[mu][a, b] += etaS[a] * vals[n]
        Wl[mu][b, a] += -etaS[b] * vals[n]
    return Wl


W = W_lorentz_sym(os_)
dW = [W_lorentz_sym(dos[nu * 24:(nu + 1) * 24]) for nu in range(4)]
syms1 = list(hs) + list(os_) + list(dhs) + list(dos)            # fields first (40), then derivatives (nu-major)
pieces = lagrangian(Hm, dH, W, dW, [])
Q1 = {k: hessian(v, syms1) for k, v in pieces.items()}
print(f'sector h + Lorentz built in {time.time() - t0:.1f} s')
nf = 40


def Mk(Q, k_up, nfld):
    # v = (phi, d_0 phi, ..., d_3 phi) with d_nu -> -i k_nu (k lower)
    k_lo = ETA4 @ k_up
    Tm = np.zeros((5 * nfld, nfld), complex); Tm[:nfld] = np.eye(nfld)
    # our derivative ordering: dh (nu-major over 16) then do (nu-major over 24); build the map explicitly
    return Tm, k_lo


def M_of_k(Q, k_up):
    k_lo = ETA4 @ k_up
    Tm = np.zeros((len(syms1), nf), complex)
    Tm[:16, :16] = np.eye(16); Tm[16:40, 16:40] = np.eye(24)
    for nu in range(4):
        for i in range(16):
            Tm[40 + nu * 16 + i, i] = -1j * k_lo[nu]
        for j in range(24):
            Tm[40 + 64 + nu * 24 + j, 16 + j] = -1j * k_lo[nu]
    M = Tm.conj().T @ Q @ Tm
    return 0.5 * (M + M.conj().T)


def combine(Qd, s=1.0, t1=0., t2=0., t3=0., tV=0., f2=0.):
    return s * Qd['pal'] + t1 * Qd['t1'] + t2 * Qd['t2'] + t3 * Qd['t3'] + tV * Qd['tV'] + f2 * Qd['sig']


def tt(s, k_up, pol='x'):
    M = M_of_k(combine(Q1, s=s), k_up)
    Mhh, Mhw, Mww = M[:16, :16], M[:16, 16:], M[16:, 16:]
    Me = Mhh - Mhw @ np.linalg.solve(Mww, Mhw.conj().T)
    h = np.zeros(16, complex)
    if pol == 'x':
        h[1 * 4 + 2] = 1; h[2 * 4 + 1] = 1                 # h^1_2 = h^2_1 (h_12 = h_21)
    else:
        h[1 * 4 + 1] = 1; h[2 * 4 + 2] = -1
    k2 = k_up @ ETA4 @ k_up
    return float(np.real(h.conj() @ Me @ h)) / k2, Me


out = {}
for s in (1.0, -1.0):
    vals = [tt(s, np.array([1.5, 0, 0, 0.5]), pol)[0] for pol in ('x', '+')] + [tt(s, np.array([0.6, 0, 0, 1.4]), pol)[0] for pol in ('x', '+')]
    print(f's = {s:+.0f}: graviton TT form / k^2 (timelike x, +; spacelike x, +): {np.round(vals, 6)}')
    out[f'tt_s{int(s)}'] = vals
s_h = 1.0 if tt(1.0, np.array([1.5, 0, 0, 0.5]))[0] > 0 else -1.0
print(f'healthy graviton needs s = {s_h:+.0f} in the referee convention')
out['s'] = s_h
# gauge null directions of the effective h form
_, Me = tt(s_h, np.array([1.3, 0.2, -0.4, 0.7]))
ev = np.linalg.eigvalsh(Me)
print(f'effective h form: {int((np.abs(ev) < 1e-9 * np.abs(ev).max()).sum())} null directions (expected 10)')
# axial torsion: algebraic form on S^d, cross terms with h
Uax = np.array([axial_to_lorentz(np.eye(4)[d]) for d in range(4)]).T          # 24 x 4
def axial_form(t1=0., t2=0., t3=0.):
    Q = combine(Q1, s=s_h, t1=t1, t2=t2, t3=t3)
    A = Uax.T @ Q[16:40, 16:40] @ Uax
    return A, Q
A0, Q0 = axial_form()
print('axial algebraic form A[d,e] (L = (1/2) S^d A_de S^e) at t = 0:\n', np.round(A0, 10))
print(f'   = {A0[0, 0] / ETA[0]:+.6f} x eta_de ?', np.allclose(A0, A0[0, 0] * ETA4))
for tset in ((0.3, 0.0, 0.0), (0.0, 0.3, 0.0), (0.0, 0.0, 0.3), (0.7, -0.2, 1.1)):
    A, _ = axial_form(*tset)
    print(f'   t = {tset}: A_00 = {A[0, 0]:+.6f}; prediction -6 (1 + 8 (t1 - t2)) = {-6 * (1 + 8 * (tset[0] - tset[1])):+.6f}')
# cross terms of the axial directions with h in momentum space M(k), split into symmetric/antisymmetric h
Ehs, Eha = [], []
for a in range(4):
    for m in range(a, 4):
        v = np.zeros(16)
        if a == m:
            v[a * 4 + a] = 1; Ehs.append(v)
        else:
            # h_{am} = eta_a h^a_m; symmetric part: h_{am} = h_{ma}  <=> eta_a h^a_m = eta_m h^m_a
            v1 = np.zeros(16); v1[a * 4 + m] = ETA[a]; v1[m * 4 + a] = ETA[m]; Ehs.append(v1)
            v2 = np.zeros(16); v2[a * 4 + m] = ETA[a]; v2[m * 4 + a] = -ETA[m]; Eha.append(v2)
Ehs, Eha = np.array(Ehs).T, np.array(Eha).T
# the rest of the Lorentz connection (vector + tensor parts): orthogonal complement of the axial directions
Uo, _ = np.linalg.qr(Uax); Urest = np.linalg.svd(np.eye(24) - Uo @ Uo.T)[0][:, :20]
for tset in ((0., 0., 0.), (0.7, -0.2, 1.1)):
    Q = combine(Q1, s=s_h, t1=tset[0], t2=tset[1], t3=tset[2])
    xs = xa = xr = 0.0
    for k_up in (np.array([1.3, 0.2, -0.4, 0.7]), np.array([0.4, 1.1, 0.3, -0.9])):
        M = M_of_k(Q, k_up)
        xs = max(xs, np.abs(Uax.T @ M[16:40, :16] @ Ehs).max()); xa = max(xa, np.abs(Uax.T @ M[16:40, :16] @ Eha).max())
        xr = max(xr, np.abs(Uax.T @ M[16:40, 16:40] @ Urest).max())
    print(f'   M(k) cross terms: axial x h_sym {xs:.1e}; axial x h_antisym {xa:.3f} (pure-gauge local-Lorentz direction); '
          f'axial x (vector+tensor) {xr:.1e}  (t = {tset})')
out['axial_A0'] = A0.tolist()
print(f'sector 1 done at {time.time() - t0:.1f} s')

# ================================================================ sector 2: mixed connection, one internal direction
xs_ = sp.symbols('x0:16')
res_mixed = {}
trm, anti, symm = mixed_modes()
for I, lab in ((IDX['v1'], 'V+'), (IDX['s1'], 'V-')):
    Wm = [sp.zeros(14, 14) for _ in range(4)]
    for a in range(4):
        for mu in range(4):
            Wm[mu][a, I] += etaS[a] * xs_[a * 4 + mu]
            Wm[mu][I, a] += -etaS[I] * xs_[a * 4 + mu]
    zero = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    dWm = [[sp.zeros(14, 14) for _ in range(4)] for _ in range(4)]
    Hz = [[0] * 4 for _ in range(4)]
    pcs = lagrangian(Hz, zero, Wm, dWm, [I])
    Qm = {k: hessian(v, list(xs_)) for k, v in pcs.items()}
    def proj(Qd, **kw):
        Q = combine(Qd, s=s_h, **kw)
        return {'trace': float((trm.T @ Q @ trm)[0, 0]), 'anti': anti.T @ Q @ anti, 'sym': symm.T @ Q @ symm,
                'x_ta': float(np.abs(trm.T @ Q @ anti).max()), 'x_ts': float(np.abs(trm.T @ Q @ symm).max()),
                'x_as': float(np.abs(anti.T @ Q @ symm).max())}
    print(f'\nmixed {lab} (I = {LABELS[I]}): pieces present: ' + ', '.join(k for k, v in Qm.items() if np.abs(v).max() > 0))
    for kw in (dict(), dict(f2=1.0), dict(tV=0.5), dict(tV=-0.3, f2=0.7)):
        r = proj(Qm, **kw)
        ea = np.linalg.eigvalsh(r['anti'])
        print(f'   {kw}: trace {r["trace"]:+.6f}; antisym eigenvalues {np.round(ea, 6)}; cross (t-a, t-s, a-s) '
              f'{r["x_ta"]:.0e} {r["x_ts"]:.0e} {r["x_as"]:.0e}')
    # closed forms: fit trace = c0 + c1 f2 ; antisym (electric/magnetic) = +-(d0 + d1 tV + d2 f2)
    r0 = proj(Qm); rf = proj(Qm, f2=1.0); rt = proj(Qm, tV=1.0)
    tr_c = (r0['trace'], rf['trace'] - r0['trace'])
    # electric modes: anti index 0..2 are (0,1),(0,2),(0,3); magnetic 3..5 are (1,2),(1,3),(2,3)
    el = lambda r: np.diag(r['anti'])[:3]; mg = lambda r: np.diag(r['anti'])[3:]
    an_c = (el(r0)[0], el(rt)[0] - el(r0)[0], el(rf)[0] - el(r0)[0], mg(r0)[0], mg(rt)[0] - mg(r0)[0], mg(rf)[0] - mg(r0)[0])
    print(f'   closed forms (Hessian, L = (1/2) c A c): trace = {tr_c[0]:+.6f} {tr_c[1]:+.6f} f^2;  '
          f'electric antisym = {an_c[0]:+.6f} {an_c[1]:+.6f} tV {an_c[2]:+.6f} f^2;  magnetic = {an_c[3]:+.6f} {an_c[4]:+.6f} tV {an_c[5]:+.6f} f^2')
    sy = np.linalg.eigvalsh(r0['sym'])
    print(f'   symmetric traceless (t = f = 0) eigenvalues: {np.round(sy, 6)}')
    res_mixed[lab] = dict(trace=tr_c, anti=an_c, sym0=sy.tolist())
out['mixed'] = res_mixed
json.dump(out, open('r2_tree_output.json', 'w'), indent=1, default=lambda x: x.tolist() if hasattr(x, 'tolist') else float(x))
print(f'\ndone in {time.time() - t0:.1f} s')
