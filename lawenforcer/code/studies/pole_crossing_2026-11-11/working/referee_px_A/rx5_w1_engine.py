"""Referee A, check 4b/3b: W1's engine on content A, flat starts at 3e17 GeV or below, DOWN TO THE POLE AND NO FURTHER.
(The brief allows exactly this. Hard limits kept by construction: Lb <= 3e17 asserted; the flow has a terminal event
at nu = NU_STOP and is never continued; no crossing rule is applied to any engine flow; content A only; W1's engine
is imported read-only, sys.dont_write_bytecode.)

Sections:
 0  machinery: block read-out by block Laplacians (the draft's s.4.6), checked on cN (the draft's C6);
 1  the draft's C1: flat starts at 1e16, 3e16, 1e17, 3e17 GeV against W1's stored V_4(D5) at m_R;
 2  flat start at 3e17 GeV (and 1e17), run below m_R to the blow-up: where is the pole (the draft's '9.8 e-folds')?
 3  the approach to the pole: exponents, block matrix, weights, the perfect-square test, the free part of the
    bidoublet's quartic, the spread of the decuplet directions (D5's shape part);
 4  the exponents kappa of the linearised scalar flow at the candidate blow-up rays, from W1's structure constants.
Run with the codex python, PYTHONPATH = scripts/_deps.
"""
import sys, math, json, glob, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
W1DIR = NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
from w1_rg import W1, special_starts              # noqa: E402  (read-only)

np.set_printoptions(precision=5, linewidth=180)
PI = math.pi; K16 = 16 * PI * PI
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
LB_MAX = 3.0e17                                    # hard limit of the brief
NU_STOP = 3000.0                                   # the flow stops here (never continued)
T0 = time.time()

w = W1(); C = w.C; B = w.M.B; K = w.K; n = C.n
sp = special_starts(w)
spv = {k: B.val(v) for k, v in sp.items()}
SPV = np.array(list(spv.values())); SPK = list(spv.keys())
print(f'W1 engine loaded in {time.time() - T0:.0f} s: K = {K} couplings, n = {n} real fields, b = {w.b}')

# ------------------------------------------------------------------------------------------- 0. block read-out
blocks = [(name, slice(C.off[name], C.off[name] + 2 * C.nc[name])) for name, _ in C.fields]
nb = [2 * C.nc[name] for name, _ in C.fields]
D = np.zeros((K, 3, 3))
t0 = time.time()
for j in range(n):
    e = np.zeros(n); e[j] = 1.0
    H = np.array(B.hess(e))                        # (K, n, n)
    bj = [i for i, (_, sl) in enumerate(blocks) if sl.start <= j < sl.stop][0]
    for a, (_, sl) in enumerate(blocks):
        D[:, a, bj] += 2 * np.trace(H[:, sl, sl], axis1=1, axis2=2)
LamT = np.zeros((K, 3, 3))
for a in range(3):
    for b_ in range(3):
        LamT[:, a, b_] = D[:, a, b_] / (2 * nb[a] * (nb[a] + 2) if a == b_ else 2 * nb[a] * nb[b_])
def Lam_of(c): return np.tensordot(c, LamT, axes=1)
print(f'0. block Laplacians built in {time.time() - t0:.0f} s; blocks {[(nm, k) for (nm, _), k in zip(blocks, nb)]}')
print('   Lam of cN (expected all ones):'); print(Lam_of(w.cN))
assert np.allclose(Lam_of(w.cN), 1.0, atol=1e-9)
cD = w.expand(lambda p: ((p[blocks[0][1]] @ p[blocks[0][1]] + p[blocks[1][1]] @ p[blocks[1][1]]) ** 2) / 4.0)   # (|R|^2+|L|^2)^2/4
cR = w.expand(lambda p: (p[blocks[0][1]] @ p[blocks[0][1]]) ** 2 / 4.0)
wts = np.array([1.0, 1.0, 0.12])
cW = w.expand(lambda p: (sum(wt * (p[sl] @ p[sl]) for wt, (_, sl) in zip(wts, blocks))) ** 2 / 4.0)
print('   Lam of the declared perfect square with weights (1, 1, 0.12) minus w w^T (max abs):',
      float(np.abs(Lam_of(cW) - np.outer(wts, wts)).max()))


# ------------------------------------------------------------------------------------------- running
def famof(fm, pat):
    return [{'f': fm * PATS[pat][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]


def pack(g, fam):
    return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(3) for s in ('f', 'y')])


def unpack(v):
    return {'4': v[0], 'L': v[1], 'R': v[2]}, [{'f': v[3 + 2 * i], 'y': v[4 + 2 * i]} for i in range(3)]


def gy_rhs(t, v):
    g, fam = unpack(v)
    dg, dfam, res = w.beta_gy(g, fam)
    return pack(dg, dfam)


def couplings(fm, pat, Lb, below=4.0):
    """gauge and Yukawa couplings on [ln m_R - below, ln Lb]: W1's one-loop system from the matching at m_R, run up
    (as W1) and, with the same equations, down below m_R (needed only to reach a pole that lies below m_R)."""
    v0 = pack(G0, famof(fm, pat))
    up = solve_ivp(gy_rhs, (math.log(MR), math.log(Lb)), v0, method='RK45', rtol=1e-9, atol=1e-12, dense_output=True)
    dn = solve_ivp(gy_rhs, (math.log(MR), math.log(MR) - below), v0, method='RK45', rtol=1e-9, atol=1e-12, dense_output=True)
    tm = math.log(MR)
    return lambda t: (up.sol(t) if t >= tm else dn.sol(t))


def nu_of(c):
    return -4.0 * float((SPV @ c).min())


def flat_down(fm, pat, Lb, t_end, stop=True, rtol=1e-11):
    assert Lb <= LB_MAX * (1 + 1e-12), 'hard limit: no flat start above 3e17 GeV'
    cp = couplings(fm, pat, Lb)
    def rhs(t, c):
        g, fam = unpack(cp(t))
        return w.beta_c(c, g, fam)
    def ev(t, c): return nu_of(c) - NU_STOP
    ev.terminal = True; ev.direction = 1
    sol = solve_ivp(rhs, (math.log(Lb), t_end), np.zeros(K), method='DOP853', rtol=rtol, atol=1e-14, dense_output=True,
                    events=ev if stop else None)
    return sol, cp, rhs


# ------------------------------------------------------------------------------------------- 1. C1
print('\n1. the draft\'s C1: flat starts on content A against W1\'s stored V_4(D5) at m_R')
stored = {}
for fn in sorted(glob.glob(str(W1DIR / 'w1_scan_out' / '*.jsonl'))):
    for line in open(fn, encoding='utf-8'):
        r = json.loads(line)
        if r['lambdaN'] == 0:
            stored[(r['Lb'], r['fmax'], r['pattern'])] = r
worst = 0.0
for fm, pat in ((1e-5, 'H'), (0.5681, 'D')):
    for Lb in (1.0e16, 3.0e16, 1.0e17, 3.0e17):
        sol, cp, _ = flat_down(fm, pat, Lb, math.log(MR))
        cm = sol.sol(math.log(MR))
        v = float(cm @ spv['D5_R']); s = stored[(Lb, fm, pat)]['VD5_mR']
        worst = max(worst, abs(v / s - 1))
        print(f'   ({fm}, {pat}) Lambda_b = {Lb:.1e}: V4(D5) at m_R = {v:.10f}, stored {s:.10f}, relative difference {abs(v / s - 1):.1e}'
              f'   [status {sol.status}]')
print(f'   worst relative difference {worst:.1e} (the draft asks 1e-6; W1 ran RK45 at rtol 1e-9, this run DOP853 at 1e-11)')

# ------------------------------------------------------------------------------------------- 2, 3. to the pole
def to_pole(fm, pat, Lb, verbose=True):
    sol, cp, rhs = flat_down(fm, pat, Lb, math.log(MR) - 3.9)
    assert sol.status == 1, f'no blow-up reached (status {sol.status})'
    t_s = sol.t_events[0][0]; c_s = sol.y_events[0][0]
    # pole by linear extrapolation of 1/nu at the stop (nu = NU_STOP, so the step to the pole is of order 1e-4)
    h = 1e-7; dc = rhs(t_s, c_s)
    dnu = (nu_of(c_s + h * dc) - nu_of(c_s - h * dc)) / (2 * h)
    tp = t_s - (1 / NU_STOP) / (-dnu / NU_STOP ** 2)
    Tp = math.log(Lb) - tp
    print(f'\n   flat start ({fm}, {pat}) at {Lb:.1e} GeV: the flow was stopped at nu = {NU_STOP:.0f}; pole at {math.exp(tp):.4e} GeV = '
          f'{math.exp(tp) / MR:.4f} m_R, {Tp:.4f} e-folds below the start ({math.log(MR) - tp:+.4f} e-folds below m_R)')
    if not verbose:
        return tp, Tp
    taus = [2.0, 1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005]
    taus = [x for x in taus if tp + x <= math.log(Lb)]
    rows = []
    for tau in taus:
        c = sol.sol(tp + tau); L = Lam_of(c)
        s = {k: float(c @ spv[k]) for k in SPK}
        rows.append((tau, c, L, s))
    print('   V_4 on the special directions (per unit field):')
    print('     tau      lam_D5=4V    D5_R+D5_L/D5  Sinv/D5   r2c/D5   S8/D5   Phi_diag/D5  Phi_up/D5   [D5 - S8]x4  [D5 - Sinv]x4')
    for tau, c, L, s in rows:
        d = s['D5_R']
        print(f'     {tau:7.4f} {4 * d:11.4f} {s["D5_R+D5_L"] / d:11.4f} {s["Sinv_R"] / d:9.4f} {s["rank2colour_R"] / d:8.4f} {s["S8_R"] / d:8.4f} '
              f'{s["Phi_diag"] / d:11.5f} {s["Phi_up"] / d:11.5f} {4 * (d - s["S8_R"]):11.4f} {4 * (d - s["Sinv_R"]):11.4f}')
    print('   block read-out (draft s.4.6): Lam_RR, Lam_RL, Lam_RP, Lam_PP; x = (Lam_RR + Lam_RL)/2; weight w = Lam_RP/x;')
    print('   the free part of the bidoublet block: z0 = Lam_PP - h Lam_RP^2/x with h = 120/116; local slopes d ln|.|/d ln tau')
    print('     tau       Lam_RR      Lam_RL      Lam_RP      Lam_PP        w       Lam_RP^2/(x Lam_PP)   z0(block)   z0(Phi_up)  z0(Phi_diag)   slopes (x, RP, PP)   share')
    prev = None
    a2 = 1 / 1.09; b2 = 0.09 / 1.09
    for tau, c, L, s in rows:
        x = 0.5 * (L[0, 0] + L[0, 1]); y = L[0, 2]; z = L[2, 2]; hh = 120 / 116
        ev = np.linalg.eigvalsh(L); share = np.abs(ev).max() / np.abs(ev).sum()
        # direction-specific: portal along D5_R + Phi_up from the stored-type mix, quartics 4 V
        Kp = (s['D5_R+Phi_up'] - a2 * a2 * s['D5_R'] - b2 * b2 * s['Phi_up']) / (a2 * b2)      # V = a^4 V1 + a^2 b^2 K + b^4 V2
        y_d5 = 2 * Kp; x_d5 = 4 * s['D5_R']
        z0_up = 4 * s['Phi_up'] - hh * y ** 2 / x
        z0_dg = 4 * s['Phi_diag'] - hh * y ** 2 / x
        sl = ''
        if prev is not None:
            lt = math.log(tau / prev[0])
            sl = f'{math.log(abs(x / prev[1])) / lt:+.4f} {math.log(abs(y / prev[2])) / lt:+.4f} {math.log(abs(z / prev[3])) / lt:+.4f}'
        print(f'     {tau:7.4f} {L[0, 0]:11.4f} {L[0, 1]:11.4f} {y:11.5f} {z:11.6f} {y / x:9.5f} {y * y / (x * z):14.4f} '
              f'{z - hh * y * y / x:14.5f} {z0_up:11.5f} {z0_dg:11.5f}   {sl:28s} {share:.4f}')
        prev = (tau, x, y, z)
    print('   [w from the D5-specific portal (D5_R + Phi_up mix) at the smallest tau: '
          f'{(2 * (rows[-1][3]["D5_R+Phi_up"] - a2 * a2 * rows[-1][3]["D5_R"] - b2 * b2 * rows[-1][3]["Phi_up"]) / (a2 * b2)) / (4 * rows[-1][3]["D5_R"]):.5f}]')
    # all 37 couplings: which grow like 1/tau, which stay finite (local exponents between the last two taus)
    (ta, ca), (tb, cb) = (rows[-3][0], rows[-3][1]), (rows[-1][0], rows[-1][1])
    with np.errstate(divide='ignore', invalid='ignore'):
        expo = -np.log(np.abs(cb / ca)) / math.log(tb / ta)
    print('   local exponents kappa_m of the 37 engine couplings (|c_m| ~ tau^-kappa_m) between tau = '
          f'{ta} and {tb}, sorted: ')
    print('     ' + ' '.join(f'{x:.3f}' for x in np.sort(expo)))
    return tp, Tp


print('\n2-3. flat starts run to the blow-up (stopped there)')
tp1, Tp1 = to_pole(1e-5, 'H', 3.0e17)
tp2, Tp2 = to_pole(0.5681, 'D', 3.0e17, verbose=False)
tp3, Tp3 = to_pole(0.5681, 'S', 3.0e17, verbose=False)
tp4, Tp4 = to_pole(1e-5, 'H', 1.0e17, verbose=False)
tp5, Tp5 = to_pole(1e-5, 'H', 1.0e16, verbose=False) if (math.log(MR) - 3.9) < math.log(1e16) - 12 else (None, None)
print(f'\n   summary: e-folds from the flat start to the pole: {Tp1:.3f} ((1e-5, H), 3e17), {Tp2:.3f} ((0.5681, D), 3e17), '
      f'{Tp3:.3f} ((0.5681, S), 3e17), {Tp4:.3f} ((1e-5, H), 1e17)')
print('   the draft\'s linear extrapolation gave 9.80 for (1e-5, H).')

# ------------------------------------------------------------------------------------------- 4. exponents at rays
print('\n4. exponents of the linearised scalar flow at candidate blow-up rays (W1 structure constants Gm, own algebra):')
print('   near a ray c = -16 pi^2 rho / tau with rho = Gm(rho, rho)/2, a perturbation goes as tau^-kappa, kappa an')
print('   eigenvalue of Gm(rho, .). kappa = 2 is the shift of t_p; kappa > 1 otherwise means the ray is not approached.')
Gm = w.Gm
def spectrum(c_ray, nblk, label):
    rho = c_ray / (2 * (nblk + 8))
    res = np.abs(rho - 0.5 * np.einsum('mkl,k,l->m', Gm, rho, rho)).max() / np.abs(rho).max()
    J = 0.5 * (np.einsum('mkl,k->ml', Gm, rho) + np.einsum('mlk,k->ml', Gm, rho))
    ev = np.linalg.eigvals(J)
    ev = ev[np.argsort(-ev.real)]
    vals, cnt = np.unique(np.round(ev.real, 5), return_counts=True)
    print(f'   {label}: fixed-ray residual {res:.1e}; max |Im kappa| = {np.abs(ev.imag).max():.1e}')
    print('     kappa (multiplicity): ' + ', '.join(f'{v:.5f} (x{c})' for v, c in sorted(zip(vals, cnt), reverse=True)))
    return ev
spectrum(w.cN, 128, 'isotropic O(128) ray (B1)')
evD = spectrum(cD, 120, 'decuplet ray, O(120)-symmetric (R + L)')
spectrum(cR, 60, 'single-decuplet ray, O(60) (R only)')
print(f'   reference values: 12/(n+8) = {12 / 128:.5f} (n = 120), (n+2)/(n+8) = {122 / 128:.5f}, 2/(n+8) = {2 / 128:.5f}, (n+16)/(n+8) = {136 / 128:.5f}')
print(f'\ndone in {time.time() - T0:.0f} s. No flow was continued past its stop.')
