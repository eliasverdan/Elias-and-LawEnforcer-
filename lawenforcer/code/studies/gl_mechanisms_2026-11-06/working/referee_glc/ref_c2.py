"""Referee recomputation of GL-C's C2 combined factor F at a limit point, with a DIFFERENT integration scheme:
the full two-loop quartic beta is evaluated on the fly along the trajectory itself (coupled predictor-corrector on a
graded grid below the matched start t_1, quadratic interpolation of S(t) (t_b - t)^3 between grid points), instead of
GL-C's 10-node Chebyshev source with outer iterations. The two-loop beta functional is GL-C's (glc/glc_common.py
Model.beta2, fit 'sym' as in their deviation D1; imported read-only, validated separately in ref_2hdm.py); everything else
(running, matched start, GW assembly, scale variation, O(128) singlet projection, three-loop term) is the referee's
own (ref_gw.py). Frozen rule (GL-C protocol s.3.6): ln F = |ln(M_abc/M_0)| + u_3 + u_d.
Usage: python ref_c2.py <H_c|D_c|S_c> [lambda_1] > ref_c2_<label>[_l<lambda_1>]_run1_output.txt"""
import sys, math, json, time, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_gw as RG
sys.path.insert(0, str(RG.NOTES / 'gl_mechanisms_2026-11-06' / 'glc'))
import glc_common as G                                    # GL-C's two-loop functional (read-only)

label = sys.argv[1]
CASE, LB = {'H_c': ((1e-5, 'H'), 9824818083935302.0), 'D_c': ((0.5681, 'D'), 1.1787098003866594e16),
            'S_c': ((0.5681, 'S'), 1.0417e16)}[label]
B3 = None
t0 = time.time()
E = RG.Engine(); w = E.w; n = E.C.n
GM = G.Model(npts=44, verbose=False)
assert np.allclose(GM.w.cN, w.cN)
tR = math.log(RG.MR); tb = math.log(LB)
lam1 = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0; t1 = tb - 1 / (RG.A1 * lam1)
tag = label if lam1 == 1.0 else f'{label}_l{lam1:g}'
fam0 = RG.fam0_of(*CASE)
su1 = E.run_up(fam0, loops=1); su2 = E.run_up(fam0, loops=2)
# O(128) singlet projection lambda_N(c) = sum_ab lambda_aabb / (2 n (n+2)), via tr V''(e_b)
svec = np.zeros(w.K)
for b in range(n):
    e = np.zeros(n); e[b] = 1.0
    Hb = np.array(w.M.B.hess(e))
    svec += 2 * np.einsum('kii->k', Hb)
svec /= (2 * n * (n + 2))
print(f'singlet projection check: lambda_N(c_N) = {svec @ w.cN:.12f} (expect 1)', flush=True)
# O(128) three-loop coefficient in W1's normalisation (Kleinert et al. eq. (8), n = 128): c3 6^4/(3 (16pi^2)^3)
z3 = 1.2020569031595943; nn = 128
c3 = (33 * nn ** 2 + 922 * nn + 2960 + 96 * z3 * (5 * nn + 22)) / 432
B3 = c3 * 6 ** 4 / (3 * RG.K16 ** 3)
print(f'b_3 = {B3:.7f}', flush=True)

# ---------------------------------------------------------------- R0, Rb
R0 = E.limit_point(su1, LB, 1e4); Rb = E.limit_point(su2, LB, 1e4)
print(f'{label}: case {CASE}, Lambda_b {LB:.6e}; M_0 = {R0["MWR"]:.6e} (mu* {R0["mustar"]:.5e}); M_b = {Rb["MWR"]:.6e} '
      f'(ratio {Rb["MWR"] / R0["MWR"]:.5f}); {time.time() - t0:.0f} s', flush=True)
up = E.run_down(su2, 1e4 * w.cN, tb, t1)
c_start = up.y[:, -1]
print(f'matched start: t_1 = ln Lambda_b - {tb - t1:.5f}; singlet lambda_N(t_1) = {svec @ c_start:.5f}', flush=True)

# ---------------------------------------------------------------- coupled integration with the two-loop beta on the fly
def beta2(c, t):
    g, fam = su2.unpack(su2.sol(t))
    b2, dg = GM.beta2(c, g, fam, fit='sym')
    return b2, dg
s_end = t1 - tR
grid = [0.0]
while grid[-1] < s_end - 1e-9:
    s = grid[-1]
    h = min(0.08 * (1 + s) * min(1.0, (tb - t1) * RG.A1), 0.35)      # finer near t_1 for lambda_1 > 1
    grid.append(min(s + h, s_end))
ts = [t1 - s for s in grid]
print(f'grid: {len(ts)} points from t_1 down to ln m_R (steps {grid[1] - grid[0]:.3f} .. {max(np.diff(grid)):.3f})', flush=True)
wgt = lambda t: (tb - t) ** 3
def quad_interp(tk, Wk):
    tk = np.array(tk); Wk = np.array(Wk)
    def f(t):
        if len(tk) == 1:
            return Wk[0]
        if len(tk) == 2:
            a = (t - tk[1]) / (tk[0] - tk[1]); return a * Wk[0] + (1 - a) * Wk[1]
        L = []
        for i in range(3):
            o = [j for j in range(3) if j != i]
            L.append((t - tk[o[0]]) * (t - tk[o[1]]) / ((tk[i] - tk[o[0]]) * (tk[i] - tk[o[1]])))
        return L[0] * Wk[0] + L[1] * Wk[1] + L[2] * Wk[2]
    return f
def seg(c0, ta, tbb, Wf, extra=None):
    def src(t, c):
        s_ = Wf(t) / wgt(t)
        if extra is not None:
            s_ = s_ + extra(t, c)
        return s_
    return E.run_down(su2, c0, ta, tbb, src=src, nsave=20)
Ws = []; sols = []; diags = []
c = c_start.copy()
b2, dg = beta2(c, ts[0]); Ws.append(b2 * wgt(ts[0])); diags.append(dg)
for k in range(len(ts) - 1):
    ta, tbb = ts[k], ts[k + 1]
    # predictor: extrapolate W from the last (up to) three points
    pk = list(range(max(0, k - 2), k + 1))
    Wp = quad_interp([ts[i] for i in pk], [Ws[i] for i in pk])
    sp_ = seg(c, ta, tbb, Wp)
    b2n, dgn = beta2(sp_.y[:, -1], tbb)
    Ws.append(b2n * wgt(tbb)); diags.append(dgn)
    # corrector: interpolate through (k-1, k, k+1)
    pk = list(range(max(0, k - 1), k + 2))
    Wc = quad_interp([ts[i] for i in pk], [Ws[i] for i in pk])
    sc_ = seg(c, ta, tbb, Wc)
    pc_diff = float(np.abs(sc_.y[:, -1] - sp_.y[:, -1]).max() / np.abs(sc_.y[:, -1]).max())
    c = sc_.y[:, -1]; sols.append((ta, tbb, sc_, Wc))
    lamD5 = c @ E.v5
    print(f'  step {k + 1}/{len(ts) - 1}: t = {tbb:.4f} (s = {t1 - tbb:.3f}); lambda_D5 = {lamD5:+.6f}; predictor-corrector diff {pc_diff:.1e}; '
          f'fit residual {dgn["fit_res"]:.1e}; {time.time() - t0:.0f} s', flush=True)

class Piecewise:
    def __init__(self, sols):
        self.sols = sols
        tt = []; yy = []
        for (ta, tbb, s_, _) in sols:
            tt += list(s_.t); yy += list(s_.y.T)
        self.t = np.array(tt); self.y = np.array(yy).T
    def sol(self, t):
        for (ta, tbb, s_, _) in self.sols:
            if tbb - 1e-12 <= t <= ta + 1e-12:
                return s_.sol(t)
        raise ValueError(t)
traj = Piecewise(sols)
Rabc = E.method1(traj, su2, tR)
assert Rabc is not None
M_abc = Rabc['MWR']
print(f'Rabc (coupled): M_abc = {M_abc:.6e} = {M_abc / R0["MWR"]:.5f} M_0 (mu* {Rabc["mustar"]:.5e}); quartic two-loop effect '
      f'M_abc/M_b = {M_abc / Rb["MWR"]:.5f}', flush=True)
# (d) scale variation on the coupled trajectory
ms = Rabc['mustar']
vals = []
for j in range(-4, 5):
    mu = ms * 2 ** (j / 4)
    if mu < RG.MR * (1 - 1e-12) or math.log(mu) > t1:
        continue
    vals.append((mu, E.method2(traj, su2, math.log(mu))['MWR']))
u_d = max(abs(math.log(M / M_abc)) for _, M in vals)
valsW = []
for x in np.linspace(-0.5, 1.0, 7):
    mu = ms * math.e ** x
    if mu < RG.MR * (1 - 1e-12) or math.log(mu) > t1:
        continue
    valsW.append((mu, E.method2(traj, su2, math.log(mu))['MWR']))
u_dW = max(abs(math.log(M / M_abc)) for _, M in valsW)
print(f'(d): u_d = {u_d:.4f} (factor 2, mu >= m_R; points {len(vals)}); W1 range [e^-1/2, e] mu*: {u_dW:.4f}', flush=True)
# u_3: the same stored two-loop source plus the O(128) three-loop singlet term on the fly
extra = lambda t, c_: B3 * (svec @ c_) ** 4 * w.cN
c = c_start.copy(); sols3 = []
for (ta, tbb, _, Wc) in sols:
    s3 = seg(c, ta, tbb, Wc, extra=extra); c = s3.y[:, -1]; sols3.append((ta, tbb, s3, Wc))
R3 = E.method1(Piecewise(sols3), su2, tR)
u_3 = abs(math.log(R3['MWR'] / M_abc))
lnF = abs(math.log(M_abc / R0['MWR'])) + u_3 + u_d
print(f'Rabc3: M = {R3["MWR"]:.6e}; u_3 = {u_3:.4f}', flush=True)
print(f'C2 at {label} (referee, coupled): ln F = {abs(math.log(M_abc / R0["MWR"])):.4f} + {u_3:.4f} + {u_d:.4f} = {lnF:.4f}; F = {math.exp(lnF):.4f}; '
      f'with W1 range F = {math.exp(abs(math.log(M_abc / R0["MWR"])) + u_3 + u_dW):.4f}; Lambda_b/M_abc = {LB / M_abc:.1f}', flush=True)
glc = json.load(open(RG.NOTES / 'gl_mechanisms_2026-11-06' / 'glc' / 'c2_out' / ({'D_c_l2': 'D_c_l2.json', 'D_c_l0.5': 'D_c_l05.json'}.get(tag, f'{label}.json'))))
print(f'GL-C {label}: M_0 {glc["R0"]["MWR"]:.6e}, M_b {glc["Rb"]["MWR"]:.6e}, M_abc {glc["Rabc"]["MWR"]:.6e} '
      f'({glc["Rabc"]["MWR"] / glc["R0"]["MWR"]:.5f} M_0), u_3 {glc["Rabc3"]["u3"]:.4f}, u_d {glc["d"]["u_d"]:.4f}, F {glc["F"]:.4f}', flush=True)
json.dump(dict(label=tag, lam1=lam1, M0=R0['MWR'], Mb=Rb['MWR'], Mabc=M_abc, u3=u_3, u_d=u_d, u_dW1=u_dW, F=math.exp(lnF),
               grid=ts, max_fit_res=max(d['fit_res'] for d in diags)), open(HERE / f'ref_c2_{tag}_output.json', 'w'), indent=1)
print(f'done in {time.time() - t0:.0f} s')
