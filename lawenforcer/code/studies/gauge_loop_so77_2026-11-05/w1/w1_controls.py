"""W1 controls (run before the protocol freeze; none of these is the decisive computation):
C1 FastV value/gradient vs the basis code; C2 gauge b; C3 SM matching couplings at m_R (two-loop gauge, one-loop y_t,
record inputs at M_t); C4 one up-run (Yukawa projection residual, no Landau pole below 2.4e18); C5 a Class B down-run:
parity-even and PQ-neutral coefficients preserved; C6 optimiser control on V = |phi|^4/4 - eps * (3/2) tr M_V^4 at
fixed couplings (Phase 0 + convexity across irreducible fields fix its minimum to the D5 orbit, R or L)."""
import sys, math, time, json, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
from w1_rg import W1, FastV, sphere_min, orbit_info, is_D5, special_starts
HERE = pathlib.Path(__file__).resolve().parent
t0 = time.time()
w = W1()
C = w.C
out = {}
# C1
rng = np.random.default_rng(1)
c = rng.normal(size=w.K)
fv = FastV(w, c)
X = rng.normal(size=(4, C.n))
V, G = fv.val_grad(X)
Vb = np.array([c @ w.M.B.val(x) for x in X]); Gb = np.array([c @ w.M.B.grad(x) for x in X])
out['C1'] = dict(val=float(np.abs(V - Vb).max() / np.abs(Vb).max()), grad=float(np.abs(G - Gb).max() / np.abs(Gb).max()))
print('C1 FastV vs basis: rel. dev value', out['C1']['val'], 'gradient', out['C1']['grad'])
# C2
print('C2 gauge b (one loop):', w.b); out['C2'] = w.b
# C3: SM running to m_R (own two-loop gauge RGE, record inputs at M_t)
b1 = np.array([41 / 10, -19 / 6, -7.0]); B2 = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12.0], [11 / 10, 9 / 2, -26.0]])
CT = np.array([17 / 10, 3 / 2, 2.0]); K = 16 * math.pi**2
def rhs(t, y):
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = b1 * g**3 / K + g**3 * (B2 @ g2 - CT * yt * yt) / K**2
    return [*dg, yt * (4.5 * yt * yt - 17 / 20 * g2[0] - 9 / 4 * g2[1] - 8 * g2[2]) / K]
y0 = [0.46272691686424955, 0.6476429142857143, 1.1651599142857143, 0.9328587999999999]   # record inputs at M_t (P0.4)
sol = solve_ivp(rhs, (math.log(172.57), math.log(1e17)), y0, method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True)
tR = brentq(lambda t: 1 / sol.sol(t)[0]**2 - 0.6 / sol.sol(t)[1]**2 - 0.4 / sol.sol(t)[2]**2, math.log(1e11), math.log(1e16), xtol=1e-13)
gm = sol.sol(tR); mR = math.exp(tR)
out['C3'] = dict(mR=mR, g3=gm[2], g2=gm[1], yt=gm[3])
print(f'C3 m_R = {mR:.6e}; g4 = g3 = {gm[2]:.6f}, gL = gR = g2 = {gm[1]:.6f}, y_t = {gm[3]:.6f} (record: 0.568100, 0.540761, 0.458480)')
# C4: up-run with f = (0.01, 0.1, 0.5), y on family 3
g0 = {'4': gm[2], 'L': gm[1], 'R': gm[1]}
fam0 = [{'f': 0.01, 'y': 0.0}, {'f': 0.1, 'y': 0.0}, {'f': 0.5, 'y': gm[3]}]
su = w.run_up(mR, g0, fam0, 2.435e18)
gL, famL = w.unpack(su.y[:, -1])
out['C4'] = dict(g_at_Lb=gL, fam_at_Lb=famL, yuk_proj_res=w.maxres)
print(f'C4 at 2.435e18: g = {gL}, families = {famL}, max Yukawa projection residual {w.maxres:.1e}')
# C5: Class B down-run, lambda_N = 0.05
c0 = 0.05 * w.cN
sd = w.run_down(su, c0, 2.435e18, mR)
cR = sd.y[:, -1]
par = np.abs(w.Pm.T @ cR - cR).max(); pqv = np.abs(cR[w.pq != 0]).max()
out['C5'] = dict(parity_violation=float(par), pq_violation=float(pqv), c_mR=cR.tolist())
print(f'C5 down-run: |P^T c - c| = {par:.1e}; max |c| on PQ-charged terms = {pqv:.1e}; c0 parity {np.abs(w.Pm.T@c0-c0).max():.1e}')
# C6: optimiser control
cg = sum(1.5 * g0[f1]**2 * g0[f2]**2 * T for (f1, f2), T in w.Tm.items())
cctrl = 1.0 * w.cN - 0.02 * cg
fv = FastV(w, cctrl)
sp = special_starts(w)
starts = np.array(list(sp.values()) + [rng.normal(size=C.n) for _ in range(40)])
pol, f_all = sphere_min(fv, C.n, starts, iters=4000)
best = pol[0]
info = orbit_info(w, best[1])
vals_sp = {k: float(fv.val_grad(v[None, :])[0][0]) for k, v in sp.items()}
out['C6'] = dict(best=float(best[0]), info=info, isD5=is_D5(info), special=vals_sp)
print('C6 control minimum', best[0], 'orbit', info, 'D5:', is_D5(info))
print('   special-start values:', {k: round(v, 6) for k, v in vals_sp.items()})
json.dump(out, open('w1_controls_output.json', 'w'), indent=1, default=float)
print(f'done in {time.time()-t0:.0f}s')
