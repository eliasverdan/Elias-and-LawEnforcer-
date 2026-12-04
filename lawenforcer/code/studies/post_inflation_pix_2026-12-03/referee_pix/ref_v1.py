"""Referee PIX, check 1 (V1): a patch declared 'safe' by run 2's amplitude criterion (a whole 0.25-e-fold chunk with
max |h| < h_bar / 2) - does it stay inside if integrated on? PIX's V_U objects (read-only import of pix_run2.py); own
loop = run_post without any safe break, a wall-time budget, logging per chunk max|h| / h_bar and the energy.
Usage: py -3.11 -B ref_v1.py NM HS TRH THERM FRAC [BUDGET_S]   (h0 = FRAC x PIX's run-2 h_crit of that cell)
"""
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; PIX = HERE.parent
sys.path.insert(0, str(PIX))
import pix_run2 as P   # noqa: E402
from scipy.integrate import solve_ivp   # noqa: E402

nm, hs, trh_s, tm, frac = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4], float(sys.argv[5])
budget = float(sys.argv[6]) if len(sys.argv) > 6 else 600.0
MR = P.sm_setup(); P.jsplines(); np = P.np
m = P.matchings()[nm]
BG = {r['kind'] + f'{r["H_star"]:g}': r for r in P.jload(PIX / 'pix_part_bg.json')['rows']}
b = BG[f'E{hs:g}']; bg = P.load_bg('E', hs); He = b['H_end']
X = P.XTab(m['x_X'], m['lam'], m['x'])
pr = P.SL.Profile(m['x'], P.xi_of(m), 'i', lam_x=m['lam'])
xi_end = float(pr.at(min(0.5 * math.log(12 * He * He), pr.t1))['xi'])
sp = P.spread(bg, xi_end)
V = P.UV(pr, X); fl = P.flat_barrier(V, pr.mu1)
ceil = P.trh_ceiling(He)
trh = ceil if trh_s == 'ceil' else float(trh_s)
D = P.jload(PIX / f'pix_run2_part_D_{nm}_{hs:g}.json')
row = [r for r in D['rows'] if r['xi_reading'] == 'i' and not r['osc'] and not r['off'] and r['therm'] == tm
       and r['kind'] == 'E' and abs(r['T_RH'] / trh - 1) < 1e-6][0]
hc = row['hc']['h_crit']
th = P.thermal_history(He, trh, b['m_phi'], tm)
Tn = lambda n: float(np.interp(n, th['N'], th['T']))


def rhs(n, z):
    H = He * math.exp(-1.5 * n); R = 3 * H * H
    return [z[1], -1.5 * z[1] - V.dV(z[0], R, Tn(n)) / (H * H)]


h0 = frac * hc
y = [h0, sp['g'] * h0]; n = 0.0; t0 = time.time(); trig = None; rows = []; status = 'running'
while n < P.N_CAP and time.time() - t0 < budget:
    n1 = n + 0.25
    sol = solve_ivp(rhs, (n, n1), y, method='DOP853', rtol=1e-8, atol=1e-6 * max(abs(y[0]), 1.0), dense_output=True)
    ts = np.linspace(n, n1, 41); hsv = sol.sol(ts)[0]
    if not np.all(np.isfinite(hsv)):
        status = 'nonfinite'; break
    ex = any(abs(hh) / MR > min(X.a_sp(3 * (He * math.exp(-1.5 * tt)) ** 2 / MR ** 2, Tn(tt) / MR), P.AMAX) for tt, hh in zip(ts, hsv))
    mx = float(np.max(np.abs(hsv)))
    y = list(sol.y[:, -1]); n = n1
    H = He * math.exp(-1.5 * n)
    E = 0.5 * (H * y[1]) ** 2 + float(V(np.array([y[0]]), 3 * H * H, Tn(n))[0])
    if trig is None and mx < 0.5 * fl['h_bar']:
        trig = n
    rows.append(dict(N=n, max_h_over_hbar=mx / fl['h_bar'], T=Tn(n), E_over_Vbar=E / fl['V_bar'], sec=round(time.time() - t0, 1)))
    if ex:
        status = 'fell'; break
if status == 'running':
    status = 'reached N_cap' if n >= P.N_CAP else 'budget'
after = [r['max_h_over_hbar'] for r in rows if trig is not None and r['N'] > trig]
mono = all(after[i + 1] <= after[i] * 1.05 for i in range(len(after) - 1)) if after else None
out = dict(nm=nm, hs=hs, T_RH=trh, therm=tm, h_crit=hc, h0=h0, frac=frac, h_bar=fl['h_bar'], V_bar=fl['V_bar'],
           v1_trigger_N=trig, status=status, N_end=n, max_after_trigger=max(after) if after else None,
           nonincreasing_after_trigger=mono, rows=rows)
tag = f'{nm}_{hs:g}_{trh_s}_{tm}_{frac:g}'
(HERE / f'v1_{tag}.json').write_text(json.dumps(P.jclean(out), indent=1), encoding='utf-8')
print(f'{tag}: h0 {h0 / MR:.4f} m_R; V1 trigger N {trig}; status {status} at N {n}; max|h|/h_bar after trigger '
      f'{out["max_after_trigger"]}; non-increasing (5 %) {mono}; last rows ' +
      '; '.join(f'N {r["N"]}: {r["max_h_over_hbar"]:.3e}, T {r["T"]:.2e}' for r in rows[-4:]), flush=True)
