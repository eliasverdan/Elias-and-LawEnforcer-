"""Referee check R3 (CB): how much does the treatment-(b) quartic fit (cb_beta2 stage 1) test?

The NOTE says the residual of the quartic fit of R(t) "tests every single log of V2". If one V2 term type p were off by a
factor (1 + delta), R would change by -delta mu d_mu V2_p(t), and the fit residual by delta times the residual of
fitting mu d_mu V2_p(t) alone. So the detectable delta for term p is (observed residual) / (residual of part p).
Here, at point k and mu_m, the per-term mu d_mu V2_p(t) is recomputed exactly as cb_beta2 does (full mode, m_t^2 = 0,
E = 0, s = 1, central difference in ln Q by rescaling, eps = 0.05), on cb_beta2's run-4 grid t = 0, 0.05, ..., 0.3.
Also: R refitted with even powers only (a + b t^2 + c t^4), since V is even in h.
Usage: py -3.11 ref_cb_fitpower.py <k>    (stdout only)

EXPECTED OUTCOME (written before the first run): per-term residuals of order 1e-4 to 1e-2 of max |R|, so the fit
would detect a normalisation error in any term at the 1e-6 level or below; even-only refit residual of the same
order as cb_beta2's (1e-11 to 1e-8).
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import cb_beta2 as B2   # noqa: E402  (imports cb_run: asserts the protocol prefix, builds the engine)

RUN = B2.RUN; L = B2.L; hs = RUN.hs; G = RUN.G
K16 = L.K16
TERMS = ('SSS', 'SS', 'VS', 'SSV', 'VVS', 'gauge', 'FFS', 'FFbarS', 'FFV', 'FFbarV')
t0 = time.time()
k = int(sys.argv[1])
ref = json.loads((HERE.parent / 'out' / f'cb_beta2_{k}.json').read_text(encoding='utf-8'))
sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
rr = RUN.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
tt = math.log(st.mend)
v = np.array(rr['su'].sol(tt), float)
c = np.array(rr['sd'].sol(tt), float); g, fam = hs.unpack(v)
LS, r, E = RUN.light_at(c, rec)
P = L.PlanePotential(RUN.cp, c, g, fam, r, np.zeros_like(E), 0.0, two_loop=True)
print(f'R3 point {k}, mu_m: plane built ({time.time() - t0:.0f} s)', flush=True)
eps = 0.05
rows = []
for pt in ref['points']:
    t = pt['t']; s = 1.0; h = t * s
    parts = {}
    for sg in (+1, -1):
        Q2 = math.exp(2 * sg * eps)
        _, res = P.V2g(s / math.sqrt(Q2), h / math.sqrt(Q2), parts=True, full=True)
        for p in TERMS:
            parts.setdefault(p, []).append(res[p] / K16 ** 2 * Q2 ** 2)
    mud = {p: (parts[p][0] - parts[p][1]) / (2 * eps) for p in TERMS}
    tot = sum(mud.values())
    rows.append(dict(t=t, mud=mud, tot=tot, R=pt['R'], mudV2_ref=pt['mudV2']))
    print(f'  t {t:.2f}: sum of parts {tot:+.10e} vs cb_beta2 mu dV2 {pt["mudV2"]:+.10e} (rel {abs(tot - pt["mudV2"]) / abs(pt["mudV2"]):.1e})'
          f'  ({time.time() - t0:.0f} s)', flush=True)
ts = np.array([r_['t'] for r_ in rows]); R = np.array([r_['R'] for r_ in rows])
X = np.vstack([ts ** 0, ts, ts ** 2, ts ** 3, ts ** 4]).T
Xe = np.vstack([ts ** 0, ts ** 2, ts ** 4]).T


def resid(Xm, y):
    co, *_ = np.linalg.lstsq(Xm, y, rcond=None)
    return float(np.max(np.abs(Xm @ co - y))), co


rR, coR = resid(X, R); rRe, coRe = resid(Xe, R)
scale = float(np.max(np.abs(R)))
print(f'R fit (5 terms): residual {rR / scale:.2e} of max |R| (cb_beta2: {ref["fit_resid_rel"]:.2e});'
      f' even-only (a + b t^2 + c t^4): residual {rRe / scale:.2e}; c (5-term) {coR[4]:+.6e} vs (even) {coRe[2]:+.6e}')
print('per term: residual of fitting mu d_mu V2_p(t) alone (relative to max |R|) and the smallest detectable relative'
      ' normalisation error delta = (observed R residual) / (part residual):')
for p in TERMS:
    y = np.array([r_['mud'][p] for r_ in rows])
    if np.max(np.abs(y)) == 0.0:
        print(f'   {p:7s}: identically zero on the grid'); continue
    rp, _ = resid(X, y); rpe, _ = resid(Xe, y)
    print(f'   {p:7s}: max |mu dV2_p| {np.max(np.abs(y)):.3e}; 5-term residual {rp / scale:.2e} -> delta_min {rR / max(rp, 1e-300):.1e};'
          f' even-only residual {rpe / scale:.2e} -> delta_min {rRe / max(rpe, 1e-300):.1e}', flush=True)
print(f'done ({time.time() - t0:.0f} s)', flush=True)
