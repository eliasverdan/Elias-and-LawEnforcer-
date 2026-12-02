"""Scoping XI, tasks 4-5: combine the linear response (out/xi_resp.json), the running (out/xi_run.json) and the SM
requirement (out/xi_sm.json) at H_b.
  xi_eff = sum_b c_b xi_b + thr_vf + sum_i tau_i (xi_i - 1/6),   c_R scaled to the central two-loop K/2B 1.18672 [TL]
  requirement: xi_eff >= xi_req(M_h) (H_max >= H_K1), xi_req(125.347) from xi_sm.json.
Output: out/xi_combine.json and printed lines."""
import json, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
O = HERE / 'out'
rs = json.loads((O / 'xi_resp.json').read_text())
rn = json.loads((O / 'xi_run.json').read_text())
sm = json.loads((O / 'xi_sm.json').read_text())
BL = rn['blocks']                                  # R L P S X
K2B_1L = rs['vacuum']['K2B']; K2B_C = 1.18672      # [TL] two loops along r1 (rider INF)
c1 = np.array([rs['tree_coef'][b]['xi'] for b in BL])
tau = np.array([rs['thr_scalar'][b]['xi'] for b in BL])
thr = rs['thr_vf']['xi']
xreq = {k: v for k, v in sm['xi_req'].items()}
XR = xreq['125.347']
out = dict(c_1loop=c1.tolist(), tau=tau.tolist(), thr_vf=thr, xi_req=xreq)


def xi_eff(xi, K2B=K2B_C, c=c1):
    c = c.copy(); c[0] = -K2B
    xi = np.asarray(xi, float)
    return float(c @ xi + thr + tau @ (xi - 1 / 6))


lines = []
def pr(s):
    print(s); lines.append(s)


x16 = np.full(5, 1 / 6)
pr(f'record (all 1/6): xi_eff {xi_eff(x16):+.5f} (rider central -0.03976); requirement at M_h 125.347: {XR:+.5f}')
pr(f'scalar-threshold coefficients tau: ' + ', '.join(f'{b} {t:+.5f}' for b, t in zip(BL, tau)) +
   f'; sum {tau.sum():+.5f} (all xi_i = 0 adds {-tau.sum() / 6:+.5f})')
need = XR - xi_eff(x16)
pr(f'needed shift over the record: {need:+.5f}')
# one block (or a set) moved at m_R, others 1/6
sets = {'Delta (R=L)': ['R', 'L'], 'Phi': ['P'], 'Sigma': ['S'], 'doublets (Phi, Sigma)': ['P', 'S'],
        'all (common)': BL, 'Delta + Sigma': ['R', 'L', 'S']}
req_mR = {}
for lab, bs in sets.items():
    v = np.array([1.0 if b in bs else 0.0 for b in BL])
    slope = xi_eff(x16 + v) - xi_eff(x16)       # linear
    d = need / slope
    req_mR[lab] = dict(slope=slope, delta=d, xi=1 / 6 + d, pct=100 * d * 6)
    pr(f'  at m_R, move {lab:22s}: slope {slope:+.5f}; survive iff xi {">=" if slope > 0 else "<="} {1 / 6 + d:.4f} '
       f'({100 * d * 6:+.1f} % of 1/6)')
out['req_at_mR'] = req_mR
xi0 = np.zeros(5)
pr(f'common xi(m_R) = 0: xi_eff {xi_eff(xi0):+.5f}; common 1e-3: {xi_eff(np.full(5, 1e-3)):+.5f}')
out['common0_mR'] = xi_eff(xi0)
# K/2B spread at common 0 and at 1/6
for K in (K2B_1L, 1.13771, 1.31785):
    pr(f'  K/2B {K:.5f}: all 1/6 -> {xi_eff(x16, K):+.5f}; common 0 at m_R -> {xi_eff(xi0, K):+.5f}')
# running from Lambda_b
props = {'full (Lambda_b -> m_R)': rn['P_Lb_to_mR']}
for k, v in rn.items():
    if k.startswith('P_from_tau_'):
        props[f'from tau {k[11:]}'] = v
run = {}
for lab, P in props.items():
    P = np.array(P)
    cC = c1.copy(); cC[0] = -K2B_C
    e = (cC + tau) @ P                      # d xi_eff / d xi_i(start)
    row = dict(e=e.tolist())
    for st, x0 in (('0', 0.0), ('1e-3', 1e-3), ('1/6', 1 / 6)):
        xm = 1 / 6 + P @ (np.full(5, x0) - 1 / 6)
        row[st] = dict(xi_mR=xm.tolist(), xi_eff=xi_eff(xm))
    # Phi start needed (others at 0) for survival
    base = 1 / 6 + P @ (np.zeros(5) - 1 / 6)
    xe0 = xi_eff(base)
    row['Phi_start_needed_others0'] = float((XR - xe0) / e[2])
    row['Phi_start_needed_others16'] = float(1 / 6 + (XR - xi_eff(x16)) / e[2])
    # the start that gives a common xi(m_R) = 0 (inverse running)
    row['start_for_common0_at_mR'] = (1 / 6 + np.linalg.solve(P, np.full(5, -1 / 6))).tolist()
    run[lab] = row
    pr(f'running {lab}: d xi_eff/d xi_i(start) = ' + ', '.join(f'{b} {x:+.4f}' for b, x in zip(BL, e)))
    for st in ('0', '1e-3'):
        pr(f'   start {st}: xi(m_R) = ' + ', '.join(f'{b} {x:.4f}' for b, x in zip(BL, row[st]['xi_mR'])) +
           f'; xi_eff {row[st]["xi_eff"]:+.5f}')
    pr(f'   Phi start needed (others 0): {row["Phi_start_needed_others0"]:.3f}; (others 1/6): '
       f'{row["Phi_start_needed_others16"]:.3f}')
    pr(f'   start giving common xi(m_R) = 0: ' + ', '.join(f'{b} {x:.3f}' for b, x in zip(BL, row['start_for_common0_at_mR'])))
out['running'] = run
out['lines'] = lines
(O / 'xi_combine.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
