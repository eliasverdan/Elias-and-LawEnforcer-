"""Test GL-W, W-G (reported estimates only; protocol s.9).
(1) Scale variation at the R3 window centres (all fits): method 2 at mu_j = mu* 2^(j/4), j = -4..4 (mu_j >= m_R), and
    W1's range [mu* e^-1/2, e mu*]; u_d = max |ln(M(mu_j)/M_WR)|.
(2) The O(248) boundary series (Kleinert et al., hep-th/9503230, as GL-C's c2_boundary.py).
(3) Two-loop gauge running with Sigma at the R3 window centres, all fits: M_WR(2L gauge)/M_WR(1L) at fixed Lambda_b.
Usage: python glw_higher.py > glw_higher_run<N>_output.txt ; writes glw_higher.json."""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import quad
import glw_lib as L

H = L.assert_frozen(L.FROZEN)
print('frozen protocol prefix sha256', H, flush=True)
WIN = json.load(open(L.HERE / 'glw_windows.json'))
assert WIN['protocol_sha256'] == H
R3 = [[0.5681, 'D'], [0.5681, 'S'], [1e-5, 'H']]
rows = [r for r in WIN['rows'] if r['window'].get('L_c') and r['case'] in R3]
out = dict(protocol_sha256=H, scale=[], twoloop=[], boundary=None)
T0 = time.time()

# ---------------- (2) O(248) boundary series ----------------
n = 248
b = L.on_b(n)
K = L.K16
print(f'(2) n = {n}: b_k (d lambda_N/dt = sum b_k lambda^(k+1), W1 normalisation): ' + ', '.join(f'{x:+.6e}' for x in b), flush=True)
print(f'    checks: b_1 = 2(n+8)/16pi^2 = {2 * (n + 8) / K:.6f}; b_2 = -12(3n+14)/(16pi^2)^2 = {-12 * (3 * n + 14) / K ** 2:.6f}', flush=True)


def beta(lam, k):
    return sum(b[j] * lam ** (j + 2) for j in range(k))


trunc = []
for k in range(1, 6):
    poly = np.array([b[j] for j in range(k)][::-1])
    roots = np.roots(poly) if k > 1 else np.array([])
    pos = sorted(r.real for r in roots if abs(r.imag) < 1e-10 and r.real > 0)
    rec = dict(k=k, fixed_points=pos)
    for lmax in (2.0, 4.0, math.inf):
        if pos and pos[0] <= lmax:
            rec[f'T_{lmax}'] = None; continue
        if lmax == math.inf:
            val = quad(lambda x: 1 / beta(x, k), 1.0, 50.0, limit=200)[0] + \
                quad(lambda y: 1 / (beta(1 / y, k) * y * y), 1e-12, 1 / 50.0, limit=200)[0]
        else:
            val = quad(lambda x: 1 / beta(x, k), 1.0, lmax, limit=200)[0]
        rec[f'T_{lmax}'] = val
    trunc.append(rec)
    fp = ', '.join(f'{p:.4f}' for p in pos) if pos else 'none'
    g_ = lambda v: 'undefined' if v is None else f'{v:.5f}'
    print(f'    truncation k = {k}: UV fixed points {fp}; T(2 -> 1) {g_(rec["T_2.0"])}, T(4 -> 1) {g_(rec["T_4.0"])}, '
          f'T(inf -> 1) {g_(rec["T_inf"])} e-folds', flush=True)
rel = {}
for lam in (0.25, 0.5, 1.0, 2.0):
    rel[str(lam)] = [b[j] * lam ** j / b[0] for j in range(5)]
    print(f'    relative size of the k-loop term at lambda_N = {lam}: ' + ', '.join(f'{x:+.4f}' for x in rel[str(lam)]), flush=True)
aLO = n / (8 * math.pi ** 2)
print(f'    large n: leading rate n/8pi^2 = {aLO:.5f} vs one loop (n+8)/8pi^2 = {b[0]:.5f}; T(inf -> 1) {1 / aLO:.5f} vs '
      f'{1 / b[0]:.5f} e-fold; O(1/n) series variable x = 6 n lambda_N/16pi^2 = {6 * n / K:.4f} lambda_N', flush=True)
anyfp = any(r['fixed_points'] for r in trunc)
Tinf = [r['T_inf'] for r in trunc if r['T_inf'] is not None]
spread = (max(Tinf) - min(Tinf)) if Tinf else None
BR = 'BR-CONTROLLED' if (not anyfp and spread is not None and spread <= math.log(1.25)) else 'BR-UNCONTROLLED'
print(f'    truncations with a UV fixed point: {[r["k"] for r in trunc if r["fixed_points"]]}; T(inf -> 1) of the others '
      f'{[round(x, 5) for x in Tinf]} (spread {spread}); reading (GL-C BR rule): {BR}', flush=True)
out['boundary'] = dict(n=n, b=b, truncations=trunc, rel=rel, large_n=dict(aLO=aLO, a1=b[0]), BR=BR, spread=spread)

# ---------------- (1) and (3) at the R3 centres ----------------
W = L.GLW('sigma')
g2l = L.Gauge2L(W)
for r in rows:
    case, flab, w = r['case'], r['fit'], r['window']
    fit = L.fit_by_label(flab)
    Lb = w['L_c']
    su, info = W.up(case[0], case[1], fit, 3e16)
    gwp = W.point(su, Lb, 1e4)
    M0 = gwp['MWR']; mus = gwp['mustar']; sd = gwp['sd']
    sc = []
    for j in range(-4, 5):
        mu = mus * 2 ** (j / 4)
        if mu < L.MR * (1 - 1e-12):
            continue
        m2 = W.method2(sd, su, math.log(mu))
        sc.append((mu / mus, m2.get('MWR')))
    ud = max(abs(math.log(m / M0)) for _, m in sc if m)
    sc_w1 = []
    for x in np.linspace(-0.5, 1.0, 13):
        mu = mus * math.exp(x)
        if mu < L.MR * (1 - 1e-12) or mu >= Lb:
            continue
        m2 = W.method2(sd, su, math.log(mu))
        sc_w1.append((math.exp(x), m2.get('MWR')))
    ud_w1 = max(abs(math.log(m / M0)) for _, m in sc_w1 if m)
    rec = dict(case=case, fit=flab, Lb=Lb, MWR=M0, mustar=mus, v=gwp['v'], scale=sc, u_d=ud, scale_W1=sc_w1, u_d_W1=ud_w1)
    print(f"(1) ({case[0]:g}, {case[1]}) {flab} L_c {Lb:.4e}: M_WR {M0:.4e}, mu* {mus:.4e} (mu*/m_R {mus / L.MR:.3f}), "
          f"v/mu* {gwp['v'] / mus:.3f}; method 2 at mu/mu* = " + ', '.join(f'{x:.3f}:{(m / M0 if m else float("nan")):.4f}' for x, m in sc) +
          f"; u_d = {ud:.4f}; W1's range up to e mu*: u_d = {ud_w1:.4f}", flush=True)
    out['scale'].append(rec)
    # (3) two-loop gauge
    su2 = L.run_up_2L(W, g2l, case[0], case[1], fit, 3e16)
    su2.t_events = [np.array([])]
    sd2 = W.down(su2, 1e4, Lb)
    r2 = W.method1(sd2, su2)
    M2 = r2['MWR'] if (r2 and r2.get('B', 0) > 0 and 'MWR' in r2) else None
    gb1 = W.S.unpack(su.sol(math.log(Lb)))[0]; gb2 = W.S.unpack(su2.sol(math.log(Lb)))[0]
    rec2 = dict(case=case, fit=flab, Lb=Lb, MWR_1L=M0, MWR_2Lgauge=M2, ratio=(M2 / M0 if M2 else None),
                mustar_2L=(r2['mustar'] if r2 else None), g_at_Lb_1L=gb1, g_at_Lb_2L=gb2)
    out['twoloop'].append(rec2)
    print(f"(3) ({case[0]:g}, {case[1]}) {flab}: two-loop gauge running: M_WR {M2 if M2 is None else round(M2 / 1e13, 4)}e13 vs "
          f"{M0 / 1e13:.4f}e13 (ratio {rec2['ratio'] if rec2['ratio'] is None else round(rec2['ratio'], 4)}); g(Lambda_b) 1L "
          f"{[round(gb1[k], 5) for k in '4LR']} 2L {[round(gb2[k], 5) for k in '4LR']}", flush=True)
json.dump(L.jclean(out), open(L.HERE / 'glw_higher.json', 'w'), indent=1)
print(f'done in {time.time() - T0:.0f} s', flush=True)
