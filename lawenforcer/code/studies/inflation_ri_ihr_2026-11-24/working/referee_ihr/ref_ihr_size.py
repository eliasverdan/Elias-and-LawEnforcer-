"""Referee IH-R: what the Part A choices and the matching's own uncertainties do to H_max and the label (sizing; nothing
here is a label input). Reads out_ref/ref_ihr_partA.json and out_ref/ref_ihr_dtau.json (own Part A and d_tau terms)
and Check LD's F blocks; SM side by Check IH's referee library (ref_ih_lib, read-only), as in ref_ihr_sm.py.

 1. H_max at the alternative xi_eff(k): IH-R's; the threshold's response with F's K/2B at X's vacuum; the threshold at
    Check RI's point with F's K/2B; that plus the d_tau terms (tau's derivatives with the couplings at x_k, and, BEST,
    with the couplings near tau*, ref_ihr_dtau.py); and (k = 1) the fields-run K/2B of Check RI's referee
    (REFEREE_RI finding 3, old plane: K 0.019009 / B 0.008168 against 0.018440 / 0.007577).
 2. M_h,req at the BEST xi_eff, and the margins M_h - M_h,req.
 3. The flat-space barrier top against h_min at H_K1 and at H_max (the return after inflation, as DISPOSITIONS_IH F14).
 4. The record's named M_h corrections and omissions against the margins: Check LD's kappa term (F6), Check RI's
    fields-run and V2-freeze shifts (F3, F7), and the two-loop running that RI omits, transplanted from Check LD's
    fixed-scale (b) - (a) differences along r1 (ESTIMATE by analogy only).
Usage: py -3.11 ref_ihr_size.py   Output: stdout; out_ref/ref_ihr_size.json
"""
import sys
sys.dont_write_bytecode = True
import json   # noqa: E402
import math   # noqa: E402
import pathlib   # noqa: E402
import time   # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
CK = W.parent
NOTES = CK.parent
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
IHREF = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working' / 'referee_ih'
sys.path.insert(0, str(IHREF))
t00 = time.time()
import numpy as np   # noqa: E402
from scipy.optimize import brentq   # noqa: E402
import ref_ih_lib as RL   # noqa: E402  (read-only)

H_K1 = 1.3494e10 / 2
OUTF = HERE / 'out_ref' / 'ref_ihr_size.json'
RES = {}


def log(m):
    print(f'[{time.time() - t00:6.0f} s] {m}', flush=True)


def jload(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def save():
    def cl(v):
        if isinstance(v, dict):
            return {str(k): cl(w) for k, w in v.items()}
        if isinstance(v, (list, tuple)):
            return [cl(w) for w in v]
        if isinstance(v, (np.floating, np.integer)):
            return v.item()
        if isinstance(v, float) and (math.isinf(v) or math.isnan(v)):
            return str(v)
        return v
    OUTF.write_text(json.dumps(cl(RES), indent=1), encoding='utf-8')


def hmax_R1(P, lo=1e8, hi=3e11, n=41, Bc=180.0):
    Hs = np.exp(np.linspace(math.log(lo), math.log(hi), n))
    Bs = [RL.Bst(H, P)['B'] for H in Hs]
    ok = [i for i in range(n) if Bs[i] >= Bc]
    if not ok:
        return lo
    if max(ok) == n - 1:
        return hi
    i = max(ok)
    f = lambda lh: min(RL.Bst(math.exp(lh), P)['B'], 1e12) - Bc
    return math.exp(brentq(f, math.log(Hs[i]), math.log(Hs[i + 1]), xtol=1e-11))


PA = jload(HERE / 'out_ref' / 'ref_ihr_partA.json')['k']
SM = jload(HERE / 'out_ref' / 'ref_ihr_sm.json')
DT = jload(HERE / 'out_ref' / 'ref_ihr_dtau.json')['k']
KS = [k for k in ('0.5', '1', '2') if k in PA]
# the best estimate: the threshold at Check RI's point with the matching's K/2B, plus the d_tau terms with tau's
# derivatives at couplings near tau* (ref_ihr_dtau.py)
for k in KS:
    alt = PA[k]['xi_eff_alternatives']
    alt['RI_point_F_resp_dtau_imp'] = alt['RI_point_F_resp'] + DT[k]['dc_dtau']
    alt['BEST'] = alt['RI_point_F_resp_dtau_imp']
FB = {}
for k in ('0.5', '1', '2'):
    F = jload(LDW / 'out' / f'ld_ri_k{k}.json')['F']
    FB[k] = dict(x=math.exp(float(F['tau'])), tau=float(F['tau']), lam=float(F['lam']), Mh=float(F['Mh']),
                 K2B=F['K'] / (2 * F['B']))

# ---------------------------------------------------------------- 1. H_max at the alternative xi_eff
RES['alt'] = {}
for k in KS:
    alt = {nm: v for nm, v in PA[k]['xi_eff_alternatives'].items() if nm not in ('BEST', 'RI_point_F_resp_dtau_vac')}
    if k == '1':
        K2B_run = 0.019009 / (2 * 0.008168); K2B_asrun = 0.018440 / (2 * 0.007577)
        ts = PA[k]['A_dec']['t_s']
        alt['fields_run_K2B_estimate'] = alt['ihr'] - (K2B_run - K2B_asrun) * (1.0 / 6.0 + ts)
    rows = {}
    for nm, xi in alt.items():
        h = hmax_R1(RL.Prof(FB[k]['x'], xi, lam_x=FB[k]['lam']))
        rows[nm] = dict(xi=xi, H_max=h, ratio=h / H_K1)
    RES['alt'][k] = rows
    log(f'k = {k}: ' + '; '.join(f'{nm} xi {v["xi"]:+.5f} -> {v["ratio"]:.3f} H_K1' for nm, v in rows.items()))
    save()

# ---------------------------------------------------------------- 2. M_h,req at the d_tau-corrected xi_eff
RES['Mh_req_alt'] = {}
for k in KS:
    xi = PA[k]['xi_eff_alternatives']['BEST']
    fb = FB[k]
    f = lambda l: math.log(hmax_R1(RL.Prof(fb['x'], xi, lam_x=l)) / H_K1)
    lr = brentq(f, fb['lam'] - 0.003, fb['lam'] + 0.003, xtol=2e-8)
    P = RL.Prof(fb['x'], xi, lam_x=lr)
    RES['Mh_req_alt'][k] = dict(xi=xi, lam_req=lr, Mh_req=P.Mh, margin=fb['Mh'] - P.Mh,
                                Mh_req_ihr=SM['Mh_req'][k]['Mh_req'])
    log(f'k = {k}: at xi {xi:+.5f} (RI point, F response, d_tau terms): M_h,req {P.Mh:.4f} GeV (IH-R xi: '
        f'{SM["Mh_req"][k]["Mh_req"]:.4f}); margin {fb["Mh"] - P.Mh:+.4f} GeV')
    save()

# ---------------------------------------------------------------- 3. the return after inflation
RES['return'] = {}
for k in ('0.5', '1', '2'):
    fb = FB[k]
    P = RL.Prof(fb['x'], SM['points'][k]['xi_eff'], lam_x=fb['lam'])
    top = RL.flat_top(P)
    hm = SM['points'][k]['H_max']
    st_max = RL.Bst(hm * (1 - 1e-6), P)
    st_k1 = RL.Bst(H_K1, P)
    RES['return'][k] = dict(flat_top=top, h_min_at_H_max=st_max['h_min'], h_bar_at_H_max=st_max['h_bar'],
                            h_min_at_H_K1=st_k1['h_min'], kind_at_H_K1=st_k1['kind'])
    log(f'k = {k}: flat barrier top {top:.3e} GeV; at H_max h_min {st_max["h_min"]:.3e}, h_bar {st_max["h_bar"]:.3e}; '
        f'at H_K1 {st_k1["kind"]}, h_min {st_k1["h_min"]}')
save()

# ---------------------------------------------------------------- 4. the matching's named corrections and omissions
# Check LD along r1 (NOTE s.5): (a) and (b) two-loop M_h at x = 0.5, 1, 2
a_ = {0.5: 123.787, 1.0: 125.171, 2.0: 126.282}
b_ = {0.5: 125.104, 1.0: 125.171, 2.0: 124.832}
t = np.array([math.log(0.5), 0.0, math.log(2.0)])
d = np.array([b_[0.5] - a_[0.5], 0.0, b_[2.0] - a_[2.0]])
co = np.polyfit(t, d, 2)
RES['matching'] = dict(b_minus_a_fit=co.tolist(), rows={})
for k in ('0.5', '1', '2'):
    fb = FB[k]
    tr = float(np.polyval(co, fb['tau']))
    req = SM['Mh_req'][k]['Mh_req']
    kap = {'0.5': 0.001, '1': 0.0, '2': -0.070}[k]
    row = dict(tau=fb['tau'], Mh=fb['Mh'], Mh_req=req, margin=fb['Mh'] - req, kappa_shift=kap,
               b_transplant=tr, Mh_with_b_transplant=fb['Mh'] + tr, passes_with_b_transplant=fb['Mh'] + tr >= req)
    RES['matching']['rows'][k] = row
    log(f'k = {k}: tau {fb["tau"]:+.3f}; M_h {fb["Mh"]:.3f}, M_h,req {req:.3f}, margin {fb["Mh"] - req:+.3f} GeV; kappa term '
        f'{kap:+.3f}; (b)-(a) transplanted {tr:+.2f} GeV -> {fb["Mh"] + tr:.2f} ({"pass" if fb["Mh"] + tr >= req else "fail"})')
lab = lambda p: 'IHR-HOLDS' if all(p.values()) else ('IHR-MARGINAL' if p['1'] else 'IHR-FAILS')
pt = {k: RES['matching']['rows'][k]['passes_with_b_transplant'] for k in ('0.5', '1', '2')}
RES['matching']['label_with_b_transplant'] = lab(pt)
log(f'label with the transplanted (b) - (a) shifts (ESTIMATE): {lab(pt)} {pt}')
save()

# ---------------------------------------------------------------- 5. the measured M_h (way (ii)) with IH-R's xi_eff
RES['way_ii'] = {}
for k in ('0.5', '1', '2'):
    fb = FB[k]
    xis = {'ihr': SM['points'][k]['xi_eff']}
    if k in PA:
        xis['dtau'] = PA[k]['xi_eff_alternatives']['BEST']
    row = {}
    for nm, xi in xis.items():
        P = RL.Prof(fb['x'], xi, lam_Mt=RL.lam_obs(125.20, 172.57))
        h = hmax_R1(P)
        row[nm] = dict(xi=xi, Mh=P.Mh, lam_mu_m=P.lam_x, H_max=h, ratio=h / H_K1)
    if k == '1':
        xi = xis.get('dtau', xis['ihr'])
        f = lambda mt: math.log(hmax_R1(RL.Prof(fb['x'], xi, lam_Mt=RL.lam_obs(125.20, mt), Mt=mt)) / H_K1)
        mt_req = brentq(f, 171.0, 172.57, xtol=1e-4)
        row['Mt_req'] = dict(xi=xi, Mt_req=mt_req)
        fm = lambda mh: math.log(hmax_R1(RL.Prof(fb['x'], xi, lam_Mt=RL.lam_obs(mh, 172.57))) / H_K1)
        row['Mh_req_way_ii'] = dict(xi=xi, Mh_req=brentq(fm, 125.0, 126.5, xtol=1e-4))
    RES['way_ii'][k] = row
    log(f'k = {k}, measured M_h 125.20 (way (ii), central M_t, alpha_s): '
        + '; '.join(f'{nm}: xi {v["xi"]:+.4f}, lambda(mu_m) {v["lam_mu_m"]:+.6f}, H_max/H_K1 {v["ratio"]:.3f}'
                    for nm, v in row.items() if 'ratio' in v)
        + (f'; M_t,req {row["Mt_req"]["Mt_req"]:.3f} GeV, M_h,req {row["Mh_req_way_ii"]["Mh_req"]:.3f} GeV'
           if 'Mt_req' in row else ''))
    save()
RES['sec'] = round(time.time() - t00, 1)
save()
log('done')
