"""Rider INF: assemble inputs_<POINT>.json for inf_score.py (PROTOCOL_INF s.1 (a), (d)).

Per entry, in order of preference:
 [TL] the two-loop rider's own number for the frozen input (Check LD along r1: ld_bv / ld_btreat / ld_ri at the point),
      if its output file exists in ../twoloop/out/;
 [E]  otherwise PROTOCOL_INF s.1(a)'s estimate: K1's record value + the shift new - K1 of the nearest computed quantity:
      K/2B: + Delta X(x) (this rider's one-loop X-subspace K/2B, new - K1; interpolated in ln x for IH-R's x_k);
      lambda: + the two-loop rider's shift of the same treatment without r1 (BV two loops (a) at x = 1, BV one loop
      at x = 1, BV (b) at x = 0.5, 2; RI as-run two loops at each k; else the k = 1 shift).
 delta_thr: this rider's Part A [C] at x = 0.5, 1, 2; at IH-R's x_k by a quadratic in ln x through them ([E]; on K1
 this reproduces Check IH-R's thresholds to 3e-5).
Usage: py -3.11 make_inputs.py POINT"""
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
LDO = NOTES / 'light_direction_ld_2026-11-23' / 'working' / 'out'
BVO = NOTES / 'benchmark_check_bv_2026-11-22' / 'working' / 'out'
RIO = NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working' / 'out'
IHO = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working' / 'out'
TLO = HERE.parent / 'out' / 'tl'          # Test SP: this test's two-loop outputs (../out/tl/)
P = sys.argv[1]
sys.path.insert(0, str(HERE.parent))
import sp_common as SC                       # noqa: E402  (Test SP: points)


def L(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def opt(p):
    return L(p) if pathlib.Path(p).exists() else None


# ---- this rider's Part A (x = 1 from inf_xi_<P>.json, 0.5 and 2 from inf_xi_<P>_0.5_2.json); K1 from Check IH
X = {}
for f in (HERE / 'out' / f'inf_xi_{P}.json', HERE / 'out' / f'inf_xi_{P}_0.5_2.json'):
    d = opt(f)
    if d:
        for k, e in d.get('x', {}).items():
            if 'delta_thr' in e:
                X[float(k)] = dict(K2B=e['k2b']['K2B'], dthr=e['delta_thr'])
ihx = L(IHO / 'ih_xi.json')['x']
XK1 = {float(k): dict(K2B=e['k2b']['K2B'], dthr=e['delta_thr']) for k, e in ihx.items()}
xs = sorted(X)
lx = np.log(xs)


def interp(key_new, x):
    if len(xs) == 3:
        return float(np.polyval(np.polyfit(lx, [X[v][key_new] for v in xs], 2), math.log(x)))
    return None


def dX(x):
    """Delta X K/2B (new - K1) at x: exact at computed x, else quadratic in ln x (needs 3 points), else the x = 1 shift."""
    if x in X:
        return X[x]['K2B'] - XK1[x]['K2B'], 'C'
    if len(xs) == 3:
        k1 = np.polyfit(np.log([0.5, 1.0, 2.0]), [XK1[v]['K2B'] for v in (0.5, 1.0, 2.0)], 2)
        return float(interp('K2B', x) - np.polyval(k1, math.log(x))), 'E-interp'
    return X[1.0]['K2B'] - XK1[1.0]['K2B'], 'E-x1'


def dthr(x):
    if x in X:
        return X[x]['dthr'], 'C'
    if len(xs) == 3:
        return interp('dthr', x), 'E-interp'
    return XK1.get(x, {}).get('dthr', None), 'missing'


# ---- K1 record inputs
bv = {round(float(r['x']), 6): r for r in L(LDO / 'ld_bv_r1.json')['scales']}
bt = {round(float(r['x']), 6): r for r in L(LDO / 'ld_btreat.json')['rows']}
bvK1 = {round(float(r['x']), 6): r for r in L(BVO / 'bv_run_K1.json')['scales']}
btK1 = {round(float(r['x']), 6): r for r in L(BVO / 'bv_btreat_K1.json')['rows']}
out = dict(point=P, H_K1=1.3494e10 / 2, notes={}, IH={}, IHR={})

# ---- IH cases
tl_bv = opt(TLO / f'bv_run_{P}_x1.json')
tl_ldbv = opt(TLO / f'ld_bv_{P}_x1.json') or opt(TLO / f'ld_bv_r1_{P}_x1.json')
for case, sub in (('two_x1', 'two'), ('one_x1', 'one')):
    if tl_ldbv and (tl_ldbv['scales'][0] if 'scales' in tl_ldbv else tl_ldbv).get(sub, {}).get('lam') is not None:
        r = (tl_ldbv['scales'][0] if 'scales' in tl_ldbv else tl_ldbv)[sub]
        out['IH'][case] = dict(x=1.0, K2B=r['K_eff'] / (2 * r['B_eff']), lam=r['lam'], Mh=r['Mh'], src='TL ld_bv', tag='TL')
    elif tl_bv:
        rK = bv[1.0][sub]; rn = tl_bv['scales'][0][sub]
        rk1 = bvK1[1.0][sub] if sub == 'two' else bv[1.0]['bv_one']
        d, t = dX(1.0)
        out['IH'][case] = dict(x=1.0, K2B=rK['K_eff'] / (2 * rK['B_eff']) + d, lam=rK['lam'] + (rn['lam'] - rk1['lam']),
                               Mh_est=rK['Mh'] + (rn['Mh'] - rk1['Mh']), src=f'E: K1 LD {sub} + dX({t}) + BV {sub} shift',
                               tag='E', alt_K2B_BVshift=rK['K_eff'] / (2 * rK['B_eff'])
                               + (rn['K_eff'] / (2 * rn['B_eff']) - (rk1['K_eff'] / (2 * rk1['B_eff']))))
    if case in out['IH']:
        out['IH'][case]['delta_thr'], out['IH'][case]['thr_tag'] = dthr(1.0)
for x, case in ((0.5, 'b_x0.5'), (2.0, 'b_x2')):
    tl_ldbt = opt(TLO / f'ld_btreat_{P}_x{x:g}.json')
    tl_bt = opt(TLO / f'bv_btreat_{P}_x{x:g}.json')
    rK = bt[x]
    th, tt = dthr(x)
    r = None
    if tl_ldbt:
        r = tl_ldbt.get('row') or ([q for q in tl_ldbt.get('rows', []) if abs(float(q['x']) - x) < 1e-9] or [None])[0]
    if r and r.get('lam_b') is not None:
        out['IH'][case] = dict(x=x, K2B=r['K'] / (2 * r['B']), lam=r['lam_b'], Mh=r['Mh_b'], src='TL ld_btreat', tag='TL')
    elif tl_bt and tl_bt.get('row', {}).get('lam_b') is not None:
        rn = tl_bt['row']; rk1 = btK1[x]
        d, t = dX(x)
        out['IH'][case] = dict(x=x, K2B=rK['K'] / (2 * rK['B']) + d, lam=rK['lam_b'] + (rn['lam_b'] - rk1['lam_b']),
                               Mh_est=rK['Mh_b'] + (rn['Mh_b'] - rk1['Mh_b']), src=f'E: K1 LD (b) + dX({t}) + BV (b) shift',
                               tag='E')
    if case in out['IH']:
        out['IH'][case]['delta_thr'], out['IH'][case]['thr_tag'] = th, tt

# ---- IH-R
rshift = {}
for k in (0.5, 1.0, 2.0):
    rn = opt(TLO / f'ri_run_{P}_k{k:g}.json')
    if rn and rn.get('two', {}).get('lam') is not None:
        rk1 = L(RIO / f'ri_run_k{k:g}.json')['two']
        rshift[k] = dict(dlam=rn['two']['lam'] - rk1['lam'], dMh=rn['two']['Mh'] - rk1['Mh'],
                         x_new=rn['two'].get('mu_over_mR'), x_K1=math.exp(rk1['tau_vac']))
out['studies']['RI_shifts'] = {f'{k:g}': v for k, v in rshift.items()}
for k in (0.5, 1.0, 2.0):
    tl_F = opt(TLO / f'ld_ri_{P}_k{k:g}.json')
    FK = L(LDO / f'ld_ri_k{k:g}.json')['F']
    if tl_F:
        F = tl_F['F']; x = math.exp(float(F['tau']))
        e = dict(x=x, K2B=F['K'] / (2 * F['B']), lam=F['lam'], Mh=F['Mh'], src='TL ld_ri F', tag='TL')
    else:
        sh = rshift.get(k) or rshift.get(1.0)
        if sh is None:
            continue
        x = sh['x_new'] if k in rshift and sh.get('x_new') else math.exp(float(FK['tau']))
        d, t = dX(x)
        e = dict(x=x, K2B=FK['K'] / (2 * FK['B']) + d, lam=FK['lam'] + sh['dlam'], Mh_est=FK['Mh'] + sh['dMh'],
                 src=f'E: K1 LD F + dX({t}) + RI as-run shift ({"own k" if k in rshift else "k=1"})', tag='E')
    e['delta_thr'], e['thr_tag'] = dthr(e['x'])
    out['IHR'][f'{k:g}'] = e
# ---- last resort [E-engine]: no two-loop-rider number at all for a case. M_h shift = the engine records' one-loop
# M_h(dK1) shift (S2H_<P> vs S2H_CTRL), applied to K1's record M_h of the case; lambda from that M_h at x (central inputs).
BSO = NOTES / 'benchmark_sextet_bs_2026-11-25' / 'working' / 'out'
# Test SP: the point's M_h(dK1) is Test WR's stored one (H_b: S2H_H_b), against the same K1 control S2H_CTRL
_mh_pt = (L(BSO / 'S2H_H_b.json')['s2']['final']['dk1']['Mh_dK1'] if P == 'Hb' else SC.wr_json(P)['Mh_dK1'])
dMh_eng = _mh_pt - L(BSO / 'S2H_CTRL.json')['s2']['final']['dk1']['Mh_dK1']
out['studies']['dMh_engine'] = dMh_eng
need = [c for c in ('two_x1', 'one_x1', 'b_x0.5', 'b_x2') if c not in out['IH']] + \
       [k for k in ('0.5', '1', '2') if k not in out['IHR']]
if need:
    sys.path.insert(0, str(NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'))
    import ih_sm_lib as SL
    rec = dict(two_x1=(1.0, bv[1.0]['two']['K_eff'] / (2 * bv[1.0]['two']['B_eff']), bv[1.0]['two']['Mh']),
               one_x1=(1.0, bv[1.0]['one']['K_eff'] / (2 * bv[1.0]['one']['B_eff']), bv[1.0]['one']['Mh']))
    rec['b_x0.5'] = (0.5, bt[0.5]['K'] / (2 * bt[0.5]['B']), bt[0.5]['Mh_b'])
    rec['b_x2'] = (2.0, bt[2.0]['K'] / (2 * bt[2.0]['B']), bt[2.0]['Mh_b'])
    for k in ('0.5', '1', '2'):
        FK = L(LDO / f'ld_ri_k{k}.json')['F']
        rec[k] = (math.exp(float(FK['tau'])), FK['K'] / (2 * FK['B']), FK['Mh'])
    for c in need:
        x, k2b, mh = rec[c]
        d, t = dX(x)
        th, tt = dthr(x)
        mh_new = mh + dMh_eng
        lam = SL.Profile(x, 0.0, 'ii', Mh=mh_new).lam_x
        e = dict(x=x, K2B=k2b + d, lam=lam, Mh_est=mh_new, delta_thr=th, thr_tag=tt, tag='E-engine',
                 src=f'E-engine: K1 record M_h {mh:.3f} + engine dK1 shift {dMh_eng:+.3f}; K/2B + dX({t})')
        (out['IH'] if c in rec and not c[0].isdigit() else out['IHR'])[c] = e
(HERE / f'inputs_{P}.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
print(json.dumps(out, indent=1))
