"""Test GL-C, C3 (decisive; protocol working/GLC_PROTOCOL.txt s.4): m_R from the GW vacuum's own heavy spectrum,
self-consistent rematch, Lambda_b^sc. Windows from c1_scan_out/worker*.json.
Usage: python c3_thresholds.py [cases] > c3_thresholds_run<N>_output.txt ; writes c3_out/c3_<tag>.json.
cases: 'all' (default) or 'R3'."""
import sys, math, json, time, glob
import numpy as np
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G
import glc_thresholds as T

H = G.assert_frozen()
print('frozen protocol prefix sha256', H, flush=True)
which = sys.argv[1] if len(sys.argv) > 1 else 'all'
t0 = time.time()
m = G.Model(npts=44)
w = m.w
emb = T.SMEmbed(m)
sm = T.sm_solution()
print(f'SM y_t at m_R = 4.518e13: {sm.sol(math.log(G.MR))[3]:.6f} (W1 uses 0.458480)', flush=True)
wins = {}
for f in glob.glob(str(G.HERE / 'c1_scan_out' / 'worker*.json')):
    for c in json.load(open(f))['cases']:
        wins[(c['fmax'], c['pattern'])] = c['window']
R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
CASES = R3 if which == 'R3' else sorted(wins)


def gw_limit(su, Lb, mu_match):
    tm = math.log(mu_match)
    sd = m.run_down_1L(su, 1e4 * w.cN, Lb, tm)
    r = m.gw_method1(sd, su)
    if r is not None and 'MWR' in r:
        return dict(crossing=True, MWR=r['MWR'], v=r['v'], t_eval=r['tstar'], c=r['cs'], g=r['g'], fam=r['fam'], B=r['B'], sd=sd)
    r2 = m.gw_method2(sd, su, tm)
    g, fam = su.unpack(su.sol(tm))
    return dict(crossing=False, MWR=r2['MWR'], v=r2['v'], t_eval=tm, c=sd.sol(tm), g=g, fam=fam, B=r2['B'], sd=sd)


def own(gw, su, second='portal', at_v=False, ln_kappa=0.0, smsol=None):
    smsol = smsol or sm
    if at_v:
        tv = min(max(math.log(gw['v']), gw['sd'].t[-1]), gw['sd'].t[0])     # stay inside the run (no extrapolation)
        c = gw['sd'].sol(tv); g, fam = su.unpack(su.sol(tv))
    else:
        c, g = gw['c'], gw['g']
    sp = T.spectrum(m, emb, c, g, gw['v'], second=second)
    D = T.thresholds_D(sp['heavy'], sp['rLQ'], ln_kappa=ln_kappa)
    r = T.mR_own(smsol, D, ln_kappa=ln_kappa)
    r['spec'] = sp
    return r


SU_CACHE = {}


def evaluate(case, Lb, full=True):
    fam0 = G.fam0_of(*case)
    if case not in SU_CACHE:
        SU_CACHE[case] = m.run_up(fam0, 2.435e18)
    su = SU_CACHE[case]
    gw = gw_limit(su, Lb, G.MR)
    o = own(gw, su)
    sp = o['spec']
    rec = dict(case=case, Lb=Lb, crossing=gw['crossing'], MWR=gw['MWR'], v=gw['v'], B=gw['B'], mR_own=o['MWR'],
               mR_own_ratio=o['MWR'] / G.MR, rho=gw['MWR'] / o['MWR'], g4_match=o['g4'], gL_match=o['gL'], yt_match=o['yt'],
               min_m2_over_MWR2=sp['min_m2'] / sp['MWR'] ** 2, m_dn_over_MWR=math.sqrt(max(sp['m2_dn'], 0)) / sp['MWR'],
               m_up_over_MWR=math.sqrt(max(sp['m2_up'], 0)) / sp['MWR'], rLQ=sp['rLQ'], rZp=sp['rZp'],
               scalon_over_MWR=math.sqrt(8 * gw['B']) * gw['v'] / gw['MWR'] if gw['B'] > 0 else None,
               scalar_mass_range=[min(math.sqrt(e['m2']) for b, lm, e in sp['heavy'] if e['m2'] > 0) / sp['MWR'],
                                  max(math.sqrt(e['m2']) for b, lm, e in sp['heavy'] if e['m2'] > 0) / sp['MWR']])
    MN = []
    for cp in gw['fam']:
        MN += list(cp['f'] * np.linalg.svd(w.M.ys['f'](m.nD5), compute_uv=False)[:1] * gw['v'])
    rec['M_nuR'] = MN
    if not full:
        return rec
    o_v = own(gw, su, at_v=True)
    o_k = [own(gw, su, ln_kappa=math.log(k)) for k in (0.5, 2.0)]
    u_spec = abs(math.log(o_v['MWR'] / o['MWR']))
    u_match = max(abs(math.log(x['MWR'] / o['MWR'])) for x in o_k)
    rec.update(u_spec=u_spec, u_match=u_match, u=u_spec + u_match)
    # rematch at mu_m = m_R(own)
    mu_m = o['mu']
    su_m = m.run_up(G.fam0_of(case[0], case[1], y3=o['yt']), 2.435e18, g0={'4': o['g4'], 'L': o['gL'], 'R': o['gL']}, mR=mu_m)
    gw2 = gw_limit(su_m, Lb, mu_m)
    rec.update(MWR_re=gw2['MWR'], crossing_re=gw2['crossing'], rho_re=gw2['MWR'] / o['MWR'], B_re=gw2['B'])
    o2 = own(gw2, su_m)
    rec.update(mR_own_2=o2['MWR'], iter_change=o2['MWR'] / o['MWR'] - 1)
    rec['_gw2'] = gw2
    return rec


def show(rec):
    print(f"  {rec['case']} Lb {rec['Lb']:.4e}: M_WR {rec['MWR']:.4e} (crossing {rec['crossing']}); m_R(own) {rec['mR_own']:.4e} "
          f"(= {rec['mR_own_ratio']:.4f} m_R); rho {rec['rho']:.4f}; rho' {rec.get('rho_re', float('nan')):.4f}; "
          f"u {rec.get('u', float('nan')):.4f} (spec {rec.get('u_spec', float('nan')):.4f}, match {rec.get('u_match', float('nan')):.4f}); "
          f"2nd iter {rec.get('iter_change', float('nan')):+.2e}; heavy scalars {rec['scalar_mass_range'][0]:.3f}-{rec['scalar_mass_range'][1]:.3f} M_WR, "
          f"down doublet {rec['m_dn_over_MWR']:.3f}, scalon {rec['scalon_over_MWR'] if rec['scalon_over_MWR'] is None else round(rec['scalon_over_MWR'], 3)}, "
          f"min m^2/M_WR^2 {rec['min_m2_over_MWR2']:+.3f}", flush=True)


out = dict(protocol_sha256=H, points=[], sc=[], variants=[])
for case in CASES:
    wd = wins[case]
    print(f'case {case}: window {wd}', flush=True)
    pts = [wd.get(k) for k in ('L_lo_ext', 'L_lo_M1', 'L_c', 'L_hi')]
    pts = [p for p in pts if p]
    if case in R3 and wd.get('L_lo_ext') and wd.get('L_hi'):
        pts += list(np.exp(np.linspace(math.log(wd['L_lo_ext']), math.log(wd['L_hi']), 12)))
    for Lb in sorted(set(round(p, 3) for p in pts)):
        rec = evaluate(case, Lb); rec.pop('_gw2', None)
        out['points'].append(rec); show(rec)
    if case in R3 and wd.get('L_lo_ext') and wd.get('L_hi'):
        f = lambda x: math.log(evaluate(case, math.exp(x))['rho_re'])
        lo, hi = math.log(wd['L_lo_ext'] / 1.3), math.log(wd['L_hi'] * 1.3)
        try:
            xs = brentq(f, lo, hi, xtol=1e-4)
            rec = evaluate(case, math.exp(xs))
            gw2 = rec.pop('_gw2')
            ff = m.flat_first(gw2['c'])
            rec.update(sph_hess_min=m.sph_hess_min(gw2['c']), flat=ff, in_ext_window=wd['L_lo_ext'] <= math.exp(xs) <= wd['L_hi'],
                       in_M1_window=(wd['L_lo_M1'] or 1e99) <= math.exp(xs) <= wd['L_hi'])
            out['sc'].append(rec)
            print(f"  Lambda_b^sc = {math.exp(xs):.5e} GeV: rho' = {rec['rho_re']:.5f}; in extended window {rec['in_ext_window']}, in M1 window "
                  f"{rec['in_M1_window']}; B' {rec['B_re']:.4e}; spherical Hessian min {rec['sph_hess_min']:+.4e}; D5 flat first {ff['isD5']} "
                  f"(minV {ff['minV']:+.2e}); m_R(own) {rec['mR_own']:.4e}; {time.time() - t0:.0f} s", flush=True)
        except ValueError as e:
            print(f'  no Lambda_b^sc in [{math.exp(lo):.3e}, {math.exp(hi):.3e}]: {e}', flush=True)
            out['sc'].append(dict(case=case, Lb=None))
        # information variants at the window centre
        if wd.get('L_c'):
            fam0 = G.fam0_of(*case); su = m.run_up(fam0, 2.435e18); gw = gw_limit(su, wd['L_c'], G.MR)
            base = own(gw, su)['MWR']
            var = dict(case=case, Lb=wd['L_c'], base=base)
            for sec in ('light', 'MWR'):
                var[f'second_{sec}'] = own(gw, su, second=sec)['MWR'] / base
            for lab, inp in (('alphas+', dict(alphas=T.E.INPUTS['alphas'] + 0.0009)), ('alphas-', dict(alphas=T.E.INPUTS['alphas'] - 0.0009)),
                             ('MW+', dict(MW=T.E.INPUTS['MW'] + 0.0133)), ('MW-', dict(MW=T.E.INPUTS['MW'] - 0.0133))):
                var[lab] = own(gw, su, smsol=T.sm_solution(inp))['MWR'] / base
            out['variants'].append(var)
            print('  variants at L_c (m_R(own) ratios): ' + ', '.join(f'{k} {v:.4f}' for k, v in var.items() if k not in ('case', 'Lb', 'base')), flush=True)

# verdict (frozen s.4.6)
ok_pts = [p for p in out['points'] if wins[tuple(p['case'])]['L_lo_ext'] and wins[tuple(p['case'])]['L_lo_ext'] * (1 - 1e-9) <= p['Lb'] <= wins[tuple(p['case'])]['L_hi'] * (1 + 1e-9)
          and abs(math.log(p['rho_re'])) <= p['u']]
sc_ok = [s for s in out['sc'] if s.get('Lb') and s['B_re'] > 0 and s['sph_hess_min'] > -1e-9 and s['flat']['isD5']]
sc_in = [s for s in sc_ok if s['in_ext_window']]
consistent = bool(sc_in) or (bool(ok_pts) and bool(sc_ok))
verdict = 'CONSISTENT' if consistent else 'INCONSISTENT'
print('=' * 100)
print(f'C3: window points with |ln rho\'| <= u: {len(ok_pts)}; Lambda_b^sc found in the extended window with the K-checks passing: '
      f'{[(s["case"], round(s["Lb"], -12)) for s in sc_in]}')
print('C3 VERDICT (frozen rule s.4.6):', verdict)
out['verdict'] = verdict
(G.HERE / 'c3_out').mkdir(exist_ok=True)
json.dump(out, open(G.HERE / 'c3_out' / f'c3_{which}.json', 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
print(f'done in {time.time() - t0:.0f} s')
