# Control C6 (before the freeze): the GL-JN3 referee's post-hoc b84 point reproduced (the tied completion with A's
# direction, the b84 component times 1.5186432, sAF = 1, GL-JN2's iteration-1 couplings: a 0.9732026, M_h with dK1
# 124.984924 GeV by the referee's rg2 matching). Listed in the protocol s.2 as NOT blind.
# Then PLUMBING on the same, not-blind boundary family (A's direction, tied): the chain driver with its S2c stage
# (this is the fallback the protocol names if the rule fails), the b84-factor job, the comparison job and the ORDER
# driver on nine starts. None of it is a result of this test; the rule's direction is not computed.
import importlib, time
import gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra
for m in (gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra):
    importlib.reload(m)
import rg2_lib as RG2
C4 = gljn4_common; E4 = gljn4_eng; EX = gljn4_extra; EN = E4.EN; HE = E4.HE
CODE = C4.code_hashes(); log('code', CODE)
C4.check_sources(C4.ENGINE_SOURCES)
d = C4.load(C4.J2OUT / 'S2_c1_it1.json'); pb = d['final_boundary']
ref = C4.load(C4.J3REF / 'out' / 'a07_pp_points_run1.json'); q = ref['b84'][-1]
A = EN.point_A(R); sig = A['sig']
out = dict(utc=C4.utc(), code=CODE); t0 = time.time()
base = dict(p=dict(pb['p']), bhat_src=[float(x) for x in pb['bhat']], t84=1.0, sign=1.0, a=float(pb['a']),
            y=float(pb['y']), s=float(pb['s']), retuned=[], completed=True, direction='A (control C6)')
EN.restore_setting(); EN.set_majorana(d['f_in'])
try:
    fb = dict(base); fb['t84'] = float(q['t'])
    log(f"C6a: b84 x {fb['t84']!r} (partner tied), sAF 1: solve3 from (0.97, stored y, stored s)")
    sol = E4.solve3(R, fb['p'], E4.bvec(fb), sig, (0.97, fb['y'], fb['s']), log=log, alt=False)
    out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
    assert 'fail' not in sol, sol
    fb.update(a=sol['a'], y=sol['y'], s=sol['s'])
    rec = E4.record3(R, CTX, fb, sig, log=log)
    log('C6a: ' + E4.brief(rec, fb))
    r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
    m = RG2.matching(R, r, sig=sig, conv='M1', modes=('proj',)); pr = m['modes']['proj']
    dev = dict(a=sol['a'] / q['a'] - 1, y=sol['y'] / q['y'] - 1, s=sol['s'] / q['s'] - 1,
               rg2_Mh=pr['Mh'] - q['Mh'], rg2_Mh_dK1=pr['Mh_dK1'] - q['Mh_dK1'], rg2_k=m['k'] / q['k'] - 1,
               tb=rec['yuk']['tb'] / q['tb'] - 1, gap=rec['second_doublet']['gap'] / q['gap'] - 1,
               c84=float(r['c_m'][84]) / q['c84_mR'] - 1, engine_Mh=rec['Mh'] - q['Mh'],
               engine_Mh_dK1=rec['Mh_dK1'] - q['Mh_dK1'], engine_k=rec['MWR_over_mR'] / q['k'] - 1)
    bq = dict(a=sol['a'] - 0.9732026, rg2_Mh_dK1=pr['Mh_dK1'] - 124.984924, engine_Mh_dK1=rec['Mh_dK1'] - 124.984924)
    oka = bool(abs(dev['a']) < 1e-8 and abs(dev['y']) < 1e-8 and abs(dev['s']) < 1e-8 and abs(dev['rg2_Mh']) < 1e-5
               and abs(dev['rg2_Mh_dK1']) < 1e-5 and abs(dev['rg2_k']) < 1e-8 and abs(dev['tb']) < 1e-8
               and abs(dev['c84']) < 1e-7 and abs(bq['a']) < 5e-8 and abs(bq['rg2_Mh_dK1']) < 1e-5
               and abs(dev['engine_Mh_dK1']) < 1e-4 and rec['parity_ok'] and rec['N1'] and rec['N2_hess'] and rec['N3'])
    out.update(rec=rec, rg2=dict(Mh=pr['Mh'], Mh_dK1=pr['Mh_dK1'], k=m['k']), dev=dev, dev_vs_brief=bq, ok_point=oka)
    log(f"C6a: deviations from the referee's stored point {dev}; from the brief's numbers {bq} -> "
        f"{'PASS' if oka else 'FAIL'} [{time.time() - t0:.0f} s]")
finally:
    EN.restore_setting()
# ---- plumbing (b): the chain driver with S2c from A's direction (the fallback's code path)
tag = 'c1_A'
o = E4.s2(R, CTX, log, RUN, 1, 0, dry_base=base, dry_f=d['f_in'], dry_tag=tag,
          dry_kw=dict(s2c_budget=dict(n=4, t_end=time.time() + 1800)))
src = f'dry_S2_{tag}_run{RUN}.json'
sv = o.get('solved') or {}; fin = o['final']; s2c = o.get('S2c') or {}
okb = bool(abs((sv.get('Mh_dK1') or 0) - 115.650206) < 1e-5 and abs(o['solved_boundary']['a'] - 0.6038048133) < 1e-9
           and s2c.get('success') and o['retuned'] == ['a', 't84'] and fin['N1'] and fin['N2_hess'] and fin['N3']
           and fin['N4'] and fin['parity_ok'] and abs(fin['Mh_dK1'] - 125.0) <= 1.0
           and 1.3 < o['final_boundary']['t84'] < 1.7)
out.update(chain=dict(solved_a=o['solved_boundary']['a'], solved_Mh_dK1=sv.get('Mh_dK1'),
                      trials=s2c.get('trials'), t84=o['final_boundary']['t84'], a=o['final_boundary']['a'],
                      Mh_dK1=fin.get('Mh_dK1'), retuned=o['retuned'], flags=o['flags']), ok_chain=okb)
log(f"C6b: the chain with S2c from A's direction: {out['chain']} -> {'PASS' if okb else 'FAIL'}")
# ---- plumbing (c): the b84-factor job, (d): the comparison job, (e): the ORDER driver on nine starts
f = EX.fine84_job(R, CTX, log, RUN, 1, 0, dry_src=src)
mh = [x['Mh_dK1'] for x in f['points']]
okc = bool(len(f['points']) == 5 and all(b > a for a, b in zip(mh[:-1], mh[1:])) and f.get('slope_central'))
out.update(fine=dict(points=[(x['f'], x['a'], x['Mh_dK1']) for x in f['points']], slope=f.get('slope_central'),
                     interval=f.get('interval'), edges=(f.get('edge_low_Mh'), f.get('edge_high_Mh'))), ok_fine=okc)
log(f"C6c: the b84-factor job: {out['fine']} -> {'PASS' if okc else 'FAIL'}")
cmp_ = EX.compare_job(R, CTX, log, RUN, 1, 0, dry_src=src)
okd = bool(all(s_.get('dev') is not None and max(abs(x) for x in s_['dev']) < 1e-7 for s_ in cmp_['other_starts'])
           and abs(cmp_['rows']['GLJN2']['tb'] - 0.565489) < 2e-6 and abs(cmp_['rows']['GLJN3']['tb'] - 0.413251) < 2e-6)
out.update(compare=dict(other_starts=[(s_['start_factor'], s_.get('dev')) for s_ in cmp_['other_starts']],
                        minus_GLJN2=cmp_['GLJN4_minus']['GLJN2']), ok_compare=okd)
log(f"C6d: the comparison job -> {'PASS' if okd else 'FAIL'}")
oo = E4.order_job(R, CTX, log, RUN, 1, 0, 0, 1, dry_src=src, only=(0, 20, 44, 59, 70, 85, 91, 95, 100), do_scan=False)
oke = bool(oo is not None and len(oo['rows']) == 9 and oo['n_starts'] == C4.N_STARTS and oo['hess']['ok']
           and min(x['value'] for x in oo['rows']) > -1e-9)
out.update(order_rows=[(x['i'], x['name'], x['group'], x['value'], x['isD5'], x['side']) for x in oo['rows']],
           ok_order=oke)
log(f"C6e: the ORDER driver on nine starts: {out['order_rows']} -> {'PASS' if oke else 'FAIL'}")
out['ok'] = bool(out.get('ok_point') and okb and okc and okd and oke)
out['sec'] = round(time.time() - t0, 1)
C4.dump(C4.OUT / f'C6_run{RUN}.json', out)
log(f"CONTROL C6: {'PASS' if out['ok'] else 'FAIL'} [{out['sec']} s]")
