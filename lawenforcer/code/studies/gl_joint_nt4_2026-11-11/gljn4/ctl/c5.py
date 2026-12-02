# Control C5 (before the freeze): the Newton solve returns Check PP's root at K1 (tied completion with A's direction,
# sAF = 1, GL-JN2's iteration-1 couplings: a 0.6038048133) from three starts. A stored point, not blind.
import importlib, time
import gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra
for m in (gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra):
    importlib.reload(m)
C4 = gljn4_common; E4 = gljn4_eng; EN = E4.EN
CODE = C4.code_hashes(); log('code', CODE)
C4.check_sources(C4.ENGINE_SOURCES)
d = C4.load(C4.J2OUT / 'S2_c1_it1.json'); pb = d['final_boundary']
pp = C4.load(C4.PPOUT / 'S2_K1_run1.json')['solve']
fb = dict(p=dict(pb['p']), bhat_src=[float(x) for x in pb['bhat']], t84=1.0, sign=1.0, a=float(pb['a']),
          y=float(pb['y']), s=float(pb['s']), completed=True)
A = EN.point_A(R); sig = A['sig']
out = dict(utc=C4.utc(), code=CODE, starts=[]); t0 = time.time()
EN.restore_setting(); EN.set_majorana(d['f_in'])
try:
    for xs in (1.0, 0.45, 1.5):
        log(f'C5: solve3 on the tied completion (A direction, sAF 1) from ({xs} a_stored, stored y, stored s)')
        sol = E4.solve3(R, fb['p'], E4.bvec(fb), sig, (xs * fb['a'], fb['y'], fb['s']), log=log, alt=False)
        e = {k: v for k, v in sol.items() if k != 'c0'}
        e['start_factor'] = xs
        if 'fail' not in sol:
            e['dev_vs_PP'] = [sol['a'] / pp['a'] - 1, sol['y'] / pp['y'] - 1, sol['s'] / pp['s'] - 1]
            e['a_minus_brief'] = sol['a'] - 0.6038048133
        out['starts'].append(e)
        log(f"   -> a {sol.get('a')}; relative deviation from Check PP's stored (a, y, s) {e.get('dev_vs_PP')}; a minus "
            f"the brief's number {e.get('a_minus_brief')}")
    out['ok'] = bool(all('dev_vs_PP' in e and max(abs(x) for x in e['dev_vs_PP']) < 1e-8
                         and abs(e['a_minus_brief']) < 1e-9 for e in out['starts']))
    log(f"CONTROL C5: {'PASS' if out['ok'] else 'FAIL'} [{time.time() - t0:.0f} s]")
finally:
    EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
C4.dump(C4.OUT / f'C5_run{RUN}.json', out)
