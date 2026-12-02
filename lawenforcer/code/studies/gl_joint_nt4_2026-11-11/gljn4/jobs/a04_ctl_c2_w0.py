# Control C2 (before the freeze): GL-JN3's K1 final record (tied completion with A's direction, sAF 0.97919,
# iteration-1 couplings): Newton from a displaced start returns a 0.6991016016; the record gives M_h 126.180703 /
# 125.140220 GeV and k 1.1366727776. It is a stored record, listed in the protocol s.2 as not blind.
import importlib, time
import gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra
for m in (gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra):
    importlib.reload(m)
C4 = gljn4_common; E4 = gljn4_eng; EN = E4.EN
CODE = C4.code_hashes(); log('code', CODE)
C4.check_sources(C4.ENGINE_SOURCES)
d = C4.load(C4.J3OUT / 'S2_c1_it1.json'); pb = d['final_boundary']; fin = d['final']
fb = dict(p=dict(pb['p']), bhat_src=[float(x) for x in pb['bhat_src']], t84=1.0, sign=1.0, a=float(pb['a']),
          y=float(pb['y']), s=float(pb['s']), retuned=list(pb['retuned']), completed=True)
A = EN.point_A(R); sig = A['sig']
out = dict(utc=C4.utc(), code=CODE); t0 = time.time()
EN.restore_setting(); EN.set_majorana(d['f_in'])
try:
    stored = (fb['a'], fb['y'], fb['s'])
    sol = E4.solve3(R, fb['p'], E4.bvec(fb), sig, (0.9 * fb['a'], fb['y'] + 0.01, fb['s']), log=log, alt=False)
    out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
    assert 'fail' not in sol, sol
    dsol = [sol['a'] / stored[0] - 1, sol['y'] / stored[1] - 1, sol['s'] / stored[2] - 1]
    fb.update(a=sol['a'], y=sol['y'], s=sol['s'])
    rec = E4.record3(R, CTX, fb, sig, log=log)
    log('C2: ' + E4.brief(rec, fb))
    dev = dict(Mh=rec['Mh'] - fin['Mh'], Mh_dK1=rec['Mh_dK1'] - fin['Mh_dK1'],
               k=rec['MWR_over_mR'] / fin['MWR_over_mR'] - 1, iv=rec['iv_full']['CW'] / fin['iv_full']['CW'] - 1,
               hess=rec['hess']['lowest_nonzero'] / fin['hess']['lowest_nonzero'] - 1)
    bq = dict(a=sol['a'] - 0.6991016016, Mh=rec['Mh'] - 126.180703, Mh_dK1=rec['Mh_dK1'] - 125.140220,
              k=rec['MWR_over_mR'] - 1.1366727776)
    ok = bool(max(abs(x) for x in dsol) < 1e-8 and abs(dev['Mh']) < 1e-5 and abs(dev['Mh_dK1']) < 1e-5
              and all(abs(v) < 1e-7 for k, v in dev.items() if k not in ('Mh', 'Mh_dK1'))
              and abs(bq['a']) < 1e-9 and abs(bq['Mh']) < 1e-5 and abs(bq['Mh_dK1']) < 1e-5 and abs(bq['k']) < 1e-9
              and rec['N3_selfcons'] and rec['parity_ok'] and rec['N1'] and rec['N2_hess'] and rec['N3'] and rec['N4'])
    out.update(rec=rec, dev_solve=dsol, dev_vs_stored=dev, dev_vs_brief=bq, ok=ok)
    log(f"C2: Newton from (0.9 a, y + 0.01, s): relative deviation from the stored (a, y, s) {dsol}; record minus the "
        f"stored one {dev}; minus the brief's numbers {bq}; parity control {rec['parity_ok']} -> CONTROL C2: "
        f"{'PASS' if ok else 'FAIL'} [{time.time() - t0:.0f} s]")
finally:
    EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
C4.dump(C4.OUT / f'C2_run{RUN}.json', out)
