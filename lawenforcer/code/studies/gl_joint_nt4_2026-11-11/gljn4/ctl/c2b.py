# Control C2, second version (before the freeze). Run 1 (ctl/c2.py, kept with its output C2_run1.json) FAILED by its
# own coded criterion on one clause: (iv) at the re-solved point differs from GL-JN3's stored value by 7.3e-7
# relative, against a tolerance of 1e-7 that I had set for all ratios; a, y, s, M_h, M_h with dK1, k and the Hessian
# were reproduced (3e-8 GeV, 4e-14, 4e-12). (iv) contains a finite-difference one-loop curvature (GL-JN3's referee,
# m4: reproducible to about 3e-4 relative under another step), and the re-solved (a, y, s) differ from the stored
# ones at 9e-12. This version separates the two: (i) the record at GL-JN3's STORED (a, y, s) must reproduce every
# stored number including (iv) to 1e-7 relative; (ii) the Newton solve from a displaced start must return the stored
# (a, y, s) to 1e-8, and the record at the re-solved point must give the brief's numbers (a 0.6991016016, M_h
# 126.180703 / 125.140220 GeV, k 1.1366727776), with (iv) within 1e-5 relative of the stored value.
import importlib, time
import gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra
for m in (gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra):
    importlib.reload(m)
C4 = gljn4_common; E4 = gljn4_eng; EN = E4.EN
CODE = C4.code_hashes(); log('code', CODE)
C4.check_sources(C4.ENGINE_SOURCES)
d = C4.load(C4.J3OUT / 'S2_c1_it1.json'); pb = d['final_boundary']; fin = d['final']
fb0 = dict(p=dict(pb['p']), bhat_src=[float(x) for x in pb['bhat_src']], t84=1.0, sign=1.0, a=float(pb['a']),
           y=float(pb['y']), s=float(pb['s']), retuned=list(pb['retuned']), completed=True)
A = EN.point_A(R); sig = A['sig']
out = dict(utc=C4.utc(), code=CODE, note='second version of control C2; run 1 failed on the (iv) tolerance'); t0 = time.time()


def devs(rec):
    return dict(Mh=rec['Mh'] - fin['Mh'], Mh_dK1=rec['Mh_dK1'] - fin['Mh_dK1'],
                k=rec['MWR_over_mR'] / fin['MWR_over_mR'] - 1, iv=rec['iv_full']['CW'] / fin['iv_full']['CW'] - 1,
                hess=rec['hess']['lowest_nonzero'] / fin['hess']['lowest_nonzero'] - 1)


EN.restore_setting(); EN.set_majorana(d['f_in'])
try:
    rec0 = E4.record3(R, CTX, fb0, sig, log=log)
    dev0 = devs(rec0)
    ok0 = bool(abs(dev0['Mh']) < 1e-5 and abs(dev0['Mh_dK1']) < 1e-5
               and all(abs(v) < 1e-7 for k, v in dev0.items() if k not in ('Mh', 'Mh_dK1')) and rec0['parity_ok'])
    log(f"C2 (i): the record at the stored (a, y, s) minus GL-JN3's stored record {dev0} -> {'PASS' if ok0 else 'FAIL'} "
        f"[{time.time() - t0:.0f} s]")
    stored = (fb0['a'], fb0['y'], fb0['s'])
    sol = E4.solve3(R, fb0['p'], E4.bvec(fb0), sig, (0.9 * fb0['a'], fb0['y'] + 0.01, fb0['s']), log=log, alt=False)
    out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
    assert 'fail' not in sol, sol
    dsol = [sol['a'] / stored[0] - 1, sol['y'] / stored[1] - 1, sol['s'] / stored[2] - 1]
    fb = dict(fb0); fb.update(a=sol['a'], y=sol['y'], s=sol['s'])
    rec = E4.record3(R, CTX, fb, sig, log=log)
    log('C2 (ii): ' + E4.brief(rec, fb))
    dev = devs(rec)
    bq = dict(a=sol['a'] - 0.6991016016, Mh=rec['Mh'] - 126.180703, Mh_dK1=rec['Mh_dK1'] - 125.140220,
              k=rec['MWR_over_mR'] - 1.1366727776)
    ok1 = bool(max(abs(x) for x in dsol) < 1e-8 and abs(dev['Mh']) < 1e-5 and abs(dev['Mh_dK1']) < 1e-5
               and abs(dev['k']) < 1e-7 and abs(dev['hess']) < 1e-7 and abs(dev['iv']) < 1e-5
               and abs(bq['a']) < 1e-9 and abs(bq['Mh']) < 1e-5 and abs(bq['Mh_dK1']) < 1e-5 and abs(bq['k']) < 1e-9
               and rec['N3_selfcons'] and rec['parity_ok'] and rec['N1'] and rec['N2_hess'] and rec['N3'] and rec['N4'])
    out.update(rec_stored_point=rec0, dev_stored_point=dev0, ok_stored_point=ok0, rec=rec, dev_solve=dsol,
               dev_vs_stored=dev, dev_vs_brief=bq, ok_resolved=ok1, ok=bool(ok0 and ok1),
               iv=dict(stored=fin['iv_full']['CW'], at_stored_point=rec0['iv_full']['CW'],
                       at_resolved_point=rec['iv_full']['CW']))
    log(f"C2 (ii): Newton from (0.9 a, y + 0.01, s): relative deviation from the stored (a, y, s) {dsol}; record minus "
        f"the stored one {dev}; minus the brief's numbers {bq}; (iv) {out['iv']} -> {'PASS' if ok1 else 'FAIL'}")
    log(f"CONTROL C2 (second version): {'PASS' if out['ok'] else 'FAIL'} [{time.time() - t0:.0f} s]")
finally:
    EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
C4.dump(C4.OUT / f'C2_run{RUN + 1}.json', out)
