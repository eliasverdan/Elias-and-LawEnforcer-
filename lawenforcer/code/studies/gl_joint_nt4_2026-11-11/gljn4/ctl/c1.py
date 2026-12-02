# Control C1 (before the freeze): GL-JN2's stored K1 record (iteration 1) on the STORED, parity-breaking boundary,
# to 1e-5 GeV; and the margin machinery there (V0-V3, V4 with the Newton re-solve) against GL-JN2's M_c1_it1.json.
import importlib, time
import gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra
for m in (gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra):
    importlib.reload(m)
C4 = gljn4_common; E4 = gljn4_eng; EN = E4.EN
CODE = C4.code_hashes(); log('code', CODE)
C4.check_sources(C4.ENGINE_SOURCES)
d = C4.load(C4.J2OUT / 'S2_c1_it1.json'); pb = d['final_boundary']; fin = d['final']
fb = dict(p=dict(pb['p']), bhat_src=[float(x) for x in pb['bhat']], a=float(pb['a']), y=float(pb['y']),
          s=float(pb['s']), retuned=list(pb['retuned']), completed=False)
A = EN.point_A(R); sig = A['sig']
out = dict(utc=C4.utc(), code=CODE); t0 = time.time()
EN.restore_setting(); EN.set_majorana(d['f_in'])
try:
    rec = E4.record3(R, CTX, fb, sig, log=log)
    log('C1: ' + E4.brief(rec, fb))
    dev = dict(Mh=rec['Mh'] - fin['Mh'], Mh_dK1=rec['Mh_dK1'] - fin['Mh_dK1'],
               k=rec['MWR_over_mR'] / fin['MWR_over_mR'] - 1, iv=rec['iv_full']['CW'] / fin['iv_full']['CW'] - 1,
               hess=rec['hess']['lowest_nonzero'] / fin['hess']['lowest_nonzero'] - 1,
               v=rec['base']['GW']['v'] / fin['base']['GW']['v'] - 1,
               six=rec['L_levels']['six'] / fin['L_levels']['six'] - 1)
    ok = bool(abs(dev['Mh']) < 1e-5 and abs(dev['Mh_dK1']) < 1e-5
              and all(abs(v) < 1e-7 for k, v in dev.items() if k not in ('Mh', 'Mh_dK1'))
              and rec['hess']['nzero'] == 10 and rec['hess']['rankT'] == 9 and rec['N1'] and rec['N2_hess']
              and rec['N3'] and rec['N4'] and abs(rec['Mh_dK1'] - 124.922427) < 1e-5 and not rec['parity_ok'])
    out.update(rec=rec, dev=dev, ok_record=ok, parity_stored_boundary=rec['parity'])
    log(f"C1: deviations from the stored record {dev} -> {'PASS' if ok else 'FAIL'} [{time.time() - t0:.0f} s]; the "
        f"stored boundary is NOT invariant: {rec['parity']['at_Lb']['dV_max']:.3e} at Lambda_b")
    mg = E4.margin3(R, fb, sig, log, v47=('V4',), do_scale=False)
    st = C4.load(C4.J2OUT / 'M_c1_it1.json')['V']
    dv = {k: mg['V'][k]['Mh'] - st[k]['Mh'] for k in ('V0', 'V1', 'V2', 'V3', 'V4')}
    da = mg['V']['V4']['a'] / st['V4']['a'] - 1
    okm = bool(all(abs(v) < 1e-4 for v in dv.values()) and abs(da) < 1e-7 and mg['V']['V2']['usable']
               and mg['V']['V3']['usable'])
    out.update(margin=mg, margin_dev=dv, V4_a_dev=da, ok_margin=okm)
    log(f"C1: margin minus GL-JN2's stored M_c1_it1 (GeV) {dv}; V4's re-solved amplitude against the stored one "
        f"{da:+.2e} -> {'PASS' if okm else 'FAIL'} [{time.time() - t0:.0f} s]")
finally:
    EN.restore_setting()
out['ok'] = bool(out.get('ok_record') and out.get('ok_margin'))
out['sec'] = round(time.time() - t0, 1)
C4.dump(C4.OUT / f'C1_run{RUN}.json', out)
log(f"CONTROL C1: {'PASS' if out['ok'] else 'FAIL'}")
