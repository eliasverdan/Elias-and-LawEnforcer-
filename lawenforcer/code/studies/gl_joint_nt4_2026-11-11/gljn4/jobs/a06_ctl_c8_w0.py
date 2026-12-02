# Control C8 (before the freeze; this agent's addition): the code path of THE OTHER SIGN on a known point. The
# GL-JN3 referee's opposite-sign completion with A's direction at K1 (sAF = 1, GL-JN2's iteration-1 couplings):
# a 1.6844764005, M_h 136.004226 / 135.287104 GeV, k 1.1538140, invariant under P_(pi/2) and not under P
# (N/gl_joint_nt3_2026-11-11/working/referee_gljn3/out/a03_flip_run1.json). Listed in the protocol s.2 as NOT blind.
import importlib, time
import gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra
for m in (gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra):
    importlib.reload(m)
C4 = gljn4_common; E4 = gljn4_eng; EX = gljn4_extra; EN = E4.EN
CODE = C4.code_hashes(); log('code', CODE)
C4.check_sources(C4.ENGINE_SOURCES)
d = C4.load(C4.J2OUT / 'S2_c1_it1.json'); pb = d['final_boundary']
ref = C4.load(C4.J3REF / 'out' / 'a03_flip_run1.json')['flipped_sAF1']
qs = [x for x in ref['solutions'] if x['ok']][0]; qr = ref['record']
out = dict(utc=C4.utc(), code=CODE); t0 = time.time()
o = EX.other_job(R, CTX, log, RUN, dry=dict(bhat_src=pb['bhat'], f_in=d['f_in'],
                                            start=(pb['a'], pb['y'], pb['s']), tag='A'))
rec = o.get('record') or {}
ok = False
if rec.get('adm'):
    par = rec['parity']['at_Lb']; hm = rec.get('hess_mirror') or {}
    dev = dict(a=o['boundary']['a'] / qs['a'] - 1, y=o['boundary']['y'] / qs['y'] - 1, s=o['boundary']['s'] / qs['s'] - 1,
               Mh=rec['Mh'] - qr['Mh'], Mh_dK1=rec['Mh_dK1'] - qr['Mh_dK1'], k=rec['MWR_over_mR'] / qr['k'] - 1,
               tb=rec['yuk']['tb'] / qr['tb'] - 1)
    ok = bool(max(abs(dev[k]) for k in ('a', 'y', 's', 'k', 'tb')) < 1e-8 and abs(dev['Mh']) < 1e-5
              and abs(dev['Mh_dK1']) < 1e-5 and rec['parity_ok'] and par['dV_Phalf'] < 1e-12 and par['dV_P'] > 1e-6
              and abs(hm.get('V', 1.0)) < 1e-9 and rec['N1'])
    out.update(dev=dev, parity=par, mirror=hm, flags=o.get('flags'), a=o['boundary']['a'], Mh=rec['Mh'],
               Mh_dK1=rec['Mh_dK1'], k=rec['MWR_over_mR'], b=o['boundary']['b_nonzero'])
    log(f"C8: deviations from the referee's stored opposite-sign point {dev}; parity at Lambda_b: P_(pi/2) "
        f"{par['dV_Phalf']:.2e}, engine P {par['dV_P']:.2e}; mirror image V {hm.get('V')}; flags {o.get('flags')}")
out['solve'] = o.get('solve')
out['ok'] = ok
out['sec'] = round(time.time() - t0, 1)
C4.dump(C4.OUT / f'C8_run{RUN}.json', out)
log(f"CONTROL C8: {'PASS' if ok else 'FAIL'} [{out['sec']} s]")
