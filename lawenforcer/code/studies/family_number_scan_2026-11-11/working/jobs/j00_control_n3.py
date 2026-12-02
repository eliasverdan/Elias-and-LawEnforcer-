# FNS control: N = 3 through the modified path (fns_eng.setup) must reproduce GL-JN's stored C1 numbers:
# k 1.1543, a 0.8119, M_h with dK1 122.29, (iv) +0.031. No ORDER here (a separate job).
import importlib, json, math
import fns_sm, fns_eng
importlib.reload(fns_sm); importlib.reload(fns_eng)
FE = fns_eng
C1 = FE.c1_boundary()
st, p = FE.setup(R, 3, C1['f'], Lb=C1['Lb'])
log('N = 3 point:', {k: p[k] for k in ('mR', 'g0', 'yt', 'yb', 'ytau')}, 'b', dict(R.hs.b))
c0 = HE.c0_L1(R, C1['p'], C1['a'] * C1['bhat'])
rec = EN.record(R, c0, 1, C1['y'], C1['s'], do_order=False, log=log)
b = FE.brief(rec)
log('strict at C1 final boundary:', json.dumps(b))
ref = dict(k=1.1543311123980322, Mh=123.933040499444, Mh_dK1=122.29000352326769, iv_CW=0.030933922529238767,
           B=0.008130625042742628)
dev = {k: b[k] - ref[k] for k in ref}
log('deviations from the stored C1 record:', dev)
# the amplitude solve from GL-JN's it0 base (a 0.81225594, y 0.51285301, s 0.00666686) must return a 0.81192708
sol = EN.solve(R, C1['p'], C1['bhat'], 1, 0.8122559386249549, 0.5128530104057002, 0.006666858845201161)
log('solve:', {k: v for k, v in sol.items() if k != 'c0'})
ok = (abs(dev['k']) < 1e-6 and abs(dev['Mh_dK1']) < 1e-3 and abs(dev['iv_CW']) < 1e-5 and 'a' in sol
      and abs(sol['a'] - 0.8119270816898014) < 1e-6)
log('CONTROL', 'PASS' if ok else 'FAIL')
CTX['control_ok'] = ok
FE.dump(OUT / ('control_n3_run%d.json' % RUN), dict(point=p, strict=b, ref=ref, dev=dev,
        solve={k: v for k, v in sol.items() if k != 'c0'}, ok=ok, sph=FE.sph(R, rec['base']['GW'] and HE.evaluate(R, c0, C1['y'], C1['s'])['gw']['c_e'])))
