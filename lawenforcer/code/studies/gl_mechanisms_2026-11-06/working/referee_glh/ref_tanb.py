"""Referee GL-H item 6: model G window fixed points at other tan b (both s signs), S1/S2 check via glh_lib.light_state.
Iterates y -> y_t/(cb (cu + kq s su / y)) at s = X_d/(sb sd), sd = +-sqrt(1-cd^2), cd = Y_d/(sb y)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
GLH = pathlib.Path(__file__).resolve().parents[2] / 'glh'
sys.path.insert(0, str(GLH))
import numpy as np
import glh_lib as L
gr = L.gr
H = L.GLH('sigma')
CFGS = [((1.5e15, 1.0, 0.4, 'D'), 1.0, 1.0), ((1.5e15, 3.0, 0.4, 'D'), 1.0, 1.0), ((2e15, 3.0, 0.4, 'D'), 1.0, 1.0)]
TBS = [float(a) for a in sys.argv[1:]] or [0.3, 0.5, 0.7, 0.85, 1.15, 1.5, 2.0, 3.0, 5.0]
out = open(pathlib.Path(__file__).with_suffix('.jsonl'), 'a')
for cfg in CFGS:
    (Lb, lN, fm, pat), rho, sb_ = cfg
    for tb in TBS:
        beta = math.atan(tb); sb, cb = math.sin(beta), math.cos(beta)
        for ssg in (-1, 1):
            y = L.YT / cb; ok = True
            for it in range(6):
                cd = L.YD / (sb * y)
                if cd >= 1: ok = False; break
                sdv = ssg * math.sqrt(1 - cd * cd); s = L.XD / (sb * sdv)
                info, su, sd, G = H.run(Lb, lN, rho * lN, sb_, fm, pat, y, s)
                if not info['admissible']: ok = False; break
                bl = H.blocks(sd.sol(math.log(gr.MR))); u0 = bl['u0']
                if (y * u0[0].real + L.KQ * s * u0[1].real) < 0: u0 = -u0
                ynew = (L.YT / cb - L.KQ * s * u0[1].real) / u0[0].real
                if abs(ynew - y) < 1e-6: y = ynew; break
                y = ynew
            rec = dict(cfg=str(cfg), tanb=tb, ssg=ssg, ok=ok, y=y)
            if ok:
                cd = L.YD / (sb * y); sdv = ssg * math.sqrt(1 - cd * cd); s = L.XD / (sb * sdv)
                d = np.array([cd, sdv])
                LS = H.light_state(bl['Mu'], bl['Md'], u0, d, beta)
                rec.update(s=s, conv=abs(ynew - y), d=d.tolist(), u0=u0.real.tolist(), wu=bl['wu'].tolist(), wd=bl['wd'].tolist(),
                           d0=bl['d0'].real.tolist(), lam=LS['lam'], eig=LS['eig'], S1=LS['lowest'], E=LS['Enorm'],
                           S2=LS['Enorm'] <= 0.01, MWR=None if G is None else G.get('MWR'))
            out.write(json.dumps(L.clean(rec)) + '\n'); out.flush()
            print(json.dumps(L.clean({k: rec.get(k) for k in ('cfg', 'tanb', 'ssg', 'ok', 'y', 's', 'wu', 'wd', 'lam', 'eig', 'S1', 'E', 'MWR')})), flush=True)
print('done')
