"""Referee GL-H item 1: scan the narrow window |s| ~ |X_d|/sin b (d ~ pure sigma_d), parametrised by y.
Computes u0(y) at s = sign*X_d/sin b*(1+tiny) and the residual y*cu + KQ*s*su - YT/cb for tanb 1.5, 3."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
GLH = pathlib.Path(__file__).resolve().parents[2] / 'glh'
sys.path.insert(0, str(GLH))
import numpy as np
import glh_lib as L
gr = L.gr
src = (GLH / 'glh_run.py').read_text(encoding='utf-8').split("fout = open(")[0]
sys.argv = ['x', '0', '1']
R = {'__file__': str(GLH / 'glh_run.py'), '__name__': 'r'}
exec(compile(src, 'glh_run.py', 'exec'), R)
H = R['H']
CFGS = [((1.5e15, 1.0, 0.4, 'D'), 1.0, 1.0), ((1.5e15, 1.0, 0.4, 'D'), 0.3, 0.5),
        ((2e15, 3.0, 0.5681, 'D'), 1.0, 1.0), ((1.5e15, 0.3, 0.5681, 'D'), 0.3, 0.5),
        ((1e15, 0.3, 0.4, 'D'), 0.3, 0.5), ((2e15, 1.0, 0.5681, 'D'), 1.0, 0.5)]
YS = [0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 2.6, 3.4]
out = open(pathlib.Path(__file__).with_suffix('.jsonl'), 'a')
print('XD', L.XD, 'YD', L.YD, flush=True)
for cfg in CFGS:
    (Lb, lN, fm, pat), rho, sb_ = cfg
    for ssg in (1, -1):
        s = ssg * abs(L.XD) / math.sin(math.atan(1.5)) * 1.00001
        for y in YS:
            t0 = time.time()
            info, su, sd, G = H.run(Lb, lN, rho * lN, sb_, fm, pat, y, s)
            rec = dict(cfg=str(cfg), y=y, s=s, adm=info['admissible'])
            if info['admissible']:
                bl = H.blocks(sd.sol(math.log(gr.MR)))
                cu, su_ = float(bl['u0'][0].real), float(bl['u0'][1].real)
                rec.update(cu=cu, su=su_, wu=bl['wu'].tolist(), wd=bl['wd'].tolist(), d0=bl['d0'].real.tolist(),
                           GW=None if G is None else dict(B=G['B'], MWR=G.get('MWR')))
                for tb in (1.5, 3.0):
                    cb = math.cos(math.atan(tb))
                    rec[f'yt_over_cb_needed_{tb}'] = L.YT / cb
                rec['eff'] = abs(y * cu + L.KQ * s * su_)
            rec['sec'] = round(time.time() - t0, 1)
            out.write(json.dumps(L.clean(rec)) + '\n'); out.flush()
            print(rec['cfg'], f"y {y} s {s:+.5f} adm {rec['adm']} cu {rec.get('cu')} |y cu| {rec.get('eff')} GW {rec.get('GW')} ({rec['sec']}s)", flush=True)
print('done')
