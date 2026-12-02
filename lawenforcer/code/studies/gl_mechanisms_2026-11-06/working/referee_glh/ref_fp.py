"""Referee GL-H item 1b: root-find model G self-consistency in the window, parametrised by y (cd = YD/(sb y)),
then run GL-H's own frozen chain (glh_fp.evaluate, which reuses glh_run's code). Usage: python ref_fp.py"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
GLH = pathlib.Path(__file__).resolve().parents[2] / 'glh'
sys.path.insert(0, str(GLH))
from scipy.optimize import brentq
src = (GLH / 'glh_fp.py').read_text(encoding='utf-8').split(chr(10) + 'fout = open(')[0]
sys.argv = ['x', '0', '1']
F = {'__file__': str(GLH / 'glh_fp.py'), '__name__': 'f'}
exec(compile(src, 'glh_fp.py', 'exec'), F)
L, H, gr, evaluate = F['L'], F['H'], F['gr'], F['evaluate']
CFGS = [((1.5e15, 1.0, 0.4, 'D'), 1.0, 1.0), ((1.5e15, 1.0, 0.4, 'D'), 0.3, 0.5), ((2e15, 3.0, 0.5681, 'D'), 1.0, 1.0)]
out = open(pathlib.Path(__file__).with_suffix('.jsonl'), 'a')
def pars(y, tb, ssg):
    beta = math.atan(tb); sb = math.sin(beta); cd = L.YD / (sb * y)
    sdv = ssg * math.sqrt(1 - cd * cd); s = L.XD / (sb * sdv); return beta, cd, sdv, s
def res(cfg, y, tb, ssg):
    (Lb, lN, fm, pat), rho, sb_ = cfg; beta, cd, sdv, s = pars(y, tb, ssg)
    info, su, sd, G = H.run(Lb, lN, rho * lN, sb_, fm, pat, y, s)
    bl = H.blocks(sd.sol(math.log(gr.MR))); u = bl['u0']
    return abs(y * u[0].real + L.KQ * s * u[1].real) * math.cos(beta) - L.YT
for cfg in CFGS:
    for tb, br in ((1.5, (0.8, 0.95)), (3.0, (1.3, 1.6))):
        for ssg in (1, -1):
            t0 = time.time()
            try:
                y = brentq(lambda yy: res(cfg, yy, tb, ssg), *br, xtol=1e-7)
            except Exception as ex:
                print(cfg, tb, ssg, 'no root', repr(ex), flush=True); continue
            beta, cd, sdv, s = pars(y, tb, ssg)
            rec = evaluate(cfg, tb, y, s, cd, sdv, beta)
            rec.update(cfg=str(cfg), ssg=ssg, sec=round(time.time() - t0))
            out.write(json.dumps(L.clean(rec)) + '\n'); out.flush()
            m = rec.get('match', {}); iv = rec.get('iv', {})
            print(cfg, f"tanb {tb} y {y:.6f} s {s:+.6f} ytchk {rec['yt_check']:.5f} S1 {rec['S1']} |E| {rec['Enorm']:.3e} lam_h {rec['lam_h']:.5f} "
                  f"eig {[round(e,5) for e in rec['M4_eig']]} band {rec['band']} GW {rec['GW']} ORDER {rec.get('ORDER')} "
                  f"lam_mR {m.get('lam_mR')} two_field {m.get('two_field')} dl_mf {m.get('dl_mf')} dl1 {m.get('dl_1loop')} Mh {m.get('Mh')} "
                  f"stab {m.get('stability')} Div_tree {iv.get('Delta_iv_tree')} Div_CW {iv.get('Delta_iv_CW')} adm {rec['admissible']} ({rec['sec']}s)", flush=True)
print('done')
