"""Referee reruns for GL-HR (writes only in glhr/referee/). Imports glhr_lib read-only.
P1: idx 70 chain (sig +1, model G) -> Mh, ORDER; ORDER re-checked with 16 random starts (seed 78) and V at D5.
P2: idx 134 ORDER at y = 0.8 (D5?), and a fine G scan y in [0.45, 0.48] on the exact blocks (S1, |E|, two-field).
"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import glhr_lib as RL
RL.assert_frozen()
G = RL.G; gr = RL.gr
ST = G.Setting(0.4, 'D'); LB = 1.5e15
R = RL.HR()
out = {}

def vD5(c):
    fv = gr.FastVS(R.S, c)
    n = R.S.nD5 / np.linalg.norm(R.S.nD5)
    return float(fv.val_grad(n[None, :])[0][0])

t0 = time.time()
c0 = R.c0_L1(1.0, 0.03, 0.09, 1, 1, 1)
y, s = 0.5288135593220339, 0.005994398810488488
ch = RL.chain(R, ST, LB, c0, 'p1', 1, y, s, 'G')
m = ch.get('match') or {}
r = R.at(ST, LB, c0, y, s)
ce = r['gw']['c_e']
ff16, _ = gr.flat_first(R.S, ce, nrand=16, seed=78)
out['P1'] = dict(sc=ch['self_consistent'], Enorm=ch['Enorm'], tanb=ch['tanb'], Mh=m.get('Mh'), lam_mR=m.get('lam_mR'),
                 stab=m.get('stability'), ORDER6=ch['ORDER'], band=ch['band'], MWR=ch['MWR_over_mR'],
                 conv=r['gw']['conv'], V_D5_at_ce=vD5(ce), ORDER16=dict(minV=ff16['minV'], isD5=ff16['isD5'],
                 second=ff16['second'], info={k: (float(v) if isinstance(v, (float, np.floating)) else v)
                                             for k, v in ff16['info'].items()}), sec=time.time() - t0)
print('P1', json.dumps(RL.L.clean(out['P1'])), flush=True)

t0 = time.time()
c0 = R.c0_L1(1.0, 0.3, 0.9, 1, 1, 1)
r8 = R.at(ST, LB, c0, 0.8, RL.S_REF)
ff, _ = gr.flat_first(R.S, r8['gw']['c_e'], nrand=6)
scan = []
for y in np.linspace(0.45, 0.48, 13):
    rr = R.at(ST, LB, c0, float(y), RL.S_REF)
    if not rr['adm']:
        scan.append(dict(y=float(y), adm=False)); continue
    for sig in (1, -1):
        s_ = RL.s_root(rr['MuR'], rr['MdR'], float(y), sig)
        if s_ is None:
            scan.append(dict(y=float(y), sig=sig, s=None)); continue
        le = RL.light_eval(rr['MuR'], rr['MdR'], float(y), s_, sig)
        LS, u0 = G.light_from(R.hs, rr['bl'], le['d'], math.atan(le['tb']), float(y), s_)
        tf = RL.plane_two_field(R, rr['c_m'], LS['h'], LS['lam'], rr['gw']['B'])
        scan.append(dict(y=float(y), sig=sig, s=s_, tb=le['tb'], S1m=le['S1_margin'], E=LS['Enorm'],
                         tf=tf['two_field']))
out['P2'] = dict(ORDER_y08=dict(minV=ff['minV'], isD5=ff['isD5']), conv=r8['gw']['conv'],
                 MWR=r8['gw']['MWR'] / RL.MR if r8['gw']['MWR'] else None, scan=scan, sec=time.time() - t0)
print('P2', json.dumps(RL.L.clean(out['P2'])), flush=True)
json.dump(RL.L.clean(out), open(HERE / 'ref_glhr_output.json', 'w'), indent=1)
