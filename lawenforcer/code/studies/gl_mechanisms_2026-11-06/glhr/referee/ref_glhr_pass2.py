"""Referee pass 2: (a) full chains at two L2 eps_FS points cut by D3's proxy; (c) D4 point idx 134 |E| 0.029:
reproduce, ORDER with 16 random starts (seed 78) at its c_e, and size of E relative to the light gaps.
Imports glhr_L2 with a dummy part (it then writes nothing) to reuse its block/E_hess shift."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
_a = sys.argv; sys.argv = [_a[0], 'none']
import glhr_L2 as L2
sys.argv = _a
import numpy as np
RL = L2.RL; GR = L2.GR; R = L2.R; gr = L2.gr
out = {}


def run(tag, idx, kind, eps, sig, y, s0):
    L2.SHIFT['kind'], L2.SHIFT['eps'] = kind, eps
    fam, p = L2.B[idx]; c0 = GR.c0_of(R, fam, p)
    s = GR.refine_G(R, c0, y, s0, sig) if s0 is None or kind else s0
    if s is None:
        out[tag] = dict(fail='refine'); print(tag, out[tag], flush=True); return None, None
    R.FLAT.pop(idx, None)
    ch = RL.chain(R, GR.ST, GR.LB, c0, idx, sig, y, s, 'G')
    m = ch.get('match') or {}
    out[tag] = dict(y=y, s=s, sc=ch.get('self_consistent'), S1m=ch.get('S1_margin'), E=ch.get('Enorm'),
                    lam_h=ch.get('lam_h'), M4=ch.get('M4_eig'), wu=ch.get('wu'), wd=ch.get('wd'),
                    two_field=m.get('two_field'), dl_mf=m.get('dl_mf'), dl_1loop=m.get('dl_1loop'),
                    lam_mR=m.get('lam_mR'), Mh=m.get('Mh'), stab=m.get('stability'), ORDER=ch.get('ORDER'),
                    band=ch.get('band'), MWR=ch.get('MWR_over_mR'), C4=ch.get('C4'))
    print(tag, json.dumps(RL.L.clean(out[tag])), flush=True)
    return c0, s


# (a) eps_FS points from L2_A (frozen G choice, cut by D3)
for tag, idx, eps, sig, y in (('a1_134_FS+0.005', 134, 0.005, 1, 0.47796610169491527),
                              ('a2_34_FS+0.02', 34, 0.02, -1, 0.7067796610169492)):
    L2.SHIFT['kind'], L2.SHIFT['eps'] = 'FS', eps
    fam, p = L2.B[idx]; c0 = GR.c0_of(R, fam, p)
    rr = R.at(GR.ST, GR.LB, c0, y, RL.S_REF, want_gw=False)
    s0 = RL.s_root(rr['MuR'], rr['MdR'], y, sig)
    run(tag, idx, 'FS', eps, sig, y, s0)

# (c) D4 point, no shift
L2.SHIFT['kind'], L2.SHIFT['eps'] = None, 0.0
c0, s = run('c_134_E029', 134, None, 0.0, 1, 0.5288135593220339, 0.005994461723512596)
r = R.at(GR.ST, GR.LB, c0, 0.5288135593220339, s)
ff, _ = gr.flat_first(R.S, r['gw']['c_e'], nrand=16, seed=78)
out['c_ORDER16'] = dict(minV=ff['minV'], isD5=ff['isD5'], second=ff['second'], conv=r['gw']['conv'])
print('c_ORDER16', out['c_ORDER16'], flush=True)
json.dump(RL.L.clean(out), open(HERE / 'ref_glhr_pass2_output.json', 'w'), indent=1)
