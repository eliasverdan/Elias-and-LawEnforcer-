"""Rider INF (PROTOCOL_INF s.1(b)): a stand-in for Check RI's ri_common, exposing the names that Check VC's vc_common and
Check LD's ld_x read (R, S, C, hs, EN, RF, MR, LB, RUN, BELOW, couplings, RDIR, BVW, TAU_MIN, TAU_MAX), built on

  INF_POINT = K1    the record engine and K1's boundary (gljn4/out/S2_c1_it1.json), as ri_common;
  INF_POINT = H_b   Test BS's engine bs_eng.make_R('bsx') (stored m_x/ fit), Lambda_b 1.3750292912761855e15 GeV,
                    the final boundary and f_in of out/S2H_H_b.json;
  INF_POINT = H_a2  the same at Lambda_b 1.5e15 GeV with out/S2H_H_a2.json.

INF_BELOW=1 also builds the run below m_R (RF.run_below, x_min 0.2), needed for x < 1. Read-only imports only; nothing
outside this folder is written. Inserted as sys.modules['ri_common'] by the drivers before vc_common is imported."""
import json
import math
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
BSW = NOTES / 'benchmark_sextet_bs_2026-11-25' / 'working'
J4 = NOTES / 'gl_joint_nt4_2026-11-11'
BVW = NOTES / 'benchmark_check_bv_2026-11-22' / 'working'
RIW = NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working'
sys.path.insert(0, str(BSW))
import numpy as np   # noqa: E402

_t0 = time.time()
import bs_eng as BE   # noqa: E402  (Test BS, read-only)

POINT = os.environ.get('INF_POINT', 'K1')
LB_OF = {'K1': 1.5e15, 'H_b': 1.3750292912761855e15, 'H_a2': 1.5e15}
MODE = 'record' if POINT == 'K1' else 'bsx'
HE = BE.HE; E4 = BE.E4; EN = BE.EN; RF = E4.RF; G = E4.G
R = BE.make_R(MODE)
hs = R.hs; S = R.S; C = R.C
MR = HE.MR
if POINT == 'K1':
    _d = json.loads((J4 / 'gljn4' / 'out' / 'S2_c1_it1.json').read_text(encoding='utf-8'))
    FB = E4._base_of(_d['final_boundary']); F_IN = [float(v) for v in _d['f_in']]
    SRC = 'gljn4/out/S2_c1_it1.json'
else:
    _d = json.loads((BSW / 'out' / f'S2H_{POINT}.json').read_text(encoding='utf-8'))
    FB = E4._base_of(_d['s2']['final_boundary']); F_IN = [float(v) for v in _d['f_in']]
    SRC = f'benchmark_sextet_bs/out/S2H_{POINT}.json'
_A = EN.point_A(R); EN.restore_setting(); EN.set_majorana(F_IN)
HE.LB = LB_OF[POINT]
LB = HE.LB
SIG = _A['sig']
C0 = E4.c0_of(R, FB)
RUN = HE.evaluate(R, C0, FB['y'], FB['s'], want_gw=True)
BELOW = RF.run_below(R, RUN, x_min=0.2) if os.environ.get('INF_BELOW') == '1' else None
TAU_MIN, TAU_MAX = math.log(0.2), math.log(LB / MR)
_om = RF.own_matching(R, RUN, t=math.log(MR), modes=('proj',))
RDIR = np.asarray(_om['_rdir'], float)
SETUP_SEC = round(time.time() - _t0, 1)


def couplings(tau):
    """(c, g, fam) at mu = m_R e^tau (as ri_common.couplings)."""
    assert TAU_MIN - 1e-12 <= tau <= TAU_MAX + 1e-12, tau
    t = math.log(MR) + tau
    if tau < 0:
        if BELOW is None:
            raise RuntimeError('x < 1 needs INF_BELOW=1')
        c = np.asarray(BELOW[1].sol(t), float); v = BELOW[0].sol(t)
    else:
        c = np.asarray(RUN['sd'].sol(t), float); v = RUN['su'].sol(t)
    g, fam = hs.unpack(v)
    return c, g, fam


def c3_check():
    """INF-C3: the run's GW frame against the point's stored record."""
    gw = RUN['gw']
    if POINT == 'K1':
        ref = _d['final']['base']['GW'] if 'final' in _d else None
    else:
        ref = _d['s2']['final']['base']['GW']
    out = dict(v=gw['v'], MWR_over_mR=gw['MWR'] / MR, B=gw['B'], mu_e=gw['mu_e'], src=SRC, n=C.n, K=S.K)
    if ref:
        out.update(v_ref=ref['v'], MWR_ref=ref['MWR'], rel_v=abs(gw['v'] / ref['v'] - 1),
                   rel_MWR=abs(gw['MWR'] / ref['MWR'] - 1), rel_B=abs(gw['B'] / ref['B'] - 1))
        out['PASS'] = bool(out['rel_v'] <= 1e-8 and out['rel_MWR'] <= 1e-8)
    return out
