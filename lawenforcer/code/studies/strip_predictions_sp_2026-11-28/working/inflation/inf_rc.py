"""Test SP: stand-in for Check RI's ri_common under Check VC's vc_common / Check LD's ld_x / Check IH's ih_x (as the
riders' inflation/inf_rc.py, PROTOCOL_INF s.1(b)), with the point set of Test SP: INF_POINT = a Test SP point
(sp_common.POINTS). Engine bs_eng.make_R('bsx') (stored m_x fit), Lambda_b = H_b's, the point's boundary rebuilt from
Test WR's stored solve (wr_lib.boundary), f_in = K1's (as Test WR). INF_BELOW=1 builds the run below m_R (x_min 0.2).
Read-only imports only; nothing outside this folder is written. Inserted as sys.modules['ri_common'] by inf_xi.py."""
import json
import math
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
import sp_common as SC   # noqa: E402
BSW = SC.BSW
J4 = NOTES / 'gl_joint_nt4_2026-11-11'
BVW = NOTES / 'benchmark_check_bv_2026-11-22' / 'working'
RIW = NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working'
sys.path.insert(0, str(BSW))
import numpy as np   # noqa: E402

_t0 = time.time()
import bs_eng as BE   # noqa: E402  (Test BS, read-only)

POINT = os.environ.get('INF_POINT', '')
assert POINT in SC.POINTS, 'set INF_POINT to a Test SP point'
MODE = 'bsx'
HE = BE.HE; E4 = BE.E4; EN = BE.EN; RF = E4.RF; G = E4.G
_PT, _LB, _MARGIN, SPEC, XSOL, WR = SC.point_inputs(POINT)
R = BE.make_R(MODE)
hs = R.hs; S = R.S; C = R.C
MR = HE.MR
FB = E4._base_of(_PT['final_boundary']); F_IN = [float(v) for v in _PT['f_in']]
SRC = f'Test WR stored solve of {POINT} (spec {SPEC}), wr_lib.boundary'
_A = EN.point_A(R); EN.restore_setting(); EN.set_majorana(F_IN)
HE.LB = _LB; HE.LN = 1.0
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
    """INF-C3 (as the riders'): the run's GW frame against Test WR's stored M_WR / m_R of the point."""
    gw = RUN['gw']
    out = dict(v=gw['v'], MWR_over_mR=gw['MWR'] / MR, B=gw['B'], mu_e=gw['mu_e'], src=SRC, n=C.n, K=S.K,
               MWR_over_mR_ref=WR['k'])
    out['rel_k'] = abs(out['MWR_over_mR'] / WR['k'] - 1)
    out['PASS'] = bool(out['rel_k'] <= 1e-8)
    return out
