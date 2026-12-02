"""Check BV: shared setup (machinery only; PROTOCOL_BV.txt, frozen 2026-11-22T18:53:40Z, prefix sha256 501dd01b...2d88).

Builds GL-HE's 191 engine and the benchmark points exactly as GL-JN4's margin_job does (read-only imports, in GL-JN4's
server's path order): glhe_lib (HE), GL-JN's gljn_eng (EN), GL-JN2's gljn2_eng (E2), GL-JN4's gljn4_eng (E4) and
gljn4_common (C4), GL-JN's referee ref_lib (RF); and computation CB's cb_lib, cb_couplings and twoloop_funcs (read-only).
Nothing outside this folder is written.
"""
import hashlib
import json
import math
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent                 # .../benchmark_check_bv_2026-11-22/working
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
OWN_PREFIX = '501dd01b1b969111bc38157298f62c7fcc9900bb7d0763070ea4860dfe292d88'
_b = (HERE.parent / 'PROTOCOL_BV.txt').read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == OWN_PREFIX, 'PROTOCOL_BV prefix changed'
assert OWN_PREFIX in (HERE.parent / 'FREEZE_WITNESS_BV.txt').read_text(encoding='utf-8')

J1 = NOTES / 'gl_joint_nt_2026-11-10'
J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'
J4 = NOTES / 'gl_joint_nt4_2026-11-11'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
CBW = NOTES / 'scalon_stiffness_two_loop_2026-11-22' / 'working'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          J3 / 'working' / 'referee_gljn3', GLMF / 'glhe', J4 / 'gljn4', CBW):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import numpy as np   # noqa: E402

_t0 = time.time()
import glhe_lib as HE   # noqa: E402  (GL-HE, read-only)
R = HE.make_HR('191')
import gljn4_common as C4   # noqa: E402
import gljn4_eng as E4   # noqa: E402  (GL-JN4, read-only)
EN = E4.EN; E2 = E4.E2; RF = E4.RF; G = E4.G; L = E4.L; gr = E4.gr
hs = R.hs; S = R.S; C = R.C
MR = HE.MR
import cb_couplings as CBc   # noqa: E402  (computation CB, read-only)
import cb_lib as CBL   # noqa: E402
cp = CBc.Couplings(hs)
OUT = HERE / 'out'
OUT.mkdir(exist_ok=True)
SETUP_SEC = round(time.time() - _t0, 1)
X_SCALES = (0.5, 1.0, 2.0, 4.0)


def point(cand):
    """GL-JN4's candidate cand (1: K1, 2: K2) at iteration 1, set up as margin_job: point A's sig, the Majorana setting
    f_in, the final boundary. Returns a dict with c0, y, s, sig, fb, f_in and the engine run r (evaluate, want_gw)."""
    d = C4.load(J4 / 'gljn4' / 'out' / f'S2_c{cand}_it1.json')
    fb = E4._base_of(d['final_boundary'])
    A = EN.point_A(R)
    EN.restore_setting()
    EN.set_majorana(d['f_in'])
    sig = A['sig']
    c0 = E4.c0_of(R, fb)
    y, s = fb['y'], fb['s']
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    return dict(cand=cand, d=d, fb=fb, sig=sig, c0=c0, y=y, s=s, r=r, f_in=d['f_in'])


def stored_margin(cand):
    return C4.load(J4 / 'gljn4' / 'out' / f'M_c{cand}_it1.json')


def at_scale(pt, x, below=None):
    """the record's own matching at mu = x m_R (GL-JN's referee own_matching, B held and B(mu')), plus everything the
    direct method needs: couplings, light direction, lam_h, the engine's tree exchange dl_mf."""
    r = pt['r']
    t = math.log(x * MR)
    om = RF.own_matching(R, r, t=t, below=below, modes=('proj',))
    pl = om['plane']; e = om['modes']['proj']
    ab = RF.own_AB(R, om['_c'], om['_g'], om['_fam'])
    lam_Bmu = 4 * (pl['Lh'] - (pl['K'] + e['dK1']) ** 2 / (4 * ab['B'])) + om['tree']['dl'] + e['dl_1loop']
    Z = np.zeros((C.n, C.n))
    dl_mf, mf_min, _ = G.tree_multifield_E(hs, om['_c'], om['_rdir'], om['lam_h'], Z)
    return dict(x=x, mu=om['mu'], c=np.asarray(om['_c'], float), g=om['_g'], fam=om['_fam'], rdir=np.asarray(om['_rdir'], float),
                lam_h=om['lam_h'], record=dict(K=pl['K'], Lh=pl['Lh'], lD=pl['lD'], dK1=e['dK1'], dl_tree=om['tree']['dl'],
                                                dl_1loop=e['dl_1loop'], lam_B_held=e['lam_dK1'], Mh_B_held=e['Mh_dK1'],
                                                B_held=pt['r']['gw']['B'], B_mu=float(ab['B']), A_mu=float(ab['A']),
                                                lam_D5=float(ab['lam']), lam_B_mu=lam_Bmu, Mh_B_mu=RF.mh_of(lam_Bmu, om['mu'])[0]),
                dl_mf=float(dl_mf), dl_mf_heavy_min=float(mf_min))


def v_ext_over_mu(sc):
    """the GW estimate of the vacuum at mu from the CW coefficients at mu (as cb_run.scale_setup)."""
    ab = RF.own_AB(R, sc['c'], sc['g'], sc['fam'])
    return math.exp(-(ab['lam'] + ab['A']) / (2 * ab['B']) - 0.25)


def clean(x):
    return RF.clean(x)
