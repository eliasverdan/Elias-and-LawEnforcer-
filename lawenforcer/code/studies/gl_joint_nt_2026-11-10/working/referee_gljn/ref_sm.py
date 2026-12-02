"""Referee check (Q2): how the two SM inputs of the Higgs-mass read-out move with the top mass and alpha_s.
(1) y_t(m_R) from GL-H's two-loop SM run (the engine's target YT = 0.458480 is W1's value);
(2) M_h for a fixed lambda(m_R) (the SM side of the matching).
With the measured slope dM_h / d(y_t target) = 98.6 GeV per unit (job j03), the two are combined.
Light: imports glh_lib only (no engine object)."""
import sys, math, pathlib, json
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
GLMF = HERE.parents[2] / 'gl_mechanisms_2026-11-06'
sys.path.insert(0, str(GLMF / 'glh'))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import glh_lib as L

MR = L.MR; YT = L.YT
LAM = -0.017631487           # C1: lambda(m_R) with dK1 (out/S2_c1_it1.json)
SLOPE = 98.6                 # GeV per unit of the top-Yukawa target at m_R (referee job j03)


def run(l, Mt, als, mu1=MR):
    return solve_ivp(L.beta_sm, (math.log(Mt), math.log(mu1)), L.sm_init(l, Mt=Mt, als=als), method='DOP853',
                     rtol=1e-11, atol=1e-14).y[:, -1]


def mh_of(lam, Mt, als, mu1=MR):
    l = brentq(lambda x: run(x, Mt, als, mu1)[4] - lam, 1e-4, 0.4, xtol=1e-12)
    return 125.15 + (l - 0.12604 + 0.00004 * (Mt - 173.34)) / 0.00206, l


out = []
base = None
for Mt, als in ((172.57, 0.1180), (172.27, 0.1180), (172.87, 0.1180), (172.57, 0.1171), (172.57, 0.1189)):
    mh, l = mh_of(LAM, Mt, als)
    yt = run(l, Mt, als)[3]
    if base is None:
        base = (mh, yt)
    d_sm = mh - base[0]
    d_ps = SLOPE * (yt - base[1])
    out.append(dict(Mt=Mt, als=als, yt_mR=yt, Mh_SM_side=mh, d_SM=d_sm, d_yt=yt - base[1], d_PS=d_ps, d_total=d_sm + d_ps))
    print('Mt %.2f als %.4f: y_t(m_R) %.6f (engine YT %.6f) | M_h at fixed lambda(m_R) %.4f (%+.3f) | y_t target shift '
          '%+.5f -> %+.3f GeV | total %+.3f -> %.3f' % (Mt, als, yt, YT, mh, d_sm, yt - base[1], d_ps, d_sm + d_ps,
                                                       base[0] + d_sm + d_ps))
(HERE / 'out' / 'ref_sm_run1.json').write_text(json.dumps(out, indent=1), encoding='utf-8', newline='\n')
