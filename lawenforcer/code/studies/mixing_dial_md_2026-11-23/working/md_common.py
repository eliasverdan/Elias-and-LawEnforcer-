"""Scoping MD: shared setup (machinery only; PROTOCOL_MD.txt, frozen 2026-11-23T09:00:55Z, prefix sha256 8641e430...9ba4).

Builds GL-HE's 191 engine and GL-JN4's K1 exactly as GL-JN4's margin job does (read-only imports, GL-JN4's server path
order, as Check BV's bv_common), and gives the helpers every MD script uses: the zero-charged blocks, the response of
vec E(m_R) to boundary directions, the chain (GL-JN4's solve3), the Higgs read-out (GL-JN4's margin3 V0 and V0_own) and
the reduced ORDER check. Nothing outside this folder is written.
"""
import hashlib
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent                 # .../mixing_dial_md_2026-11-23/working
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
OWN_PREFIX = '8641e4302add2941d056e9bfbf225ee95dd64f6dbc9ab267f85cf18f449d9ba4'
_b = (HERE.parent / 'PROTOCOL_MD.txt').read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == OWN_PREFIX, 'PROTOCOL_MD prefix changed'
assert OWN_PREFIX in (HERE.parent / 'FREEZE_WITNESS_MD.txt').read_text(encoding='utf-8')

J1 = NOTES / 'gl_joint_nt_2026-11-10'
J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'
J4 = NOTES / 'gl_joint_nt4_2026-11-11'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
TBW = NOTES / 'theta_bar_scoping_2026-11-11' / 'working'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          J3 / 'working' / 'referee_gljn3', GLMF / 'glhe', J4 / 'gljn4'):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import numpy as np   # noqa: E402
from scipy.optimize import brentq   # noqa: E402

_t0 = time.time()
import glhe_lib as HE   # noqa: E402  (GL-HE, read-only)
R = HE.make_HR('191')
import gljn4_common as C4   # noqa: E402
import gljn4_eng as E4   # noqa: E402  (GL-JN4, read-only)
EN = E4.EN; E2 = E4.E2; RF = E4.RF; G = E4.G; L = E4.L; gr = E4.gr
RL = HE.RL
hs = R.hs; S = R.S; C = R.C
MR = HE.MR
NN = HE.NN; KTOT = HE.KTOT
OUT = HERE / 'out'
OUT.mkdir(exist_ok=True)
SETUP_SEC = round(time.time() - _t0, 1)
WINDOW = (122.2, 128.2)
Y_WINDOW = (0.5186, 0.5372)
SUB = [84, 85, 86, 93]
EPS = 1e-3


def k1():
    """GL-JN4's K1 at iteration 1, set up as margin_job: point A's sig, the Majorana setting f_in, the final boundary.
    Leaves the engine at K1's Majorana setting."""
    d = C4.load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')
    fb = E4._base_of(d['final_boundary'])
    A = EN.point_A(R)
    EN.restore_setting()
    EN.set_majorana(d['f_in'])
    return dict(d=d, fb=fb, sig=A['sig'], p=dict(fb['p']), y=float(fb['y']), s=float(fb['s']), a=float(fb['a']),
                b_dir=np.asarray(E4.bvec(fb), float), f_in=d['f_in'])


def blocks(p, y, s, b=None):
    """one engine evaluation (no GW) at the boundary p with charged couplings b (None: zero): real M_u, M_d, E and r."""
    r = HE.evaluate(R, HE.c0_L1(R, p, None if b is None else np.asarray(b, float)), y, s, want_gw=False)
    if not r['adm']:
        return None
    return dict(Mu=np.real(r['Mu']), Md=np.real(r['Md']), E=np.real(r['E']), r=r)


def vecE(Em):
    return np.real(np.asarray(Em)).reshape(-1)


def response(p, y, s, cols, eps=EPS, raw=False):
    """J[:, i] = d vec E(m_R) / d (coefficient of cols[i]) at zero charged couplings, fixed (y, s) (gljn4_rule.response
    without GL-HE's setting assertion). The step on column i is eps / |cols[i]| (a Euclidean step eps), or eps itself
    with raw=True (gljn4_rule.response's own step, for control MD-C2)."""
    r0 = blocks(p, y, s)
    J = np.zeros((4, len(cols)))
    for i, u in enumerate(cols):
        u = np.asarray(u, float); nu = float(np.linalg.norm(u)); h = eps if raw else eps / nu
        r1 = blocks(p, y, s, h * u)
        J[:, i] = (vecE(r1['E']) - vecE(r0['E'])) / h
    return J, vecE(r0['E'])


def linearity(p, y, s, u, J_col, eps=EPS):
    u = np.asarray(u, float); h = 2 * eps / float(np.linalg.norm(u))
    r0 = blocks(p, y, s); r2 = blocks(p, y, s, h * u)
    j2 = (vecE(r2['E']) - vecE(r0['E'])) / h
    return float(np.abs(j2 - J_col).max() / np.abs(J_col).max())


def chain(p, b, sig, start, log=None):
    """GL-JN4's solve3 (Newton on (a, y, s), the engine's fixed point) on the direction b."""
    return E4.solve3(R, p, np.asarray(b, float), sig, start, log=log)


def light_read(p, c0, y, s, sig):
    r = HE.evaluate(R, c0, y, s, want_gw=False)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    Md = np.real(r['Md']); wd, Ud = np.linalg.eigh(Md); d0 = Ud[:, 0]
    d = np.asarray(lf['d'], float)
    RP = float(G.wrap_pi(G.line_angle(d[0], d[1]) - G.line_angle(d0[0], d0[1])))
    return dict(r=r, lf=lf, E=np.real(r['E']), d=d, d0=d0, RP=RP, tb=float(lf['tb']), gap=float(lf['gap']),
                Enorm=float(np.linalg.norm(np.real(r['E']))), lam_h=float(lf['lam_h']))


def higgs(c0, y, s, sig):
    """GL-JN4's margin3 V0 (the frozen convention at mu = m_R with dK1) and V0_own (GL-JN's referee own_matching)."""
    st = HE.ST
    base = HE.full_record(R, c0, sig, y, s, 'md', do_order=False, do_iv=False)
    mt = base['match']
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    dk = EN.dk1(R, r, lf, mt['lam_mR'], mt['K'], st)
    om = RF.own_matching(R, r)
    e = om['modes']['proj']
    return dict(Mh_V0=float(dk['Mh_dK1']), lam_V0=float(dk['lam_dK1']), long_lived=bool(dk['long_lived']),
                Mh_noK1=float(mt['Mh']), Mh_V0_own=float(e['Mh_dK1']), RG=float(base['RG']), S3=base['S3'],
                conv=r['gw']['conv'], v=float(r['gw']['v']), B=float(r['gw']['B']), r=r, lf=lf)


def order44(r, sig, log=None):
    """the first 44 starts of GL-JN4's order_starts at the GW couplings c_e, minimised as GL-JN4's order_job."""
    ce = np.asarray(r['gw']['c_e'])
    starts, _, _ = E4.order_starts(R, r, sig)
    starts = starts[:44]
    fv = gr.FastVS(S, ce)
    n = S.nD5
    vD5 = float(fv.val_grad(n[None, :])[0][0])
    rows = []
    for i, (nm, grp, x0, ft) in enumerate(starts):
        v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=ft)[0]
        info = gr.orbit_info_S(S, x)
        rows.append(dict(i=i, name=nm, value=float(v), isD5=bool(gr.is_D5_S(info)),
                         side=('R' if info['normR'] >= info['normL'] else 'L')))
        if log:
            log(f'   ORDER [{i:2d}] {nm}: V {v:+.4e} D5 {rows[-1]["isD5"]} ({rows[-1]["side"]})')
    other = [q['value'] for q in rows if not q['isD5']]
    ok = bool(all(v > vD5 for v in other))
    return dict(V_D5=vD5, rows=rows, lowest_other=(min(other) if other else None), holds=ok)


def clean(x):
    return RF.clean(x)


def dump(name, obj):
    (OUT / name).write_text(json.dumps(clean(obj), indent=1), encoding='utf-8')
