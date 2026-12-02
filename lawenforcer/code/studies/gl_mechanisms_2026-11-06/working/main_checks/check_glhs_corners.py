"""Main-session check of the GL-HS referee's two MUST-FIXes (working/referee_glhs.txt, M1 and M2), with GL-HS's own
frozen pipeline (glhs/glhs_lib.py: Evaluator, conditions, refine_G, light_from and the chain's pieces).

M1 (claim): near tan b -> 1, at (0.4, D) L_c on B1, branch -, model G has self-consistent solutions (S1-S4) off the
frozen tan b grid, with short-lived electroweak vacua (tan b 0.985 and 0.990: |E| 0.0054 and 0.0081, lambda(m_R)
-0.117 and -0.103, M_h 68.6 and 79.7 GeV). A long-lived vacuum needs |E| ~ 0.020 (tan b 0.9965: |E| 0.0235, outside
S2's cap: lambda -0.037, M_h 115.3 GeV, margin +0.014).
M2 (claim): on the model-G family at (1e-5, H) LO, branch +, beyond the last map node s = 1.35, S1 fails (the up state
is heavier: Delta_ii > 0) while the two-field part 4 (Lam_h - K^2/4B) is positive.

Independent of the referee's code. The roots are found here with GL-HS's refine_G (M1; bracketed in u around the
referee's point) or with brentq in y at fixed s on GL-HS's exact R_G (M2). Every number is GL-HS's own evaluation. The
chain below is a copy of glhs_run.chain (glhs_run.py cannot be imported: it runs a pass and writes to glhs/out on
import), with two switches for the readings: ignore_S2 (M1 at tan b 0.9965) and ignore_S1 (M2). Nothing is written
outside this script's stdout.
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import math
import json
import time
import pathlib

HERE = pathlib.Path(__file__).resolve().parent            # working/main_checks
FOLDER = HERE.parent.parent                                # gl_mechanisms_2026-11-06
sys.path.insert(0, str(FOLDER / 'glhs'))
import numpy as np
from scipy.optimize import brentq
import glhs_lib as G

FROZEN = G.assert_frozen()
L, W, gr = G.L, G.W, G.gr
WJ = json.load(open(FOLDER / 'glw' / 'glw_windows.json'))


def window(case, fit='F:0.8'):
    for r in WJ['rows']:
        if r['case'] == list(case) and r['fit'] == fit:
            return r['window']
    raise KeyError(case)


LN = 1e4
B1 = (1.0, 1.0)
hs = G.HS()
S, H = hs.S, hs.H
ev = G.Evaluator(hs)
FLAT = {}
print(f"GL-HS frozen prefix {FROZEN[:16]}; glhs_lib from {pathlib.Path(G.__file__).resolve()}", flush=True)


def chain(st, Lb, cfg, sig, y, s, ignore_S1=False, ignore_S2=False):
    """glhs_run.chain (copied), less the bookkeeping; ignore_S1 / ignore_S2 let a reading point through the gate."""
    r = ev.at(st, Lb, cfg, y, s, want_gw=True, lN=LN)
    rec = dict(y=y, s=s, sig=sig)
    if not r['adm']:
        rec.update(S4=False); return rec
    Mu = tuple(np.array([x]) for x in r['Mu']); Md = tuple(np.array([x]) for x in r['Md'])
    c = {k: (float(v[0]) if isinstance(v, np.ndarray) else v) for k, v in
         G.conditions(Mu, Md, np.array([y]), np.array([s]), sig, st.yt, st.yb, st.ytau).items()}
    bl = r['bl']; beta = math.atan(c['tb']); d = np.array([c['cd'], c['sd']])
    LS, u0 = G.light_from(hs, bl, d, beta, y, s)
    cb, sb = math.cos(beta), math.sin(beta)
    yt_e = cb * (y * u0[0].real + G.KQ * s * u0[1].real)
    yb_e = sb * (y * d[0] + G.KQ * s * d[1]); ytau_e = sb * (y * d[0] + G.KL * s * d[1])
    rec.update(S4=True, tanb=c['tb'], lam_h=LS['lam'], Enorm=LS['Enorm'], S1=bool(LS['lowest']), S1_closed=bool(c['S1']),
               S1_margin=c['S1_margin'], S2=bool(LS['Enorm'] <= 0.01), RG=c['RG'],
               Delta_ii=c['wu0'] - c['wd0'], sigma_u=float(u0[1].real ** 2),
               masses=dict(mt=abs(yt_e) * gr.V_EW, mb=abs(yb_e) * gr.V_EW, mtau=abs(ytau_e) * gr.V_EW))
    S3 = abs(c['RG']) < 1e-8 and abs(abs(yb_e) - st.yb) < 1e-10 and abs(abs(ytau_e) - st.ytau) < 1e-10
    rec['S3'] = bool(S3)
    rec['self_consistent'] = bool(rec['S1'] and rec['S2'] and S3)
    gw = r['gw']
    rec['MWR_over_mR'] = (gw['MWR'] / G.MR) if gw['MWR'] is not None else None
    gw_ok = gw['B'] > 0 and gw['MWR'] is not None
    rec['band'] = bool(gw_ok and G.BAND[0] <= gw['MWR'] <= G.BAND[1])
    rec['B'] = gw['B']
    gate = (rec['S1'] or ignore_S1) and (rec['S2'] or ignore_S2) and S3
    if not gate:
        return rec
    h = LS['h']; rdir = H.real_dir(h); E = LS['M4'][:2, 2:]
    c_m = r['c_m']
    if gw_ok:
        ts = np.linspace(math.log(gw['mu_e']), math.log(Lb), 40)
        Lh_min = min(float(r['sd'].sol(t) @ S.M.B.val(rdir)) for t in ts)
        key = (round(Lb, -6), cfg)
        if key not in FLAT:
            ff, _ = gr.flat_first(S, gw['c_e'], nrand=6)
            FLAT[key] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']))
        ff = FLAT[key]
        rec['ORDER'] = dict(Lh_min=Lh_min, minV=ff['minV'], isD5=ff['isD5'],
                            ok=bool(ff['isD5'] and ff['minV'] >= -1e-9 and Lh_min > 0))
    else:
        rec['ORDER'] = None
    (lD, Kp, Lh), pres = H.plane(c_m, rdir)
    hbd = float(np.real(h.conj() @ np.block([[bl['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bl['Md']]]) @ h))
    Kf = Kp + (LS['lam'] - hbd) / 2
    out = dict(Lam_h=Lh, K=Kf, K_over_half_lam=Kf / (LS['lam'] / 2))
    if gw_ok:
        out['two_field'] = 4 * (Lh - Kf * Kf / (4 * gw['B']))
    full = bool(gw_ok and rec['band'] and rec['ORDER'] and rec['ORDER']['ok'])
    if full:
        Eh = hs.E_hess(E)
        out['dl_mf'], _, _ = G.tree_multifield_E(hs, c_m, rdir, LS['lam'], Eh)
        g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
        V1, _ = G.V1_heavy_E(hs, c_m, g_m, fam_m, gw['v'], rdir, LS['lam'], st.mend, E)
        a4, _ = L.GLH.quartic_coef(V1, gw['v'])
        out['dl_1loop'] = 4 * a4
        lam = out['two_field'] + out['dl_mf'] + out['dl_1loop']
        out['lam_mR'] = lam
        Mh, lMt = G.Mh_of_at(lam, st.mend)
        out['Mh'] = Mh
        if Mh is not None:
            out['stability'] = G.stability_at(lMt, st.mend)
        iv = G.iv_at(hs, gw['c_e'], gw['g'], gw['fam'], gw, E)
        out['iv'] = {k: v for k, v in iv.items() if isinstance(v, (int, float, bool))} if isinstance(iv, dict) else iv
    rec['match'] = out
    return rec


def show(tag, rec):
    m = rec.get('match', {})
    stb = m.get('stability') or {}
    keep = {k: stb[k] for k in stb if isinstance(stb[k], (bool, int, float))}
    print(f"  {tag}: y {rec['y']:.5f} s {rec['s']:.5f} tan b {rec.get('tanb', float('nan')):.5f} | S1 {rec.get('S1')} "
          f"margin {rec.get('S1_margin', float('nan')):+.3e} Delta_ii {rec.get('Delta_ii', float('nan')):+.3e} "
          f"|E| {rec.get('Enorm', float('nan')):.4f} S2 {rec.get('S2')} S3 {rec.get('S3')} RG {rec.get('RG', float('nan')):+.1e} | "
          f"M_WR/m_R {rec.get('MWR_over_mR')} band {rec.get('band')} ORDER {(rec.get('ORDER') or {}).get('ok')} | "
          f"Lam_h {m.get('Lam_h', float('nan')):.5f} K {m.get('K', float('nan')):.5f} (K/(lam_h/2) "
          f"{m.get('K_over_half_lam', float('nan')):.6f}) B {rec.get('B', float('nan')):.5f} two-field "
          f"{m.get('two_field', float('nan')):+.5f} lambda(m_R) {m.get('lam_mR')} M_h {m.get('Mh')} stability {keep} "
          f"iv {m.get('iv')}", flush=True)


t0 = time.time()
# ---------------------------------------------------------------------------------------------------- M1
st = G.Setting(0.4, 'D', label='m_R')
Lb = window((0.4, 'D'))['L_c']
sig = -1
XD, YD = G.branch_data(sig, st.yb, st.ytau)
print(f"\nM1: (0.4, D) L_c, Lambda_b {Lb:.4e} GeV, B1, branch {sig:+d}, model G", flush=True)
REF_M1 = {0.985: (0.75228, 0.01985), 0.990: (0.75237, 0.01980), 0.9965: (0.75249, 0.01973)}   # the referee's points
for tb, (yr, sr) in REF_M1.items():
    ur = (yr / sr) * abs(XD) / YD
    root = G.refine_G(ev, st, Lb, B1, sig, tb, 0.97 * ur, 1.03 * ur, lN=LN)
    if root is None:
        print(f"  tan b {tb}: no root of R_G in the bracket ({time.time() - t0:.0f} s)", flush=True)
        continue
    rec = chain(st, Lb, B1, sig, root[0], root[1], ignore_S2=(tb > 0.992))
    show(f"tan b {tb}" + (" [reading: S2 ignored]" if tb > 0.992 else ""), rec)
    print(f"     ({time.time() - t0:.0f} s)", flush=True)

# ---------------------------------------------------------------------------------------------------- M2
st2 = G.Setting(1e-05, 'H', label='m_R')
Lb2 = window((1e-05, 'H'))['L_lo_M1'] * 1.001
sig2 = +1
print(f"\nM2: (1e-5, H) LO, Lambda_b {Lb2:.4e} GeV, B1, branch {sig2:+d}, model G; the strip beyond s = 1.35", flush=True)
REF_M2 = {1.41: 0.57123, 1.47: 0.52455, 1.53: 0.42189}                                       # the referee's guesses


def RG_at(y, s):
    c, r = G.exact_cond(ev, st2, Lb2, B1, y, s, sig2, LN)
    if c is None:
        raise ValueError('inadmissible')
    return c['RG']


for s_, yg in REF_M2.items():
    try:
        a, b = yg - 0.03, yg + 0.03
        fa, fb = RG_at(a, s_), RG_at(b, s_)
        if fa * fb > 0:
            print(f"  s {s_}: no sign change of R_G on [{a:.3f}, {b:.3f}] ({fa:+.2e}, {fb:+.2e})", flush=True)
            continue
        y_ = brentq(lambda yy: RG_at(yy, s_), a, b, xtol=1e-13, rtol=1e-13, maxiter=200)
    except ValueError as e:
        print(f"  s {s_}: {e}", flush=True)
        continue
    rec = chain(st2, Lb2, B1, sig2, y_, s_, ignore_S1=True)
    show(f"s {s_} [reading: S1 ignored]", rec)
    print(f"     ({time.time() - t0:.0f} s)", flush=True)
print(f"\ndone in {time.time() - t0:.0f} s", flush=True)
