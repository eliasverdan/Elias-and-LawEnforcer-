"""Referee extras for audit HA (written by the referee, 22 Nov 2026). Read-only; imports ../ha_run.py as a module.
Writes only ref_ha_extra.json in this folder (+ stdout to ref_ha_extra_run<N>_output.txt).

EXPECTED OUTCOME (written before the first run):
 E1 The light direction r is mostly Phi at points 0-5 (Sigma weight < 30 %); the full-theory doublet anomalous
    dimension differs from the SM's by |dgamma| ~ 0.003-0.01 per e-fold, so the zero-momentum (no delta Z) matching
    drifts spuriously by 4 dgamma lambda ln4 ~ +0.002 to +0.01 between mend and 4 mend: a few per cent of the spread.
    gamma_R (Delta_R) is ~ -0.03 to -0.04 per e-fold: it moves v by ~5 % over ln 4, a small part of the factor ~2.
 E2 The light state rotates little between mend and 4 mend (|r(mend).r(4 mend)| > 0.99).
 E3 HA2's near-degenerate partners (13 solutions) are full doublets at sqrt(gap) v ~ 1e10-1e11 GeV, far below m_R.
Usage: py -3.11 ref_ha_extra.py
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
sys.path.insert(0, str(WORK))
T0 = time.time()
import ha_run as HA   # noqa: E402
G = HA.G; hs = HA.hs; S = HA.S; H = HA.H; C = HA.C
K16 = 16 * math.pi ** 2
OUT = {}


def log(*a):
    print(*a, flush=True)


sols = HA.all_solutions()
GLM = HA.NOTES / 'gl_mechanisms_2026-11-06'
SC = None
for kk in range(3):
    d = json.load(open(GLM / 'glw' / 'glw_thr_out' / f'worker{kk}.json', encoding='utf-8'))
    for cc in d['combos']:
        if cc['fit'] == 'F:0.8' and cc.get('sc') and tuple(cc['case']) == (1e-05, 'H'):
            SC = cc['sc']
ST5 = G.Setting(1e-05, 'H', mend=SC['mu_m'], g0={'4': SC['g4_match'], 'L': SC['gL_match'], 'R': SC['gL_match']},
                yt=SC['yt_match'], label='mu_m')


def recompute(sol):
    rec = sol['rec']
    if sol['src'] == 'GLHS_B1_w1':
        st, lN = ST5, 1e4
        rr = HA.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    else:
        rec, st, lN, rr = HA.recompute(sol)
    return rec, st, lN, rr


def gam_groups(v):
    FB = hs.FB
    g2 = v[:3] ** 2; Y = v[3:3 + 3 * FB.ns].reshape(3, FB.ns)
    return (FB.Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (FB.C2m @ g2)) / K16


oP, oS = C.off['P'], C.off['S']
log(f'HA imported ({time.time() - T0:.0f} s); groups {S.groups}')
# ------------------------------------------------------------------------- E1, E2
e1 = []
for k in range(6):
    sol = HA.pick(sols, *HA.HA1_PTS[k])
    rec, st, lN, rr = recompute(sol)
    d = json.loads((WORK / 'out' / f'ha1_{k}.json').read_text(encoding='utf-8'))
    rows = []
    rs = []
    for fac in (1.0, 4.0):
        mu = st.mend * fac; tt = math.log(mu)
        c = np.array(rr['sd'].sol(tt), float); v = np.array(rr['su'].sol(tt), float)
        g, fam = hs.unpack(v)
        bl, LS, h, r, E, hbd = HA.light_at(c, rec)
        rs.append(r)
        wP = float(r[oP:oP + 8] @ r[oP:oP + 8]); wS = float(r[oS:oS + 120] @ r[oS:oS + 120])
        gam = gam_groups(v)
        gi = {gname: float(gam[i]) for i, gname in enumerate(S.groups)}
        gfull = wP * gi['P'] + wS * gi['S']
        gY2 = 1.0 / (1.0 / g['R'] ** 2 + (2.0 / 3.0) / g['4'] ** 2)
        # SM Higgs field anomalous dimension, Landau gauge: (3 y_t^2 - 9/4 g^2 - 3/4 g'^2)/16pi^2 (y_t at mu from h)
        Fr = sum(fam[2][kq] * S.M.ys[kq](r) for kq in S.names)
        svr = np.sort(np.linalg.svd(Fr, compute_uv=False))[::-1]
        cand = [x for x in svr if x > 1e-6 and int(np.sum(np.abs(svr - x) < 1e-9 * max(x, 1e-12))) >= 6]
        yt_mu = float(cand[0]) * math.sqrt(2) if cand else float('nan')   # the 6-fold (3 colours x 2 Weyl) value
        gsm = (3 * yt_mu ** 2 - 2.25 * g['L'] ** 2 - 0.75 * gY2) / K16
        rows.append(dict(fac=fac, wP=wP, wS=wS, gamma=gi, gamma_h_full=gfull, gamma_h_SM=gsm, dgamma=gfull - gsm,
                         yt_mu=yt_mu, gR=gi['R']))
    lam1 = d['scales'][0]['lam_val']; lam4 = d['scales'][2]['lam_val']
    lam_avg = 0.5 * (lam1 + lam4)
    dg_avg = 0.5 * (rows[0]['dgamma'] + rows[1]['dgamma'])
    drift = 4 * dg_avg * lam_avg * math.log(4.0)
    vshift = -0.5 * (rows[0]['gR'] + rows[1]['gR']) * math.log(4.0)
    ov = abs(float(rs[0] @ rs[1]))
    e1.append(dict(k=k, rows=rows, lam_mend=lam1, lam_4mend=lam4, spurious_drift=drift, spread=lam4 - lam1,
                   vshift_gammaR=vshift, overlap_r=ov))
    log(f'point {k}: w_Phi {rows[0]["wP"]:.3f} w_Sigma {rows[0]["wS"]:.3f}; gamma_P {rows[0]["gamma"]["P"]:+.4f} gamma_S '
        f'{rows[0]["gamma"]["S"]:+.4f} gamma_R {rows[0]["gR"]:+.4f}; gamma_h full {rows[0]["gamma_h_full"]:+.4f} SM '
        f'{rows[0]["gamma_h_SM"]:+.4f} (y_t(mu) {rows[0]["yt_mu"]:.4f}); at 4 mend dgamma {rows[1]["dgamma"]:+.4f};'
        f' spurious drift 4 dgamma lam ln4 {drift:+.4f} vs spread {lam4 - lam1:+.4f}; d ln v (gamma_R) {vshift:+.3f};'
        f' |r(mend).r(4mend)| {ov:.5f}')
OUT['E1'] = e1

# ------------------------------------------------------------------------- E3
rows23 = json.loads((WORK / 'out' / 'ha23.json').read_text(encoding='utf-8'))['rows']
e3 = []
for rw in rows23:
    if not rw['partners']:
        continue
    sol = sols[rw['i']]
    rec, st, lN, rr = recompute(sol)
    v = rr['gw']['v']
    masses = [math.sqrt(p['gap']) * v for p in rw['partners'] if p['gap'] > 0]
    e3.append(dict(i=rw['i'], src=rw['src'], tanb=rw['tanb'], sig=rw['sig'], v=v, gaps=[p['gap'] for p in rw['partners']],
                   partner_GeV=masses, mend=st.mend))
    log(f'  HA2 row {rw["i"]:2d} {rw["src"]:10s} tb {rw["tanb"]:.3g} sig {rw["sig"]:+d}: v {v:.3e}; partner doublets at '
        f'{", ".join(f"{m:.2e}" for m in masses)} GeV (m_R ~ {st.mend:.2e})')
OUT['E3'] = e3
OUT['sec'] = round(time.time() - T0, 1)
json.dump(G.clean(OUT), open(HERE / 'ref_ha_extra.json', 'w', encoding='utf-8'), indent=1)
log(f'done ({time.time() - T0:.0f} s)')
