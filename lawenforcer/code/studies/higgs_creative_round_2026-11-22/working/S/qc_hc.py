"""Quick checks for the screen of creative round HC (main session; screening aid, not a frozen kill test).

QC1, for candidates C1 (Callan-Symanzik portal) and C2 (decoupled flatness) of ../G/G_CANDIDATES.txt.
 - C1 tunes the light doublet massless at D5 with its portal instead of a mass, so K(v) = 0. The scalon then couples to
   h^2 only through the portal's running, K_eff = beta_K/2. The window needs |K_eff| = 0.025-0.030.
 - Here, at K-S1's three representative solutions, the portal along h is set to zero with the uniform portal invariant
   GLH.AP (it shifts every doublet level at D5 equally, so the composition and E are unchanged). Then:
   - beta_K is read from the record's one-loop beta (glw FastBeta) as the a^2 b^2 coefficient of beta_c on the plane
     (n_D5, r_h);
   - K_eff(C1) = beta_K/2, and K_eff(C2) = beta_K (1/2 + ln(v/mu_e));
   - the two-field indication 4 [Lam_h - K_eff^2/(4B)] and its M_h.
   dl_mf, dl_1loop and E's own running are left out. The coloured and other doublet levels at the shifted point are
   reported, for ORDER.
QC6, for candidate C6 (Majorana lever).
 - At GL-HS's first B1 solution (same Lb, cfg, y, s; pattern H, and pattern D for comparison), the Majorana scale fm is
   varied over 1e-5 .. 0.9 (below GL-Z's lock near 0.95).
 - For each: B, the plane's K and Lam_h along the solution's fixed h, and the ratio K^2/(4 B Lam_h). The window needs
   K x0.55-0.70 or B x2-4 at fixed composition.

EXPECTED OUTCOME (written before the first run):
 - QC1: |beta_K|/2 = 0.002-0.012 at the K = 0 points, below the window's 0.025-0.030, so C1 and C2 overshoot
   (two-field lambda(m_R) about +0.06 to +0.08, M_h above 140 GeV): KILLED-QUICK.
 - QC6: across fm 1e-5 .. 0.9, K moves by less than 15 % and B by less than 30 %: KILLED-QUICK.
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
NOTES = HERE.parents[2]
GLHS_DIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glhs'
HSM_OUT = NOTES / 'higgs_meeting_point_2026-11-21' / 'working' / 'out'
sys.path.insert(0, str(GLHS_DIR))
import glhs_lib as G   # noqa: E402

G.assert_frozen()
hs = G.HS(); S = hs.S; H = hs.H
ev = G.Evaluator(hs)


def load(fn, src):
    setting = None; out = []
    for line in open(fn, encoding='utf-8'):
        r = json.loads(line)
        if r.get('kind') == 'setting':
            setting = r
        elif r.get('kind') == 'solution' and r.get('self_consistent'):
            out.append(dict(src=src, rec=r, setting=setting))
    return out


def reps():
    a = [s for s in load(HSM_OUT / '1e-05H_mpsc_t0.jsonl', 'HSM_t0') if abs(s['rec']['tanb'] - 0.2) < 1e-6 and s['rec']['sig'] == 1]
    b = [s for s in load(HSM_OUT / '1e-05H_mpsc_t1.jsonl', 'HSM_t1') if abs(s['rec']['tanb'] - 0.1) < 1e-6 and s['rec']['sig'] == -1]
    c = load(GLHS_DIR / 'out' / 'B1_w0.jsonl', 'GLHS_B1_w0')[:1]
    return [a[0], b[0], c[0]]


def setting_of(sol, fm=None, pat=None):
    if sol['src'].startswith('HSM'):
        st_ = sol['setting']
        return G.Setting(fm if fm is not None else st_['case'][0], pat or st_['case'][1], mend=st_['mend'], g0=st_['g0'],
                         yt=st_['yt'], yb=st_['yb'], ytau=st_['ytau']), float(sol['rec'].get('lN', st_['lN']))
    return G.Setting(fm if fm is not None else 1e-5, pat or 'H', label='m_R'), 1e4


def qc1(sol):
    rec = sol['rec']; st, lN = setting_of(sol)
    rr = ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    gw = rr['gw']; c_m = np.array(rr['c_m'], float); bl = rr['bl']
    LS, u0 = G.light_from(hs, bl, np.array(rec['d'], float), rec['beta'], rec['y'], rec['s'])
    h = LS['h']; r = H.real_dir(h)
    (lD, Kp, Lh), _ = H.plane(c_m, r)
    hbd = float(np.real(h.conj() @ np.block([[bl['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bl['Md']]]) @ h))
    K_full = Kp + (LS['lam'] - hbd) / 2
    tm = math.log(st.mend); v_gy = rr['su'].sol(tm)
    g_m, fam_m = hs.unpack(v_gy)
    beta0 = hs.FB.beta(c_m, v_gy)
    bK0 = H.plane(beta0, r)[0][1]
    c1 = c_m - 4.0 * K_full * np.array(H.AP, float)
    (lD1, Kp1, Lh1), _ = H.plane(c1, r)
    bl1 = hs.blocks(c1)
    LS1, _ = G.light_from(hs, bl1, np.array(rec['d'], float), rec['beta'], rec['y'], rec['s'])
    hbd1 = float(np.real(h.conj() @ np.block([[bl1['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bl1['Md']]]) @ h))
    K1 = Kp1 + (LS1['lam'] - hbd1) / 2
    beta1 = hs.FB.beta(c1, v_gy)
    bpl = H.plane(beta1, r)[0]
    bK = float(bpl[1])
    A1, B1, _ = S.cw_AB(c1, g_m, fam_m)
    an = S.analyze(c1)
    v = gw['v']; mu = gw['mu_e']
    out = dict(src=sol['src'], conv=gw['conv'], K_full_B1=K_full, Lam_h=Lh, B_B1=gw['B'], beta_K_B1=bK0,
               K_after=K1, lam_h_after=LS1['lam'], Lam_h_after=Lh1, beta_K=bK, beta_Lam_h=float(bpl[2]),
               beta_lam_D5=float(bpl[0]), B_after=float(B1), lam_col_after=an['lam_col'], min_PS_after=an['min_PS'],
               lam_up_after=an['lam_up'], lam_dn_after=an['lam_dn'], v_over_mu=v / mu if v else None)
    for nm, Ke in (('C1', bK / 2), ('C2', bK * (0.5 + math.log(v / mu)) if v else None)):
        if Ke is None:
            continue
        lam2 = 4 * (Lh1 - Ke * Ke / (4 * B1))
        Mh, _ = G.Mh_of_at(lam2, st.mend)
        out[nm] = dict(K_eff=Ke, two_field=lam2, Mh_two_field=Mh)
    return out


def qc6(sol):
    rec = sol['rec']
    st0, lN = setting_of(sol)
    rr0 = ev.at(st0, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    LS, u0 = G.light_from(hs, rr0['bl'], np.array(rec['d'], float), rec['beta'], rec['y'], rec['s'])
    r = H.real_dir(LS['h'])
    rows = []
    for pat in ('H', 'D'):
        for fm in (1e-5, 0.1, 0.3, 0.5681, 0.8, 0.9):
            st, _ = setting_of(sol, fm=fm, pat=pat)
            t0 = time.time()
            rr = ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
            if not rr['adm']:
                rows.append(dict(pat=pat, fm=fm, adm=False)); print(pat, fm, 'not admissible', flush=True); continue
            gw = rr['gw']; c_m = np.array(rr['c_m'], float)
            (lD, Kp, Lh), _ = H.plane(c_m, r)
            bl = rr['bl']
            row = dict(pat=pat, fm=fm, adm=True, conv=gw['conv'], B=gw['B'], K_plane=Kp, Lam_h=Lh,
                       ratio=Kp * Kp / (4 * gw['B'] * Lh) if gw['B'] > 0 and Lh > 0 else None,
                       wu0=float(np.linalg.eigvalsh(np.real(bl['Mu']))[0]), wd0=float(np.linalg.eigvalsh(np.real(bl['Md']))[0]),
                       MWR=gw['MWR'], sec=round(time.time() - t0, 1))
            rows.append(row)
            print(json.dumps(G.clean(row)), flush=True)
    return rows


if __name__ == '__main__':
    t0 = time.time()
    R = reps()
    res = dict(qc1=[], qc6=None)
    for sol in R:
        o = qc1(sol)
        res['qc1'].append(o)
        print('QC1', json.dumps(G.clean(o)), flush=True)
    res['qc6'] = qc6(R[2])
    res['sec'] = round(time.time() - t0, 1)
    (HERE / 'qc_hc.json').write_text(json.dumps(G.clean(res), indent=1), encoding='utf-8')
    print('done', res['sec'])
