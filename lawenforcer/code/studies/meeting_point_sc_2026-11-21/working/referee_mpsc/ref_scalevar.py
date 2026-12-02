"""Referee: is ln 1.25 a fair higher-order band at Test MP-SC's fixed points? GL-W W-G (1)'s scale variation
(method 2 at mu_j = mu_ref 2^(j/4), j = -4..4, mu_j >= the bottom of the trajectory; u_d = max |ln M(mu_j)/M_WR|):
  (a) at GL-W's R3 centre L_c (un-rematched run from m_R, method 1), as glw_higher.py did - validation against
      glw_higher.json;
  (b) at Test MP-SC's 1L and 2L fixed points (the record's Lambda*), on the rematched trajectory, extended convention
      (mu_ref = mu_m, so only j >= 0);
  (c) at GL-W's Lambda_b^sc (rho' = 1), same construction as (b).
Cases (0.5681, D) and (1e-5, H), fit F:0.5. Usage: py -3.11 ref_scalevar.py > ref_scalevar_output.txt"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_common as RC
L = RC.L

T0 = time.time()
R = RC.Ref(); W = R.W
REC = RC.read_records(HERE.parent)
WIN = json.load(open(RC.GLW_DIR / 'glw_windows.json', encoding='utf-8'))
HIG = json.load(open(RC.GLW_DIR / 'glw_higher.json', encoding='utf-8'))


def sv(sd, su, mu_ref, M0, mu_floor, js=range(-4, 5)):
    rows = []
    for j in js:
        mu = mu_ref * 2 ** (j / 4)
        if mu < mu_floor * (1 - 1e-12):
            continue
        m = W.method2(sd, su, math.log(mu)).get('MWR')
        rows.append((j, m / M0 if m else float('nan')))
    ud = max(abs(math.log(x)) for _, x in rows if x == x)
    return ud, rows


for case in ((0.5681, 'D'), (1e-5, 'H')):
    flab = 'F:0.5'
    fm, pat = case
    su, info = R.up1(fm, pat, L.fit_by_label(flab), RC.LTOP0)
    w = [r for r in WIN['rows'] if r['case'] == list(case) and r['fit'] == flab][0]['window']
    hg = [r for r in HIG['scale'] if r['case'] == list(case) and r['fit'] == flab][0]
    gwp = W.point(su, w['L_c'], RC.LN_N)
    ud, rows = sv(gwp['sd'], su, gwp['mustar'], gwp['MWR'], L.MR)
    print(f"\n{case} {flab}\n  (a) GL-W centre L_c {w['L_c']:.5e}: crossing {gwp['crossing']}, mu*/m_R {gwp['mustar'] / L.MR:.4f}, "
          f"v/mu* {gwp['v'] / gwp['mustar']:.3f}; M(mu_j)/M_WR " + ', '.join(f'j{j:+d}:{x:.4f}' for j, x in rows)
          + f"; u_d = {ud:.4f} (glw_higher.json {hg['u_d']:.4f})", flush=True)
    for lab, Lx in (("(b) MP-SC 1L fixed point", REC[(RC.ckey(case), flab, '1L')]['Lstar']),
                    ("(b) MP-SC 2L fixed point (test construction)", REC[(RC.ckey(case), flab, '2L')]['Lstar']),
                    ("(c) GL-W Lambda_b^sc", REC[(RC.ckey(case), flab, '1L')]['Lsc_GLW'])):
        out = R.final(fm, pat, flab, su, Lx, 1, need_u=False, second=False)
        gw2 = out['_gw2']; o = out['_o']
        ud, rows = sv(gw2['sd'], out['_s'], o['mu'], gw2['MWR'], o['mu'], js=range(0, 5))
        v = gw2['v']
        print(f"  {lab}: Lambda {Lx:.5e}; crossing' {gw2['crossing']}; rho' {out['rho_re']:.4f}; v/mu_m {v / o['mu']:.3f}; "
              f"lambda_D5(mu_m) {float(gw2['c'] @ W.S.vD5):.5f}; M(mu_m 2^(j/4))/M " + ', '.join(f'j{j:+d}:{x:.4f}' for j, x in rows)
              + f"; u_d = {ud:.4f}", flush=True)
print(f'\ndone in {time.time() - T0:.0f} s', flush=True)
