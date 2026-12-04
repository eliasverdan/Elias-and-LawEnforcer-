"""Referee PIX: run one (matching, H_*, xi reading, T_RH, thermalisation) cell with PIX's V_U objects (read-only import of
pix_run2.py; nothing is written outside referee_pix/). Used for the cells PIX did not run (xi readings ii/iii at
T_RH = 1e11 and the ceiling), and with --safe frozen|v1|none to compare safe tests.
Usage: py -3.11 -B ref_cell.py NM HS READING TRH THERM [--safe v1|frozen] [--alpha 0.03]
"""
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
PIX = HERE.parent
sys.path.insert(0, str(PIX))
import pix_run2 as P   # noqa: E402

nm, hs, rd, trh_s, tm = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
safe = sys.argv[sys.argv.index('--safe') + 1] if '--safe' in sys.argv else 'v1'
if '--alpha' in sys.argv:
    P.ALPHA_TH = float(sys.argv[sys.argv.index('--alpha') + 1])
if safe == 'frozen':
    P.T_GUARD = 300.0
MR = P.sm_setup(); P.jsplines()
M = P.matchings(); m = M[nm]
BG = {r['kind'] + f'{r["H_star"]:g}': r for r in P.jload(PIX / 'pix_part_bg.json')['rows']}
b = BG[f'E{hs:g}']; bg = P.load_bg('E', hs); He = b['H_end']
X = P.XTab(m['x_X'], m['lam'], m['x'])
xA = P.jload(PIX / 'pix_part_X1a.json')
xi = P.xi_of(m, rd, xA['F2_iii']['dLtau'])
pr = P.SL.Profile(m['x'], xi, 'i', lam_x=m['lam'])
xi_end = float(pr.at(min(0.5 * math.log(12 * He * He), pr.t1))['xi'])
sp = P.spread(bg, xi_end)
V = P.UV(pr, X); fl = P.flat_barrier(V, pr.mu1)
ceil = P.trh_ceiling(He)
trh = ceil if trh_s == 'ceil' else float(trh_s)
th = P.thermal_history(He, trh, b['m_phi'], tm)
if safe == 'frozen':
    # frozen pix.py run_post: no V1 amplitude criterion
    import importlib.util
    spec = importlib.util.spec_from_file_location('pix_frozen', PIX / 'pix.py')
    F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
    F.sm_setup(); F.jsplines()
    hc = F.h_crit(V, X, He, sp['g'], th, fl)
else:
    hc = P.h_crit(V, X, He, sp['g'], th, fl)
No = P.n_obs(b['H_star_GeV'], He, trh)
sv = P.survival(hc['h_crit'], sp, He, No, hc.get('N_exit'), xi_end)
out = dict(nm=nm, hs=hs, reading=rd, xi=xi, xi_end=xi_end, T_RH=trh, therm=tm, safe=safe, alpha_th=P.ALPHA_TH, hc=hc,
           h_crit_mR=hc['h_crit'] / MR, N_obs=No, u_BD=sv['BD']['u'], margin=sv['BD']['margin'], T_peak=th['T_peak'])
tag = f'{nm}_{hs:g}_{rd}_{trh_s}_{tm}_{safe}' + (f'_a{P.ALPHA_TH:g}' if '--alpha' in sys.argv else '')
(HERE / f'cell_{tag}.json').write_text(json.dumps(P.jclean(out), indent=1), encoding='utf-8')
print(tag, f'xi {xi:.5f} h_crit {hc["h_crit"]/MR:.4f} m_R ({hc["bound"]}) u_BD {sv["BD"]["u"]:.4g} margin {sv["BD"]["margin"]:+.1f}', flush=True)
