"""Referee PIX, check 6: PIX's osc reading with its NaN fault repaired. The only change: the RG-improvement scale uses
mu^2 = h^2 + |R| + T^2 (PIX's h^2 + R + T^2 is negative when the oscillating R < 0, giving NaN -> 'fell').
Everything else is PIX's own (pix_run2.py objects: V_U, X tables, exact oscillating background for N <= 3, matter after,
h_crit bisection, survival). Usage: py -3.11 -B ref_osc_fixed.py HS TRH THERM"""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; PIX = HERE.parent
sys.path.insert(0, str(PIX))
import pix_run2 as P
hs, trh_s, tm = float(sys.argv[1]), sys.argv[2], sys.argv[3]
MR = P.sm_setup(); P.jsplines(); np = P.np
m = P.matchings()['RI_k1']
BG = {r['kind'] + f'{r["H_star"]:g}': r for r in P.jload(PIX / 'pix_part_bg.json')['rows']}
b = BG[f'E{hs:g}']; bg = P.load_bg('E', hs); He = b['H_end']
X = P.XTab(1.0, m['lam'], m['x'])
pr = P.SL.Profile(m['x'], P.xi_of(m), 'i', lam_x=m['lam'])


class UVa(P.UV):
    def vsm(self, h, R, T):
        h = np.asarray(h, float); h2 = h * h
        mu2 = h2 + abs(R) + T * T
        c = self.c_at(mu2)
        return (0.5 * c['xi'] * R * h2 + 0.25 * c['lam'] * h2 * h2 + P.SL.v1(h2, R, mu2, c, True)
                - P.SL.v1(0.0 * h2, R, mu2, c, True))


V = UVa(pr, X); fl = P.flat_barrier(V, pr.mu1)
xi_end = float(pr.at(min(0.5 * math.log(12 * He * He), pr.t1))['xi'])
sp = P.spread(bg, xi_end)
trh = P.trh_ceiling(He) if trh_s == 'ceil' else float(trh_s)
th = P.thermal_history(He, trh, b['m_phi'], tm)
res = {}
for lab, ob in (('osc', bg), ('avg', None)):
    hc = P.h_crit(V, X, He, sp['g'], th, fl, osc_bg=ob)
    No = P.n_obs(b['H_star_GeV'], He, trh)
    sv = P.survival(hc['h_crit'], sp, He, No, hc.get('N_exit'), xi_end)
    res[lab] = dict(hc=hc, h_crit_mR=hc['h_crit'] / MR, u=sv['BD']['u'], margin=sv['BD']['margin'])
    print(f'RI_k1 {hs} {trh_s} {tm} {lab}: h_crit {hc["h_crit"] / MR:.4f} m_R ({hc["bound"]}, exit N {hc.get("N_exit")}), u_BD {sv["BD"]["u"]:.4g}, margin {sv["BD"]["margin"]:+.1f}', flush=True)
(HERE / f'oscfixed_{hs:g}_{trh_s}_{tm}.json').write_text(json.dumps(P.jclean(res), indent=1), encoding='utf-8')
