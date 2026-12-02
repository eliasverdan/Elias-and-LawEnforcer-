"""Test SP, O3 (PROTOCOL_SP s.3): the top-mass bound M_t* at point P with Test THM2's NNLO code (thm2_budget.Profile2,
lnB; imported read-only) and the referee's four-loop QCD term in the central value (REFEREE_THM2: dyt = rel4 * y_t,
ref_4loop.py l.11-24). The history is THM2's (H_K1, N_e 60, B_crit 180); the point enters only through its matching
scale x_k and its xi_eff at x_k (IH-R block F: xi = (1/6)(1 - K/2B) + delta_thr), read from
inflation/inputs_<P>.json. Usage: py -3.11 -B sp_thm.py P [tag]   ('control': K1's inputs, THM2's central)
Output out/SP_<P>_thm[_tag].json."""
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp_common as SC              # noqa: E402
THW = SC.NOTES / 'test_thm_nnlo_2026-11-26' / 'working'
sys.path.insert(1, str(THW))
import thm2_budget as B             # noqa: E402 (read-only)
from scipy.optimize import brentq   # noqa: E402
T = B.T
P = sys.argv[1]
tag = sys.argv[2] if len(sys.argv) > 2 else ''
t0 = time.time()
rel4 = -(0.195 / 163.643) / (1 + (7.557 + 1.617 + 0.501) / 163.643) * (0.1180 / 0.1185) ** 4
yt = 0.93690 + 0.00556 * (172.45 - 173.34) - 0.00042 * (0.1180 - 0.1184) / 0.0007
DYT = rel4 * yt                      # -0.0010312 (REFEREE_THM2)


def mt_star(x, xi, als=T.ALS0, Mh=T.MH0, dyt=DYT):
    f = lambda mt: B.lnB(B.Profile2(x, xi, mt, als, Mh, dyt=dyt))
    return brentq(f, 168.0, 178.0, xtol=1e-3)


out = dict(point=P, prefix=SC.prefix(), code={'sp_thm.py': SC.sha(__file__)}, dyt=DYT, H_K1=T.H_K1, rows={})
if P == 'control':
    # THM2's central with K1's x and xi at k = 1 (THM2 prof(): T.ri_F(1), T.xi_eff(1)); referee value 172.6268
    for k in (0.5, 1.0, 2.0):
        F = T.ri_F(k)
        out['rows'][f'{k:g}'] = dict(x=F['x'], xi=T.xi_eff(k), Mt_star=mt_star(F['x'], T.xi_eff(k)), src='K1 (THM2)')
    out['ref_central'] = 172.6268460215937
    out['PASS'] = bool(abs(out['rows']['1']['Mt_star'] - out['ref_central']) < 2e-3)
else:
    fi = HERE / 'inflation' / f'inputs_{P}{("_" + tag) if tag else ""}.json'
    if P == 'Hb' and tag == 'stored':
        fi = SC.RIDW / 'inflation' / 'inputs_H_b_FINAL.json'     # the riders' final H_b inputs [R]
    elif not fi.exists():
        fi = HERE / 'inflation' / f'inputs_{P}.json'
    out['inputs_file'] = str(fi)
    inp = json.loads(fi.read_text(encoding='utf-8'))
    for k, e in inp.get('IHR', {}).items():
        xi = (1.0 / 6.0) * (1 - e['K2B']) + e['delta_thr']
        row = dict(x=e['x'], K2B=e['K2B'], delta_thr=e['delta_thr'], xi=xi, tag=e.get('tag'), src=e.get('src'))
        row['Mt_star'] = mt_star(e['x'], xi)
        if k == '1':
            row['Mt_star_als_0.1171'] = mt_star(e['x'], xi, als=0.1171, dyt=DYT * (0.1171 / 0.1180) ** 4)
            row['Mt_star_als_0.1189'] = mt_star(e['x'], xi, als=0.1189, dyt=DYT * (0.1189 / 0.1180) ** 4)
        out['rows'][k] = row
        print(f'{P} k {k}: x {e["x"]:.5f} xi {xi:+.5f} ({e.get("tag")}) -> M_t* {row["Mt_star"]:.4f}', flush=True)
out['sec'] = round(time.time() - t0, 1)
(SC.OUT / f'SP_{P}_thm{("_" + tag) if tag else ""}.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
print(json.dumps(out, indent=1)[:2000], flush=True)
