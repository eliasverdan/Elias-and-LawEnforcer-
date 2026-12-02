"""Check IH-R, the SM side at Check RI's points (PROTOCOL_IHR s.2.3-s.2.4) and controls IHR-C1, IHR-C2. Reads
out/ihr_xi.json; Check IH's ih_sm_lib is imported read-only.

 - IHR-C1: Check IH's central case through this pipeline (x = 1, Check IH's xi_eff two_x1 and Check LD's two-loop lambda)
   against Check IH's central H_max.
 - At each k: the profile at mu_m = m_R e^tau (lambda(mu_m) = F lam, xi(mu_m) = xi_eff(k)), IHR-C2, H_max, H_cl, B(H_K1),
   Lambda_I, Lambda_eff; the readings (way (i) M_t, alpha_s; mu^2 x1/4, x4; delta_thr = 0; M_h,req).

EXPECTED OUTCOME (written before the first run; PROTOCOL_IHR s.5): IHR-C1 and C2 pass; H_max / H_K1 about 0.5, 1.8 and
3.3 at k = 1/2, 1, 2 (k = 1/2 fails, k = 1 and 2 pass: IHR-MARGINAL); at k = 1 every way-(i) variation still passes;
M_h,req about 125.6 GeV at each k.

Usage: py -3.11 ihr_sm.py    Output: out/ihr_sm.json; stdout to ihr_sm_run<N>_output.txt. Results go to NOTE.md, not
into this file.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
t0 = time.time()
import ihr_common as HC   # noqa: E402
sys.path.insert(1, str(HC.IHW))
import ih_sm_lib as SL   # noqa: E402  (Check IH, read-only)
from scipy.optimize import brentq   # noqa: E402

fn = HC.OUT / 'ihr_sm.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def fmt(v, f='.4e'):
    return 'None' if v is None else format(v, f)


def hmax(prof, kmu2=1.0):
    sc = SL.H_scan(prof, kmu2, True, 180)
    h = sc['H_max'] if sc['H_max'] else (1e12 if 'H_max above grid' in sc['flags'] else 1e7)
    return h, sc


XI = HC.load(HC.OUT / 'ihr_xi.json')
out = dict(setup_sec=round(time.time() - t0, 1), ihr_xi_sha256=HC.file_sha(HC.OUT / 'ihr_xi.json'), k={})

# ---------------------------------------------------------------- IHR-C1
ihxi = HC.load(HC.IHW / 'out' / 'ih_xi.json'); ihsm = HC.load(HC.IHW / 'out' / 'ih_sm.json')
m = ihxi['xi_eff']['two_x1']
h1, _ = hmax(SL.Profile(1.0, m['xi_eff'], 'i', lam_x=m['lam']))
tgt = ihsm['cases']['central']['H_max']
out['C1'] = dict(H_max=h1, target=tgt, rel=abs(h1 / tgt - 1), PASS=bool(abs(h1 / tgt - 1) <= 1e-6))
log(f'IHR-C1: H_max {h1:.7e} against Check IH {tgt:.7e} (rel {out["C1"]["rel"]:.1e}): PASS {out["C1"]["PASS"]}')
HC.save(fn, out)

# ---------------------------------------------------------------- the three points
for k in HC.K_ALL:
    e = XI['k'][HC.key(k)]
    F = HC.ri_F(k)
    xi_eff = e['xi_eff']
    prof = SL.Profile(F['x'], xi_eff, 'i', lam_x=F['lam'])
    c2 = dict(Mh=prof.Mh, Mh_F=F['Mh'], dMh=prof.Mh - F['Mh'], K2B_used=1 - 6 * e['xi_tree'], K2B_F=F['K2B'])
    c2['PASS'] = bool(abs(c2['dMh']) <= 1e-6 and abs(c2['K2B_used'] - c2['K2B_F']) <= 1e-12)
    H, sc = hmax(prof)
    k1 = SL.B_of(HC.H_K1, prof)
    hm = SL.B_of(sc['H_max'], prof) if sc['H_max'] else None
    ent = dict(k=k, mu_m=prof.mu1, x_m=F['x'], lam=F['lam'], Mh=prof.Mh, xi_eff=xi_eff, xi_tree=e['xi_tree'],
               delta_thr=e['delta_thr'], C2=c2, H_max=sc['H_max'], H_cl=sc['H_cl'], flags=sc['flags'],
               monotonic=sc['monotonic'], ratio=(sc['H_max'] / HC.H_K1 if sc['H_max'] else None),
               passes=bool((sc['H_max'] is not None and sc['H_max'] >= HC.H_K1) or 'H_max above grid' in sc['flags']),
               at_H_K1=k1, at_H_max=hm, Lambda_I=prof.lambda_I(), Lambda_eff=SL.lambda_eff_turnover(prof),
               xi_1e10=float(prof.at(math.log(1e10))['xi']), scan=dict(H=sc['grid_H'], B=sc['grid_B']))
    log(f'k = {k}: mu_m {prof.mu1:.4e} GeV, M_h {prof.Mh:.4f} (F {F["Mh"]:.4f}), xi_eff {xi_eff:+.6f}; H_max '
        f'{fmt(sc["H_max"])} ({fmt(ent["ratio"], ".4f")} H_K1), H_cl {fmt(sc["H_cl"])}; B(H_K1) {fmt(k1["B"])} '
        f'({k1["kind"]}); passes {ent["passes"]}; IHR-C2 {c2["PASS"]} {sc["flags"]}')
    out['k'][HC.key(k)] = ent
    HC.save(fn, out)
    # readings (s.2.4)
    rd = {}
    for nm, kw in HC.WAY_I.items():
        p2 = SL.Profile(F['x'], xi_eff, 'i', lam_x=F['lam'], **kw)
        h2, s2 = hmax(p2)
        rd[nm] = dict(kw=kw, Mh=p2.Mh, H_max=h2, ratio=h2 / HC.H_K1, flags=s2['flags'])
    for nm, km in (('mu2_quarter', 0.25), ('mu2_x4', 4.0)):
        h2, s2 = hmax(prof, km)
        rd[nm] = dict(kmu2=km, H_max=h2, ratio=h2 / HC.H_K1, flags=s2['flags'])
    p0 = SL.Profile(F['x'], e['xi_tree'], 'i', lam_x=F['lam'])
    h2, s2 = hmax(p0)
    rd['no_thr'] = dict(xi=e['xi_tree'], H_max=h2, ratio=h2 / HC.H_K1, flags=s2['flags'])
    f = lambda lam: math.log(hmax(SL.Profile(F['x'], xi_eff, 'i', lam_x=lam))[0] / HC.H_K1)
    lo, hi = F['lam'] - HC.LAM_BRACKET, F['lam'] + HC.LAM_BRACKET
    flo, fhi = f(lo), f(hi)
    if flo * fhi < 0:
        lr = brentq(f, lo, hi, xtol=1e-7)
        rd['Mh_req'] = dict(lam_req=lr, Mh_req=SL.Profile(F['x'], xi_eff, 'i', lam_x=lr).Mh)
    else:
        rd['Mh_req'] = dict(lam_req=None, note=f'no sign change on [{lo:.5f}, {hi:.5f}]: f {flo:+.3f}, {fhi:+.3f}')
    ent['readings'] = rd
    log('  readings: ' + '; '.join(f'{nm} {v.get("ratio", float("nan")):.3f}' for nm, v in rd.items() if 'ratio' in v)
        + f'; M_h,req {rd["Mh_req"].get("Mh_req")}')
    HC.save(fn, out)

out['provenance'] = HC.provenance(__file__, HERE / 'ihr_common.py', HC.IHW / 'ih_sm_lib.py', HC.IHW / 'ih_common.py')
out['sec'] = round(time.time() - t0, 1)
HC.save(fn, out)
log('done')
