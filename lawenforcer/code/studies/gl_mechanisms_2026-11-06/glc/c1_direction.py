"""Test GL-C, C1 direction checks (protocol s.2): W1's flat-first multistart at mu* (lambda_N = 1e4) for the R5 cases at
every grid point inside their M1 windows, and for all 15 cases at the grid point nearest the geometric centre of each
case's M1 window. Usage: python c1_direction.py > c1_direction_run<N>_output.txt ; writes c1_direction_output.json."""
import sys, math, json, glob, time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G

H = G.assert_frozen()
print('frozen protocol prefix sha256', H, flush=True)
t0 = time.time()
m = G.Model(npts=44)
w = m.w
res = []
for f in sorted(glob.glob(str(G.HERE / 'c1_scan_out' / 'worker*.json'))):
    res += json.load(open(f))['cases']
R5 = [(1e-5, 'H'), (0.3, 'H'), (0.5681, 'S'), (0.5681, 'H'), (0.5681, 'D')]
jobs = []
for c in res:
    case = (c['fmax'], c['pattern']); wd = c['window']
    if not (wd['L_lo_M1'] and wd['L_hi']):
        continue
    inw = [p['Lb'] for p in c['points'] if wd['L_lo_M1'] <= p['Lb'] <= wd['L_hi'] and p['10000.0']['crossing']]
    if case in R5:
        jobs += [(case, Lb, 'window grid point') for Lb in inw]
    if wd['L_c']:
        cen = min((p['Lb'] for p in c['points'] if p['10000.0']['crossing']), key=lambda L: abs(math.log(L / wd['L_c'])))
        if not (case in R5 and cen in inw):
            jobs.append((case, cen, 'nearest the window centre'))
print(f'{len(jobs)} direction checks', flush=True)
out = []
sus = {}
for case, Lb, why in jobs:
    if case not in sus:
        sus[case] = m.run_up(G.fam0_of(*case), 2.435e18)
    su = sus[case]
    sd = m.run_down_1L(su, 1e4 * w.cN, Lb, math.log(G.MR))
    r = m.gw_method1(sd, su)
    ff = m.flat_first(r['cs'])
    rec = dict(case=case, Lb=Lb, why=why, isD5=ff['isD5'], minV=ff['minV'], info=ff['info'], MWR=r['MWR'], sph=m.sph_hess_min(r['cs']))
    out.append(rec)
    print(f"  {case} Lb {Lb:.4e} ({why}): D5 flat first {ff['isD5']} (min V_4 on the sphere {ff['minV']:+.2e}; {ff['info']}); "
          f"spherical Hessian min {rec['sph']:+.4e}; {time.time() - t0:.0f} s", flush=True)
nfail = sum(1 for r in out if not (r['isD5'] or r['minV'] >= -1e-9))
print(f'direction checks: {len(out)}; D5 flat first (or min V_4 >= -1e-9) at {len(out) - nfail}; failures {nfail}')
json.dump(dict(protocol_sha256=H, checks=out, nfail=nfail), open(G.HERE / 'c1_direction_output.json', 'w'), indent=1, default=float)
print(f'done in {time.time() - t0:.0f} s')
