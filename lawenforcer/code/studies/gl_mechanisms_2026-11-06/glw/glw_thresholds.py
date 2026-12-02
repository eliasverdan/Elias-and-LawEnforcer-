"""Test GL-W, W-D (decisive; protocol s.6): self-consistent thresholds with Sigma (GL-C's C3).
Reads glw_windows.json. For every combo with a window: GL-C's evaluate at L_lo^ext, L_lo^M1, L_c, L_hi (m_R(own), rho,
own band u, rematch rho'). For R3 x all fits: Lambda_b^sc (rho' = 1) with the K-checks (B' > 0, spherical Hessian,
W-B's multistart) at the rematched point; the rematched crossing edge (W1's convention after the rematch) with rho' and
u there. Variants at R3 x F(0.5), L_c: all colour-singlet doublets heavy; SM inputs alpha_s, M_W.
Usage: python glw_thresholds.py <worker> <nworkers> > glw_thresholds_w<worker>_run<N>_output.txt ; writes
glw_thr_out/worker<worker>.json after every combo (resume: combos already there are skipped)."""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
import glw_lib as L

H = L.assert_frozen(L.FROZEN)
print('frozen protocol prefix sha256', H, flush=True)
WK, NW = int(sys.argv[1]), int(sys.argv[2])
WIN = json.load(open(L.HERE / 'glw_windows.json'))
assert WIN['protocol_sha256'] == H
R3 = [[0.5681, 'D'], [0.5681, 'S'], [1e-5, 'H']]
rows = [r for r in WIN['rows'] if r['window'].get('L_c')]
order = [r for r in rows if r['case'] in R3] + [r for r in rows if r['case'] not in R3]
mine = [r for i, r in enumerate(order) if i % NW == WK]
outdir = L.HERE / 'glw_thr_out'; outdir.mkdir(exist_ok=True)
fout = outdir / f'worker{WK}.json'
out = json.load(open(fout)) if fout.exists() else dict(protocol_sha256=H, worker=WK, nworkers=NW, combos=[])
done = set()
for ff in outdir.glob('worker*.json'):                    # resume across every worker file (D3)
    try:
        done |= {(tuple(c['case']), c['fit']) for c in json.load(open(ff))['combos']}
    except (json.JSONDecodeError, KeyError):
        pass
W = L.GLW('sigma'); TS = L.Thresholds(W)
T0 = time.time()


def short(rec):
    return (f"Lb {rec['Lb']:.4e}: M_WR {rec['MWR']:.4e} (crossing {rec['crossing']}); m_R(own) {rec['mR_own']:.4e} "
            f"(= {rec['mR_own_ratio']:.4f} m_R); rho {rec['rho']:.4f}; rho' {rec.get('rho_re') or float('nan'):.4f} "
            f"(crossing' {rec.get('crossing_re')}); u {rec.get('u', float('nan')):.4f}; light {rec['light']}; "
            f"min m^2/M_WR^2 {rec['min_m2_over_MWR2']:+.3f}; 2nd iter {rec.get('iter_change', float('nan')):+.1e}")


def clean_rec(rec):
    rec = dict(rec); rec.pop('_gw2', None)
    return L.jclean(rec)


for r in mine:
    case, flab, w = r['case'], r['fit'], r['window']
    if (tuple(case), flab) in done:
        continue
    t0 = time.time()
    isR3 = case in R3
    fit = L.fit_by_label(flab)
    su, info = W.up(case[0], case[1], fit, 3e16)
    crec = dict(case=case, fit=flab, window={k: w.get(k) for k in ('L_lo_ext', 'L_lo_M1', 'L_c', 'L_hi', 'L_cross', 'L_06')},
                points=[], sc=None, edge=None, variants=None)
    print(f'combo ({case[0]:g}, {case[1]}) {flab}: window {crec["window"]}', flush=True)
    for nm in ('L_lo_ext', 'L_lo_M1', 'L_c', 'L_hi'):
        Lb = w.get(nm)
        if not Lb or not W.admissible(info, Lb):
            continue
        try:
            rec, _ = TS.evaluate(case[0], case[1], flab, Lb, su)
        except Exception as e:                                   # noqa: BLE001
            print(f'  {nm}: evaluation failed: {e!r}', flush=True)
            crec['points'].append(dict(name=nm, Lb=Lb, error=repr(e))); continue
        rec['name'] = nm
        crec['points'].append(clean_rec(rec))
        print(f'  {nm} ' + short(rec), flush=True)
    if isR3:
        # ---- Lambda_b^sc
        def lnrho(x):
            rec, _ = TS.evaluate(case[0], case[1], flab, math.exp(x), su, need_u=False)
            if not rec.get('rho_re'):
                raise ValueError('no rematched M_WR')
            return math.log(rec['rho_re'])
        xs = None
        for lo, hi in ((w['L_lo_ext'] / 1.3, w['L_hi'] * 1.3), (w['L_lo_ext'], w['L_hi'] * 1.3), (w['L_lo_M1'], w['L_hi'] * 1.3)):
            try:
                xs = brentq(lnrho, math.log(lo), math.log(hi), xtol=1e-4); break
            except Exception as e:                               # noqa: BLE001
                print(f'  sc bracket [{lo:.3e}, {hi:.3e}] failed: {e!r}', flush=True)
        if xs is not None:
            Lsc = math.exp(xs)
            rec, gwp = TS.evaluate(case[0], case[1], flab, Lsc, su)
            gw2 = rec.pop('_gw2')
            smin, smin_nd = W.sph_mins(gw2['c'])
            ff = L.flat_first(W, gw2['c'])
            rec.update(sph_min=smin, sph_min_nondoublet=smin_nd, flat=ff,
                       in_ext_window=bool(w['L_lo_ext'] * (1 - 1e-9) <= Lsc <= w['L_hi'] * (1 + 1e-9)),
                       in_M1_window=bool(w['L_lo_M1'] * (1 - 1e-9) <= Lsc <= w['L_hi'] * (1 + 1e-9)),
                       K_ok=bool(rec['B_re'] > 0 and smin >= -1e-9 and ff['flat_first']))
            crec['sc'] = clean_rec(rec)
            print(f"  Lambda_b^sc = {Lsc:.5e}: rho' {rec['rho_re']:.5f}; in extended window {rec['in_ext_window']}, in M1 "
                  f"window {rec['in_M1_window']}; crossing' {rec['crossing_re']}; B' {rec['B_re']:.4e}; sph min {smin:+.4e}; "
                  f"D5 flat first {ff['flat_first']} (minV {ff['minV']:+.2e}); m_R(own) {rec['mR_own']:.4e} "
                  f"({rec['mR_own_ratio']:.4f} m_R); u {rec['u']:.4f}", flush=True)
        else:
            crec['sc'] = dict(Lb=None)
        # ---- the rematched crossing edge (W1's convention after the rematch)
        def cross_re(x):
            rec, _ = TS.evaluate(case[0], case[1], flab, math.exp(x), su, need_u=False)
            return bool(rec['crossing_re'])
        a_, b_ = math.log(w['L_hi']), math.log(w['L_lo_ext'])
        try:
            ca, cb = cross_re(a_), cross_re(b_)
        except Exception as e:                                   # noqa: BLE001
            ca, cb = None, None
            print(f'  edge: endpoint failed {e!r}', flush=True)
        if ca and cb is False:
            for _ in range(40):
                mid = 0.5 * (a_ + b_)
                if cross_re(mid):
                    a_ = mid
                else:
                    b_ = mid
                if abs(a_ - b_) < 1e-4:
                    break
            Le = math.exp(a_)
            rec, _ = TS.evaluate(case[0], case[1], flab, Le, su)
            met = bool(rec['crossing_re'] and rec.get('rho_re') and (abs(math.log(rec['rho_re'])) <= rec['u'] or rec['rho_re'] < 1))
            crec['edge'] = dict(clean_rec(rec), L_edge=Le, below_M1=bool(Le < w['L_lo_M1']), W1_convention_meets_band=met)
            print(f"  rematched crossing edge {Le:.5e} (C1 M1 edge {w['L_lo_M1']:.5e}): rho' {rec['rho_re']:.4f}, u {rec['u']:.4f}, "
                  f"|ln rho'| {abs(math.log(rec['rho_re'])):.4f}; W1's convention meets the own band: {met}", flush=True)
        else:
            crec['edge'] = dict(L_edge=None, crossing_at_L_hi=ca, crossing_at_L_lo_ext=cb)
            print(f'  rematched crossing edge not bracketed: crossing at L_hi {ca}, at L_lo_ext {cb}', flush=True)
        # ---- variants at L_c for F(0.5)
        if flab == 'F:0.5':
            gwp = W.point(su, w['L_c'], 1e4)
            which, lam, E = TS.light_E_at(gwp)
            base = TS.own(gwp, su, E)['MWR']
            var = dict(base=base, all_doublets_heavy=TS.own(gwp, su, None)['MWR'] / base)
            for lab, inp in (('alphas+', dict(alphas=L.GT.E.INPUTS['alphas'] + 0.0009)),
                             ('alphas-', dict(alphas=L.GT.E.INPUTS['alphas'] - 0.0009)),
                             ('MW+', dict(MW=L.GT.E.INPUTS['MW'] + 0.0133)), ('MW-', dict(MW=L.GT.E.INPUTS['MW'] - 0.0133))):
                var[lab] = TS.own(gwp, su, E, smsol=L.GT.sm_solution(inp))['MWR'] / base
            crec['variants'] = var
            print('  variants at L_c (m_R(own) ratios): ' + ', '.join(f'{k} {v:.5f}' for k, v in var.items() if k != 'base'),
                  flush=True)
    crec['sec'] = round(time.time() - t0, 1)
    out['combos'].append(crec)
    json.dump(L.jclean(out), open(fout, 'w'), indent=1)
    print(f'  combo done in {crec["sec"]:.0f} s', flush=True)
print(f'worker {WK} done in {time.time() - T0:.0f} s', flush=True)
