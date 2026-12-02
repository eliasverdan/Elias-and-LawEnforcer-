"""Test GL-W, W-B / W-C / W-E / W-F at the window points (decisive for W-B and W-E; protocol s.4, 5, 7, 8).
Reads glw_windows.json (glw_merge.py). Window points of a combo: LO = L_lo^M1 x 1.001, Lc = L_c, HI = L_hi; all at
lambda_N = 1e4 with W1's method 1.
  W-C (every point): GL-S's analyze at mu*, m_R, min(2 mu*, Lambda_b), min(v, Lambda_b).
  W-B (R3 combos: LO, Lc, HI; other combos: Lc): GL-S's multistart at mu*.
  W-E (every combo: Lc; R3 combos: LO and HI too): the computed lowest colour-singlet doublet (primary) and the fit's h
      (reading); two-field GW test at mu*, GL-O's matching at m_R and the SM side; the full-field tree check at the R3
      centres (reading).
  W-F (every point): GL-I's criterion with V^(1/4) = Lambda_b, xi = 1/6; r; restoration-temperature estimates.
Usage: python glw_points.py <worker> <nworkers> [fast|slow|all] > glw_points_<mode>_w<worker>_run<N>_output.txt ;
appends to glw_points_out/<mode>_worker<worker>.jsonl (resume: points already written are skipped).
Modes (D2, performance): 'fast' = W-C, W-E (without the tree check) and W-F at every point; 'slow' = W-B's multistarts
and W-E's full-field tree check at their points; 'all' = both in one record. glw_analyze.py merges the records."""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import glw_lib as L

H = L.assert_frozen(L.FROZEN)
print('frozen protocol prefix sha256', H, flush=True)
WK, NW = int(sys.argv[1]), int(sys.argv[2])
MODE = sys.argv[3] if len(sys.argv) > 3 else 'all'
assert MODE in ('fast', 'slow', 'all')
DO_FAST = MODE in ('fast', 'all'); DO_SLOW = MODE in ('slow', 'all')
WIN = json.load(open(L.HERE / 'glw_windows.json'))
assert WIN['protocol_sha256'] == H
R3 = [[0.5681, 'D'], [0.5681, 'S'], [1e-5, 'H']]
rows = [r for r in WIN['rows'] if r['window'].get('L_c')]
# balance: R3 combos (expensive) dealt first, then the others
order = [r for r in rows if r['case'] in R3] + [r for r in rows if r['case'] not in R3]
mine = [r for i, r in enumerate(order) if i % NW == WK]
outdir = L.HERE / 'glw_points_out'; outdir.mkdir(exist_ok=True)
fout = outdir / f'{MODE}_worker{WK}.jsonl'
done = set()
for ff in outdir.glob(f'{MODE}_worker*.jsonl'):          # resume across every file of this mode (D3)
    for l in open(ff, encoding='utf-8'):
        try:
            q = json.loads(l)
        except json.JSONDecodeError:
            continue
        done.add((tuple(q['case']), q['fit'], q['label']))
f = open(fout, 'a', encoding='utf-8')
W = L.GLW('sigma')
MPL = L.MPL
T0 = time.time()


def traces(c, g, fam):
    """GL-I's traces per unit field along D5 at the coefficients c (gli_estimates.spectrum_traces, all structures)."""
    Vpp = np.tensordot(c, W.H_D5, axes=1)
    trS = float(np.trace(Vpp))
    trV = float(np.trace(W.C.mass2(W.nD5, {0: g['4'], 1: g['L'], 2: g['R']})))
    trF = 0.0
    for cp in fam:
        MF = sum(cp[s] * W.S.M.ys[s](W.nD5) for s in W.S.names)
        trF += float(np.sum(np.linalg.svd(MF, compute_uv=False) ** 2))
    return trS, trV, trF


ANA_KEYS = ('lam_up', 'lam_dn', 'Delta_ii', 'lam_col', 'lam_col_sector', 'lam_light', 'Delta_iv', 'Delta_iv_up',
            'sigma_frac_up', 'sigma_frac_dn', 'coloured_min', 'hol_max', 'off_sector_max', 'PS_Delta_coupling',
            'sph_min', 'sph_min_nondoublet', 'up_second', 'dn_second')
for r in mine:
    case, flab, w = r['case'], r['fit'], r['window']
    isR3 = case in R3
    labels = [('LO', w['L_lo_M1'] * 1.001), ('Lc', w['L_c']), ('HI', w['L_hi'])]
    if MODE == 'slow':
        labels = [(lb, Lb) for lb, Lb in labels if (isR3 or lb == 'Lc')]
    todo = [(lb, Lb) for lb, Lb in labels if (tuple(case), flab, lb) not in done]
    if not todo:
        continue
    fit = L.fit_by_label(flab)
    su, info = W.up(case[0], case[1], fit, 3e16)
    for lb, Lb in todo:
        t0 = time.time()
        rec = dict(case=case, fit=flab, label=lb, Lb=Lb, lambdaN=1e4, admissible=W.admissible(info, Lb))
        gwp = W.point(su, Lb, 1e4)
        rec['GW'] = dict(crossing=gwp['crossing'], mustar=gwp.get('mustar'), B=gwp['B'], v=gwp['v'], MWR=gwp['MWR'],
                         A=gwp.get('A'), Bparts=gwp.get('Bparts'), ratio=(Lb / gwp['MWR']) if gwp['MWR'] else None)
        if not gwp['crossing']:
            rec['note'] = 'no crossing above m_R at this window point'
            f.write(json.dumps(L.jclean(rec)) + '\n'); f.flush()
            print(f"{case} {flab} {lb}: no crossing", flush=True)
            continue
        sd = gwp['sd']; mus = gwp['mustar']
        B, v = gwp['B'], gwp['v']
        msg = (f"({case[0]:g}, {case[1]}) {flab} {lb} Lb {Lb:.4e}: M_WR {gwp['MWR']:.4e} ({gwp['MWR'] / L.MR:.3f} m_R) ratio "
               f"{Lb / gwp['MWR']:.2f} B {B:.5f}")
        if DO_FAST:
            # ---- W-C
            scales = {'mustar': mus, 'mR': L.MR, '2mustar': min(2 * mus, Lb), 'v': min(gwp['v'], Lb)}
            rec['WC'] = {}
            for nm, mu in scales.items():
                c = gwp['c'] if nm == 'mustar' else (sd.sol(math.log(mu)) if mu < Lb else sd.y[:, 0])
                a = W.analysis(c)
                rec['WC'][nm] = dict(mu=mu, **{k: a[k] for k in ANA_KEYS if k in a})
            # ---- W-E (primary and the fit's h; the tree check is in the slow pass)
            if isR3 or lb == 'Lc':
                rec['WE'] = L.doublet_eval(W, gwp, su, light='lowest', mlist=[('mR', L.MR)], want_tree=(MODE == 'all' and isR3 and lb == 'Lc'))
                rec['WE_fit'] = L.doublet_eval(W, gwp, su, light='fit', fit=fit, mlist=[('mR', L.MR)])
            # ---- W-F
            inf = L.inflation(Lb, B, v)
            trS, trV, trF = traces(gwp['c'], gwp['g'], gwp['fam'])
            cT = (trS + 3 * trV + trF) / 24.0
            gh = (248 - 9) + 27 + 7 / 8 * 6
            Tc = dict(highT=v * math.sqrt(math.exp(-0.5) * B / cT), free_energy=v * (45 * B / (math.pi ** 2 * gh)) ** 0.25,
                      ref_014v=0.14 * v)
            TRH = {k: (t / 0.449) ** 2 / math.sqrt(inf['H'] * MPL) for k, t in Tc.items()}
            svf = float(np.linalg.svd(W.S.M.ys['f'](W.nD5), compute_uv=False).max())     # Takagi value along D5 (GL-C c3)
            rec['WF'] = dict(inf, cT=cT, traces=[trS, trV, trF], Tc=Tc, TRH_max=TRH,
                             MN=[float(cp['f']) * svf * v for cp in gwp['fam']], Tg=gwp['MWR'] / 13)
            a = rec['WC']['mustar']
            msg += (f" | Delta_ii {a['Delta_ii']:+.2e} Delta_iv {a['Delta_iv']:+.2e} ({a['lam_col_sector']}) sph {a['sph_min']:+.4f}")
            if 'WE' in rec:
                e = rec['WE']; tf = e['two_field']
                msg += (f" | light {e['light']} lam {e['lam_light_hessian']:.4f} K {e['K']:.4f} Lam_h {e['Lam_h']:+.4f} "
                        f"local {e['lam_local']:+.4f} global min a {tf['a_min']:.3f} b {tf['b_min']:.3f} D5 global {tf['D5_global']}")
            msg += f" | H/v {inf['H_over_v']:.2e} global_ok {inf['global_ok']} r {inf['r']:.2e}"
        if DO_SLOW:
            # ---- W-B
            if isR3 or lb == 'Lc':
                rec['WB'] = L.flat_first(W, gwp['c'])
                msg += f" | flat first {rec['WB']['flat_first']} (minV {rec['WB']['minV']:+.1e})"
            # ---- W-E reading (e): the full-field tree check at the R3 centres
            if MODE == 'slow' and isR3 and lb == 'Lc':
                which, (lam, nh, u, E) = W.light_doublet(gwp['c'])
                ds = W.doublet_setup(nh)
                ms = W.match(ds, gwp['c'], W.heavy_M2(ds, gwp['c'], B))
                tc = L.tree_doublet_check(W, gwp['c'], E, ms['K'])
                tc['GW_depth_D5'] = -B / 2; tc['deeper_than_D5'] = bool(tc['F_min'] < -B / 2); tc['light'] = which
                rec['WE_tree'] = tc
                msg += f" | tree check F_min {tc['F_min']:+.5f} vs -B/2 {-B / 2:+.5f} (doublet fraction {tc['doublet_fraction']:.3f})"
        rec['sec'] = round(time.time() - t0, 1)
        f.write(json.dumps(L.jclean(rec)) + '\n'); f.flush()
        print(msg + f" ({rec['sec']:.0f} s)", flush=True)
print(f'worker {WK} done in {time.time() - T0:.0f} s', flush=True)
