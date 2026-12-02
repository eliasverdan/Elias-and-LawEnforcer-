"""GL-Z decisive runs (protocol working/GLZ_PROTOCOL.txt s.3 M-1, M-2, M-4, M-5, M-6, M-7 readings).
Usage: python glz_run.py <SET> <worker> <nworkers>  -> glz_run_<SET>_w<worker>.jsonl (one JSON line per job; resumes:
jobs already in the file are skipped).
Sets:
  REF  the reference (lambda_N 1e4, F_UV 100): Z-A {D, S} x {F(0.5), F(0.7), F(0.8), F'(0.5)}; Z-F (pole ratio).
  LAD  the ladders of P3 for Z-A D F(0.5), Z-A S F(0.5), Z-F: F_UV in {sqrt(4pi), 2sqrt(4pi), 4pi, 20, 40, 400} at
       lambda_N 1e4; lambda_N in {1e5, 1e6, 1e7} at F_UV 100; (lambda_N, F_UV) = (1e4, 1000).
  RD   readings: Z-F literal equal start at F_UV in {4pi, 100, 1000} (lambda_N 1e4); Z-F pole ratio with s > 0.
Each job: the 41-point grid in [1e14, 2.4e18] GeV; windows in W1's convention, the extended convention and at 2 mu*;
window points (LO, L_c, HI) with the spherical-Hessian minimum, the probe minimum, K/B/Lam_h, the top reach (Z-F);
GL-M's comparison words against R at P_A."""
import sys, math, json, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glz_lib as Z
H = Z.assert_frozen()

SET, WK, NW = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
SQ = math.sqrt(4 * math.pi)
POLE = (1.0, 1 / math.sqrt(8), 1 / math.sqrt(2))
FITS = ('F:0.5', 'F:0.7', 'F:0.8', "F':0.5")


def job(name, variant, pattern, fit, lN, FUV, ratios=(1.0, 1.0, 1.0)):
    return dict(key=f'{SET}|{name}|{variant}|{pattern}|{fit}|lN={lN:g}|F={FUV:.6g}|r={ratios}', name=name,
                variant=variant, pattern=pattern, fit=fit, lN=lN, F_UV=FUV, ratios=list(ratios))


def jobs_for(SET):
    J = []
    if SET == 'REF':
        for pat in ('D', 'S'):
            for fl in FITS:
                J.append(job('ref', 'ZA', pat, fl, 1e4, 100.0))
        J.append(job('ref', 'ZF', 'S', None, 1e4, 100.0, POLE))
    elif SET == 'LAD':
        prim = [('ZA', 'D', 'F:0.5', (1.0, 1.0, 1.0)), ('ZA', 'S', 'F:0.5', (1.0, 1.0, 1.0)), ('ZF', 'S', None, POLE)]
        # order (7 Nov, after the freeze, before LAD started; the job set is unchanged): the points that decide Z-6
        # (F_UV 40 and 400, lambda_N 1e5-1e7, the order-of-limits pair) first, then the small-F_UV readings
        for v, p, fl, r in prim:
            for FUV in (40.0, 400.0):
                J.append(job('L1', v, p, fl, 1e4, FUV, r))
            for lN in (1e5, 1e6, 1e7):
                J.append(job('L2', v, p, fl, lN, 100.0, r))
            J.append(job('L3', v, p, fl, 1e4, 1000.0, r))
        for v, p, fl, r in prim:
            for FUV in (SQ, 2 * SQ, 4 * math.pi, 20.0):
                J.append(job('L1', v, p, fl, 1e4, FUV, r))
    elif SET == 'L20':       # protocol D3b: the F_UV = 20 ladder readings restored (they bear on GL-M's word)
        prim = [('ZA', 'D', 'F:0.5', (1.0, 1.0, 1.0)), ('ZA', 'S', 'F:0.5', (1.0, 1.0, 1.0)), ('ZF', 'S', None, POLE)]
        for v, p, fl, r in prim:
            J.append(job('L1', v, p, fl, 1e4, 20.0, r))
    elif SET == 'RD':
        for FUV in (4 * math.pi, 100.0, 1000.0):
            J.append(job('ZF-equal', 'ZF', 'S', None, 1e4, FUV, (1.0, 1.0, 1.0)))
        J.append(job('ZF-s-sign', 'ZF', 'S', None, 1e4, 100.0, (POLE[0], POLE[1], -POLE[2])))
    else:
        raise SystemExit('unknown set')
    return J


def compact(rec):
    """the grid record, without the heavy parts."""
    o = dict(Lb=rec['Lb'], traj_ok=rec['traj_ok'], sec=rec['sec'],
             shoot={k: rec['shoot'].get(k) for k in ('ok', 'nfev', 'resid', 'u') if k in rec['shoot']})
    if rec['traj_ok']:
        d = rec['diag']
        o.update(consistent=rec['consistent'], f_mR=d['f_mR'], y3_mR=d['y3_mR'], s3_mR=d['s3_mR'],
                 Lambda_f=d['Lambda_f'], max_y3_below_Lf=d['max_y3_below_Lf'], max_s3_below_Lf=d['max_s3_below_Lf'],
                 Y_top=d['Y_top'], g_top=d['g_top'])
        p = rec['gw']
        keep = ('w1', 'cross', 'mustar', 'A', 'B', 'Bparts', 'v', 'MWR', 'MWR_2mu', 'MWR_ext', 'v_ext', 'A_mR', 'B_mR',
                'Bparts_mR', 'lam_end', 'lam_min', 'monotone', 'down_ok', 'runaway', 'solver_status', 'mu_stop',
                'mu_runaway', 'runaway_by', 'stop_elements', 'stop_maxabs', 'first_neg_probe',
                'probe_min_at_mustar')
        o['gw'] = {k: p[k] for k in keep if k in p}
        o['probes_end'] = p.get('probes_end')
    return o


def status(rec):
    if not rec['traj_ok']:
        return 'NO-TRAJ'
    p = rec['gw']
    if p['w1']:
        return 'W1'
    if p.get('MWR_ext') is not None:
        return 'EXT'
    if p['runaway']:
        return 'RUNAWAY'
    if not p['down_ok']:
        return 'STEP-FAILURE'
    return 'NO-VALUE'


def window_point(E, gauge, jb, Lb, dbl):
    """a window point: trajectory, GW point with the couplings at mu*, the spherical-Hessian minimum, K/B/Lam_h,
    the top reach (from the m_R values)."""
    fit = Z.fit_by_label(jb['fit']) if jb['fit'] else None
    traj, info = Z.solve_traj(E, gauge, Lb, jb['variant'], jb['pattern'], jb['F_UV'], fit, ratios=tuple(jb['ratios']))
    if traj is None:
        return dict(Lb=Lb, traj_ok=False)
    comp = [(i, 0) for i in Z.PATTERN_FAMS[jb['pattern']]] if jb['variant'] == 'ZA' else [(2, 0), (2, 1), (2, 2)]
    d = Z.traj_diagnostics(traj, comp)
    p = Z.gw_point(E, traj, Lb, jb['lN'], want=True)
    o = dict(Lb=Lb, traj_ok=True, f_mR=d['f_mR'], y3_mR=d['y3_mR'], s3_mR=d['s3_mR'], Lambda_f=d['Lambda_f'],
             max_y3_below_Lf=d['max_y3_below_Lf'], max_s3_below_Lf=d['max_s3_below_Lf'],
             consistent=bool(d['max_y3_below_Lf'] < Z.SQ4PI and d['max_s3_below_Lf'] < Z.SQ4PI),
             w1=p['w1'], mustar=p.get('mustar'), B=p.get('B'), Bparts=p.get('Bparts'), MWR=p.get('MWR'),
             MWR_2mu=p.get('MWR_2mu'), MWR_ext=p.get('MWR_ext'), probe_min_at_mustar=p.get('probe_min_at_mustar'),
             runaway=p['runaway'])
    if p['w1']:
        cs = p['_cs']; g = p['_g']
        o['Lb_over_MWR'] = Lb / p['MWR']
        o['f_mustar'] = [p['_fam'][i]['f'] for i in range(3)]
        o['g_mustar'] = g
        o['r_f_over_gR_mustar'] = p['_fam'][2]['f'] / g['R']
        o['sph_hess_min'] = E.S.sph_hess_min(cs)
        try:
            o['doublet'] = dbl.evaluate(cs, p['B'])
        except Exception as e:                                  # noqa: BLE001
            o['doublet'] = dict(error=str(e))
    o['top'] = Z.top_reach(d['y3_mR'], d['s3_mR'])
    return o


E = Z.Engine(); gauge = Z.Gauge1L(E.bv, Mb=Z.MB_PA, db=Z.DB_CLASSN); dbl = Z.Doublet(E)
J = jobs_for(SET)
fout = HERE / f'glz_run_{SET}_w{WK}.jsonl'
done = set()
if fout.exists():
    for l in open(fout, encoding='utf-8'):
        try:
            done.add(json.loads(l)['key'])
        except (json.JSONDecodeError, KeyError):
            pass
print(f'set {SET}: {len(J)} jobs; worker {WK}/{NW}; protocol {H[:12]}...; {len(done)} already done', flush=True)
out = open(fout, 'a', encoding='utf-8')
T0 = time.time()
CLAIMS = HERE / 'glz_claims'                                   # 7 Nov 11:55Z: job claims (bookkeeping only), so that
CLAIMS.mkdir(exist_ok=True)                                     # two processes can share a set without duplicates
import hashlib as _hl, os as _os
for jn, jb in enumerate(J):
    if jn % NW != WK or jb['key'] in done:
        continue
    _claim = CLAIMS / (_hl.sha1(jb['key'].encode()).hexdigest() + '.claim')
    try:
        _fd = _os.open(str(_claim), _os.O_CREAT | _os.O_EXCL | _os.O_WRONLY)
        _os.write(_fd, f"{jb['key']} | {SET} {WK}/{NW} | {time.strftime('%H:%M:%S')}\n".encode()); _os.close(_fd)
    except FileExistsError:
        print(f"skip (claimed by another process): {jb['key']}", flush=True)
        continue
    t0 = time.time()
    fit = Z.fit_by_label(jb['fit']) if jb['fit'] else None
    ev = Z.Evaluator(E, gauge, jb['variant'], jb['pattern'], fit, jb['F_UV'], jb['lN'], ratios=tuple(jb['ratios']))
    RF = 'all' if SET == 'REF' else 'needed_b'               # protocol D1/D1b: LAD, RD refine run ends only where needed
    W1w, grid = Z.find_windows(ev, conv='W1', refine=RF)
    Wex, _ = Z.find_windows(ev, conv='ext', grid_recs=grid, refine=RF)
    W2m, _ = Z.find_windows(ev, conv='2mu', grid_recs=grid, refine=RF)
    rec = dict(jb, protocol_sha256=H, refine=RF, fit_values=(None if fit is None else dict(y=fit['y'], s=fit['s'])),
               grid=[compact(r) for r in grid], status=[status(r) for r in grid],
               windows=dict(W1=W1w['windows'], ext=Wex['windows'], mu2=W2m['windows']),
               runs=dict(W1=W1w['runs'], ext=Wex['runs'], mu2=W2m['runs']))
    words = {}
    for conv in ('W1', 'ext', 'mu2'):
        ws = rec['windows'][conv]
        words[conv] = [Z.G.compare(w['L_lo'], w['L_hi'], Z.FB_PA) for w in ws] or ['NO-WINDOW']
    rec['words'] = words
    pts = []
    for w in rec['windows']['W1']:
        lo, hi = w['L_lo'], w['L_hi']
        cand = [('L_c', math.sqrt(lo * hi))] if hi / lo < 1.004 else [('LO', 1.001 * lo), ('L_c', math.sqrt(lo * hi)),
                                                                       ('HI', 0.999 * hi)]
        for nm, Lb in cand:
            wp = window_point(E, gauge, jb, Lb, dbl)
            wp['where'] = nm; wp['window'] = [lo, hi]
            pts.append(wp)
    rec['window_points'] = pts
    rec['n_evals'] = len(ev.cache); rec['sec'] = round(time.time() - t0, 1)
    out.write(json.dumps(Z.jclean(rec)) + '\n'); out.flush()
    st = rec['status']
    summ = {s: st.count(s) for s in sorted(set(st))}
    fm = [r['f_mR'][2] for r in rec['grid'] if r.get('f_mR')]
    frange = f'{min(fm):.4g}-{max(fm):.4g}' if fm else 'none'
    print(f"{jb['key']}: status {summ}; W1 windows {[(round(w['L_lo'] / 1e15, 4), round(w['L_hi'] / 1e15, 4)) for w in rec['windows']['W1']]}e15 "
          f"{words['W1']}; ext {[(round(w['L_lo'] / 1e15, 4), round(w['L_hi'] / 1e15, 4)) for w in rec['windows']['ext']]}e15 "
          f"{words['ext']}; f_3(m_R) {frange}; {rec['n_evals']} evals; {rec['sec']} s", flush=True)
print(f'worker {WK} done in {time.time() - T0:.0f} s', flush=True)
