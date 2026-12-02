"""Test GL-W, W-A (decisive; protocol glw/GLW_PROTOCOL.txt s.3): the strong-coupling limit with Sigma inside the norm
on the Lambda_b grid, convergence in lambda_N, the windows at the limit (root-finding), and the GW data at the window
points (LO = L_lo^M1 x 1.001, L_c, HI = L_hi): B, the spherical Hessian, GL-S's sector analysis at mu*.
Usage: python glw_scan.py <worker> <nworkers> > glw_scan_w<worker>_run<N>_output.txt ; writes
glw_scan_out/worker<worker>.json after every combo (resume: combos already in that file are skipped)."""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import glw_lib as L

H = L.assert_frozen(L.FROZEN)
print('frozen protocol prefix sha256', H, flush=True)

ALL15 = [(fm, p) for fm in (1e-5, 0.3, 0.4, 0.5, 0.5681) for p in ('S', 'H', 'D')]
SUB7 = [(1e-5, 'H'), (0.3, 'H'), (0.4, 'D'), (0.5, 'D'), (0.5681, 'S'), (0.5681, 'H'), (0.5681, 'D')]
COMBOS = [(cs, 'F:0.5') for cs in ALL15] + [(cs, fl) for fl in ('F:0.7', 'F:0.8', "F':0.5") for cs in SUB7]
LBS = [2e14 * 100 ** (k / 24) for k in range(25)]
LNS = [30.0, 1e2, 1e3, 1e4]
LTOP = 3e16

WK, NW = int(sys.argv[1]), int(sys.argv[2])
mine = [c for i, c in enumerate(COMBOS) if i % NW == WK]
outdir = L.HERE / 'glw_scan_out'; outdir.mkdir(exist_ok=True)
fout = outdir / f'worker{WK}.json'
out = json.load(open(fout)) if fout.exists() else dict(protocol_sha256=H, worker=WK, nworkers=NW, combos=[])
done = {(tuple(r['case']), r['fit']) for r in out['combos']}
T0 = time.time()
W = L.GLW('sigma')
for (fm, pat), flab in mine:
    if ((fm, pat), flab) in done:
        continue
    t0 = time.time()
    fit = L.fit_by_label(flab)
    su, info = W.up(fm, pat, fit, LTOP)
    rec = dict(case=[fm, pat], fit=flab, fitvals=dict(y=fit['y'], s=fit['s'], tanb=fit['tanb']), uprun=info, points=[])
    for Lb in LBS:
        pt = dict(Lb=Lb, admissible=W.admissible(info, Lb))
        if pt['admissible']:
            for lN in LNS:
                p, _ = L.scan_point(W, su, Lb, lN, want_sph=(lN == 1e4))
                pt[str(lN)] = p
            M = {lN: pt[str(lN)] for lN in LNS}
            if M[1e4]['crossing'] and M[1e3]['crossing']:
                pt['conv_1e4_1e3'] = M[1e4]['MWR'] / M[1e3]['MWR'] - 1
            if M[1e3]['crossing'] and M[1e2]['crossing']:
                pt['conv_1e3_1e2'] = M[1e3]['MWR'] / M[1e2]['MWR'] - 1
            if M[1e2]['crossing'] and M[30.0]['crossing']:
                pt['conv_1e2_30'] = M[1e2]['MWR'] / M[30.0]['MWR'] - 1
        rec['points'].append(pt)
    w = L.windows_at_limit(W, su, info, LBS, rec['points'])
    if w.get('L_c'):
        for nm, Lb in (('LO', w['L_lo_M1'] * 1.001), ('Lc', w['L_c']), ('HI', w['L_hi'])):
            p, _ = L.scan_point(W, su, Lb, 1e4, want_sph=True, want_analysis=True)
            p['Lb'] = Lb
            w['pt_' + nm] = p
    rec['window'] = w
    rec['sec'] = round(time.time() - t0, 1)
    out['combos'].append(L.jclean(rec))
    json.dump(out, open(fout, 'w'), indent=1)
    conv = [abs(p['conv_1e4_1e3']) for p in rec['points'] if 'conv_1e4_1e3' in p]
    f_ = lambda x: 'None' if x is None else f'{x:.4e}'
    msg = (f"combo ({fm:g}, {pat}) {flab}: admissible to {math.exp(info['t_ok']):.3e}; crossings at limit "
           f"{sum(1 for p in rec['points'] if p.get('10000.0', {}).get('crossing'))}/{len(LBS)}; max |M(1e4)/M(1e3)-1| "
           f"{(max(conv) if conv else float('nan')):.2e}; M1 window [{f_(w.get('L_lo_M1'))}, {f_(w.get('L_hi'))}], "
           f"ext lower {f_(w.get('L_lo_ext'))}, crossing edge {f_(w.get('L_cross'))}, L_c {f_(w.get('L_c'))}")
    if w.get('L_c'):
        pc = w['pt_Lc']
        msg += (f"; at L_c: M_WR {pc['MWR']:.4e} ratio {pc['Lb'] / pc['MWR']:.2f} B {pc['B']:.5f} sph {pc['sph_min']:+.4f} "
                f"Delta_ii {pc['analysis']['Delta_ii']:+.2e} Delta_iv {pc['analysis']['Delta_iv']:+.2e}")
    print(msg + f' ({rec["sec"]:.0f} s)', flush=True)
print(f'worker {WK} done in {time.time() - T0:.0f} s', flush=True)
