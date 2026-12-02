"""GL-EB E-4 (decisive run; protocol ../working/GLEB_PROTOCOL.txt s.3.4): neighbourhood and tuning around the headline
H* (out/E2_P*.jsonl, selection rule s.3.3), with GL-HE's s.3.5 measure; then the widening to GL-HS's other primary points.
Usage: python gleb_e4.py <worker> <nworkers> <phase>
  phase MAIN   : PQ steps (each SUB component +-0.01 x max|b|) and Lambda_b (x 1.01, x 0.99, the window's two
                 other points), amplitude re-solved, full record -> out/E4_w<k>.jsonl
  phase FINE   : +-0.001 x max|b| for the SUB components with a +-0.01 record that is not feasible (reads E4_w*.jsonl)
                 -> out/E4F_w<k>.jsonl
  phase COARSE : +-0.1 x max|b| (GL-HE's base step) for every SUB component -> out/E4C_w<k>.jsonl
  phase WIDE : the other primary points at H*'s target tan b on H*'s branch (roots from GL-HS's maps, refined
               exactly), declared chain, controlled solve -> out/E4W_w<k>.jsonl
Printed output gleb_e4_<phase>_w<k>_run<N>_output.txt."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gleb_lib as EB
HASH = EB.assert_frozen()
EB.AMP_XTOL = EB.AMP_XTOL_D2     # D2 (protocol): amplitude brentq xtol 1e-7 in E-3 and E-4
log = EB.log
G = EB.G
K_, M_, PHASE = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
OUT = HERE / 'out'
Hrec = EB.headline(OUT)
k = {'P1': 0, 'P2': 1}[Hrec['point']]
name, lab, st, Lb, sig = EB.corner_points()[k]
log(f'GL-EB E-4 {PHASE} w{K_}/{M_}; protocol {HASH[:16]}; H*: {Hrec["point"]} {Hrec["kind"]} tan b target '
    f'{Hrec["tb_target"]} -> {EB.summary(Hrec["rec"])}')
CT = EB.Controlled()
n = EB.NN
bhat = np.zeros(EB.KTOT - n)
for j, v in zip(CT.SUB, Hrec['bhat']):
    bhat[j - n] = v
aH = Hrec['rec']['a']; yH, sH = Hrec['rec']['y'], Hrec['rec']['s']
bH = aH * bhat; bmax = float(np.abs(bH).max())


def emit(fname, line):
    with open(OUT / fname, 'a', encoding='utf-8') as fh:
        fh.write(json.dumps(EB.clean(line)) + '\n')


if PHASE in ('MAIN', 'FINE', 'COARSE'):
    jobs = []
    if PHASE == 'MAIN':
        for j in CT.SUB:
            for d in (EB.PQ_MAIN, -EB.PQ_MAIN):
                jobs.append(('pq', j, d, Lb))
        w = EB.window((0.4, 'D') if k == 0 else (1e-05, 'H'))
        others = {'LO': w['L_lo_M1'] * 1.001, 'Lc': w['L_c'], 'HI': w['L_hi']}
        jobs += [('lb', 'x1.01', 1.01, Lb * (1 + EB.LB_STEP)), ('lb', 'x0.99', 0.99, Lb * (1 - EB.LB_STEP))]
        jobs += [('lb', lb_, None, v) for lb_, v in others.items() if lb_ != lab]
        fname = f'E4_w{K_}.jsonl'
    elif PHASE == 'FINE':
        prev = []
        for f in sorted(OUT.glob('E4_w*.jsonl')):
            prev += [json.loads(l) for l in open(f)]
        for j in CT.SUB:
            sides = [p for p in prev if p['kind'] == 'pq' and p['par'] == j and abs(abs(p['step']) - EB.PQ_MAIN) < 1e-12]
            if len(sides) < 2 or not all(p['rec'].get('all') for p in sides):
                jobs += [('pq', j, EB.PQ_FINE, Lb), ('pq', j, -EB.PQ_FINE, Lb)]
        lbs = [p for p in prev if p['kind'] == 'lb' and p['par'] in ('x1.01', 'x0.99')]
        if len(lbs) < 2 or not all(p['rec'].get('all') for p in lbs):
            jobs += [('lb', 'x1.001', 1.001, Lb * (1 + EB.LB_FINE)), ('lb', 'x0.999', 0.999, Lb * (1 - EB.LB_FINE))]
        fname = f'E4F_w{K_}.jsonl'
    else:
        for j in CT.SUB:
            jobs += [('pq', j, EB.PQ_COARSE, Lb), ('pq', j, -EB.PQ_COARSE, Lb)]
        fname = f'E4C_w{K_}.jsonl'
    log(f'  {len(jobs)} jobs')
    for ji, (kind, par, step, Lbx) in enumerate(jobs):
        if ji % M_ != K_:
            continue
        t0 = time.time()
        if kind == 'pq':
            b = bH.copy(); b[par - n] += step * bmax
        else:
            b = bH.copy()
        rec = EB.solve_direction(CT, st, Lbx, EB.LN, b, sig, yH, sH, a_center=1.0, logf=log)
        line = dict(kind=kind, par=par, step=step, Lb=Lbx, b_max_H=bmax, a_H=aH, rec=rec, sec=time.time() - t0)
        emit(fname, line)
        log(f'  {kind} {par} {step}: {EB.summary(rec)} ({time.time() - t0:.0f} s)')

elif PHASE == 'WIDECTRL':
    # D4: the controlled solve only at the declared widening roots (phase WIDEDEC, out/E4WD_w*.jsonl) with declared
    # S1, S3, ORDER, band, |E| <= E_MAX and declared M_h in WIDE_MH, nearest 125.2 GeV first, at most WIDE_NMAX.
    pts = {(p[0], p[1]): p for p in EB.primary_points()}
    cands = []
    for f in sorted(OUT.glob('E4WD_w*.jsonl')):
        for l in open(f):
            d = json.loads(l)
            for q in d['roots']:
                dec = q.get('declared') or {}
                m = (dec.get('match') or {}).get('Mh')
                if dec.get('C13') and dec.get('Enorm', 1) <= EB.E_MAX and m is not None and EB.WIDE_MH[0] <= m <= EB.WIDE_MH[1]:
                    cands.append((abs(m - EB.MH_TARGET), d['name'], d['label'], q['y'], q['s'], m))
    cands = sorted(cands)[:EB.WIDE_NMAX]
    log(f'  {len(cands)} widening roots selected: {[(c[1], c[2], round(c[5], 2)) for c in cands]}')
    for ji, (dm, nm, lb_, y0, s0, m) in enumerate(cands):
        if ji % M_ != K_:
            continue
        t0 = time.time()
        _, _, stw, Lbw = pts[(nm, lb_)]
        dirn = EB.target_direction(CT, stw, Lbw, EB.LN, sig, y0, s0)
        rec = EB.solve_direction(CT, stw, Lbw, EB.LN, dirn['bhat'], sig, y0, s0, logf=log)
        line = dict(kind='wide', name=nm, label=lb_, Lb=Lbw, tb=Hrec['tb_target'], sig=sig,
                    roots=[dict(y=y0, s=s0, declared_Mh=m, bhat=dirn['bhat'][[j - n for j in CT.SUB]].tolist(),
                                lstsq_res=dirn['lstsq_res'], J_sv=dirn['J_sv'], rec=rec)], sec=time.time() - t0)
        emit(f'E4W_w{K_}.jsonl', line)
        log(f'  {nm} {lb_}: declared M_h {m:.2f} -> controlled {EB.summary(rec)} ({time.time() - t0:.0f} s)')

elif PHASE in ('WIDE', 'WIDEDEC'):
    DEC = EB.Declared()
    tb = Hrec['tb_target']
    pts = [p for p in EB.primary_points() if not (p[0] == name and p[1] == lab)]
    for ji, (nm, lb_, stw, Lbw) in enumerate(pts):
        if ji % M_ != K_:
            continue
        t0 = time.time()
        mp = np.load(EB.GLMF / 'glhs' / 'maps' / f'{nm}_B1.npz', allow_pickle=True)
        combos = mp['combos']
        kk = int(np.argmin([abs(float(c[0]) - Lbw) for c in combos]))
        assert abs(float(combos[kk][0]) / Lbw - 1) < 1e-6, (nm, lb_, combos, Lbw)
        ip = G.InterpLocal(mp, kk)
        br = G.roots_G(ip, sig, tb, Lbw, stw.yt, stw.yb, stw.ytau, near=2e-3)
        line = dict(kind='wide', name=nm, label=lb_, Lb=Lbw, tb=tb, sig=sig, brackets=br, roots=[])
        log(f'  {nm} {lb_}: {len(br)} brackets at tan b {tb}')
        for (ua, ub, flag) in br:
            root = DEC.root(stw, Lbw, sig, tb, ua, ub, flag=flag)
            if root is None:
                line['roots'].append(dict(fail='norefine', bracket=(ua, ub, flag))); continue
            dec = DEC.chain(stw, Lbw, sig, root[0], root[1], ignore_S2=True)
            ent = dict(y=root[0], s=root[1], declared=dec)
            if PHASE == 'WIDE' and dec.get('S1') and dec.get('S3') and dec.get('Enorm', 1) <= EB.E_MAX:
                dirn = EB.target_direction(CT, stw, Lbw, EB.LN, sig, root[0], root[1])
                rec = EB.solve_direction(CT, stw, Lbw, EB.LN, dirn['bhat'], sig, root[0], root[1], logf=log)
                ent.update(bhat=dirn['bhat'][[j - n for j in CT.SUB]].tolist(), lstsq_res=dirn['lstsq_res'],
                           J_sv=dirn['J_sv'], rec=rec)
                log(f'    root y {root[0]:.5f} s {root[1]:.5f}: declared {EB.summary(dec)} -> controlled {EB.summary(rec)}')
            else:
                log(f'    root y {root[0]:.5f} s {root[1]:.5f}: declared {EB.summary(dec)} (no controlled solve: S1 '
                    f'{dec.get("S1")} S3 {dec.get("S3")} |E| {dec.get("Enorm")})')
            line['roots'].append(ent)
        line['sec'] = time.time() - t0
        emit(f'E4W_w{K_}.jsonl' if PHASE == 'WIDE' else f'E4WD_w{K_}.jsonl', line)
        log(f'  {nm} {lb_} done ({time.time() - t0:.0f} s)')
log('done')
