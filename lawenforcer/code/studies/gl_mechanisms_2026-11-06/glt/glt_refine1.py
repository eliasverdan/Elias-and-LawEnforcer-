"""Test GL-T decisive scan, REFINE pass with deviation D3 (a copy of glt_run.py; only the REFINE pick differs:
one interval per case unless no window solution exists on the grid). Protocol ../working/GLT_PROTOCOL.txt.
Usage: python glt_run.py <worker> <nworkers> SCAN|REFINE [case-index ...]
  SCAN: for every assigned case: the Lambda_b grid (protocol s.2.3), reference records at GL-W's fits and window points,
  GL-HS's (y, s) map at every grid point (batched down-runs), and GL-HS's search with the P1 chain at every grid point
  (glt_lib.search_P1, glt_lib.P1Chain).
  REFINE (protocol s.2.9): reads out/SCAN_w*.jsonl; in at most three grid intervals per case in which a branch crosses
  or touches the Higgs window, the sub-grid Lambda_k exp(-0.05 j), j = 1, 2, 3, with the same map, search and chain.
Outputs: maps/<key>[_refine].npz, out/<PASS>_w<k>.jsonl; stdout as glt_run_<PASS>_w<k>_run<N>_output.txt."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import glt_lib as T
FROZEN = T.assert_frozen()
G, L, W, gr = T.G, T.L, T.W, T.gr
K_, M_, PASS = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
ONLY = [int(x) for x in sys.argv[4:]]
(HERE / 'maps').mkdir(exist_ok=True); (HERE / 'out').mkdir(exist_ok=True)
LN = 1e4
B1 = (1.0, 1.0)
WJ = json.load(open(T.GLMF / 'glw' / 'glw_windows.json'))
FITS = ('F:0.5', 'F:0.7', 'F:0.8', "F':0.5")
CASES = [(1e-05, 'H'), (0.4, 'D'), (0.5681, 'D'), (0.5681, 'S')]
ASSIGN = {0: [0, 2], 1: [1, 3]}           # fixed assignment for two workers: (1e-5, H) + (0.5681, D); (0.4, D) + (0.5681, S)
DELTA = 0.2; NGRID = 11                   # protocol s.2.3


def rows(case):
    return [r for r in WJ['rows'] if r['case'] == list(case) and r['fit'] in FITS]


def grid(case):
    per = {r['fit']: r['window']['L_cross'] for r in rows(case)}
    Lc = max(per.values())
    top = 1.02 * Lc
    return [top * math.exp(-DELTA * k) for k in range(NGRID)], Lc, per


if PASS not in ('SCAN', 'REFINE'):
    raise SystemExit('pass must be SCAN or REFINE')
mine = ONLY if ONLY else (ASSIGN[K_] if M_ == 2 else list(range(len(CASES))))
fout = open(HERE / 'out' / f'{PASS}_w{K_}.jsonl', 'a', encoding='utf-8')


def emit(rec):
    fout.write(json.dumps(G.clean(rec)) + '\n'); fout.flush()


def log(m):
    print(m, flush=True)


hs = G.HS(); S = hs.S; H = hs.H
ev = G.Evaluator(hs)
CH = T.P1Chain(hs, ev, lN=LN, cfg=B1)
log(f'GL-T scan worker {K_}/{M_}; frozen {FROZEN[:16]}; cases {[CASES[i] for i in mine]}')
emit(dict(kind='start', worker=K_, frozen=FROZEN, cases=[CASES[i] for i in mine], time=time.time(),
          code_sha256=dict(glt_lib=T.sha256_file(HERE / 'glt_lib.py'), glt_run=T.sha256_file(HERE / 'glt_run.py'))))

T0 = time.time()
if PASS == 'REFINE':
    recs = T.load_records(sorted((HERE / 'out').glob('SCAN_w*.jsonl')))
    for ic in mine:
        case = CASES[ic]
        key = f'{case[0]}{case[1]}_mR'
        st = G.Setting(case[0], case[1], label='m_R')
        ints = T.crossing_intervals(recs, key)
        anywin = any(r.get('window') for r in recs if r.get('kind') == 'solution')
        nmax = 3 if not anywin else 1          # deviation D3: one interval per case unless no window solution exists
        pick = sorted(ints.items(), key=lambda kv: (-kv[1], -kv[0][0]))[:nmax]
        Lsub = []
        for (lU, lL), n in pick:
            Lsub += [math.exp(lU - 0.05 * j) for j in (1, 2, 3)]
        emit(dict(kind='refine_plan', key=key, intervals=[[math.exp(a), math.exp(b), n] for (a, b), n in ints.items()],
                  picked=[[math.exp(a), math.exp(b), n] for (a, b), n in pick], Lsub=Lsub))
        log(f'{key}: {len(ints)} crossing intervals; refining {len(pick)}: sub-grid {[f"{x:.4e}" for x in Lsub]}')
        if not Lsub:
            continue
        t1 = time.time()
        mp = T.build_map_P1(hs, st, Lsub, cfg=B1, lN=LN, log=lambda m: log(f'{key} {m}'))
        np.savez(HERE / 'maps' / f'{key}_refine.npz', **{k: v for k, v in mp.items() if k != 'info'})
        emit(dict(kind='map', key=key, refine=True, sec=round(time.time() - t1, 1), info=mp['info']))
        for k, Lb in enumerate(Lsub):
            t2 = time.time()
            sols = T.search_P1(CH, st, key, Lb, mp, k, emit, log=log, cfg=B1)
            nsc = sum(1 for r in sols if r.get('self_consistent')); nad = sum(1 for r in sols if r.get('admissible'))
            nw = sum(1 for r in sols if r.get('window'))
            log(f'{key} [refine] Lb {Lb:.4e} ({Lb / T.MR:.2f} m_R): {len(sols)} refined, {nsc} self-consistent, '
                f'{nad} admissible, {nw} in the window ({time.time() - t2:.0f} s)')
    emit(dict(kind='end', worker=K_, sec=round(time.time() - T0, 1)))
    log(f'done {time.time() - T0:.0f} s')
    raise SystemExit(0)
for ic in mine:
    case = CASES[ic]
    key = f'{case[0]}{case[1]}_mR'
    st = G.Setting(case[0], case[1], label='m_R')
    Lbs, Lc, per = grid(case)
    emit(dict(kind='grid', key=key, case=list(case), Lbs=Lbs, Lb_over_mR=[x / T.MR for x in Lbs], L_cross_max=Lc,
              L_cross_per_fit=per))
    log(f'{key}: grid {Lbs[0]:.4e} .. {Lbs[-1]:.4e} GeV ({len(Lbs)} points); L_cross max {Lc:.4e}')
    # reference records (exact): lam_D5(m_R) and a0 at GL-W's fits on the grid, and at GL-W's window points (a reading)
    for r_ in rows(case):
        F = W.fit_by_label(r_['fit'])
        w = r_['window']
        pts = [('grid', Lb) for Lb in Lbs] + [('GLW_' + nm, w[nm]) for nm in ('L_lo_M1', 'L_c', 'L_hi') if w.get(nm)]
        for tag, Lb in pts:
            r = ev.at(st, Lb, B1, F['y'], abs(F['s']), want_gw=False, lN=LN)
            if r['adm']:
                emit(dict(kind='reference', key=key, fit=r_['fit'], tag=tag, Lb=Lb, lam_D5=float(r['c_m'] @ S.vD5),
                          a0=T.a0_singlet(r['c_m'], CH.tau), Mu=r['Mu'], Md=r['Md']))
            else:
                emit(dict(kind='reference', key=key, fit=r_['fit'], tag=tag, Lb=Lb, adm=False))
    t1 = time.time()
    mp = T.build_map_P1(hs, st, Lbs, cfg=B1, lN=LN, log=lambda m: log(f'{key} {m}'))
    np.savez(HERE / 'maps' / f'{key}.npz', **{k: v for k, v in mp.items() if k != 'info'})
    emit(dict(kind='map', key=key, sec=round(time.time() - t1, 1), info=mp['info'], max_imag=float(np.nanmax(mp['imag'])),
              adm_fraction=[float(mp['adm'][:, :, k].mean()) for k in range(len(Lbs))],
              a0_range=[[float(np.nanmin(mp['a0'][:, :, k])), float(np.nanmax(mp['a0'][:, :, k]))] if mp['adm'][:, :, k].any()
                        else None for k in range(len(Lbs))],
              lamD5_range=[[float(np.nanmin(mp['lamD5'][:, :, k])), float(np.nanmax(mp['lamD5'][:, :, k]))]
                           if mp['adm'][:, :, k].any() else None for k in range(len(Lbs))]))
    log(f'{key}: map done in {time.time() - t1:.0f} s')
    for k, Lb in enumerate(Lbs):
        t2 = time.time()
        sols = T.search_P1(CH, st, key, Lb, mp, k, emit, log=log, cfg=B1)
        nsc = sum(1 for r in sols if r.get('self_consistent')); nad = sum(1 for r in sols if r.get('admissible'))
        nw = sum(1 for r in sols if r.get('window'))
        log(f'{key} Lb {Lb:.4e} ({Lb / T.MR:.2f} m_R): {len(sols)} refined, {nsc} self-consistent, {nad} admissible, '
            f'{nw} in the window ({time.time() - t2:.0f} s)')
emit(dict(kind='end', worker=K_, sec=round(time.time() - T0, 1)))
log(f'done {time.time() - T0:.0f} s')
