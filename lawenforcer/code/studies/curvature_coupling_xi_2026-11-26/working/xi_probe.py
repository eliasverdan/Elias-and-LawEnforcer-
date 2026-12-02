"""Scoping XI, probe: content of the H_b engine (Test BS 'bsx'), block masks, DOUB membership, n_D5 / n_L blocks,
vector and fermion counts, the coupling trajectory available (inf_rc), and the gauge generators' Casimirs per block.
Read-only imports; writes only out/xi_probe.json."""
import os, sys, json, math, pathlib, time
sys.dont_write_bytecode = True
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
INFW = NOTES / 'benchmark_sextet_riders_2026-11-26' / 'working' / 'inflation'
os.environ['INF_POINT'] = 'H_b'
sys.path.insert(0, str(INFW))
t0 = time.time()
import inf_rc as RC   # noqa: E402 (rider INF, read-only)
import numpy as np    # noqa: E402
C = RC.C; S = RC.S; R = RC.R
out = dict(setup=RC.SETUP_SEC, n=C.n, fields=[list(f) for f in C.fields], K=S.K)
print('fields', C.fields, 'n', C.n, 'K', S.K, flush=True)
masks = {nm: np.asarray(C.mask(nm), bool) for nm, _ in C.fields}
out['block_sizes'] = {nm: int(m.sum()) for nm, m in masks.items()}
DOUB = list(R.hs.H.DOUB)
out['DOUB'] = DOUB
out['DOUB_blocks'] = {nm: int(m[DOUB].sum()) for nm, m in masks.items()}
nD5 = np.asarray(S.nD5, float); nD5 /= np.linalg.norm(nD5)
nL = np.asarray(S.sp['D5_L'], float); nL /= np.linalg.norm(nL)
out['nD5_blocks'] = {nm: float((nD5[m] ** 2).sum()) for nm, m in masks.items()}
out['nL_blocks'] = {nm: float((nL[m] ** 2).sum()) for nm, m in masks.items()}
out['factor'] = [int(f) for f in C.factor]
out['t_shape'] = list(np.shape(C.t))
# Casimir per block: sum_g (T_g T_g) restricted, per factor (4, L, R)
T = np.asarray(C.t)
cas = {}
for nm, m in masks.items():
    row = {}
    for f, lab in ((0, '4'), (1, 'L'), (2, 'R')):
        sel = [i for i, ff in enumerate(C.factor) if ff == f]
        Q = sum(T[g] @ T[g].T for g in sel)   # real generators: (T T^T) is positive
        sub = Q[np.ix_(m, m)]
        row[lab] = dict(mean=float(np.trace(sub) / m.sum()), spread=float(np.ptp(np.diag(sub))),
                        offblock=float(np.abs(Q[np.ix_(m, ~m)]).max()))
    cas[nm] = row
out['casimir_TTt'] = cas
# trajectory
g, fam = RC.hs.unpack(RC.RUN['su'].sol(math.log(RC.MR)))
out['g_at_mR'] = {k: float(v) for k, v in g.items()}
out['fam_keys'] = [list(map(str, cpf.keys())) for cpf in fam]
out['fam_at_mR'] = [{str(k): float(np.abs(v)) if np.isscalar(v) else str(np.shape(v)) for k, v in cpf.items()} for cpf in fam]
out['ys_names'] = list(map(str, S.names))
out['TAU'] = [RC.TAU_MIN, RC.TAU_MAX]
out['LB'] = RC.LB; out['MR'] = RC.MR
out['gw'] = {k: (float(v) if isinstance(v, (int, float, np.floating)) else None) for k, v in RC.RUN['gw'].items()}
out['run_keys'] = list(RC.RUN.keys())
out['sec'] = time.time() - t0
(HERE / 'out').mkdir(exist_ok=True)
(HERE / 'out' / 'xi_probe.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8')
print(json.dumps({k: out[k] for k in ('block_sizes', 'DOUB_blocks', 'nD5_blocks', 'nL_blocks', 'casimir_TTt', 'g_at_mR',
                                       'fam_at_mR', 'ys_names', 'TAU', 'gw', 'sec')}, indent=1, default=str))
