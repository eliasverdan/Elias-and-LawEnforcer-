"""Builder's prototype (console only, Sigma-free: MSJ_DRY=1, MSJ_NO_SIGMA=1, content LRT): the anchor fit at target T_I
reached by a continuation in the target from Test M's 0.050 eV (each fit seeded by the previous one), against the cold
start of M-Sigma's anchor rule (n0 = 1.50 from the starting guess) that dry run 8 uses.  No record is written."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import os
import sys
import time

os.environ['MSJ_DRY'] = '1'
os.environ['MSJ_NO_SIGMA'] = '1'
for k in ('MSJ_GRID', 'MSJ_FORCE_PATH', 'MSJ_THETA0_SIGMA', 'MSJ_FORCE_1B'):
    os.environ.pop(k, None)
HERE = str(_REPO / "code/scripts")
os.chdir(HERE)
sys.path.insert(0, HERE)
import msj_common as MJ  # noqa: E402

S = MJ.S
mem = MJ.member()
quiet = (lambda *a, **k: None)
g0, note = S.start_guess(mem, quiet)
print('member', mem['content'], '; guess', note, flush=True)
cells = [(c, fl, kH) for (c, fl, kH) in MJ.MAP_CELLS if c in sys.argv[1:]] or [('Z1', 'zero', 0.128), ('F1', 'f', 0.128)]
targets = [0.050, 0.040, 0.032, 0.026, 0.021, MJ.T_I]
for key, fl, kH in cells:
    st, n0 = g0, 1.50
    t_cell = time.time()
    for tg in targets:
        t0 = time.time()
        with MJ.mj_ctx(MJ.S_MIN, fl, kH, 'full', 'phi', tg):
            r, sn = S.fit_point(mem, MJ.MPLR, st, g0, n0, quiet)
        cons = r.get('consistency') or {}
        print('%s target %.6f eV: status %s, n* %s, M_t %s, consistent %s (failing %s), f(k_tr) %s, method %s, %.0f s'
              % (key, tg, S.status_of(r), ('%.6f' % r['n']) if r.get('n') is not None else None,
                 ('%.4f' % r['Mt']) if r.get('Mt') is not None else None, r.get('consistent'),
                 S.failing_of(cons) if cons else None, cons.get('f_ktr'), (r.get('fit') or {}).get('method'),
                 time.time() - t0), flush=True)
        if sn is None:
            break
        st, n0 = sn, r['n']
    print('%s: %.0f s in all' % (key, time.time() - t_cell), flush=True)
