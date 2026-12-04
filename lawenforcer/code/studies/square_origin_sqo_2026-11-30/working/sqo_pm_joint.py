"""Scoping SQO, computation 3: Test PM's pipeline at points Test PM's grid does not contain: the two bidoublet portals
moved TOGETHER (sAF = sFS = s, sAS = 1).  Reason: if A and S sit in one multiplet (the 126) and F in another (the 10),
the portal between them is one number; Test PM moved sAF and sFS one at a time and found M_h shifts of opposite sign.
Exploratory, not part of Test PM (no freeze; unrefereed).  Test PM's pm_run.point is imported read-only and called
directly; it returns a dict and writes nothing.  Results: working/joint_<name>.json in THIS folder.
py -3.11 -B working/sqo_pm_joint.py NAME [NAME ...]"""
import sys, os, json, time, pathlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
sys.path.insert(0, str(NOTES / 'start_map_pm_2026-11-30' / 'working'))
_argv = sys.argv[:]; sys.argv = sys.argv[:1]
import pm_run as PM                                  # noqa: E402 (read-only; its __main__ block does not run)
sys.argv = _argv
W = PM.W

POINTS = {
    'J0950': (1.0, 0.3, 0.9, 0.95, 1.0, 0.95),
    'J1050': (1.0, 0.3, 0.9, 1.05, 1.0, 1.05),
    'J0900': (1.0, 0.3, 0.9, 0.90, 1.0, 0.90),
    'J1100': (1.0, 0.3, 0.9, 1.10, 1.0, 1.10),
    'J0800': (1.0, 0.3, 0.9, 0.80, 1.0, 0.80),
    # the same at the tie pS = lambda_N (the point a single 126 norm would give)
    'T0950': (1.0, 0.3, 1.0, 0.95, 1.0, 0.95),
    'T0900': (1.0, 0.3, 1.0, 0.90, 1.0, 0.90),
}

if __name__ == '__main__':
    names = sys.argv[1:] or ['J0950', 'J1050']
    W.load_engine()
    W.log('engine loaded')
    for nm in names:
        f = HERE / f'joint_{nm}.json'
        if f.exists():
            continue
        t0 = time.time()
        try:
            out = PM.point(nm, POINTS[nm], ['SQO joint portal, exploratory'], None)
        except Exception as e:                        # noqa: BLE001
            import traceback
            out = dict(name=nm, spec=list(POINTS[nm]), label='ERROR', error=repr(e), traceback=traceback.format_exc())
        f.write_text(json.dumps(W.C4.clean(out), indent=1, default=float), encoding='utf-8')
        W.log(f"=== {nm} spec {POINTS[nm]}: {out.get('label')} M_h(dK1) {out.get('Mh_dK1')} k {out.get('k')} "
              f"dM_h {out.get('dMh_vs_Hb')} t84 {(out.get('boundary') or {}).get('t84')} "
              f"standing {(out.get('standing') or {}).get('margin')} [{time.time() - t0:.0f} s]")
    W.log('done')
