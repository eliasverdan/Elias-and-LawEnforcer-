"""Referee: re-run grid points from scratch through the frozen pipeline (wr_run.point, imported read-only) and
write the result to working/referee/REF_<name>.json (never to out/). Optionally also an independent direct solve
(no continuation) from a perturbed H_b start, to test branch uniqueness.
Usage: py -3.11 -B ref_point.py NAME:pF:pS [NAME:pF:pS ...]"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import sys, json, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.dont_write_bytecode = True
import wr_lib as W      # noqa: E402
import wr_run as WR     # noqa: E402


def dump(f, obj):
    f.write_text(json.dumps(W.C4.clean(obj), indent=1, default=float), encoding='utf-8', newline='\n')


pre = W.prefix()
W.load_engine()
for arg in sys.argv[1:]:
    nm, pF, pS = arg.split(':'); pF = float(pF); pS = float(pS)
    f = HERE / f'REF_{nm}.json'
    if f.exists():
        continue
    t0 = time.time()
    out = WR.point(nm, pF, pS, ['referee'], pre)
    # independent check of the solve: direct hybr solve at the target from the H_b solution (no continuation)
    try:
        W.setting()
        s2 = W.solve4_at((1.0, pF, pS), W.X_HB)
        out['ref_direct_solve'] = s2
    except Exception as e:
        out['ref_direct_solve'] = dict(error=repr(e))
    W.setting()
    out['ref_sec'] = round(time.time() - t0, 1)
    dump(f, out)
    W.log(f'=== REF {nm}: {out.get("label")} M_h(dK1) {out.get("Mh_dK1")} [{out["ref_sec"]} s]')
