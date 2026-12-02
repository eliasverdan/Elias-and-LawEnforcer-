"""GL-EB smoke test 2 (pre-freeze machinery only; not decisive): Controlled.full_record's code path, which
gleb_smoke.py did not reach (no amplitude root at NE). At GL-HS's non-evaluation point NE (Lambda_b 3e15 GeV, case
(0.2, H)), (y, s) = (0.6, 0.01), branch +, lambda_N 1e4, a charged boundary b_84 = 1e-2: one full record without the
ORDER multistart (flat_first on the 191 model is exercised by control C6). Prints only the stage, its timing and the
record's keys; the record is kept unread in prefreeze_smoke2.json.
Usage: python gleb_smoke2.py"""
import sys, json, time, pathlib, traceback
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gleb_lib as EB
G = EB.G
t0 = time.time()
st = G.Setting(0.2, 'H', label='NE'); Lb = 3e15
CT = EB.Controlled()
b = np.zeros(EB.KTOT - EB.NN); b[84 - EB.NN] = 1e-2
ta = time.time()
try:
    rec = CT.full_record(st, Lb, CT.c0(EB.LN, b), +1, 0.6, 0.01, do_order=False, do_iv=True)
    ok = True
except Exception:
    rec = traceback.format_exc(); ok = False
EB.log(f'stage full_record (no ORDER): {"ran" if ok else "FAILED"} ({time.time() - ta:.0f} s)')
if ok:
    EB.log('  record keys:', sorted(rec.keys()), ' match keys:', sorted((rec.get('match') or {}).keys()))
else:
    print(rec, flush=True)
json.dump(EB.clean(dict(ok=ok, rec=rec if ok else None)), open(HERE / 'prefreeze_smoke2.json', 'w'), indent=1)
EB.log(f'smoke2 total {time.time() - t0:.0f} s')
