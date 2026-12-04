"""PX2 pre-freeze timing probe 1: X engine set-up time (import, Sub(1), retune_joint F) and the cost of one valley point
and one heavy-state spectrum in conv H. Disclosed in PX2_FREEZE_WITNESS.txt. Writes nothing outside probe/."""
import sys, time, pathlib, math
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
PIXD = HERE.parents[1] / 'post_inflation_pix_2026-12-03'
sys.path.insert(0, str(PIXD))
t0 = time.time()
import pix_run2 as P
P.engine_setup()
VC = P.VC; np = P.np
print('import', round(time.time() - t0, 1), flush=True)
Sb = VC.Sub(1.0, log=print)
print('Sub', round(time.time() - t0, 1), flush=True)
Sb.retune_joint('F')
print('retune', round(time.time() - t0, 1), Sb.y_fv[0], Sb.mt2, flush=True)
y0 = Sb.y_fv.copy()
t = time.time()
for _ in range(5):
    Sb.V_and_grad(y0, 'F')
print('V_and_grad F per call', (time.time() - t) / 5, flush=True)
t = time.time()
for _ in range(5):
    Sb._spectra(y0, 'H', True)
print('spectra H per call', (time.time() - t) / 5, flush=True)
print('N', VC.N, 'DIM', VC.DIM, 'fields', VC.C.fields, 'Qs', Sb.Qs.shape, 'Qv', Sb.Qv.shape, [q.shape for q in Sb.Qf])
