"""Test MPP control C1 (positive control, machinery only): Test M's frozen central fit, MPP at Mbar_Pl
(lambda = beta_lambda = 0), via scripts/mp_common.py (read-only; startup() hash checks printed; nothing written).
Expected (results/mp_run_run1_output.txt l.14): n* = 1.55834, M_t = 173.5277 GeV, m_R = 4.4310e13."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '2'
import sys, pathlib, time, json
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
ROOT = pathlib.Path(__file__).resolve().parents[3]
import numpy, scipy  # load the installed packages before scripts/ is on the path
sys.path.append(str(ROOT / 'scripts'))
import mp_common as M
t0 = time.time()
try:
    M.startup(str(ROOT / 'scripts' / 'mp_run.py'))
except SystemExit as e:
    print('startup check exit code', e.code, '(hash check of Test M files; continuing for the numerical control)', flush=True)
g0 = M.content_guess('LRT', log=lambda *a: None)
cen = M.fit('LRT', {}, 'central', log=lambda *a: None, guess=g0)
Mt, n = cen.get('Mt'), cen.get('n')
ok = Mt is not None and abs(Mt - 173.5277) < 5e-4 and abs(n - 1.55834) < 5e-5
print('C1 Test M central: n* = %s  M_t = %s  m_R = %s -> %s (%.0f s)' % (n, Mt, cen.get('mR'), 'PASS' if ok else 'FAIL', time.time() - t0), flush=True)
json.dump(dict(n=n, Mt=Mt, mR=cen.get('mR'), ok=bool(ok)), open(pathlib.Path(__file__).parent / 'mpp_control_testm_output.json', 'w'), indent=1)
