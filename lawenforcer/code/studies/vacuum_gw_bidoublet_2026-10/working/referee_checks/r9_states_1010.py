"""Referee helper r9: rebuild the kappa = 1.010 states at the stored t1 and t_D5 (not saved by the run, N4) with the
record engine's flow (bd_common.Flow80 / rk4m_step, the frozen T2 step pattern: nodes every -0.5, then one partial RK4
step from the last node to the stored crossing time, as the secant's final iterate does). Checks: R80(XD5) at t_D5 and
the plane k at t1 against the stored values. Writes the npz files to the scratchpad (referee folder bd_referee/).
Usage: python r9_states_1010.py > r9_states_1010_output.txt
"""
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '6')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import bd_common as BC  # noqa: E402
import numpy as np  # noqa: E402

KAP = 1.010
T0 = time.time()
OUTD = BC.SCR.parent/'bd_referee'
OUTD.mkdir(exist_ok=True)


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
st = R['T2'][f'{KAP:.6f}']
t1, tD = st['a']['t1'], st['b']['t_D5']
E = BC.setup()
eng = E['eng']
fl = BC.Flow80(E, KAP)
del E
targets = sorted([('t1', t1), ('tD5', tD)], key=lambda z: -z[1])
for name, tt in targets:
    while fl.t + BC.H_STEP >= tt:
        fl.step(BC.H_STEP)
        log(f'node t = {fl.t:+.2f}; R_D5 {BC.R80(BC.XD5, BC.Lsparse(fl.lam)):+.6e}')
    hc = tt - fl.t
    lam, Y, g, m, _ = BC.rk4m_step(eng, fl.lam, fl.Y, fl.g, fl.m, hc)
    RD = BC.R80(BC.XD5, BC.Lsparse(lam))
    pl = BC.plane80(lam)
    ref = st['a']['plane'] if name == 't1' else st['b']['plane']
    log(f'{name}: partial step {hc:+.10f} from node {fl.t:+.2f} to t = {tt:.10f}; R80(XD5) {RD:+.3e}; plane k {pl["k"]:.12f} '
        f'(stored {ref["k"]:.12f}), Q {pl["Q"]:.12e} (stored {ref["Q"]:.12e}); u {np.round(m, 8).tolist()}')
    np.savez(OUTD/f'ref_lam_{name}_{KAP:.6f}.npz', lam=lam, Y=Y, g=g, m=m, t=np.array(tt))
    del lam
log('done')
