"""Referee GL-HS item 7: the tunnelling margin of the 73.5 GeV model-P vacuum with the referee's own SM RGEs.
Usage: python r_sm73.py -> printed output."""
import sys, math, pathlib
sys.dont_write_bytecode = True
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import r_common as R
for lmt in (0.01966, 0.0935):
    s = R.sm_run(lmt, mu1=R.MR, dense=True)
    tt = np.linspace(math.log(172.57), math.log(R.MR), 3000)
    lam = s.sol(tt)[4]
    marg = lam - np.array([R.lam_crit(math.exp(t)) for t in tt])
    k = int(np.argmin(marg)); j = int(np.argmin(lam))
    print(f'lambda(M_t) {lmt}: lambda(m_R) {s.y[4, -1]:+.5f}; min lambda {lam[j]:+.5f} at {math.exp(tt[j]):.3e} GeV; '
          f'min margin to the tunnelling bound {marg[k]:+.4f} at {math.exp(tt[k]):.3e} GeV (bound there {R.lam_crit(math.exp(tt[k])):+.4f})')
