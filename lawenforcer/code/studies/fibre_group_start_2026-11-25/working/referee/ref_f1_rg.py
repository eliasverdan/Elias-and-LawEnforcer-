"""Referee check A2: V4 along the saved F1 argmax cone direction after a short one-loop run (engine basis RLPSX),
compared with -beta*tau and with the report's global minimum -8.00e-4 at tau = 0.05."""
import sys, math, pathlib
sys.dont_write_bytecode = True
import numpy as np
FIB = pathlib.Path(__file__).resolve().parents[1] / 'fibre'
sys.path.insert(0, str(FIB))
import fg_rg as R
fo = R.FG('RLPSX'); C = fo.C
SIGNS = {'R': 1, 'L': 1, 'X': 1, 'S': -1}
F05 = R.gr.fit_F(0.5)
fam0 = [{'f': 0.5681, 'y': F05['y'] if i == 2 else 0.0, 's': F05['s'] if i == 2 else 0.0} for i in range(3)]
su = fo.run_up(R.G0, fam0, 1e16)
c0 = fo.Q2_start(1.0, SIGNS, 1.0)
sd = fo.run_down(su, c0, 1e16, tend=math.log(1e16) - 0.6, nsave=13)
dirs = np.load(FIB / 'cone_dir_1.0_D0.5681_F.npy')
fv0 = R.gr.FastVS(R._Shim(fo), c0)
for nm, n in zip(('argmax', 'argmin', 'deepest'), dirs):
    b0 = fo.beta_c(c0, *fo.unpack(su.sol(math.log(1e16)))) @ fo.M.B.val(n)
    out = [f'{nm}: |n| {np.linalg.norm(n):.6f}, V4(0) {c0 @ fo.M.B.val(n):+.2e}, beta {b0:+.6e}']
    for tau in (0.05, 0.5):
        c = sd.sol(math.log(1e16) - tau)
        out.append(f'tau {tau}: V4 {c @ fo.M.B.val(n):+.5e} (-beta tau {-b0 * tau:+.5e})')
    print('; '.join(out))
# FastVS normalisation check (what the multistart minimises)
c = sd.sol(math.log(1e16) - 0.05)
fv = R.gr.FastVS(R._Shim(fo), c)
n = dirs[0]
for attr in ('val', 'V', '__call__', 'value'):
    if hasattr(fv, attr):
        print('FastVS has', attr)
try:
    print('FastVS value at argmax:', fv.val(n) if hasattr(fv, 'val') else fv(n), ' basis value:', c @ fo.M.B.val(n))
except Exception as e:
    print('FastVS call failed', repr(e))
