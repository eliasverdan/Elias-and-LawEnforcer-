import r3_common as C
import numpy as np, json
P, R, A, T = C.P, C.R, C.A, C.T
np.set_printoptions(linewidth=220, precision=5)
data, dch = C.datas()
SA = C.jl('pta3_stageA.jsonl'); sols = [q for q in SA if q['sig'] == 1 and not q.get('summary')]
model = R.mk(1)
def phys(x):
    mm = model.matrices(np.asarray(x)[None])
    return np.concatenate([np.diag(mm['H'][0]).real, np.diag(mm['F'][0]).real, [mm['G'][0].imag[i, j] for i, j in C.PAIRS], [mm['r'][0].real, mm['s'][0].real, mm['tu'][0].real, mm['te'][0].real]])
print('physical (h3 f3 g01 g02 g12 r s tu te) of the kept stage-A entries near the known charged solution')
for k in (15, 35, 42, 43, 6, 17, 40, 34, 59, 120):
    x = np.asarray(sols[k]['x']); print(k, f"{sols[k]['chi2c']:.1e}", phys(x))
    obs, ext = model.observables(x[None], 'NO'); 
print('canon 15:', C.canon(sols[15]['x'], 1)); print('canon 17:', C.canon(sols[17]['x'], 1)); print('diff   :', C.canon(sols[17]['x'], 1) - C.canon(sols[15]['x'], 1))
# is the twin an image under an extra discrete map?  try G' -> permutation images of all 13 coords under family swap WITHOUT sorting
o15, _ = model.observables(np.asarray(sols[15]['x'])[None], 'NO'); o17, _ = model.observables(np.asarray(sols[17]['x'])[None], 'NO')
print('charged observables 15 vs 17 rel diff:', np.abs(o15[0, :13] / o17[0, :13] - 1).max())
# CKM delta sign / raw values
print('ckm delta 15, 17:', o15[0, 12], o17[0, 12], ' data', data['NO']['vals'][12])
