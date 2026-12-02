"""r5_c1_hard.py -- referee 3: C1 on complex-type neighbours of the self-conjugate cases that lose with Q <= 0
(SU(4) (1,1,1), SU(5) 75), plus the SU(5) 75 Standard-Model direction quoted in (R9)."""
import time
import numpy as np
from ref_lib import *
from r3_search import su_block, rep_of, invariant_subspace

f4 = su_fund(4); f5 = su_fund(5); f6 = su_fund(6)
t6_4 = sub(tensor(f4, f4), C2=5, dim=6)
t20_4 = top(f4, t6_4, 20)
t64_4 = top(t20_4, dual(f4), 64)
t10_5 = sub(tensor(f5, f5), C2=36 / 5, dim=10)
t40_5 = top(t10_5, f5, 40)
L2_6 = sub(tensor(f6, f6), C2=28 / 3, dim=15)
L3_6 = sub(tensor(L2_6, f6), C2=21 / 2, dim=20)

# SU(5) 75: SM-invariant direction
t75 = top(t10_5, dual(t10_5), 75)
sm = su_block(5, [0, 1, 2]) + su_block(5, [3, 4]) + [np.diag([2, 2, 2, -3, -3]).astype(complex)]
B = invariant_subspace(rep_of(sm, f5, t75, 1.0))
v = hw_vector(t75)
print(f'SU5 75: SM-invariant subspace dim {B.shape[1]}; F(SM)/F(hw) = {F(B[:, 0], t75) / F(v, t75):.6f} (report: 0.8205); unbroken {unbroken(B[:, 0], t75)[0]}', flush=True)

cases = [('SU4 (1,1,1) 64 [real; control: claimed 1.004132, Q<=0]', lambda: t64_4, 8, 64),
         ('SU4 (2,1,1) 140', lambda: top(t64_4, f4, 140), 8, 140),
         ('SU4 (3,1,1) 256?', lambda: top(top(t64_4, f4, 140), f4), 8, None),
         ('SU6 (0,1,1,0,0) 210', lambda: top(L2_6, L3_6, 210), 12, 210),
         ('SU5 (1,1,1,0) 280', lambda: top(t40_5, dual(t10_5), 280), 10, 280)]
for name, mk, CA, dim in cases:
    t0 = time.time()
    T = mk()
    d = T.shape[1]
    v = hw_vector(T)
    Fh = F(v, T)
    Q = hessian_Q(T, v, CA)
    e = np.linalg.eigvalsh(Q)
    npos = int(np.sum(e > 1e-7)); nneg = int(np.sum(e < -1e-7)); nz = len(e) - npos - nneg - 1
    ns = 60 if d <= 150 else 24
    fb, Hb, vals = multistart(T, nstart=ns, seed=21)
    fr, Hr, valsr = multistart(T, nstart=ns // 2, seed=22, real=True)
    print(f'{name:55s} dim {d:4d} F(hw)={Fh:.6f}  Q: {npos} positive, {nz} zero, {nneg} negative (max {e[-1]:+.5f}, largest negative {e[e < -1e-7].max():+.5f})\n'
          f'{"":55s} complex multistart best/F(hw)={fb / Fh:.8f} ({np.sum(vals > Fh * (1 - 1e-7))}/{len(vals)} at >= F(hw)); '
          f'real-coefficient starts best/F(hw)={fr / Fh:.8f}   [{time.time() - t0:.0f}s]', flush=True)
