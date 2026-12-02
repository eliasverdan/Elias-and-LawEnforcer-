"""LD_A_extra.py -- two small supplements to LD_A_derive.py.
(a) f_L vs f_R running: the Dirac coefficient of 16pi^2 beta_f/f for the nu^c nu^c (f_R) and nu_L nu_L (f_L)
    couplings, with the engine's reduced h_u sector and with a parity-symmetric full bidoublet (both columns).
(b) Y2_{Delta_R}(u^c) split by partner: the fraction carried by pairs with nu^c (relevant when N is integrated out
    before the rest of Delta_R, the W4 variant).
Run: python LD_A_extra.py > LD_A_extra_output.txt
"""
import sys, pathlib, hashlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from LD_A_common import *

for f in (__file__, str(HERE / 'LD_A_common.py')):
    print('source_sha256', pathlib.Path(f).name, hashlib.sha256(pathlib.Path(f).read_bytes()).hexdigest())

M = Model(('Phi', 'DR', 'DL'))
aR = M.ridx('DR', M.i0R, 'x'); aL = M.ridx('DL', M.i0L, 'x')
eps = 1e-7
print('\n(a) Dirac part of 16pi^2 beta_f/f (gauge off, f = f_L = 1e-7, y_nu = 1, y_t = 0):')
for full in (False, True):
    Y = M.yukawas(f=eps, fL=eps, yt=0.0, yn=1.0, phi_full_r=full)
    C2 = np.zeros((16, 16))
    bR = sum(beta_Y_parts(Y, aR, C2).values())[NUC, NUC] / Y[aR][NUC, NUC]
    bL = sum(beta_Y_parts(Y, aL, C2).values())[NUL, NUL] / Y[aL][NUL, NUL]
    print('  %-44s f_R (nu^c nu^c): %.9f   f_L (nu_L nu_L): %.9f' %
          ('full bidoublet (both columns, parity-symmetric)' if full else 'engine reduced h_u sector', bR.real, bL.real))
    Y = M.yukawas(f=eps, fL=eps, yt=1.0, yn=0.0, phi_full_r=full)
    bR = sum(beta_Y_parts(Y, aR, C2).values())[NUC, NUC] / Y[aR][NUC, NUC]
    bL = sum(beta_Y_parts(Y, aL, C2).values())[NUL, NUL] / Y[aL][NUL, NUL]
    print('  %-44s   y_t part: f_R %.9f  f_L %.9f' % ('', bR.real, bL.real))

print('\n(b) Y2_{Delta_R}(u^c_0) by partner (units f_eng^2; total 15/2):')
Y = M.yukawas(f=1.0)
s0, s1, _, _ = M.sl['DR']
W = np.einsum('aij,aij->ij', Y[s0:s1].conj(), Y[s0:s1]).real      # W_ij = sum_b |Y^b_ij|^2
row = W[UC(0)]
for j in range(8, 16):
    print('  partner %-6s %.12f  (fraction %.12f)' % (FLABELS[j], row[j], row[j] / row.sum()))
print('  total %.12f ; fraction with nu^c %.12f (2/15 = %.12f) ; Y2(u^c) without nu^c pairs = %.12f (13/2)'
      % (row.sum(), row[NUC] / row.sum(), 2 / 15, row.sum() - row[NUC]))
rowQ = np.einsum('aij,aij->ij', Y[s0:s1].conj(), Y[s0:s1]).real[NUC]
print('  Y2_{Delta_R}(nu^c) total %.12f, self pair nu^c nu^c %.12f (fraction %.12f = 4/15)'
      % (rowQ.sum(), rowQ[NUC], rowQ[NUC] / rowQ.sum()))
