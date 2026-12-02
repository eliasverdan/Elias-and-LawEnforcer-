"""Referee W4, small checks: (a) K^a = -Gamma_0 Gamma^a on S+ (W4 R1 identity) in the referee basis;
(b) time reversal bookkeeping: P_lock T_lock = Theta_lin x (D-parity class); T' = P_lock^-1 Theta_lin has the internal
action of P (V- odd, det V+ = +1), i.e. the crux's charge-conjugating class; (c) the D-parity element squares to +1."""
import sys
import numpy as np
sys.path.insert(0, '.')
from r_common import *
sys.stdout.reconfigure(encoding='utf-8')
G = build_gammas(); Sp, _ = weyl_projector(G); R_ = lambda M: Sp.T @ M @ Sp
J = prod(G, [0, 1, 2, 3]); G4 = prod(G, [10, 11, 12, 13]); Cm = prod(G, [1, 2, 3, 10, 11, 12, 13])
dev = max(np.abs(R_(Cm @ J @ (ETA[a] * G[a]) @ G4) - R_(-G[0] @ (ETA[a] * G[a]))).max() for a in range(4))
print(f'(a) K^a = -Gamma_0 Gamma^a on S+: max deviation {dev:.1e}')
def internal_class(idx):
    s = set(idx)
    oddVp = sum(i in s for i in VP) % 2; oddVm = sum(i in s for i in VM) % 2
    npos = sum(ETA[i] > 0 for i in idx); nneg = len(idx) - npos
    return dict(V_plus_odd=bool(oddVp), V_minus_odd=bool(oddVm), Spin0=(npos % 2 == 0 and nneg % 2 == 0))
P_lock = [1, 2, 3, 10]                  # x1x2x3 . s1  (Spin_0, P-type)
T_lock = [0, 6]                         # t . v3       (Spin_0, V+ odd)
Theta = [0, 1, 2, 3]                    # frame part of CPT (no internal action)
def mult(a, b):                         # product of basis reflections as a set (up to sign)
    return sorted(set(a) ^ set(b))
print('(b) P_lock T_lock =', mult(P_lock, T_lock), internal_class(mult(P_lock, T_lock)),
      '= Theta x', mult(mult(P_lock, T_lock), Theta), internal_class(mult(mult(P_lock, T_lock), Theta)))
Tp = mult(P_lock, Theta)
print('    T\' = P_lock^-1 Theta =', Tp, internal_class(Tp), '-> internal action V- odd, det V+ = +1: the charge-conjugating class (crux Prop. type:time (i)/(iii))')
S = prod(G, [8, 13])
print('(c) C_LR^2 = +1:', np.allclose(S @ S, np.eye(128)), '; a pi-rotation in a V+ plane times C_LR squares to -1:',
      np.allclose(np.linalg.matrix_power(prod(G, [4, 5]) @ S, 2), -np.eye(128)))
