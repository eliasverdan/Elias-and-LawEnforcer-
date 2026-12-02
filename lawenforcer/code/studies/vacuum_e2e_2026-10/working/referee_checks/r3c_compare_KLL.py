"""Referee r3c: the LL Hessian at D5 (R, kappa = 1.07) from the RG identity (r0_indep, finite differences of the quartic
(1/2) STr4 + legs) against the engine's one-step tensor (r4 (e)): eigenvalues are basis independent."""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import r0_indep as I  # noqa: E402

c = I.cfg('R')
t = c['t']
g2 = I.GSQ
GAM10, GAM6 = I.YM2/2 - 3*g2*6.5, I.YM2/2 - 3*g2*2.5
kap = 1.07


def P6H(H):
    Hm = H.reshape(4, 2, 4, 2)
    return (H - Hm.transpose(2, 1, 0, 3).reshape(8, 8))/2


def F_quartic(q):
    H = I.H_of(q)
    T, S, G = I.TS(H)
    HS, HT2 = I.hess_quartic_parts(H)
    K = ((1 - kap)*HS + kap*HT2/8)/I.B
    Bc = sum(G[2*cc:2*cc + 2, 2*cc:2*cc + 2] for cc in range(4))/(2*I.B)
    X = np.array([Tg @ H + H @ Tg.T for Tg in I.GEN]).reshape(18, 64)
    M2 = 2*g2*np.real(np.conj(X) @ X.T)
    s4 = np.sum(K*K) + 4*np.real(np.trace(Bc @ Bc)) + 3*np.sum(M2*M2) - 2*I.YM2**2*S
    Xg = GAM10*(H - P6H(H)) + GAM6*P6H(H)
    legs = (4*(1 - kap)*np.real(np.trace(G @ Xg @ H.conj().T)) + (kap/2)*T*np.real(np.trace(Xg @ H.conj().T)))/I.B
    return float(0.5*s4 + legs)


q0 = I.q_of(I.D5)
h = 2e-3
n = 72
E = np.eye(n)*h
f0 = F_quartic(q0)
M = np.zeros((n, n))
for i in range(n):
    M[i, i] = (F_quartic(q0 + E[i]) - 2*f0 + F_quartic(q0 - E[i]))/h**2
    for j in range(i):
        M[i, j] = M[j, i] = (F_quartic(q0 + E[i] + E[j]) - F_quartic(q0 + E[i] - E[j]) - F_quartic(q0 - E[i] + E[j])
                             + F_quartic(q0 - E[i] - E[j]))/(4*h*h)
HS, HT2 = I.hess_quartic_parts(I.D5)
K_LL = ((1 - kap)*HS + kap*HT2/8)/I.B + t*M/I.P16
mine = np.sort(np.linalg.eigvalsh(K_LL))
eng = np.sort(np.array(json.loads((HERE/'r4_engine_resummed_run1.json').read_text(encoding='utf-8'))['K_LL_D5_1.07_eigs']))
err = np.max(np.abs(mine - eng))/np.max(np.abs(eng))
print(f'K_LL(D5) eigenvalues, RG identity vs engine one-step tensor: max rel {err:.2e}', flush=True)
print('identity:', np.round(np.unique(np.round(mine, 6)), 6).tolist(), flush=True)
print('engine  :', np.round(np.unique(np.round(eng, 6)), 6).tolist(), flush=True)
K0e = np.sort(np.linalg.eigvalsh(((1 - kap)*HS + kap*HT2/8)/I.B))
print('tree K  :', np.round(np.unique(np.round(K0e, 6)), 6).tolist(), flush=True)
print(f'PASS' if err < 1e-5 else 'FAIL', flush=True)
