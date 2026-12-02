# Probe: the contraction identity sum_a Tr(Y^dag a beta^a) and the sign of Tr(Y2^2) + T2 (MV one-loop, kappa = 1/2)
import numpy as np
rng = np.random.default_rng(1)
K = 0.5
def betaY(Y, C):
    Yd = np.conj(np.transpose(Y, (0, 2, 1)))
    Y2F = np.einsum('aij,ajk->ik', Yd, Y)
    Y2S = K*np.real(np.einsum('aij,bji->ab', Yd, Y) + np.einsum('bij,aji->ab', Yd, Y))
    out = np.empty_like(Y)
    for a in range(Y.shape[0]):
        out[a] = (0.5*(Y2F.T @ Y[a] + Y[a] @ Y2F) + 2*np.einsum('bij,jk,bkl->il', Y, Yd[a], Y)
                  + np.einsum('b,bij->ij', Y2S[:, a], Y) - 3*(C.T @ Y[a] + Y[a] @ C))
    return out, Y2F, Y2S
worst = 1e9; maxid = 0
for trial in range(4000):
    nS = rng.integers(1, 6); nF = rng.integers(1, 7)
    Y = rng.normal(size=(nS, nF, nF)) + 1j*rng.normal(size=(nS, nF, nF))
    if trial % 3 == 0: Y = Y.real + 0j
    # sparsify sometimes
    if trial % 2 == 0: Y = Y * (rng.random((nS, nF, nF)) < 0.4)
    Y = 0.5*(Y + np.transpose(Y, (0, 2, 1)))
    C = np.diag(rng.random(nF))
    B, Y2F, Y2S = betaY(Y, C)
    Yd = np.conj(np.transpose(Y, (0, 2, 1)))
    lhs = sum(np.trace(Yd[a] @ B[a]) for a in range(nS))
    trY22 = np.trace(Y2F @ Y2F).real
    T2 = 2*np.einsum('aij,bjk,akl,bli->', Yd, Y, Yd, Y)
    scal = sum(Y2S[a, b]*np.trace(Yd[a] @ Y[b]) for a in range(nS) for b in range(nS))
    gauge = -6*np.trace(C @ Y2F)
    rhs = trY22 + T2 + scal + gauge
    maxid = max(maxid, abs(lhs - rhs)/max(1, abs(lhs)))
    if trY22 > 1e-12:
        worst = min(worst, (trY22 + T2.real)/trY22)
print('identity max rel err', maxid)
print('min over samples of (Tr Y2^2 + T2)/Tr Y2^2 =', worst)
