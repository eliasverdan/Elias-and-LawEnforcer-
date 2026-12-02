"""RF extra: decomposition of 10 (x) 126 by the Casimir (expect 210 + 1050: two pieces, so two mixed phase-invariant
quartics H Hbar phi phibar); and of Sym^2(10) (expect 1 + 54). Uses rf_data.npz."""
import numpy as np, scipy.linalg as sla
d = np.load('rf_data.npz')
rho, Kinv, P10, P126 = d['rho'], d['Kinv'].real, d['P10'], d['P126']
U10 = sla.orth(P10); U126 = sla.orth(P126)
r10 = np.array([U10.conj().T @ r @ U10 for r in rho]); r126 = np.array([U126.conj().T @ r @ U126 for r in rho])
I10, I126 = np.eye(10), np.eye(126)
def cas(rr):
    rk = np.tensordot(Kinv, rr, axes=(1, 0))
    return sum(a @ b for a, b in zip(rr, rk))
def spectrum(C):
    w = np.linalg.eigvals(C).real
    vals = np.unique(np.round(w, 5))
    return [(float(v), int(np.sum(np.isclose(w, v, atol=1e-4)))) for v in vals]
print('Casimir on 10:', spectrum(cas(r10)), ' on 126:', spectrum(cas(r126)))
rt = np.array([np.kron(a, I126) + np.kron(I10, b) for a, b in zip(r10, r126)])
print('10 x 126 Casimir spectrum (value, multiplicity):', spectrum(cas(rt)))
# Sym^2(10)
idx = [(i, j) for i in range(10) for j in range(i, 10)]
B = []
for i, j in idx:
    M = np.zeros((10, 10)); M[i, j] = M[j, i] = (1 if i == j else 1 / np.sqrt(2)); B.append(M)
B = np.array(B).reshape(len(idx), -1)
rs = np.array([B @ (np.kron(a, I10) + np.kron(I10, a)) @ B.T for a in r10])
print('Sym^2(10) Casimir spectrum:', spectrum(cas(rs)))
