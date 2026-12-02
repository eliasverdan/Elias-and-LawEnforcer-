import pickle, numpy as np
import mx as m, rx
d = pickle.load(open('fcrit2_winner_S2R_1e+16_1.pkl', 'rb')); x = d['x']
V = np.array([th @ x for th in m.THETAS])           # 21 x NX
U, s, Wt = np.linalg.svd(V.T, full_matrices=True)
ns = Wt[np.sum(s > 1e-7):]                           # unbroken combos (rows: coefficients on 21 generators)
print("unbroken dim", len(ns))
print("weight of unbroken combos on SU(4) / SU(2)_L / SU(2)_R:", np.round(np.sum(ns[:, :15]**2), 3), np.round(np.sum(ns[:, 15:18]**2), 3), np.round(np.sum(ns[:, 18:]**2), 3))
# structure: commutator closure -> compute Killing-like form to find simple factors
G = [sum(c*np.kron(np.eye(1), g) for c, g in zip(row[:15], m.T4)) for row in ns]
HR, HL, Ph, S = m.fields(x); H = HR.reshape(8, 8)
print("H_R Takagi singular values:", np.round(np.linalg.svd(H, compute_uv=False), 4))
T, Sx = m.split_TS(HR); print("triplet / sextet norm^2:", np.round(np.sum(abs(T)**2), 4), np.round(np.sum(abs(Sx)**2), 4))
rho_c = np.einsum('aibj,cibj->ac', HR, HR.conj()); print("colour density eigenvalues:", np.round(np.linalg.eigvalsh(rho_c), 4))
rho_s = np.einsum('aibj,ajbk->ik', HR, HR.conj()); print("SU(2)_R density eigenvalues:", np.round(np.linalg.eigvalsh(rho_s), 4))
w = rx.vec_masses(x, 1.0, 1.0); print("vector mass^2 (g=1) nonzero:", np.round(w[w > 1e-8], 4))
