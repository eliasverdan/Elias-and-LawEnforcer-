"""Scoping MD, P2's space and map (PROTOCOL_MD s.2.3) and control MD-C5.
 - The parity-even, CP-even, |PQ| = 2 boundary space from the theta-bar scoping's Pm, Cm (s1_Pm_Cm.npz, read-only; 28
   dimensions, checked in MD-C3).
 - The natural metric: G = mean of I(phi) I(phi)^T over 20000 random unit field vectors (seed 20261123), restricted to
   the space; W an orthonormal basis (W^T G W = 1), as 191-vectors.
 - J28: the response of vec E(m_R) to W's columns at K1's (y, s) and Majorana setting, zero charged couplings
   (Euclidean step 1e-3); its singular values s1..s4; the boundary direction of s1 (the attractor) and its E image.
 - K1's own boundary direction in W's coordinates (it lies in the space), and its linear E image against K1's E(m_R).
 - MD-C5: twice the step changes the largest column's response by less than 1e-3 relative.

EXPECTED OUTCOME (written before the first run): s1/s2 < 3 (PROTOCOL_MD Q4, 75 %); MD-C5 passes; K1's direction lies in
the space to 1e-12.
RUN 1 RESULT (md_space_run1_output.txt, out/md_space.json): dim 28 (invariance 6.3e-14); G28 eigenvalues 6.1e-9 to 4.1e-5
 (W^T G W - 1: 1.5e-13); J28 singular values 1787.3, 1648.6, 1150.2, 1131.8: s1/s2 1.084 (Q4 holds); MD-C5 5.8e-7 PASS;
 K1's direction in the space (1.2e-14), its linear image against K1's E(m_R): cos 1.00000000, norm 0.99983. The s1
 image is almost pure E_00 (-0.9985, -0.041, -0.034, -0.011); |cos| with K1's E (E_01-dominated) 0.033.

Usage: py -3.11 md_space.py    Output: md_space_run<N>_output.txt (stdout), out/md_space.json, out/md_space.npz.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import md_common as M   # noqa: E402

t0 = time.time()
k = M.k1()
p, y, s, sig = k['p'], k['y'], k['s'], k['sig']
z = np.load(M.TBW / 's1_Pm_Cm.npz')
Pm, Cm, pqs = z['Pm'], z['Cm'], z['pqs']
idx2 = np.where(np.abs(pqs) == 2)[0]
P2 = Pm[np.ix_(idx2, idx2)]; C2 = Cm[np.ix_(idx2, idx2)]; I2 = np.eye(len(idx2))
Q = ((I2 + P2.T) / 2) @ ((I2 + C2.T) / 2)
U, sv, _ = np.linalg.svd(Q)
r = int((sv > 1e-7).sum())
Bq = np.zeros((M.KTOT, r)); Bq[idx2] = U[:, :r]
chk = max(float(np.abs(Bq.T @ Pm - Bq.T).max()), float(np.abs(Cm @ Bq - Bq).max()))
print(f'space: dim {r}; invariance check {chk:.1e}  ({time.time() - t0:.0f} s)', flush=True)
# natural metric
B = M.S.M.B
rng = np.random.default_rng(20261123)
NPT = 20000
G = np.zeros((M.KTOT, M.KTOT))
for i0 in range(0, NPT, 1000):
    X = rng.normal(size=(1000, M.C.n)); X /= np.linalg.norm(X, axis=1, keepdims=True)
    I = np.array([B.val(x) for x in X])
    G += I.T @ I
G /= NPT
G28 = Bq.T @ G @ Bq
w, V = np.linalg.eigh(G28)
W = Bq @ (V @ np.diag(w ** -0.5) @ V.T)
orth = float(np.abs(W.T @ G @ W - np.eye(r)).max())
print(f'natural metric: G28 eigenvalues {w.min():.3e} .. {w.max():.3e}; W^T G W - 1 {orth:.1e}  ({time.time() - t0:.0f} s)',
      flush=True)
# J28
cols = [W[M.NN:, j] for j in range(r)]
J28, E0 = M.response(p, y, s, cols)
Uj, sj, Vtj = np.linalg.svd(J28, full_matrices=True)
ratio = float(sj[0] / sj[1])
a1 = Vtj[0]
bA = W @ a1
print(f'J28: singular values {sj.tolist()}; s1/s2 {ratio:.4f}; |E0| {np.abs(E0).max():.1e}  ({time.time() - t0:.0f} s)',
      flush=True)
jmax = int(np.argmax(np.linalg.norm(J28, axis=0)))
lin = M.linearity(p, y, s, cols[jmax], J28[:, jmax])
print(f'MD-C5: linearity at twice the step, column {jmax}: {lin:.2e} -> {"PASS" if lin < 1e-3 else "FAIL"}', flush=True)
# K1's own direction
bK = np.zeros(M.KTOT); bK[M.NN:] = k['b_dir']
xiK = W.T @ G @ bK
resK = float(np.linalg.norm(W @ xiK - bK) / np.linalg.norm(bK))
eK_lin = J28 @ xiK * k['a']
lrK = M.light_read(p, M.E4.c0_of(M.R, k['fb']), y, s, sig)
EK = M.vecE(lrK['E'])
cosK = float(eK_lin @ EK / (np.linalg.norm(eK_lin) * np.linalg.norm(EK)))
cosA = float(abs(Uj[:, 0] @ EK) / np.linalg.norm(EK))
print(f"K1's direction in the space: residual {resK:.1e}; its linear E image vs K1's E(m_R): cos {cosK:.8f}, norm ratio "
      f"{np.linalg.norm(eK_lin) / np.linalg.norm(EK):.6f}; |cos| (attractor image, K1's E) {cosA:.6f}", flush=True)
print(f"K1's E(m_R) {EK.tolist()}; attractor image {Uj[:, 0].tolist()}", flush=True)
out = dict(dim=r, invariance=chk, NPT=NPT, G28_eig=[float(x) for x in w], orth=orth, J28=J28.tolist(),
           sing=[float(x) for x in sj], s1_over_s2=ratio, E0=E0.tolist(), C5=dict(column=jmax, lin=lin,
           verdict='PASS' if lin < 1e-3 else 'FAIL'), attractor_coeffs=a1.tolist(), attractor_b108=bA[M.NN:].tolist(),
           attractor_E_image=Uj[:, 0].tolist(), K1=dict(residual=resK, xi=xiK.tolist(), cos_lin_vs_actual=cosK,
           E_actual=EK.tolist(), E_linear=eK_lin.tolist(), cos_attractor_image=cosA), sec=round(time.time() - t0, 1))
np.savez(M.OUT / 'md_space.npz', W=W, Bq=Bq, G28=G28, J28=J28, sj=sj, Vtj=Vtj, Uj=Uj, idx2=idx2, xiK=xiK, E0=E0)
M.EN.restore_setting()
M.dump('md_space.json', out)
print(f'done ({out["sec"]} s)', flush=True)
