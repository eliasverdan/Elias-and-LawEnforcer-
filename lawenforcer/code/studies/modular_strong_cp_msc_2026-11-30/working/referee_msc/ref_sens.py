"""Referee MSC, item 4: closed form for the response d theta-bar / d c_12 on the texture, from first-order perturbation
theory of K1's stored doublet block with TB's stored block for element 12 (both taken as given), compared with the
value obtained through the author's chain (ref_inv.py Part B, ref_inv_out.json 'sens').
det M_u = -a_u^2 b_u, a_u = conj(h0) a_P + kq conj(h1) a_S, b_u likewise, so
d theta-bar = Im[ kq d(conj h1) (2 a_S / a_u + b_S / b_u) ] + (same with h0) + (down sector with h2, h3)."""
import sys, json, math, cmath, pathlib
sys.dont_write_bytecode = True
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent; WORK = HERE.parent; N = WORK.parents[1]
KQ = 1 / math.sqrt(12); C0 = 1e-7
hb = np.load(N / 'theta_bar_scoping_2026-11-11' / 'working' / 's2_hess_blocks.npz')
K1 = json.load(open(N / 'gl_joint_nt2_2026-11-11' / 'gljn2' / 'out' / 'S2_c1_it1.json'))
kb = K1['solved']['base'] if 'base' in K1.get('solved', {}) else K1['strict']['base']
Mu0, Md0, E0 = (np.array(kb[n], complex) for n in ('Mu', 'Md', 'E'))
M = np.block([[Mu0, E0.conj()], [E0.T, Md0.T]])
dM = np.block([[hb['MuK'][12], hb['EK'][12].conj()], [hb['EK'][12].T, hb['MdK'][12].T]])
print('element 12 in TB\'s stored blocks: max|MuK| =', np.abs(hb['MuK'][12]).max(), ' max|MdK| =', np.abs(hb['MdK'][12]).max(),
      ' max|EK| =', np.abs(hb['EK'][12]).max(), ' -> it feeds the up block (Im Mu01) only')
print('element 10: max|MuK| =', np.abs(hb['MuK'][10]).max(), ' max|MdK| =', np.abs(hb['MdK'][10]).max())
w, U = np.linalg.eigh(M); h = U[:, 0] * np.sign(U[0, 0].real)
dh = sum(U[:, n] * (U[:, n].conj() @ dM @ h) / (w[0] - w[n]) for n in range(1, 4))     # per unit c_12
print('light doublet', np.round(h.real, 5), ' d h / d c_12 =', np.round(dh, 4))
d = json.load(open(WORK / 'msc_loop_output.json')); good = [f for f in d['fits'] if f['cost'] < 1.0]
sens_chain = json.load(open(HERE / 'ref_inv_out.json'))['sens']
H_K1 = np.array([0.8705, 0.0005, 0.0136, -0.4920])
Ai = np.linalg.inv(np.array([[H_K1[0], KQ * H_K1[1]], [H_K1[2], KQ * H_K1[3]]]))
dev = []
for f, sc in zip(good, sens_chain):
    x = np.array(f['x']); cu, cd = C0 * np.sinh(x[0:5]), C0 * np.sinh(x[5:10])
    aP, aS = Ai[0, 0] * cu[0] + Ai[0, 1] * cd[0], Ai[1, 0] * cu[0] + Ai[1, 1] * cd[0]
    bP, bS = Ai[0, 0] * cu[1] + Ai[0, 1] * cd[1], Ai[1, 0] * cu[1] + Ai[1, 1] * cd[1]
    au, bu = h[0] * aP + KQ * h[1] * aS, h[0] * bP + KQ * h[1] * bS
    ad, bd = h[2] * aP + KQ * h[3] * aS, h[2] * bP + KQ * h[3] * bS
    s = (np.conj(dh[0]) * (2 * aP / au + bP / bu) + KQ * np.conj(dh[1]) * (2 * aS / au + bS / bu)
         + dh[2] * (2 * aP / ad + bP / bd) + KQ * dh[3] * (2 * aS / ad + bS / bd)).imag
    dev.append(abs(s / sc - 1))
print(f'closed form against the author\'s chain at the 23 points: max relative difference {max(dev):.1e}')
print(f'|sens| from the closed form: median {np.median(np.abs(sens_chain)):.1f};  dominant piece 1.24 x (2 a_S/a_P + b_S/b_P)')
