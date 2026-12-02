"""Cross-check of ref_w6_amom.py's odd sector (one transverse compact vector + one transverse boost, J = 0) from the
hand-derived closed form, with no CC tensors and no kinematics code:
  C_(h i)(b c) a = -(1/sqrt2) t_i[c, a]  (t_i: canonical isotropy action on the 24 Goldstones),
  J = 0 integrals (by hand): s-channel 1/2 for every (lambda, lambda'); u-channel -1/4 for lambda != lambda', 0 otherwise;
  t-channel absent (C has no hh or bb block). Hence, on states (i, c, lambda), units s/f^2:
    T = -(1/8 pi) A + [lambda != lambda'] (1/16 pi) B,   A_(ic),(jd) = (t_i t_j^T)_cd,  B_(ic),(jd) = (t_i t_j^T)_dc.
Also the even sector's vector block (hh <-> bb by t/u-channel Goldstone exchange; by hand t = u = -1/4 for
lambda != lambda', 0 otherwise)."""
import math, json, sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi
n = 10; eta = np.array([1.0] * 6 + [-1.0] * 4)
def gen(A, B):
    X = np.zeros((n, n)); X[A, B] = 1.0; X[B, A] = -eta[A] * eta[B]; return X
cpt = [gen(i, j) / math.sqrt(2) for i in range(6) for j in range(i + 1, 6)] + [gen(i, j) / math.sqrt(2) for i in range(6, 10) for j in range(i + 1, 10)]
X = [gen(i, j) for i in range(6) for j in range(6, 10)]
t = np.array([[[0.5 * np.trace(X[c] @ (T @ X[a] - X[a] @ T)) for a in range(24)] for c in range(24)] for T in cpt])
print(f'sum_i t_i^T t_i = {np.einsum("ica,icb->ab", t, t)[0, 0]:.4f} x 1 (C2 of (6,4) = 4)')
A = np.einsum('ica,jda->icjd', t, t).reshape(504, 504)     # (t_i t_j^T)_cd = sum_a t_i[c,a] t_j[d,a]
B = np.einsum('ida,jca->icjd', t, t).reshape(504, 504)     # (t_i t_j^T)_dc = sum_a t_i[d,a] t_j[c,a]
Tsame = -A / (8 * PI); Tdiff = -A / (8 * PI) + B / (16 * PI)
Todd = np.block([[Tsame, Tdiff], [Tdiff, Tsame]])
ev = np.linalg.eigvalsh(0.5 * (Todd + Todd.T))
print(f'odd sector by hand: most negative {ev.min():+.6f} (x{int(np.sum(np.abs(ev - ev.min()) < 1e-9))}), most positive {ev.max():+.6f}; '
      f's-channel alone: {np.linalg.eigvalsh(np.block([[-A, -A], [-A, -A]]) / (8 * PI)).min():+.6f} (= -1/pi = {-1 / PI:+.6f})')
# even sector vector block: hh (i <= j, lambda) <-> bb (c <= d, lambda'), t/u Goldstone exchange
# M = -16 [CCt kt + CCu ku]; CCt[(hi),(hj),(bc),(bd)] = sum_a C_(hi)(bc)a C_(hj)(bd)a = (1/2)(t_i t_j^T)_cd, CCu -> (1/2)(t_i t_j^T)_dc
hh = [(i, j) for i in range(21) for j in range(i, 21)]; bb = [(c, d) for c in range(24) for d in range(c, 24)]
Nh = np.array([1 / math.sqrt(2) if i == j else 1.0 for i, j in hh]); Nb = np.array([1 / math.sqrt(2) if c == d else 1.0 for c, d in bb])
TT = np.einsum('ica,jda->ijcd', t, t)
ii = np.array([p[0] for p in hh]); jj = np.array([p[1] for p in hh]); cc = np.array([p[0] for p in bb]); dd = np.array([p[1] for p in bb])
grp = 0.5 * (TT[ii[:, None], jj[:, None], cc[None, :], dd[None, :]] + TT[ii[:, None], jj[:, None], dd[None, :], cc[None, :]])
Rdiff = -16 * grp * (-0.25) * np.outer(Nh, Nb) / (32 * PI)       # lambda != lambda' (t = u = -1/4 each, summed via grp)
Zh = np.zeros((len(hh), len(hh))); Zb = np.zeros((len(bb), len(bb))); Zhb = np.zeros((len(hh), len(bb)))
# states ordered hh(+), hh(-), bb(+), bb(-); same-helicity transitions vanish
Ev = np.block([[Zh, Zh, Zhb, Rdiff], [Zh, Zh, Rdiff, Zhb], [Zhb.T, Rdiff.T, Zb, Zb], [Rdiff.T, Zhb.T, Zb, Zb]])
eve = np.linalg.eigvalsh(Ev)
print(f'even vector block by hand: extreme eigenvalues {eve.min():+.6f}, {eve.max():+.6f}')
json.dump(dict(odd_min=float(ev.min()), odd_max=float(ev.max()), even_vec=[float(eve.min()), float(eve.max())]),
          open('ref_w6_amom_check_output.json', 'w'), indent=1)
print('done')
