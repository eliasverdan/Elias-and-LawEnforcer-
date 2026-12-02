"""Referee check r6: the note's window-theorem remark (sec. 0, last bullet): 'at leading log and in the a4 truncation the
loop acts as an extra (1,1,3) current, delta c3 = L/16 pi^2'.

a4 truncation: canonical colour-universal masses m_r^2 = a + (1/2) lambda_r(Tr_colour G), G = H H^dag, each 4 real d.o.f.
(the compression of B -> 2 B G; at rank one this is a + (w^2/2) x_r^2).  Leading log: V_LL = -(L/64 pi^2) sum_dof m^4.
Window theorem conventions (ITER_05 l.231-247; referee_iter05 l.190): V = -2 c2 t + t^2 Q(rho), G = t rho,
Q = b q + gamma - W, W = c1 |G_(15,1)|^2 + c3 |G_(1,3)|^2 + c13 |G_(15,3)|^2 + d, with |G_(1,3)|^2 = (p_B - 1/2)/4.
Test: sum_dof m^4 = 8a^2 + 4 a t + t^2/2 + 4 t^2 |G_(1,3)(rho)|^2 for random H of ANY rank -> delta c3 = L/16pi^2 AND
delta gamma = -L/128pi^2 (a negative double trace the note does not mention).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

rng = np.random.default_rng(777006)


def trc(G):            # colour partial trace, index 2c + r
    return sum(G[2 * c:2 * c + 2, 2 * c:2 * c + 2] for c in range(4))


worst = 0.0
for trial in range(8):
    rank = [1, 1, 2, 3, 8, 8, 5, 1][trial]
    X = rng.normal(size=(8, rank)) + 1j * rng.normal(size=(8, rank))
    H = X @ np.diag(rng.uniform(0.2, 1.0, rank)) @ X.T      # symmetric, rank <= rank
    G = H @ H.conj().T
    t = np.trace(G).real
    a = rng.uniform(0, 1) * t
    lam = np.linalg.eigvalsh(trc(G))
    m2 = a + 0.5 * lam
    S4 = 4 * np.sum(m2 ** 2)
    rho = G / t
    pB = np.trace(trc(rho) @ trc(rho)).real
    G13 = (pB - 0.5) / 4
    pred = 8 * a ** 2 + 4 * a * t + t ** 2 / 2 + 4 * t ** 2 * G13
    worst = max(worst, abs(S4 - pred) / S4)
print(f"r6: sum_dof m^4 = 8a^2 + 4at + t^2/2 + 4 t^2 |G_(1,3)|^2 for random H of rank 1-8: max rel err {worst:.1e}")
print("  => V_LL = -(L/64pi^2) sum m^4 contributes to t^2 Q(rho):  -(L/16pi^2)|G_(1,3)|^2  [delta c3 = +L/16pi^2]")
print("                                                     and  -(L/128pi^2)          [delta gamma = -L/128pi^2]")
# rank-one check of ITER_04 l.423 and of eta_eff
for d in (0.0, 0.1, 0.25):
    x2 = (1 + np.sqrt(1 - 4 * d)) / 2
    pB = x2 ** 2 + (1 - x2) ** 2
    print(f"  rank one, delta = {d}: |G_(1,3)|^2 = (p_B - 1/2)/4 = {(pB - 0.5) / 4:.6f} vs ITER_04 (1/2 - 2 delta)/4 = {(0.5 - 2 * d) / 4:.6f}")
print("  on the orbit -c3|G_(1,3)|^2 = const + (c3/2) delta, so delta eta_eff = delta c3/2 = L/32pi^2 = the note's eta_phi at LL")
# effect on the window conditions (ITER_05 l.242-247)
L = 1.0
dc3 = L / (16 * np.pi ** 2)
dgam = -L / (128 * np.pi ** 2)
print(f"  per unit L: (i) 2c1 + c3 - 3c13 shifts by {dc3:.5f}; (ii) c3 + 3c13 - 4b by {dc3:.5f}; (iii) unchanged;")
print(f"  (iv) [3c1 + c3 + 3c13 + 8d] - 8(b + gamma) shifts by dc3 - 8 dgamma = {dc3:.5f} + {-8 * dgam:.5f} = {dc3 - 8 * dgam:.5f}"
      f"  (the (1,1,3)-only reading gives {dc3:.5f}: half)")
print(f"  Q(D5) shift: dgamma - dc3 |G13(D5)|^2 = {dgam:.6f} - {dc3 / 8:.6f} = {dgam - dc3 / 8:.6f} = -L/64pi^2 = {-L / (64 * np.pi ** 2):.6f}")
for lab, g2, wl in (("Test M", 0.53513 ** 2, 1.479 / 9.766), ("P2", 0.28, 1 / 57)):
    s = -np.expm1(-wl ** 2) / 2
    Lv = np.log(1 / s)
    b = 1 / (8 * g2)
    print(f"  {lab}: L = {Lv:.4f}, b = {b:.4f}, delta c3/b = g^2 L/(2 pi^2) = {Lv / (16 * np.pi ** 2) / b:.4f}"
          f" ({Lv / (16 * np.pi ** 2) / b / (2 / 3):.1%} of 2b/3), delta gamma/b = {-Lv / (128 * np.pi ** 2) / b:.4f}")
