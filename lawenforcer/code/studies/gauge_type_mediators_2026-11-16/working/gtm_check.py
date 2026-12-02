"""Screen GTM: channel weights of gauge type, with a boost-channel weight of either sign. See ../NOTE.md.

Weights w = (s*a6, s*aL, s*aR, t*p) on (su(4), su(2)_L, su(2)_R, (6,2,2)), a's and p >= 0, s and t signs.
Gauge type means a6 : aL : aR = g4^2 L4 : gL^2 LL / 2 : gR^2 LR / 2 (the (1,1/2,1/2) direction at equal couplings
and logs). Channel vectors as in loophole_120_screen_2026-11-16 (refereed there)."""
import itertools
import numpy as np

rng = np.random.default_rng(2026111602)
DEC = np.array([9, 0, 8, 12.])
S10, S126 = np.array([5, 0, 0, 4.]), np.array([5, 0, 0, 20.])
A, B = np.array([0, 3, 3, 6.]), np.array([0, 3, 3, 18.])
C, D = np.array([8, 3, 3, 14.]), np.array([8, 3, 3, 10.])


def ordering(w):
    return (w @ (DEC - S10) < 0) & (w @ (DEC - S126) < 0)


N = 300000
a6, aR, p = (10 ** rng.uniform(-2, 2, N) for _ in range(3))
aL = aR.copy()  # parity
print("1. One family, Sym^2(16), both sextets: ordering and (iv) = C above A")
for s, t in itertools.product((+1, -1), repeat=2):
    W = np.stack([s * a6, s * aL, s * aR, t * p], axis=1)
    ok = ordering(W) & (W @ (C - A) > 0)
    hand = (s == -1) & (t == +1) & (p > a6) & (p < a6 / 2 + aR)
    print(f"   compact sign {s:+d}, boost sign {t:+d}: feasible {ok.sum():6d}; hand form agrees {bool((ok == hand).all())}"
          + (f"; min aR/a6 on feasible set {(aR[ok] / a6[ok]).min():.4f} (hand: > 1/2)" if ok.any() else ""))

print()
print("2. Three families, whole multiplets: ordering, and the lightest Dirac multiplet is the SYMMETRIC (1,2,2) (A),")
print("   strictly below B, C and D (so the light doublet can carry three distinct masses)")
for s, t in itertools.product((+1, -1), repeat=2):
    W = np.stack([s * a6, s * aL, s * aR, t * p], axis=1)
    ok = ordering(W) & (W @ (B - A) > 0) & (W @ (C - A) > 0) & (W @ (D - A) > 0)
    hand = (s == -1) & (t == +1) & (p > 2 * a6) & (p < a6 / 2 + aR)
    print(f"   compact sign {s:+d}, boost sign {t:+d}: feasible {ok.sum():6d}; hand form agrees {bool((ok == hand).all())}"
          + (f"; min aR/a6 {(aR[ok] / a6[ok]).min():.4f} (hand: > 3/2)" if ok.any() else ""))

print()
print("3. Three families, fixed family matrices (antisymmetric fractions x1, x15), both sextets")
x1, x15 = rng.random(N), rng.random(N)
for s, t in itertools.product((+1, -1), repeat=2):
    W = np.stack([s * a6, s * aL, s * aR, t * p], axis=1)
    iv = 8 * W[:, 0] + W[:, 3] * (8 - 4 * x15 - 12 * x1) > 0
    ok = ordering(W) & iv
    if ok.any():
        print(f"   compact sign {s:+d}, boost sign {t:+d}: feasible {ok.sum():6d}; min aR/a6 {(aR[ok] / a6[ok]).min():.4f}")
    else:
        print(f"   compact sign {s:+d}, boost sign {t:+d}: feasible      0")
print("   hand: s = -1 always. t = +1 needs k' = 8 - 4 x15 - 12 x1 > 0, p k' > 8 a6, p < a6/2 + aR: aR/a6 > 8/k' - 1/2 >= 1/2.")
print("         t = -1 needs kappa = -k' > 0, p kappa > 8 a6, p < a6/2 + aR: aR/a6 > 8/kappa - 1/2 >= 1/2.")

print()
print("4. So every case needs aR > a6/2: in gauge terms g_R^2 L_R > g_4^2 L_4.")
print("   Couplings at one-step matching (alpha_4 = alpha_3, alpha_R = alpha_L = alpha_2), one-loop SM running from M_Z:")
MZ, a3i, a2i = 91.1876, 1 / 0.1179, 1 / 0.03379
b3, b2 = -7.0, -19.0 / 6.0
for mu in (4.5e13, 1e15, 1e16, 1e17, 1e18):
    t_ = np.log(mu / MZ)
    r = (a3i - b3 * t_ / (2 * np.pi)) / (a2i - b2 * t_ / (2 * np.pi))
    print(f"    mu = {mu:.1e} GeV: alpha_R/alpha_4 = {r:.3f}  -> aR/a6 at equal logs = {r / 2:.3f} (needs > 0.5; "
          f"three-family multiplets need > 1.5)")
tx = (a2i - a3i) / ((b2 - b3) / (2 * np.pi))
print(f"    alpha_2 = alpha_3 at mu = {MZ * np.exp(tx):.2e} GeV (one loop, SM content).")

print()
print("5. SO(10) thresholds with one common sign: a6 = L_above + L_below, p = L_above (X vectors run only above M_X),")
print("   aR = a6/2. Then p <= a6, so p > 2 a6 (multiplets) and p kappa > 8 a6 with kappa <= 8 (fixed matrices) both fail.")
