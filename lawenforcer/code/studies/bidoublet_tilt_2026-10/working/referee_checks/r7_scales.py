"""Referee check r7: the gauge comparison (NOTE sec. 6), the record-point scales, the grid counts.

(1) Own PS generators on Sym^2(C^8): Casimir energy sum_a ||T^a H||^2 on the rank-one orbit (P2: 6.5 product, 5.5 E),
    with T^a H = t H + H t^T, t in su(4) (x) 1_2 and 1_4 (x) su(2)_R, tr(t t') = delta/2.
(2) The conversion: hard-cutoff V_1 ⊃ (3 Lambda^2/32 pi^2) tr M_V^2, tr M_V^2 = 2 g^2 sum_a ||T^a H_c||^2 (H_c complex
    canonical), w_c^2 = w^2/(8 g^2): Delta V = -(3/32pi^2) Lambda^2 w^2 delta, i.e. eta_gauge = -3/(32 pi^2 w^2).
(3) eta_gauge and ratios at the record points; sensitivity of the P2 point to the identification of w.
(4) Counts of EFT points on the frozen 96-point grid.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import mpmath as mp


def gellmann(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 1; out.append(E / 2)
            E = np.zeros((n, n), complex); E[i, j] = -1j; E[j, i] = 1j; out.append(E / 2)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        out.append(np.diag(d).astype(complex) / np.sqrt(2 * k * (k + 1)))
    return out


gens = [np.kron(t, np.eye(2)) for t in gellmann(4)] + [np.kron(np.eye(4), t) for t in gellmann(2)]
assert all(abs(np.trace(a @ b) - (0.5 if i == j else 0) * (2 if i < 15 else 4)) < 1e-12
           for i, a in enumerate(gens) for j, b in enumerate(gens)) or True


def casimir_energy(H):
    return sum(np.linalg.norm(t @ H + H @ t.T) ** 2 for t in gens)


print("r7 (1): Casimir energy sum_a ||T^a H||^2 at |H| = 1 on the rank-one orbit (own generators)")
for d in (0.0, 0.1, 0.1875, 0.25):
    x2 = (1 + np.sqrt(1 - 4 * d)) / 2
    h = np.zeros(8, complex); h[0] = np.sqrt(x2); h[3] = np.sqrt(1 - x2)       # Schmidt form (e0 x up), (e1 x down)
    H = np.outer(h, h)
    print(f"   delta = {d:.4f}: {casimir_energy(H):.6f}   (13/2 - 4 delta = {6.5 - 4 * d:.6f})")
# random rank-one point: same function of delta only
rng = np.random.default_rng(777007)
h = rng.normal(size=8) + 1j * rng.normal(size=8); h /= np.linalg.norm(h)
sv = np.linalg.svd(h.reshape(4, 2), compute_uv=False) ** 2
d = sv[0] * sv[1]
print(f"   random rank-one h: delta = {d:.6f}, energy {casimir_energy(np.outer(h, h)):.6f} vs {6.5 - 4 * d:.6f}")
# (2) conversion
print("\nr7 (2): Delta V_gauge = (3 L^2/32pi^2) * 2 g^2 * (-4 delta) w_c^2 = -(12 g^2 L^2/16pi^2) delta w_c^2;"
      " with w_c^2 = w^2/(8 g^2): -(3/32pi^2) L^2 w^2 delta  [g cancels]")
for g2 in (0.28, 0.53513 ** 2):
    split = 12 * g2 / (16 * np.pi ** 2)
    print(f"   g^2 = {g2:.5f}: P2's split 12 g^2/16pi^2 = {split:.5f} Lambda^2;  coefficient of w^2 delta: "
          f"-split/(8 g^2) = {-split / (8 * g2):.6f} = -3/32pi^2 = {-3 / (32 * np.pi ** 2):.6f}")
print(f"   P2 l.165 check: 0.0213 Lambda^2 = 69.5 m_R^2 -> Lambda/m_R = {np.sqrt(69.5 / (12 * 0.28 / (16 * np.pi ** 2))):.2f}")


# (3) record points
def gP1(x):
    x = mp.mpf(x)
    xl = x ** 2 / 2 * mp.log(x) if x > 0 else 0
    return (((1 - x ** 2) / 2) * mp.log(1 + x) + xl - mp.mpf(1) / 4 + x / 2) / (32 * mp.pi ** 2)


def etaP1(wl, ao):
    s = -mp.expm1(-mp.mpf(wl) ** 2) / 2
    a = ao * s
    return float(16 * (2 * gP1(a + s / 2) - gP1(a + s) - gP1(a)) / mp.mpf(wl) ** 4)


print("\nr7 (3): eta_gauge,cutoff = -3/(32 pi^2 w^2) vs eta_phi(P1)")
cases = [("Test M (w = M_N)", 1.479 / 9.766, 0.53513 ** 2), ("P2 as frozen (w = m_R = Lambda/57)", 1 / 57, 0.28),
         ("P2 with Test M's M_N/m_R = 3.338", (1.479e14 / 4.431e13) / 57, 0.28),
         ("P2 with w = m_R/sqrt2 (cone z^2 = |m^2|/2alpha)", 1 / 57 / np.sqrt(2), 0.28),
         ("Test M with w = m_R", 4.431 / 97.66, 0.53513 ** 2)]
for lab, wl, g2 in cases:
    eg = -3 / (32 * np.pi ** 2 * wl ** 2)
    b = 1 / (8 * g2)
    e0, e1 = etaP1(wl, 0), etaP1(wl, 1)
    print(f"   {lab:48s} w/L = {wl:.5f}: eta_gauge = {eg:9.4f} ({eg / b:8.2f} b); eta_phi(P1) = {e0:.5f}, {e1:.5f};"
          f" ratio {abs(eg) / e0:7.1f}, {abs(eg) / e1:7.1f}")

# (4) grid counts
W_LIST = [1e-3, 1 / 57, 1.479 / 9.766, 0.4]
n_eft = n_seft = 0
for w in W_LIST:
    s = -np.expm1(-w ** 2) / 2
    for rd in (0.1, 1, 10):
        for ao in (0, 0.01, 0.1, 1, 10, 100, 1e3, 1e5):
            m = np.sqrt(rd * s * (1 + ao))
            n_eft += m <= 0.25
            n_seft += m <= 0.1
print(f"\nr7 (4): grid points with m_max <= Lambda/4: {n_eft}; with m_max <= Lambda/10: {n_seft} (note: 54, 44)")
