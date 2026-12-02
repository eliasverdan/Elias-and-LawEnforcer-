"""Referee check rc4: the one-loop indicators K8 and K10.

K8:  the decuplet-sextet split of the (C,C)-twisted (4,4) when THREE factors SU(4)_1 x SU(4)_2 x SU(4)_2 are broken to
     the diagonal by bifundamental vevs v1 ((4bar,4,1)) and v2 ((1,4bar,4)), as in HLC Sec. 5 R6 -- not just the two
     SU(4)_2 factors used in the note. Per vector mass eigenstate e, the (10 - 6) Casimir difference is 2 g2 g3 e2 e3.
K10: vector Tr m^4 at D5 and KB, the Majorana ratios, the f threshold with an explicit normalisation, and ROT's point E
     (the maximally entangled rank-one point of the (10,1,3)+(6,1,1) arena) compared with KB.
"""
import numpy as np
from rc_common import CONF, GEN, random_unit

np.set_printoptions(precision=5, suppress=True)
rng = np.random.default_rng(44)

# ---------------------------------------------------------------- K8, three factors
print("rc4  K8: SU(4)_1 x SU(4)_2 x SU(4)_2 -> diagonal; tree couplings g_i^2 = g_s^2 / k_i (k = 1, 2, 2)")
C4 = 15 / 8
TT10, TT6 = (4.5 - 2 * C4) / 2, (2.5 - 2 * C4) / 2       # sum_a T^a x T^a on the 10 and the 6 of (4,4)
print(f"     sum_a T^a(x)T^a on (4,4): {TT10} on the 10, {TT6} on the 6 -> per eigenstate (10 - 6) = 2 g2 g3 e2 e3")


def I_loop(M, Lam=1.0):
    """a gauge-loop mass integral that decreases with M: cutoff form Lam^2 - M^2 ln(1 + Lam^2/M^2)."""
    return Lam ** 2 - (M ** 2 * np.log1p(Lam ** 2 / M ** 2) if M > 0 else 0.0)


gs = 1.0
g = np.array([gs, gs / np.sqrt(2), gs / np.sqrt(2)])
print("     v1/v2 grid (v2 = 0.05 M_s fixed scale reference); sign of m^2(10) - m^2(6) for the cutoff-form loop:")
signs = []
for r in [1e-3, 1e-2, 0.1, 0.3, 1, 3, 10, 100, 1e3]:
    for vscale in (0.02, 0.2):
        v1, v2 = vscale * np.sqrt(r), vscale / np.sqrt(r)
        u1 = np.array([g[0], -g[1], 0.0]); u2 = np.array([0.0, g[1], -g[2]])
        M2 = v1 ** 2 * np.outer(u1, u1) + v2 ** 2 * np.outer(u2, u2)
        w, E = np.linalg.eigh(M2)
        diff = sum(2 * g[1] * g[2] * E[1, i] * E[2, i] * I_loop(np.sqrt(max(w[i], 0))) for i in range(3))
        e2e3 = [E[1, i] * E[2, i] for i in range(3)]
        signs.append(diff > 0)
        print(f"       v1/v2 = {r:7.0e}, scale {vscale}: masses {np.sqrt(np.clip(w, 0, None))}, e2*e3 per state "
              f"{np.round(e2e3, 3)}, m2(10) - m2(6) = {diff:+.3e}")
print(f"     the decuplet is heavier (sextet lighter) at {sum(signs)} of {len(signs)} grid points")
# general argument check: the heavier massive eigenstate never carries e2*e3 > 0 while the lighter carries < 0?
bad = 0
for _ in range(20000):
    gg = rng.uniform(0.2, 2, size=3)
    v1, v2 = np.exp(rng.uniform(-6, 2, size=2))
    u1 = np.array([gg[0], -gg[1], 0.0]); u2 = np.array([0.0, gg[1], -gg[2]])
    w, E = np.linalg.eigh(v1 ** 2 * np.outer(u1, u1) + v2 ** 2 * np.outer(u2, u2))
    heavy = E[1, 2] * E[2, 2]
    bad += heavy > 1e-12
print(f"     random couplings and vevs (2e4): heaviest eigenstate with e2*e3 > 0 in {bad} cases "
      "(if never, the sign holds for EVERY decreasing loop function)")

# ---------------------------------------------------------------- K10, vectors at D5 and KB
def vec_masses(v):
    n = len(GEN)
    M = np.array([[np.vdot(v, (GEN[a] @ GEN[b] + GEN[b] @ GEN[a]) @ v).real for b in range(n)] for a in range(n)])
    return np.linalg.eigvalsh(M)


print("\nrc4  K10: vector mass^2 spectra (g = 1, |Delta| = 1; L = |D Delta|^2, m^2_ab = Delta^dag {T_a,T_b} Delta)")
TV = {}
for n in ("D5", "KB", "CB", "KBr", "R2"):
    ev = vec_masses(CONF[n])
    TV[n] = (ev.sum(), (ev ** 2).sum())
    nz = np.round(ev[ev > 1e-9], 4)
    print(f"     {n:4s} Tr m^2 = {ev.sum():.4f}  Tr m^4 = {(ev**2).sum():.4f}  massive spectrum {nz}")
assert abs(TV["D5"][1] - 33) < 1e-9 and abs(TV["KB"][1] - 15) < 1e-9

# ROT's E: rank-one orbit of the 8x8 symmetric arena H = h h^T, h in C^4 (x) C^2 (colour (x) SU(2)_R doublet)
from rc_common import su4_basis_orthonormal  # noqa: E402
T4 = su4_basis_orthonormal()
s = [np.array([[0, 1], [1, 0]], complex) / 2, np.array([[0, -1j], [1j, 0]], complex) / 2,
     np.array([[1, 0], [0, -1]], complex) / 2]
G8 = [np.kron(t, np.eye(2)) for t in T4] + [np.kron(np.eye(4), x) for x in s]


def arena_masses(H):
    """vector mass^2 for a symmetric 8x8 H with |H|_F = 1, generators acting as T H + H T^T."""
    act = [(T @ H + H @ T.T).reshape(64) for T in G8]
    M = np.array([[2 * np.vdot(a, b).real for b in act] for a in act])
    return np.linalg.eigvalsh(M)


e4 = np.eye(4)[3]; e3 = np.eye(4)[2]; u1 = np.array([1, 0], complex); u2 = np.array([0, 1], complex)
cases = {
    "D5 (h = e4 u1)": np.outer(np.kron(e4, u1), np.kron(e4, u1)),
    "ROT's E (h = (e3 u1 + e4 u2)/sqrt2)": np.outer(np.kron(e3, u1) + np.kron(e4, u2), np.kron(e3, u1) + np.kron(e4, u2)),
    "KB (H = I4 (x) u1 u1^T / 2)": np.kron(np.eye(4) / 2, np.outer(u1, u1)),
}
print("\nrc4  the 8x8 arena (10,1,3)+(6,1,1): Tr m^2 and Tr m^4 at |H| = 1, and the (6,1,1) fraction delta")
for n, H in cases.items():
    H = H / np.linalg.norm(H)
    ev = arena_masses(H)
    Hs = H.reshape(4, 2, 4, 2)
    six = 0.5 * (Hs - Hs.transpose(2, 1, 0, 3))          # antisymmetric in colour (and then in SU(2)): the (6,1,1)
    delta = np.linalg.norm(six) ** 2
    print(f"     {n:38s} Tr m^2 = {ev.sum():.4f}  Tr m^4 = {(ev**2).sum():.4f}  ratio Tr m^4/(Tr m^2)^2 = "
          f"{(ev**2).sum()/ev.sum()**2:.5f}  delta = {delta:.3f}")
print("     ROT's table (units w^2 with |H|^2 = 1/8): D5 13/8, 33/64; E 11/8, 15/64 -> ratios 33/169 = 0.19527 and")
print("     15/121 = 0.12397. KB's ratio is 15/169 = 0.08876. E and KB share Tr m^4 = 15 (at |H| = 1) by coincidence only:")
print("     E has Tr m^2 = 11 and a quarter of its norm in the (6,1,1); KB is a pure (10,1,3) state with Tr m^2 = 13.")

# ---------------------------------------------------------------- K10 Majorana and the threshold
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
eps = np.array([[0, 1], [-1, 0]], complex)


def maj(A, t):
    return np.kron(A, sum(t[m] * sig[m] @ eps for m in range(3)))


tC = np.array([1, 1j, 0]) / np.sqrt(2)       # Cartesian isotropic (as in hg_checks)
tR = np.array([0, 0, 1.0])
for n, (A, t) in {"D5": (np.outer(e4, e4), tC), "KB": (np.eye(4) / 2, tC), "CB": (np.outer(e4, e4), tR)}.items():
    sv = np.linalg.svd(maj(A.astype(complex), t), compute_uv=False)
    print(f"     Majorana singular values per family, coefficient-1 convention, {n}: {np.round(sv[sv > 1e-9], 4)}; "
          f"sum m^2 = {np.sum(sv**2):.3f}, sum m^4 = {np.sum(sv**4):.3f}, ratio {np.sum(sv**4)/np.sum(sv**2)**2:.3f}")
dV = 33 - 15
print("\nrc4  threshold for D5 below KB in V1 ~ -(L/64pi^2)[3 sum m_V^4 - 2 sum_Maj m_F^4], per family dF = sum m_F^4(D5-KB):")
for conv, dF in (("f defined by m_N(D5) = f |Delta| (hg_checks' effective convention)", 0.75),
                 ("f the coefficient of Delta_m psi^T sigma_m eps psi (m_N(D5) = sqrt2 f |Delta|)", 3.0)):
    for nfam in (1, 3):
        thr = (3 * dV / (2 * nfam * dF)) ** 0.25
        print(f"     {conv}; {nfam} famil{'y' if nfam == 1 else 'ies'}: f < {thr:.3f} g")
print("     record normalisation (spectral; ROT Sec. 1: m^2(W_R) = w^2/8 at D5 with w = M_N): M_N/m_WR = sqrt8, i.e.")
print(f"     f/g = {np.sqrt(8):.3f} in the first convention for ONE dominant family (rho_M = 1, Tr Y_M^dag Y_M = 8 g^2);")
print(f"     three equal families would have f/g = {np.sqrt(8/3):.3f} each.")
print("     -> with the record's one-dominant-family texture (P-H) the K10 indicator favours KB (2.83 > 2.45);")
print("        with three equal families it favours D5 (1.63 < 1.86). The note's 'f < 1.86 g' needs its convention.")
print("\nrc4  DONE")
