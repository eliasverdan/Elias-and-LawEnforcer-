"""Second referee, rc6c2: what is K11's non-D5 global minimiser (V_D = 0.250, s = 0)?

Candidate LK (closed form, rc6_common.locked_rank2): colour rank two in the (e3, e4) block, Sym^2(C^2) = the triplet of
the colour SU(2)_34, locked to the SU(2)_R triplet: LK = sum_m tau_m^(34) (x) e_m, the singlet of diag(SU(2)_34 x SU(2)_R).
Checks: (1) its invariants equal those of rc6c's numerical minimiser; (2) the stabiliser is su(2)_12 + su(2)_diag (dim 6);
(3) charge and colour; (4) it is the (10,1,3) projection of ROT's point E (h = (e3 u1 + e4 u2)/sqrt2, H = h h^T in the
8x8 arena), i.e. a state the record already has; (5) pairwise threshold D5 vs LK in the K11 indicator.
"""
import numpy as np
import rc6_common as C

np.set_printoptions(precision=5, suppress=True)
LK = C.locked_rank2()
num = np.load("rc6c_minimiser_x1_s0.npy")


def inv(psi):
    t = C.table(psi)
    vs = np.sort(np.linalg.eigvalsh(C.vector_m2(psi)))[::-1]
    ms = np.sort(C.majorana_sv(psi))[::-1]
    k, g = C.colour_gram_spectrum(psi)
    hs = np.sort(np.linalg.eigvalsh(C.scalar_hessian(psi)))[::-1]
    return t, vs, ms, k, g, hs


print("rc6c2 (1) invariants: LK (closed form) against rc6c's numerical minimiser at x = 1, s = 0")
a, b = inv(LK), inv(num)
for k in ("VD", "TV", "SF", "TS", "B2"):
    print(f"      {k:3s}: LK {a[0][k]:.6f}   minimiser {b[0][k]:.6f}")
for lab, i in (("vector m^2 spectrum", 1), ("Majorana singular values", 2), ("colour Gram spectrum", 3),
               ("triplet Gram spectrum", 4), ("scalar Hessian spectrum", 5)):
    print(f"      {lab:26s} max |LK - minimiser| = {np.max(np.abs(a[i] - b[i])):.1e}")
print(f"      exact values: V_D = 1/4, Tr m_V^4 = 73/3 = {73 / 3:.6f}, S_F = 7/12 = {7 / 12:.6f}, Tr m_S^4 = 127/3 = {127 / 3:.6f}")

print("\nrc6c2 (2) stabiliser of LK")
d, ker, sv = C.stabiliser(LK)
print(f"      dim = {d}; smallest singular values {sv[:8]}")
# check: su(2)_12 (colour generators supported on e1, e2) and the diagonal su(2)
T4s = C.T4
def colour_coeffs(M4):
    return np.array([2 * np.real(np.trace(T @ M4)) for T in T4s])          # coefficients in the T4 basis
s = [np.array([[0, 1], [1, 0]], complex) / 2, np.array([[0, -1j], [1j, 0]], complex) / 2,
     np.array([[1, 0], [0, -1]], complex) / 2]
ok12, okdiag = [], []
for k in range(3):
    M12 = np.zeros((4, 4), complex); M12[:2, :2] = s[k]
    c = np.concatenate([colour_coeffs(M12), np.zeros(3)])
    X = np.einsum('a,aij->ij', c, C.GEN)
    ok12.append(np.linalg.norm(X @ C.to_complex(LK)))
    M34 = np.zeros((4, 4), complex); M34[2:, 2:] = C._sd[k]
    cR = np.zeros(3); cR[k] = 1.0
    c = np.concatenate([colour_coeffs(M34), cR])
    X = np.einsum('a,aij->ij', c, C.GEN)
    okdiag.append(np.linalg.norm(X @ C.to_complex(LK)))
print(f"      |X LK| for su(2)_12 generators {np.round(ok12, 12)}; for diag(su(2)_34 + su(2)_R) {np.round(okdiag, 12)}")

print("\nrc6c2 (3) charge and colour")
ct, d = C.charge_test(LK, ntry=60)
print(f"      min spectral distance of a G-conjugate of Q = T3R + (B-L)/2 inside the stabiliser: {ct:.3e}"
      f" -> {'charge kept' if ct < 1e-8 else 'charge BROKEN'}")
print(f"      stabiliser su(2)+su(2) (dim {d}) contains no su(3): colour BROKEN (SU(4) x SU(2)_R -> SU(2)_12 x SU(2)_diag)")
d5ct, _ = C.charge_test(C.ORB["D5"], ntry=10)
print(f"      control: D5 gives {d5ct:.1e} (charge kept)")

print("\nrc6c2 (4) LK as the (10,1,3) part of ROT's point E")
# h in C^4 (x) C^2 (doublet of SU(2)_R with generators _sd); H = h h^T (8x8 symmetric); project onto
# Sym^2(C^4) (x) Sym^2(C^2) and map the SU(2) symmetric 2x2 part to the triplet with the intertwiner TAU.
e = np.eye(4); u = np.eye(2)
for lab, h in (("E: (e3 u1 + e4 u2)/sqrt2", (np.kron(e[2], u[0]) + np.kron(e[3], u[1])) / np.sqrt(2)),
               ("E': (e3 u2 - e4 u1)/sqrt2", (np.kron(e[2], u[1]) - np.kron(e[3], u[0])) / np.sqrt(2)),
               ("D5 check: e4 u1", np.kron(e[3], u[0]))):
    H = np.outer(h, h).reshape(4, 2, 4, 2)                       # H[i,a,j,b]
    Hs = 0.25 * (H + H.transpose(2, 1, 0, 3) + H.transpose(0, 3, 2, 1) + H.transpose(2, 3, 0, 1))
    frac10 = np.linalg.norm(Hs) ** 2 / np.linalg.norm(H) ** 2
    # coordinates: H_s[i,a,j,b] = sum_m S_m[i,j] tau_m[a,b]  -> solve for S_m by least squares on the tau's
    Tm = C.TAU.reshape(3, 4)                                     # (m, ab)
    Hmat = Hs.transpose(0, 2, 1, 3).reshape(16, 4)               # (ij, ab)
    Sm = np.linalg.lstsq(Tm.T, Hmat.T, rcond=None)[0]            # (m, ij)
    resid = np.linalg.norm(Tm.T @ Sm - Hmat.T)
    v = sum(np.kron(C.colour_of(Sm[m].reshape(4, 4)), np.eye(3)[m]) for m in range(3))
    v = v / np.linalg.norm(v)
    psi = np.concatenate([v.real, v.imag])
    t = C.table(psi)
    print(f"      {lab}: (10,1,3) fraction of |H|^2 {frac10:.3f}; fit residual {resid:.1e}; V_D {t['VD']:.4f}, "
          f"TrV4 {t['TV']:.4f}, S_F {t['SF']:.4f}, TrS4 {t['TS']:.4f}, stab {C.stabiliser(psi)[0]}")

print("\nrc6c2 (5) pairwise D5 vs LK and vs KB-real in the K11 indicator (s = 0, g^2 0.5, f = g, n_f 3):")
for x in (1.0, 0.6, 0.4, 0.38, 0.37, 0.36, 0.3):
    ind = C.Indicator(x, s=0)
    d5 = ind(C.ORB["D5"])
    print(f"      x {x:.2f}: I(LK) - I(D5) = {ind(LK) - d5:+.5f};  I(KB-real) - I(D5) = {ind(C.ORB['KB-real']) - d5:+.5f}")
# exact crossing D5 = LK
from scipy.optimize import brentq
xs = brentq(lambda x: C.Indicator(x, s=0)(LK) - C.Indicator(x, s=0)(C.ORB["D5"]), 0.2, 0.6)
print(f"      D5 = LK at x* = {xs:.4f}, i.e. |B|/|dm^2| = {0.5 * np.sqrt(1 / xs - 1):.4f}")
xk = brentq(lambda x: C.Indicator(x, s=0)(C.ORB["KB-real"]) - C.Indicator(x, s=0)(C.ORB["D5"]), 0.2, 0.9)
print(f"      D5 = KB-real at x = {xk:.4f} (|B|/|dm^2| = {0.5 * np.sqrt(1 / xk - 1):.4f}): KB-real is NOT the binding competitor")
print("\nrc6c2 DONE")
