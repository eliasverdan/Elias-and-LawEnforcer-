"""Referee check C1 (18 Oct 2026): Fact 1 of the non-additive scoping note, and where it fails.

Builds the restatement's finite Dirac operator D_E(phi, H) (RS l.1140-1165):
  H_F = C^16 (particles) + C^16 (antiparticles), C^16 = C^4 (colour) x C^4 (weak slots L1, L2, R1, R2),
  A = 1_4 x [[0, phi], [phi^dag, 0]], M = T H T^T, D_E = [[A, M], [M^dag, conj(A)]].
Colour index 3 is the lepton colour e_4; weak R1 is the T3R = +1/2 slot (up), R2 the T3R = -1/2 slot (down).

Tests
  T1  phi = 0: spec D_E = {+-sigma_k} + 16 zeros (sigma = Takagi values = singular values of H).
  T2  phi = 0: spectrum invariant under H -> U H U^T, U random in U(8).
  T3  phi = 0: D5 (w e_nu e_nu^T) and an entangled rank-one point h h^T with |h|^2 = w have equal spectra.
  T4  quaternionic phi (phi = v u, u in SU(2)): spectrum still U(8)-invariant (compensating U(8)_L).
  T5  complex non-quaternionic phi (up doublet only): D5 and the entangled point have different spectra.
  T6  second-order mass form of the bidoublet phi (8 real components) from S = Tr F(D_E^2), F(m) = exp(-m):
      D5 splits up/down by 8 (1 - e^{-w^2}) (= prop:doublet's c_up - c_down in these units); the entangled
      rank-one point does not split.
  T7  full Dirac menu: the LR block a general 8x8 complex Sigma = (1,2,2) + (15,2,2) (128 real parameters).
      Its mass-form spectrum is the same at D5 and at the entangled point (U(8)_L x U(8)_R invariance of the menu),
      whereas the colour-universal (1,2,2) restriction (T6) is not.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

rng = np.random.default_rng(20261018)
PASS = []


def check(name, ok, detail):
    PASS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def idx16(c, w):
    return 4 * c + w


def T_embed():
    T = np.zeros((16, 8), dtype=complex)
    for c in range(4):
        for r in range(2):
            T[idx16(c, 2 + r), 2 * c + r] = 1.0
    return T


T = T_embed()


def A_from_LR(B):
    """B: 8x8 complex map from R slots (C^4 x C^2_R) to L slots (C^4 x C^2_L). Returns the 16x16 particle block."""
    A = np.zeros((16, 16), dtype=complex)
    for c1 in range(4):
        for l in range(2):
            for c2 in range(4):
                for r in range(2):
                    A[idx16(c1, l), idx16(c2, 2 + r)] = B[2 * c1 + l, 2 * c2 + r]
    return A + A.conj().T


def B_from_phi(phi):
    return np.kron(np.eye(4), phi)  # colour-universal bidoublet: 1_4 x phi (index 2c + weak)


def D_E(B, H):
    A = A_from_LR(B)
    M = T @ H @ T.T
    D = np.zeros((32, 32), dtype=complex)
    D[:16, :16] = A
    D[:16, 16:] = M
    D[16:, :16] = M.conj().T
    D[16:, 16:] = A.conj()
    return D


def spec(D):
    return np.sort(np.linalg.eigvalsh(D))


def rand_sym(n=8):
    X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (X + X.T) / 2


def rand_unitary(n):
    X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(X)
    return Q * (np.diag(R) / np.abs(np.diag(R)))


Z2 = np.zeros((2, 2), dtype=complex)

# T1
H = rand_sym()
sig = np.linalg.svd(H, compute_uv=False)
target = np.sort(np.concatenate([sig, -sig, np.zeros(16)]))
err = np.max(np.abs(spec(D_E(np.zeros((8, 8), complex), H)) - target))
check("T1 spec(D_E(0,H)) = +-Takagi + 16 zeros", err < 1e-12, f"max error {err:.2e}")

# T2
errs = []
for _ in range(20):
    U = rand_unitary(8)
    errs.append(np.max(np.abs(spec(D_E(np.zeros((8, 8), complex), U @ H @ U.T)) - spec(D_E(np.zeros((8, 8), complex), H)))))
check("T2 U(8) invariance at phi = 0 (20 random U)", max(errs) < 1e-12, f"max error {max(errs):.2e}")

# D5 and entangled rank-one points with the same Takagi value w
w = 0.8
e = np.zeros(8, complex); e[2 * 3 + 0] = 1.0           # e_4 (lepton colour) x e_up
H_D5 = w * np.outer(e, e)
h = np.zeros(8, complex); h[2 * 0 + 0] = 1.0; h[2 * 1 + 1] = 1.0   # (e_1 x up + e_2 x down)/sqrt2
h *= np.sqrt(w) / np.linalg.norm(h)
H_E = np.outer(h, h)
check("T3a same Takagi values", np.allclose(np.linalg.svd(H_D5, compute_uv=False), np.linalg.svd(H_E, compute_uv=False)), "")
err = np.max(np.abs(spec(D_E(np.zeros((8, 8), complex), H_D5)) - spec(D_E(np.zeros((8, 8), complex), H_E))))
check("T3b phi = 0: D5 and entangled rank-one isospectral", err < 1e-12, f"max error {err:.2e}")

# T4 quaternionic phi
v = 0.3
u = rand_unitary(2); u = u / np.sqrt(np.linalg.det(u))
phiq = v * u
errs = []
for _ in range(20):
    U = rand_unitary(8)
    errs.append(np.max(np.abs(spec(D_E(B_from_phi(phiq), U @ H @ U.T)) - spec(D_E(B_from_phi(phiq), H)))))
errDE = np.max(np.abs(spec(D_E(B_from_phi(phiq), H_D5)) - spec(D_E(B_from_phi(phiq), H_E))))
check("T4 quaternionic phi keeps U(8) (20 random U; D5 vs entangled)", max(errs) < 1e-11 and errDE < 1e-11,
      f"max error {max(errs):.2e}; D5 vs E {errDE:.2e}")

# T5 complex phi: up doublet only (column R1 = up)
phic = np.array([[v, 0], [0, 0]], dtype=complex)
dif = np.max(np.abs(spec(D_E(B_from_phi(phic), H_D5)) - spec(D_E(B_from_phi(phic), H_E))))
check("T5 non-quaternionic phi breaks U(8): D5 vs entangled spectra differ", dif > 1e-3, f"max difference {dif:.4f}")


# T6, T7: Hessian of S = Tr g(D), g(x) = exp(-x^2) (= F(D^2), F(m) = e^{-m}), in the LR-block parameters at B = 0
def g1(x):
    return -2 * x * np.exp(-x ** 2)


def g2(x):
    return (4 * x ** 2 - 2) * np.exp(-x ** 2)


def dd_g1(lam):
    L1, L2 = np.meshgrid(lam, lam, indexing="ij")
    with np.errstate(divide="ignore", invalid="ignore"):
        out = (g1(L1) - g1(L2)) / (L1 - L2)
    diag = np.abs(L1 - L2) < 1e-9
    out[diag] = g2(((L1 + L2) / 2)[diag])
    return out


def hessian_LR(H, basis):
    D0 = D_E(np.zeros((8, 8), complex), H)
    lam, Vec = np.linalg.eigh(D0)
    K = dd_g1(lam)
    Bs = [Vec.conj().T @ D_E(Bk, np.zeros((8, 8), complex)) @ Vec for Bk in basis]  # A-part only, in eigenbasis
    n = len(basis)
    Hs = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            val = np.real(np.sum(K * Bs[i] * Bs[j].T))
            Hs[i, j] = Hs[j, i] = val
    return Hs


def phi_basis():
    out = []
    for a in range(2):
        for b in range(2):
            for z in (1.0, 1j):
                P = np.zeros((2, 2), complex); P[a, b] = z
                out.append(B_from_phi(P))
    return out


def full_basis():
    out = []
    for a in range(8):
        for b in range(8):
            for z in (1.0, 1j):
                P = np.zeros((8, 8), complex); P[a, b] = z
                out.append(P)
    return out


# finite-difference cross-check of the analytic Hessian on one entry
def S_of(B, H):
    lam = np.linalg.eigvalsh(D_E(B, H))
    return np.sum(np.exp(-lam ** 2))


pb = phi_basis()
Hd5 = hessian_LR(H_D5, pb)
eps = 1e-4
fd = (S_of(eps * pb[0], H_D5) - 2 * S_of(0 * pb[0], H_D5) + S_of(-eps * pb[0], H_D5)) / eps ** 2
check("T6a analytic Hessian = finite difference (one entry)", abs(fd - Hd5[0, 0]) < 1e-5, f"{Hd5[0,0]:.8f} vs {fd:.8f}")
ev_d5 = np.sort(np.linalg.eigvalsh(Hd5))
ev_e = np.sort(np.linalg.eigvalsh(hessian_LR(H_E, pb)))
# up column = phi[:,0] entries: basis order (a,b,z): b = 0 is the up column
up_idx = [k for k in range(8) if (k // 2) % 2 == 0]
dn_idx = [k for k in range(8) if (k // 2) % 2 == 1]
split = np.mean(np.diag(Hd5)[up_idx]) - np.mean(np.diag(Hd5)[dn_idx])
pred = 8 * (1 - np.exp(-w ** 2))
check("T6b D5: up-down split of the bidoublet mass form = 8(1 - e^{-w^2}) (prop:doublet)",
      abs(abs(split) - pred) < 1e-8, f"split {split:.8f}, predicted magnitude {pred:.8f}")
print("     D5 bidoublet mass-form eigenvalues:", np.round(ev_d5, 6))
print("     entangled rank-one eigenvalues:   ", np.round(ev_e, 6))
check("T6c entangled rank-one: no up-down split, spectrum differs from D5", np.max(np.abs(ev_d5 - ev_e)) > 1e-3,
      f"max difference {np.max(np.abs(ev_d5 - ev_e)):.6f}")

fb = full_basis()
evf_d5 = np.sort(np.linalg.eigvalsh(hessian_LR(H_D5, fb)))
evf_e = np.sort(np.linalg.eigvalsh(hessian_LR(H_E, fb)))
U = rand_unitary(8)
evf_r = np.sort(np.linalg.eigvalsh(hessian_LR(U @ H @ U.T, fb)))
evf_h = np.sort(np.linalg.eigvalsh(hessian_LR(H, fb)))
check("T7 full LR menu (128 real): mass-form spectrum equal at D5 and entangled; U(8)-invariant for random H",
      np.max(np.abs(evf_d5 - evf_e)) < 1e-10 and np.max(np.abs(evf_r - evf_h)) < 1e-10,
      f"D5 vs E {np.max(np.abs(evf_d5 - evf_e)):.2e}; random H vs U H U^T {np.max(np.abs(evf_r - evf_h)):.2e}")

print(f"\n{sum(PASS)}/{len(PASS)} checks passed")
