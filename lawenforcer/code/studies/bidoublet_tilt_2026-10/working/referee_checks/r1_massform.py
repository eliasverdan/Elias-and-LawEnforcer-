"""Referee check r1 (independent of bt_tilt.py): the bidoublet mass form at phi = 0 from the record's D_E.

Own construction in a DIFFERENT basis: within each C^16 block the index is c + 4 s (colour fast, weak slot s slow,
s = 0,1,2,3 = L1, L2, R1, R2); the 32 = particle (0..15) + antiparticle (16..31).  T embeds C^8 (index 2c + r,
colour x right slot, as in RS l.1155-1156) into the right slots s = 2 + r.  H = w hhat hhat^T (Takagi value w).
Density (Lambda = 1): S(phi) = (1/4 pi^2) sum_{lambda in spec D_E} F(lambda^2).
The full 8 x 8 real Hessian in phi is obtained by central finite differences (Richardson-extrapolated), with NO use of
divided-difference kernels, and compared with the note's prediction: eigenvalues (2/pi^2)[4F'(0) + Delta x_r^2], each
4 times, Delta = F'(w^2) - F'(0).  Also: Tr_F D_F(phi,0)^2 = 16|phi|^2, prop:doublet at D5, canonical masses.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

rng = np.random.default_rng(777001)
I4 = np.eye(4)


def A_of(phi):
    W = np.zeros((4, 4), complex)
    W[0:2, 2:4] = phi
    W[2:4, 0:2] = phi.conj().T
    return np.kron(W, I4)            # index 4 s + c


T = np.zeros((16, 8), complex)
for c in range(4):
    for r in range(2):
        T[c + 4 * (2 + r), 2 * c + r] = 1.0


def D_E(phi, H):
    A = A_of(phi)
    M = T @ H @ T.T
    return np.block([[A, M], [M.conj().T, A.conj()]])


CUTS = {
    "heat": (lambda m: np.exp(-m), lambda m: -np.exp(-m)),
    "rational": (lambda m: (1 + m) ** -2 / 6.0, lambda m: -(1 + m) ** -3 / 3.0),
}


def S(phi, H, F):
    lam = np.linalg.eigvalsh(D_E(phi, H))
    return np.sum(F(lam ** 2)) / (4 * np.pi ** 2)


BASIS = []
for l in range(2):
    for r in range(2):
        for z in (1.0, 1j):
            E = np.zeros((2, 2), complex)
            E[l, r] = z
            BASIS.append(E)


def fd_hessian(H, F, h):
    n = 8
    Hs = np.zeros((n, n))
    s0 = S(np.zeros((2, 2), complex), H, F)
    for i in range(n):
        Hs[i, i] = (S(h * BASIS[i], H, F) - 2 * s0 + S(-h * BASIS[i], H, F)) / h ** 2
        for j in range(i + 1, n):
            pp = S(h * (BASIS[i] + BASIS[j]), H, F)
            pm = S(h * (BASIS[i] - BASIS[j]), H, F)
            mp_ = S(h * (-BASIS[i] + BASIS[j]), H, F)
            mm = S(-h * (BASIS[i] + BASIS[j]), H, F)
            Hs[i, j] = Hs[j, i] = (pp - pm - mp_ + mm) / (4 * h ** 2)
    return Hs


def hessian(H, F):
    h = 4e-3
    H1 = fd_hessian(H, F, h)
    H2 = fd_hessian(H, F, h / 2)
    return (4 * H2 - H1) / 3


def schmidt(hhat):
    sv = np.linalg.svd(hhat.reshape(4, 2), compute_uv=False)
    return np.sort(sv ** 2)[::-1]


print("r1: bidoublet mass form from an independent D_E (basis c + 4s), finite-difference Hessian")
worst = 0.0
for cname, (F, Fp) in CUTS.items():
    for w in (0.05, 0.1514, 0.3, 0.8):
        for trial in range(3):
            hh = rng.normal(size=8) + 1j * rng.normal(size=8)
            hh /= np.linalg.norm(hh)
            H = w * np.outer(hh, hh)
            Hs = hessian(H, F)
            x2 = schmidt(hh)
            Delta = Fp(w ** 2) - Fp(0.0)
            pred = np.sort(np.repeat([(2 / np.pi ** 2) * (4 * Fp(0.0) + Delta * xr) for xr in x2], 4))
            ev = np.sort(np.linalg.eigvalsh(Hs))
            err = np.max(np.abs(ev - pred)) / np.max(np.abs(pred))
            worst = max(worst, err)
            # second test: the form itself equals tr[(alpha + beta rho_B) phi^dag phi] with alpha, beta from pred
            rhoB = hh.reshape(4, 2).T @ hh.reshape(4, 2).conj()     # (rho_B)_{r r'} = sum_c h_{cr} conj(h_{cr'})
            al = (2 / np.pi ** 2) * 4 * Fp(0.0) / 2
            be = (2 / np.pi ** 2) * Delta / 2
            Qm = np.zeros((8, 8))
            for i in range(8):
                for j in range(8):
                    # Hessian of tr[(al + be rho) phi^dag phi]: 2 Re tr[(al + be rho) E_i^dag E_j]
                    Qm[i, j] = 2 * np.real(np.trace((al * np.eye(2) + be * rhoB) @ BASIS[i].conj().T @ BASIS[j]))
            ferr = np.max(np.abs(Qm - Hs)) / np.max(np.abs(Hs))
            if trial == 0:
                print(f"  [{cname:8s}] w = {w:6.4f}  Schmidt x^2 = ({x2[0]:.4f}, {x2[1]:.4f})  eig rel err {err:.1e}"
                      f"  full-form rel err {ferr:.1e}")
            worst = max(worst, ferr)
print(f"  worst relative error over 24 random rank-one H (eigenvalues and full form): {worst:.2e}")
print(f"  RESULT: {'PASS' if worst < 1e-6 else 'FAIL'} (finite-difference accuracy ~1e-8 expected)")

# Tr_F D_F(phi, 0)^2 = 16 |phi|^2
errs = []
for _ in range(5):
    phi = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    D = D_E(phi, np.zeros((8, 8), complex))
    errs.append(abs(np.trace(D @ D).real - 16 * np.sum(np.abs(phi) ** 2)) / (16 * np.sum(np.abs(phi) ** 2)))
print(f"  Tr_F D_F(phi,0)^2 = 16|phi|^2: max rel err {max(errs):.1e} -> Z = (f0/8pi^2)*16 = 2 f0/pi^2")

# prop:doublet at D5 (hhat = e_lepton x e_up, C^8 index 2*3 + 0 = 6), heat kernel, w = 0.8
F, Fp = CUTS["heat"]
w = 0.8
hD = np.zeros(8, complex); hD[6] = 1.0
Hs = hessian(w * np.outer(hD, hD), F)
up = [i for i in range(8) if (i // 2) % 2 == 0]     # BASIS index i = 4 l + 2 r + z  -> r = (i // 2) % 2
dn = [i for i in range(8) if (i // 2) % 2 == 1]
cu = np.linalg.eigvalsh(Hs[np.ix_(up, up)]) / 2
cd = np.linalg.eigvalsh(Hs[np.ix_(dn, dn)]) / 2
mix = np.max(np.abs(Hs[np.ix_(up, dn)]))
pred_split = (1 / np.pi ** 2) * (1 - np.exp(-w ** 2))     # (Lambda^2/pi^2) int_0^{w^2} e^{-v} dv
print(f"  prop:doublet at D5 (w = 0.8): c_up = {cu.round(8)}, c_dn = {cd.round(8)}, up-down mixing {mix:.1e}")
print(f"    c_up - c_dn = {cu.mean() - cd.mean():.10f}  vs (1/pi^2) int_0^w^2 f = {pred_split:.10f}"
      f"  (rel diff {abs(cu.mean() - cd.mean() - pred_split) / pred_split:.1e})")
# times 4 pi^2 -> the non-additive referee's T6 units (Hessian of sum F, i.e. 2c x 4 pi^2)
print(f"    Hessian x 4pi^2 (T6 units): up {2 * 4 * np.pi ** 2 * cu.mean():.4f}, down {2 * 4 * np.pi ** 2 * cd.mean():.4f}"
      f"  (non-additive referee T6: -28.2183, -32.0000)")
# canonical masses: m^2 = c / Z, Z = 2 f0 / pi^2 (f0 = 1)
Z = 2 / np.pi ** 2
s_w = (1 - np.exp(-w ** 2)) / 2
print(f"    canonical m_up^2 - m_dn^2 = {(cu.mean() - cd.mean()) / Z:.10f}  vs s(w) = (1 - e^(-w^2))/2 = {s_w:.10f}")
print(f"    canonical base mass m_dn^2 = {cd.mean() / Z:.10f}  vs -2 f2/f0 = -2")
