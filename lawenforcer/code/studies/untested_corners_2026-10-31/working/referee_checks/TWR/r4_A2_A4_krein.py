"""r4_A2_A4_krein.py -- referee checks of A2 (rho-adjoint), A4 (twisted fermionic form) and the record's Krein pairing,
in the referee's own basis (r_common.py; R = gamma^4 (x) 1, so the "time" component is xi_4).
Run: python r4_A2_A4_krein.py > r4_A2_A4_krein_output.txt
"""
import numpy as np
from scipy.special import exp1
from r_common import *

rng = np.random.default_rng(777004)


def DA(xi, Hp, Hm):
    return np.kron(slash(xi), np.eye(NF)) + np.kron(PS_p, DmajF(Hp)) - np.kron(PS_m, DmajF(Hm))


Xp = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)); Xm = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
Hp, Hm = 0.3 * comp(Xp), 0.3 * comp(Xm)
H, Dl = (Hp + Hm) / 2, (Hp - Hm) / 2
xi = rng.normal(size=4)

# ---------------- A2: spectrum of D^+ D, D^+ = R D^dag R
D0 = DA(xi, Hp, Hp)          # Delta = 0, H = Hp
lam = np.linalg.eigvals(Rop @ D0.conj().T @ Rop @ D0)
d = np.linalg.eigvalsh(DmajF(Hp))
w = np.sqrt(xi[0] ** 2 + xi[1] ** 2 + xi[2] ** 2 + d ** 2)
pred = np.concatenate([(xi[3] + 1j * w) ** 2, (xi[3] - 1j * w) ** 2] * 2)
match = max(np.min(np.abs(lam[:, None] - pred[None, :]), axis=1).max(), np.min(np.abs(pred[:, None] - lam[None, :]), axis=1).max())
print(f'A2 spectrum (Delta = 0): eig(D^+ D) vs (xi_4 +- i sqrt(|xi_perp|^2 + d^2))^2: max mismatch {match:.1e}; '
      f'max |Im lambda| = {np.max(np.abs(lam.imag)):.3f} (complex); D^+ D normal? {np.allclose((Rop @ D0.conj().T @ Rop @ D0) @ (Rop @ D0.conj().T @ Rop @ D0).conj().T, (Rop @ D0.conj().T @ Rop @ D0).conj().T @ (Rop @ D0.conj().T @ Rop @ D0))}')
D1 = DA(xi, Hp, Hm)
lam1 = np.linalg.eigvals(Rop @ D1.conj().T @ Rop @ D1)
print(f'A2 spectrum (Delta != 0, informative): max |Im lambda| = {np.max(np.abs(lam1.imag)):.3f}, min Re lambda = {np.min(lam1.real):.3f}')
grow = []
for k in (1.0, 2.0, 3.0, 4.0, 5.0):
    Dk = DA(np.array([k, 0, 0, 0.0]), Hp, Hp)
    lk = np.linalg.eigvals(Rop @ Dk.conj().T @ Rop @ Dk)
    grow.append(abs(np.sum(np.exp(-lk))))
print(f'A2, f = e^-u: |tr f(D^+ D)| at xi = (k,0,0,0) (spatial), k = 1..5: {[f"{g:.3e}" for g in grow]}; '
      f'ratio to e^(k^2): {[f"{g / np.exp(k * k):.3f}" for g, k in zip(grow, (1, 2, 3, 4, 5))]} (unbounded: e^-D^+D not trace class)')
# pow3: 1 + lambda vanishes on the shell xi_4 = 0, |xi_perp|^2 = 1 - d^2 (d an eigenvalue of D(H), |d| < 1)
Hsm = 0.3 * Hp / np.linalg.norm(Hp)            # small field so that some |d| < 1 is nonzero
d_s = np.linalg.eigvalsh(DmajF(Hsm))
dsmall = float(np.max(d_s))
kshell = np.sqrt(1 - dsmall ** 2)
Dk = DA(np.array([kshell, 0, 0, 0.0]), Hsm, Hsm)
lk = np.linalg.eigvals(Rop @ Dk.conj().T @ Rop @ Dk)
print(f'A2, f = (1+u)^-3: at xi = (sqrt(1 - d^2), 0, 0, 0) with d = {dsmall:.4f}: min |1 + lambda| = {np.min(np.abs(1 + lk)):.1e} '
      f'(f(D^+D) does not exist there)')
# non-integrability: near the pole, with z = xi_4 + i(w - 1), the two branches give 2 Re[(2 i z)^-3]-type terms (d = 0)
for eps in (1e-1, 1e-2, 1e-3):
    rr = np.geomspace(eps, 0.2, 400); th = np.linspace(0, 2 * np.pi, 721)[:-1]
    R_, TH = np.meshgrid(rr, th, indexing='ij')
    z = R_ * np.exp(1j * TH)
    x4, wv = z.real, 1 + z.imag
    val = 2 * np.real((1 + (x4 + 1j * wv) ** 2) ** -3.0)
    dA = R_ * np.gradient(rr)[:, None] * (2 * np.pi / 720)
    print(f'  pow3 pole, annulus eps < |z| < 0.2 in the (xi_4, |xi_perp|) plane, eps = {eps:g}: int |tr f| dA = '
          f'{np.sum(np.abs(val) * dA):.3e}, int tr f dA = {np.sum(val * dA):+.3e} (absolute integral ~ 1/eps: not Lebesgue '
          f'integrable; the signed one cancels only under a symmetric principal-value choice)')

# ---------------- A4: K = P_-R R D_A P_R on H_R
PR, PmR = (np.eye(NT) + Rop) / 2, (np.eye(NT) - Rop) / 2
K = PmR @ Rop @ D1 @ PR
xi2 = xi.copy(); xi2[3] += 2.3
Xq = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
K2 = PmR @ Rop @ DA(xi2, Hp + 0.7 * comp(Xq), Hm - 0.7 * comp(Xq)) @ PR       # same H, other Delta, other xi_4
svK = np.sort(np.linalg.svd(K, compute_uv=False))[::-1][:64]
dH = np.linalg.eigvalsh(DmajF(H))
predK = np.sort(np.sqrt(xi[0] ** 2 + xi[1] ** 2 + xi[2] ** 2 + np.concatenate([dH, dH]) ** 2))[::-1]
print(f'A4: J maps H_R to H_-R: {np.allclose(Jop(PR), PmR)}; K independent of xi_4 and of Delta: {np.allclose(K, K2)}; '
      f'singular values^2 = |xi_perp|^2 + d^2 (d in spec D(H)): {np.allclose(svK, predK)}')
# convexity of the 3D density for completely monotone f, including the log-det regularisation f = E_1 (fermion determinant)
kk = np.linspace(0, 12, 6001)[1:]
for lab, f in [('e^-u', lambda u: np.exp(-u)), ('(1+u)^-3', lambda u: (1 + u) ** -3.0), ('E_1(u + 0.1) [log-det reg.]', lambda u: exp1(u + 0.1))]:
    mm = np.linspace(0, 2, 81)
    F3 = np.array([np.trapezoid(4 * np.pi * kk ** 2 * (f(kk ** 2 + m) - f(kk ** 2)), kk) for m in mm])
    conv = np.min(np.diff(F3, 2))
    vals = {}
    for nm, Hh in [('D5', H_D5), ('cone spread', H_SP), ('S8', H_S8)]:
        s = np.sqrt(0.3) * np.linalg.svd(Hh / np.linalg.norm(Hh), compute_uv=False)
        vals[nm] = float(np.sum(np.interp(s ** 2, mm, F3)))
    print(f'  A4 density F3 for f = {lab:28s}: min second difference {conv:+.2e} (convex if > 0); M = 0.3: ' +
          ', '.join(f'{k_} {v:.5e}' for k_, v in vals.items()) + f' -> rank one the {"MAX" if vals["D5"] > max(vals["cone spread"], vals["S8"]) else "min"}')

# ---------------- the record's Krein pairing (KS F_K1: B = -A^dag): exact constant-field A1 density
A = rng.normal(size=(NF, NF)) + 1j * rng.normal(size=(NF, NF))
odd = (np.abs(np.diag(gF))[:, None] > 0) & (np.diag(gF)[:, None] * np.diag(gF)[None, :] < 0)
A = A * odd                                   # gamma_F-odd, non-Hermitian
DK = np.kron(slash(xi), np.eye(NF)) + np.kron(PS_p, A) - np.kron(PS_m, A.conj().T)
DKK = DK.conj().T @ DK
pred = np.dot(xi, xi) * np.eye(NT) + np.kron(PS_p, A.conj().T @ A) + np.kron(PS_m, A @ A.conj().T)
print(f'Krein pairing (B = -A^dag): D^dag D = |xi|^2 + PS+ (x) A^dag A + PS- (x) A A^dag exactly: {np.allclose(DKK, pred)} '
      f'(no first-order term); so Tr f(D^dag D) = sum over singular values of A of RS lem:density -> prop:schur, rank one the '
      f'fixed-norm MAX for completely monotone f, at every M (exact, not only a4)')
