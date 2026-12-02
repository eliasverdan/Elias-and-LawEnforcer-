"""Check of the corrected group action for the unit-outsides result (referee M1, 13 Nov 2026).
The frozen lock's action: U on the colour (x) weak-slot index of both L and R (L's two weak slots identified with
R's), U-bar on the antiparticles. Checks, for Haar U in U(8) and Haar O in O(8):
  V commutes with J (swap particles/antiparticles + complex conjugation) and with gamma_F;
  V D_E(0,H) V* = D_E(0, U H U^T);  V P_b V* = P_b, P_b = D_E(1_2, 0);
  V P_a V* = P_a and V (P_a+P_b) V* = P_a+P_b for U in O(8), P_a = D_E(0, 1_8);
and, as the control, the action of S3's Lemma 2.1 (U on R only) fails to fix P_b.
Conventions of S3 eq. (eq:DE): C^16 = C^4 (colour) x C^4 (L1, L2, R1, R2); H_F = C^16 (+) C^16."""
import numpy as np

rng = np.random.default_rng(20261113)
Ridx = [I*4 + 2 + a for I in range(4) for a in range(2)]
Lidx = [I*4 + a for I in range(4) for a in range(2)]


def T():
    t = np.zeros((16, 8), complex)
    for k, r in enumerate(Ridx):
        t[r, k] = 1
    return t


def DE(phi, H):
    w = np.zeros((4, 4), complex); w[:2, 2:] = phi; w[2:, :2] = phi.conj().T
    A = np.kron(np.eye(4), w)
    M = T() @ H @ T().T
    return np.block([[A, M], [M.conj().T, A.conj()]])


def V(U, on_L):
    P = np.eye(16, dtype=complex)
    P[np.ix_(Ridx, Ridx)] = U
    if on_L:
        P[np.ix_(Lidx, Lidx)] = U
    Z = np.zeros((16, 16))
    return np.block([[P, Z], [Z, P.conj()]])


def haar(n, real=False):
    z = rng.normal(size=(n, n)) + (0 if real else 1j*rng.normal(size=(n, n)))
    q, r = np.linalg.qr(z)
    return q * (np.diag(r)/abs(np.diag(r)))


# J = swap o complex conjugation: J v = S conj(v); J V J^{-1} = S conj(V) S
S = np.block([[np.zeros((16, 16)), np.eye(16)], [np.eye(16), np.zeros((16, 16))]])
gw = np.diag([1, 1, -1, -1]).astype(complex)            # +1 on L slots, -1 on R slots
g16 = np.kron(np.eye(4), gw)
gF = np.block([[g16, np.zeros((16, 16))], [np.zeros((16, 16)), -g16]])   # +1 on L, Rbar; -1 on R, Lbar

H = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); H = H + H.T
Pb = DE(np.eye(2), np.zeros((8, 8)))
Pa = DE(np.zeros((2, 2)), np.eye(8))
worst = {}
for trial in range(20):
    U = haar(8); O = haar(8, real=True)
    Vc = V(U, True); Vo = V(O, True); V0 = V(U, False)
    checks = {
        "[V,J]": np.linalg.norm(S @ Vc.conj() @ S - Vc),
        "[V,gF]": np.linalg.norm(Vc @ gF - gF @ Vc),
        "V D_E(0,H) V* - D_E(0,UHU^T)": np.linalg.norm(Vc @ DE(np.zeros((2, 2)), H) @ Vc.conj().T
                                                         - DE(np.zeros((2, 2)), U @ H @ U.T)),
        "V P_b V* - P_b (corrected action)": np.linalg.norm(Vc @ Pb @ Vc.conj().T - Pb),
        "V P_a V* - P_a (O(8))": np.linalg.norm(Vo @ Pa @ Vo.conj().T - Pa),
        "V (P_a+P_b) V* - (P_a+P_b) (O(8))": np.linalg.norm(Vo @ (Pa + Pb) @ Vo.conj().T - (Pa + Pb)),
        "CONTROL: V P_b V* - P_b (U on R only)": np.linalg.norm(V0 @ Pb @ V0.conj().T - Pb),
    }
    for k, v in checks.items():
        worst[k] = max(worst.get(k, 0.0), v) if not k.startswith("CONTROL") else min(worst.get(k, np.inf), v)
for k, v in worst.items():
    print(f"{k:42s} {'min' if k.startswith('CONTROL') else 'max'} over 20 Haar draws: {v:.2e}")
ok = all(v < 1e-12 for k, v in worst.items() if not k.startswith("CONTROL")) and worst[
    "CONTROL: V P_b V* - P_b (U on R only)"] > 1
print("PASS" if ok else "FAIL")
