"""Referee check for S3 Prop 7.5: does V_U (U on R only, Lemma 2.1) fix P_b = D_E(1_2, 0)?
Compare with the frozen lock's action (U identically on the L and R slots of particles).
Conventions of S3 eq. (eq:DE): C^16 = C^4 (colour) x C^4 (L1,L2,R1,R2); H_F = C^16 (+) C^16."""
import numpy as np
rng = np.random.default_rng(1)

def T():
    # embed C^8 = C^4 (x) C^2 (colour x right slot) into C^16 right slots (indices 2,3 of the weak C^4)
    t = np.zeros((16, 8), complex)
    for I in range(4):
        for a in range(2):
            t[I*4 + 2 + a, I*2 + a] = 1
    return t

def DE(phi, H):
    w = np.zeros((4, 4), complex); w[:2, 2:] = phi; w[2:, :2] = phi.conj().T
    A = np.kron(np.eye(4), w)
    M = T() @ H @ T().T
    return np.block([[A, M], [M.conj().T, A.conj()]])

def V(U, on_L):
    # U acts on colour (x) slot index of R (and of L if on_L), conj on antiparticles
    P = np.eye(16, dtype=complex)
    # R block indices in C^16
    R = [I*4 + 2 + a for I in range(4) for a in range(2)]
    L = [I*4 + a for I in range(4) for a in range(2)]
    P[np.ix_(R, R)] = U
    if on_L:
        P[np.ix_(L, L)] = U
    return np.block([[P, np.zeros((16, 16))], [np.zeros((16, 16)), P.conj()]])

def haar(n):
    z = (rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)))/np.sqrt(2)
    q, r = np.linalg.qr(z); return q * (np.diag(r)/abs(np.diag(r)))

U = haar(8)
H = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); H = H + H.T
Pb = DE(np.eye(2), np.zeros((8, 8)))
for on_L in (False, True):
    Vu = V(U, on_L)
    e1 = np.linalg.norm(Vu @ DE(np.zeros((2, 2)), H) @ Vu.conj().T - DE(np.zeros((2, 2)), U @ H @ U.T))
    e2 = np.linalg.norm(Vu @ Pb @ Vu.conj().T - Pb)
    print(f"V_U acting on L too: {on_L}:  |V D_E(0,H) V* - D_E(0,UHU^T)| = {e1:.2e}   |V P_b V* - P_b| = {e2:.2e}")
