"""verify_e1.py -- agent "verifier", 28 Sep 2026 (pre-freeze check of the editor's new claim E1 = protocol_v2 sec. 2 D3).

Claim: O_1 = Tr_2(Phi^dag Sigma^a) X^a_R and O_2 (its SU(2)_R-triplet analogue), with X^a_R = Tr(Delta_R^dag T^a
Delta_R), are G_PS-invariant, U(1)_F- and U(1)_PQ-neutral; the fibre parity P (linear: Phi -> Phi^dag, Sigma ->
Sigma^dag, Delta_R <-> Delta_L, no conjugation) maps O to [O^*]_{R->L}, so a P-invariant potential c (O^R + O^L) + h.c.
leaves arg c free; at the D5 vev they give independent (1,3) and (2,4) entries of the doublet mass matrix, with
Tr_2(Phi^dag Sigma) = H_3^dag H_1 + H_2^dag H_4 (H_1 = i s2 phi_1^*, H_2 = phi_2, likewise H_3, H_4 for Sigma^15).
Checked numerically on explicit tensors. Nothing is written except stdout.
"""
import sys, pathlib, math
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'scripts'))
import pt_engine  # noqa: E402,F401
import numpy as np  # noqa: E402
from scipy.linalg import expm  # noqa: E402

rng = np.random.default_rng(20260928)


def su_n_gens(n):
    G = []
    for i in range(n):
        for j in range(i + 1, n):
            M = np.zeros((n, n), complex); M[i, j] = M[j, i] = 0.5; G.append(M)
            M = np.zeros((n, n), complex); M[i, j] = -0.5j; M[j, i] = 0.5j; G.append(M)
    for k in range(1, n):
        M = np.zeros((n, n), complex)
        M[:k, :k] = np.eye(k); M[k, k] = -k
        G.append(M / math.sqrt(2 * k * (k + 1)))
    return G


T4, T2 = su_n_gens(4), su_n_gens(2)
cr = lambda *s: rng.standard_normal(s) + 1j * rng.standard_normal(s)
rgrp = lambda G: expm(1j * sum(rng.uniform(-2, 2) * g for g in G))


def rand_fields():
    Phi = cr(2, 2)                                    # (L, R)
    Sig = cr(15, 2, 2)                                # Sigma^a, a = 1..15, each (L, R)
    D = cr(4, 4, 2, 2); D = D + D.transpose(1, 0, 2, 3)          # symmetric in SU(4) indices
    D = D - np.einsum('abpp->ab', D)[:, :, None, None] * np.eye(2) / 2   # traceless in SU(2)_R (triplet)
    return Phi, Sig, D


def Mmat(D):
    # M^a_{pq} = sum conj(D[b, al, r, p]) T^a[b, g] D[g, al, r, q]  (Delta^dag T^a Delta, traced over SU(4), 2x2 in SU(2))
    return np.array([np.einsum('barp,bg,garq->pq', D.conj(), T, D) for T in T4])


def ops(Phi, Sig, D):
    M = Mmat(D)
    A = np.einsum('ji,ajk->aik', Phi.conj(), Sig)                 # Phi^dag Sigma^a  (R x R)
    Ofull = np.einsum('aik,aki->', A, M)
    O1 = np.einsum('aii,ajj->', A, M) / 2
    return O1, Ofull - O1


def transform(Phi, Sig, D, U4, UL, UR):
    Phi2 = UL @ Phi @ UR.conj().T
    # Sigma = sum_a T^a (x) Sigma^a  ->  U4 Sigma U4^dag : Sigma^a -> R_ab Sigma^b with U4^dag T^a U4 = R_ab T^b
    R = np.array([[2 * np.trace(U4.conj().T @ Ta @ U4 @ Tb).real for Tb in T4] for Ta in T4])
    Sig2 = np.einsum('ab,bij->aij', R, np.einsum('ij,ajk,kl->ail', UL, Sig, UR.conj().T))
    D2 = np.einsum('ac,bd,cdpq->abpq', U4, U4, D)
    D2 = np.einsum('pr,abrs,sq->abpq', UR, D2, UR.conj().T)
    return Phi2, Sig2, D2


worst = 0.0
for _ in range(20):
    Phi, Sig, D = rand_fields()
    O1, O2 = ops(Phi, Sig, D)
    U4, UL, UR = rgrp(T4), rgrp(T2), rgrp(T2)
    O1b, O2b = ops(*transform(Phi, Sig, D, U4, UL, UR))
    worst = max(worst, abs(O1b - O1) / abs(O1), abs(O2b - O2) / abs(O2))
print('G_PS invariance of O_1, O_2 over 20 random fields x group elements: max relative residual %.2e' % worst)
Phi, Sig, D = rand_fields()
O1, O2 = ops(Phi, Sig, D)
b, g = 0.7, 1.3
O1F, O2F = ops(Phi, Sig, np.exp(-2j * b) * D)
O1P, O2P = ops(np.exp(-2j * g) * Phi, np.exp(-2j * g) * Sig, D)
print('U(1)_F (Delta -> e^{-2ib} Delta): residual %.1e, %.1e ; U(1)_PQ (Phi, Sigma -> e^{-2ig}): residual %.1e, %.1e'
      % (abs(O1F - O1) / abs(O1), abs(O2F - O2) / abs(O2), abs(O1P - O1) / abs(O1), abs(O2P - O2) / abs(O2)))
# P: (Phi, Sigma, Delta_R, Delta_L) -> (Phi^dag, Sigma^dag, Delta_L, Delta_R).
# P(O^R)(Phi, Sig, D_L) := O(Phi^dag, Sig^dag, D_L): an operator of Delta_L (SU(2)_L triplet), not of Delta_R.
# (i) it is G_PS-invariant with Delta_L transforming under SU(2)_L; (ii) P^2 = 1; (iii) it is not conj(O^R) (which
# contains Delta_R): as functions of independent (D_R, D_L) they differ, so P only ties c_L to c_R and arg c_R is free.
DL = rand_fields()[2]
PO = lambda Phi, Sig, DL: ops(Phi.conj().T, Sig.conj().transpose(0, 2, 1), DL)
w1 = 0.0
for _ in range(10):
    Phi_, Sig_, DL_ = rand_fields()
    U4, UL, UR = rgrp(T4), rgrp(T2), rgrp(T2)
    a0 = PO(Phi_, Sig_, DL_)
    Phi2 = UL @ Phi_ @ UR.conj().T
    R = np.array([[2 * np.trace(U4.conj().T @ Ta @ U4 @ Tb).real for Tb in T4] for Ta in T4])
    Sig2 = np.einsum('ab,bij->aij', R, np.einsum('ij,ajk,kl->ail', UL, Sig_, UR.conj().T))
    DL2 = np.einsum('ac,bd,cdpq->abpq', U4, U4, DL_)
    DL2 = np.einsum('pr,abrs,sq->abpq', UL, DL2, UL.conj().T)
    a1 = PO(Phi2, Sig2, DL2)
    w1 = max(w1, max(abs(a1[k] - a0[k]) / abs(a0[k]) for k in range(2)))
PPO = ops(*(lambda f: (f[0].conj().T, f[1].conj().transpose(0, 2, 1)))((Phi.conj().T, Sig.conj().transpose(0, 2, 1))), D)
print('P(O^R) is G_PS-invariant with Delta_L under SU(2)_L: max residual %.1e ; P^2 = 1: residual %.1e, %.1e'
      % (w1, abs(PPO[0] - O1) / abs(O1), abs(PPO[1] - O2) / abs(O2)))
PO1, PO2 = PO(Phi, Sig, DL)
print('P(O^R)(D_L) vs conj(O^R)(D_R) at independent D_R, D_L (must differ): relative difference %.2f, %.2f'
      % (abs(PO1 - np.conj(O1)) / abs(PO1), abs(PO2 - np.conj(O2)) / abs(PO2)))
# vev: Delta_R = (w/sqrt2) E_44 (x) tau^+ (T3R = +1 component), w = 1
Dv = np.zeros((4, 4, 2, 2), complex); Dv[3, 3, 0, 1] = 1 / math.sqrt(2)
s2 = np.array([[0, -1j], [1j, 0]])
for trial in range(3):
    Phi = cr(2, 2); S15 = cr(2, 2)
    Sig = np.zeros((15, 2, 2), complex); Sig[14] = S15
    Sig_other = cr(15, 2, 2); Sig_other[14] = 0
    O1, O2 = ops(Phi, Sig, Dv)
    O1o, O2o = ops(Phi, Sig_other, Dv)
    H1, H2 = 1j * s2 @ Phi[:, 0].conj(), Phi[:, 1]
    H3, H4 = 1j * s2 @ S15[:, 0].conj(), S15[:, 1]
    b13, b24 = np.vdot(H3, H1), np.vdot(H2, H4)
    tr = np.trace(Phi.conj().T @ S15)
    # solve O = x b13 + y b24 for (x, y) with two independent field draws
    Phi2 = cr(2, 2); S152 = cr(2, 2); Sig2 = np.zeros((15, 2, 2), complex); Sig2[14] = S152
    O1b, O2b = ops(Phi2, Sig2, Dv)
    H1b, H2b = 1j * s2 @ Phi2[:, 0].conj(), Phi2[:, 1]
    H3b, H4b = 1j * s2 @ S152[:, 0].conj(), S152[:, 1]
    Mfit = np.array([[b13, b24], [np.vdot(H3b, H1b), np.vdot(H2b, H4b)]])
    c1 = np.linalg.solve(Mfit, [O1, O1b]); c2 = np.linalg.solve(Mfit, [O2, O2b])
    print('vev trial %d: |Tr(Phi^dag Sig15) - (H3^dag H1 + H2^dag H4)| = %.1e ; O_1 -> (%.4f) H3^dag H1 + (%.4f) H2^dag H4 ;'
          ' O_2 -> (%.4f) H3^dag H1 + (%.4f) H2^dag H4 ; Sigma^{a != 15} part: %.1e'
          % (trial, abs(tr - b13 - b24), c1[0].real, c1[1].real, c2[0].real, c2[1].real, abs(O1o) + abs(O2o)))
print('done')
