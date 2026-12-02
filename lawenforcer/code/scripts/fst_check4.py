"""Part 4: invariant closure of the Higgs space, Sigma vs H containment,
bidoublet alone, and the structure of the first-order equalizer (hypercharge)."""
import numpy as np
import fst_check3 as F3
from fst_check3 import (W1, W2, A1_dir, A1_maj, real_closure, decompose, N, basis_AF, piA, pi_CC, opp,
                        majorana_on, l_segre, e4, e2R, chi6, chi4, real_dim, close)

def rspan_dim(Ws):
    A = np.array([np.concatenate([w.real.ravel(), w.imag.ravel()]) for w in Ws])
    return np.linalg.matrix_rank(A, tol=1e-8)
def rspan_basis(Ws):
    A = np.array([np.concatenate([w.real.ravel(), w.imag.ravel()]) for w in Ws])
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > 1e-8 * max(1.0, s[0])))
    return [b[:N * N].reshape(N, N) + 1j * b[N * N:].reshape(N, N) for b in vt[:k]]

print("=== Part 4 ===")
W12 = rspan_basis(W1 + W2)
print("real dim of physical first+second order space =", len(W12), " (Phi 8 + H 72 = 80 if Sigma_phys lies inside H; 96 if not)")
W1dir = real_closure(A1_dir); W1maj = real_closure(A1_maj)
print("real dim physical Dirac-induced =", len(W1dir), "; Majorana-induced =", len(W1maj),
      "; dim(Majorana-induced + H) =", rspan_dim(W1maj + W2), " (72 means Sigma_phys inside H)")
decompose(W12, "physical first+second order space (invariant closure)")
decompose(W1dir, "Dirac-induced (bidoublet) space alone")
decompose(rspan_basis(W1maj + W2), "Majorana-induced closure")

# ---- structure of the equalizer on the Segre line ----
D = majorana_on(l_segre)
rows = []
for (m, q) in basis_AF:
    a = pi_CC(m, q)
    Da = D @ a - a @ D
    rows.append(np.concatenate([(Da @ opp(b) - opp(b) @ Da).ravel() for b in piA]))
Mx = np.array(rows).T
Mr = np.vstack([Mx.real, Mx.imag])
u, s, vt = np.linalg.svd(Mr, full_matrices=False)
rank = int(np.sum(s > 1e-8 * max(1.0, s[0])))
null = vt[rank:]                      # rows: real coefficient vectors over the 40-element basis
print("equalizer real dim =", null.shape[0])
# reconstruct (m, q) for each null vector; split q into q_L, q_R via chi4
PLq, PRq = (np.eye(4) + chi4) / 2, (np.eye(4) - chi4) / 2
Ms, QLs, QRs = [], [], []
for c in null:
    m = sum(ci * mm for ci, (mm, qq) in zip(c, basis_AF))
    q = sum(ci * qq for ci, (mm, qq) in zip(c, basis_AF))
    Ms.append(m); QLs.append(PLq @ q @ PLq); QRs.append(PRq @ q @ PRq)
print("   projection dims: M4-part", rspan_dim(Ms), " H_L-part", rspan_dim(QLs), " H_R-part", rspan_dim(QRs),
      "  (C+H+M3(C) with shared C: 20, 4, 2; total 24 = 20+4+2-2)")
# does the M4-part preserve the nu line e_I0 = e4[3] (block-diagonal M3 (+) C)?
P8p = (np.eye(8) + chi6) / 2
eI0 = e4[3]
offdiag = max(np.linalg.norm((np.eye(8) - np.outer(eI0, eI0.conj())) @ P8p @ m @ eI0) for m in Ms)
print("   M4-part maps the nu_R colour line to itself (block-diagonal M3+C): residual %.1e" % offdiag)
# shared C: compare the eigenvalue of m on the nu line with the H_R element's action on e2R[0]
mismatch = 0.0
for m, qR in zip(Ms, QRs):
    lam_m = (eI0.conj() @ P8p @ m @ eI0)                 # action on the 4-block nu line... (M4 acts on 4bar via conjugate)
    lam_q = (e2R[0].conj() @ qR @ e2R[0])
    lam_q2 = (e2R[1].conj() @ qR @ e2R[1])
    mismatch = max(mismatch, abs(lam_q - np.conj(lam_q2)))
print("   H_R-part is diagonal (lambda, conj lambda) on (e_adot0, e_adot1): residual %.1e" % mismatch)
# test the identification lambda_M4 = lambda_HR or its conjugate by fitting a linear relation
X = np.array([[eI0.conj() @ P8p @ m @ eI0, e2R[0].conj() @ qR @ e2R[0]] for m, qR in zip(Ms, QRs)])
Xr = np.array([[x[0].real, x[0].imag, x[1].real, x[1].imag] for x in X])
print("   rank of {(lambda_M4, lambda_HR)} over R:", np.linalg.matrix_rank(Xr, tol=1e-8), " (2 means the two C's are identified: one U(1))")
