"""Referee 2: numerical check of Lemma A (sharp form) and Lemma B, and of F = const + a q_210 + b q_770."""
import numpy as np
import rc
from r7_takagi_lib import pieces

rng = np.random.default_rng(21)
wA = -1e9; wB = -1e9; wC = -1e9; nA = nB = 0
for i in range(600):
    kind = i % 6
    if kind == 0:
        S = rc.S_of(rng.normal(size=126) + 1j * rng.normal(size=126))
    elif kind == 1:
        chi = rng.normal(size=16) + 1j * rng.normal(size=16)
        S = rc.proj126(np.outer(chi, chi)) + 0.01 * rc.S_of(rng.normal(size=126) + 1j * rng.normal(size=126))
    elif kind == 2:
        S = rc.hw_S() + 0.02 * rc.S_of(rng.normal(size=126) + 1j * rng.normal(size=126))
    elif kind == 3:                                      # off the 126: generic symmetric
        X = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); S = X + X.T
    elif kind == 4:                                      # off the 126: near the 10
        v = rng.normal(size=10) + 1j * rng.normal(size=10)
        X = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16))
        S = np.einsum('a,aij->ij', v, rc.Gam) + 0.05 * (X + X.T)
    else:                                                # diagonal in the weight basis + small 126 noise
        S = np.diag(rng.normal(size=16) + 1j * rng.normal(size=16)) + 0.01 * rc.S_of(rng.normal(size=126) + 1j * rng.normal(size=126))
    S = S / np.linalg.norm(S)
    s, c, T, To, Td = pieces(S)
    a = s ** 2
    n2 = np.sum(abs(c) ** 2, axis=2)
    imp = 1 - np.sum(a ** 2)
    off = np.outer(a, a) * n2; np.fill_diagonal(off, 0)
    lhsA = np.sum(abs(To) ** 2); midA = 16 * off.sum(); rhs = 32 * imp
    wA = max(wA, (lhsA - midA) / rhs, (midA - rhs) / rhs); nA += 1
    wC = max(wC, n2.max() - 2)
    if kind in (0, 1, 2, 5):                             # Lemma B needs the constraint
        assert np.abs(np.einsum('i,iia->a', s, c)).max() < 1e-8
        wB = max(wB, (np.sum(abs(Td) ** 2) - rhs) / rhs, (np.sum(abs(T) ** 2) - 128 * imp) / (128 * imp)); nB += 1
print(f'Lemma A on {nA} samples (on and off the 126): max of (|T_o|^2 - 16 sum a_i a_j |c_ij|^2)/RHS and of (16 sum ... - RHS)/RHS = {wA:.3e}  (<= 0)')
print(f'max |c_ij|^2 - 2 = {wC:.3e} (<= 0)')
print(f'Lemma B and the corollary on {nB} samples of the 126: max of (|T_d|^2 - 32 imp)/(32 imp), (|T|^2 - 128 imp)/(128 imp) = {wB:.3e}  (<= 0)')

rows = []
for i in range(7):
    H = rng.normal(size=126) + 1j * rng.normal(size=126)
    if i % 2:
        H = rc.H_of(rc.hw_S()) + 0.5 * H / np.linalg.norm(H)
    H /= np.linalg.norm(H)
    q = rc.qvec(H)
    rows.append((1.0, q[3], q[2], rc.F_direct(H)[0]))
R = np.array(rows)
co, res, *_ = np.linalg.lstsq(R[:, :3], R[:, 3], rcond=None)
print('F = c0 + c210 q_210 + c770 q_770: coefficients', co, ' max residual', np.abs(R[:, :3] @ co - R[:, 3]).max(), ' (c0 = 125/9 =', 125 / 9, 'expected)')
