"""Referee check C4 (18 Oct 2026): the fuzzy (Barrett) type (1,0) traces quoted in table row B1.

D = {H, .} on M_N(C), i.e. D = H (x) 1 + 1 (x) H^T on vec. Barrett-Glaser (1510.01377) print
  Tr D^2 = 2N tr H^2 + 2 (tr H)^2,  Tr D^4 = 2N tr H^4 + 8 tr H tr H^3 + 6 (tr H^2)^2.
The note's row B1 says the single trace is "+N tr H^4"; this checks the coefficient.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

rng = np.random.default_rng(3)
ok = True
for N in (2, 3, 5, 8):
    X = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
    H = (X + X.conj().T) / 2
    I = np.eye(N)
    D = np.kron(H, I) + np.kron(I, H.T)
    tr = lambda A: np.trace(A).real
    lhs2, rhs2 = tr(D @ D), 2 * N * tr(H @ H) + 2 * tr(H) ** 2
    D4 = np.linalg.matrix_power(D, 4)
    lhs4 = tr(D4)
    rhs4 = 2 * N * tr(np.linalg.matrix_power(H, 4)) + 8 * tr(H) * tr(np.linalg.matrix_power(H, 3)) + 6 * tr(H @ H) ** 2
    wrong = N * tr(np.linalg.matrix_power(H, 4)) + 8 * tr(H) * tr(np.linalg.matrix_power(H, 3)) + 6 * tr(H @ H) ** 2
    good = abs(lhs2 - rhs2) < 1e-9 * abs(lhs2) and abs(lhs4 - rhs4) < 1e-9 * abs(lhs4) and abs(lhs4 - wrong) > 1e-3
    ok &= good
    print(f"N = {N}: Tr D^2 {lhs2:.6f} vs {rhs2:.6f}; Tr D^4 {lhs4:.6f} vs 2N-form {rhs4:.6f} (N-form {wrong:.6f})")
print(f"[{'PASS' if ok else 'FAIL'}] type (1,0): single-trace coefficient is 2N, not N")
