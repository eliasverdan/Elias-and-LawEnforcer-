"""B3 (a) junction sign, (b) Lorentzian-side finite square, (c) APS eta/h for the product boundary operator.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from math import erfc, sqrt, exp
from scipy.linalg import expm
from b_common import *
rng = np.random.default_rng(17)

print("=== (a) junction: W_R = -1/W_L as a Darboux-chart change; pair invariance under chi -> -chi ===")
def WL_closed(q, m, Z, L):
    k = sqrt(q*q + m*m); c = np.cosh(k*L); s = np.sinh(k*L)/k
    return (q*Z*(c + m*s) + q*s)/(q*q*Z*s + c - m*s)
def WL_model(q, m, Z, L):
    # first-order edge system psi' = N psi, N = [[m, q],[q, -m]] (psi = (psi_L, psi_R)); far condition psi_R(L) = -qZ psi_L(L)
    N = np.array([[m, q], [q, -m]]); P = expm(-N*L)       # maps far data to junction data
    a = np.array([1.0, -q*Z]); v = P@a
    return -v[1]/v[0]
for (q, m, Z, L) in ((0.3, 0.5, 1.2, 2.0), (2.0, 0.5, 0.7, 1.0), (6.0, 1.3, 0.2, 0.5)):
    print(f"  q={q} m={m} Z={Z} L={L}: audit closed form W_L = {WL_closed(q,m,Z,L):.8f}; first-order model -psi_R/psi_L = {WL_model(q,m,Z,L):.8f}")
print("  For a right-handed source the conjugate pair is (psi_R, -psi_L) (boundary form psi_L^* psi_R - psi_R^* psi_L is")
print("  antisymmetric), so the same Lagrangian line has slope -1/W_L in the swapped chart: W_R = -1/W_L < 0 (symplectic identity).")
for lam in (0.6, 1.4):
    for t in (0.3, 1.0):
        plus = (0.5*erfc(lam*sqrt(t)) - 0.5*exp(-t*lam*lam)) + (0.5*erfc(-lam*sqrt(t)) - 0.5*exp(-t*lam*lam))
        minus = (0.5*erfc(-lam*sqrt(t)) - 0.5*exp(-t*lam*lam)) + (0.5*erfc(lam*sqrt(t)) - 0.5*exp(-t*lam*lam))
        odd = 0.5*(erfc(lam*sqrt(t)) - erfc(-lam*sqrt(t)))
        print(f"  lam={lam} t={t}: boundary trace of a +-lam pair, chi=+: {plus:.6f}, chi=-: {minus:.6f}; chirality-odd single-channel part {odd:+.6f} (cancels in pairs)")
# which finite involution is the junction sign? 4D chirality of the slot = gamma_F on physical states
print("  Junction sign by slot (L/R frame: pL +, pR -; all-left Nambu frame: pL +, aR +):")
for nm, W in (('gamma_F', (1, -1, -1, 1)), ('chi_-', (1, -1, 1, -1)), ('chi_+', (1, 1, -1, -1))):
    print(f"    {nm:8s}: pL {W[0]:+d} pR {W[1]:+d} aL {W[2]:+d} aR {W[3]:+d}  -> matches L/R frame (pL+,pR-): {W[0]==1 and W[1]==-1}; "
          f"matches all-left frame (pL+,aR+): {W[0]==1 and W[3]==1}; Majorana block (pR-aR) weight w_pR+w_aR = {W[1]+W[3]:+d}")

print("\n=== (b) Lorentzian finite square: D_L = chi_- D_E (finite Wick rotation), Tr f(D_L^2) vs Tr f(D_E^2) ===")
def tr_pow(D, k): return np.trace(np.linalg.matrix_power(D, k)).real
for trial in range(3):
    X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))
    DEm = DE(np.zeros((2, 2)), composite(X)); DLm = CHI_M@DEm
    print(f"  pure-Majorana cone point {trial}: [chi_-, D_Maj] = 0: {np.allclose(CHI_M@DEm, DEm@CHI_M)};  Tr D_L^2 = {tr_pow(DLm,2):.6f} vs Tr D_E^2 = {tr_pow(DEm,2):.6f};"
          f" Tr D_L^4 = {tr_pow(DLm,4):.6f} vs {tr_pow(DEm,4):.6f}")
Hnu = composite(cone_X(1, 0))
for col, nm in ((0, 'up'), (1, 'down')):
    eps = 1e-3; p = np.zeros((2, 2), complex); p[col, col] = eps
    DEp = DE(p, Hnu); DE0 = DE(0*p, Hnu); DEd = DE(p, 0*Hnu)
    DLp, DL0, DLd = CHI_M@DEp, CHI_M@DE0, CHI_M@DEd
    q2E = tr_pow(DEd, 2)/eps**2; q2L = tr_pow(DLd, 2)/eps**2
    pE = (tr_pow(DEp, 4) - tr_pow(DE0, 4) - tr_pow(DEd, 4))/eps**2
    pL = (tr_pow(DLp, 4) - tr_pow(DL0, 4) - tr_pow(DLd, 4))/eps**2
    print(f"  {nm}-type doublet: quadratic Tr D^2: Euclidean {q2E:+.3f}, Lorentzian-square {q2L:+.3f};  portal (Tr D^4 cross): Euclidean {pE:+.3f}, Lorentzian-square {pL:+.3f}")
# trace reality check for Tr e^{-D_L^2}
X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)); ph = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
DL = CHI_M@DE(ph, composite(X))
ev = np.linalg.eigvals(DL@DL)
print(f"  generic point: D_L^2 eigenvalues complex? max|Im| = {np.max(np.abs(ev.imag)):.3e}; min Re = {np.min(ev.real):+.3f} (not positive => no positive Lorentzian trace)")

print("\n=== (c) APS: chiral boundary operator A+ = [[D3, DF+-],[DF-+, -D3]] ; eta(A+) vs eta(D3) * tr gamma_F|ker ===")
def eta0(A):
    e = np.linalg.eigvalsh(A); return np.sum(np.sign(e[np.abs(e) > 1e-9])), int(np.sum(np.abs(e) <= 1e-9))
for (n_plus, n_minus, rankB) in ((6, 6, 6), (6, 6, 2), (6, 6, 0), (7, 5, 3)):
    d = 5
    D3 = np.diag(rng.normal(size=d) + 0.3)   # asymmetric spectrum: eta(D3) != 0
    Bm = np.zeros((n_plus, n_minus), complex)
    if rankB:
        U = rng.normal(size=(n_plus, rankB)); V = rng.normal(size=(rankB, n_minus)); Bm = U@V
    Ap = np.block([[np.kron(D3, np.eye(n_plus)), np.kron(np.eye(d), Bm)], [np.kron(np.eye(d), dag(Bm)), -np.kron(D3, np.eye(n_minus))]])
    e_A, h_A = eta0(Ap); e_3, h_3 = eta0(D3)
    print(f"  dim H_F^+={n_plus}, H_F^-={n_minus}, rank D_F^+-={rankB}: eta(A+) = {e_A:+.0f}; eta(D3)*(n+ - n-) = {e_3*(n_plus-n_minus):+.0f}; "
          f"h(A+) = {h_A}; dim ker D3 = {h_3}")
D3 = np.diag([1.0, -0.5, 0.0, 0.7]);
for rankB in (6, 2):
    n = 6; U = rng.normal(size=(n, rankB)); V = rng.normal(size=(rankB, n)); Bm = U@V
    Ap = np.block([[np.kron(D3, np.eye(n)), np.kron(np.eye(4), Bm)], [np.kron(np.eye(4), dag(Bm)), -np.kron(D3, np.eye(n))]])
    print(f"  D3 with a zero mode, rank D_F^+- = {rankB}: h(A+) = {eta0(Ap)[1]} = dim ker D3 x (dim ker D_F) = {1*(2*n - 2*rankB)}")
print("  PS one family: tr gamma_F = ", int(np.trace(GAMMA_F).real), " => eta(A+) = 0 for every finite shape.")
