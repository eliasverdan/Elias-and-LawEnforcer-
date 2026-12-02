"""S2 (P1): superselection / massless-photon conditions on the Majorana-line arena.
For each line z (H = z z^T), compute the unbroken Lie algebra in su(4)+su(2)_R (SU(2)_L is always unbroken),
its abelian part, and test three versions of 'a massless U(1) survives':
  (a) some unbroken u(1) exists                                        (Gauss-law superselection needs only this)
  (b) some unbroken generator has a nonzero T3R component             (a U(1) that distinguishes u_R from d_R)
  (c) some unbroken generator has nonzero T3R AND a colour part with a triple eigenvalue
      (= commutes with SOME su(3) in su(4): a colour-blind, hypercharge-like U(1))
  (d) CCM's C_F condition for SOME embedding: an element (qR, qL, m) = (i n.sigma, *, i P_c) with P_c a rank-one colour
      projector and n a unit vector, lying in the NCG equalizer E_Z  (C_F = {(lam, lam, 0)}, CCM hep-th/0610241 Def. 2.20)
"""
from p_common import *
from scipy.optimize import minimize
rng = np.random.default_rng(4)

def stab_basis(z):
    M = np.array([np.concatenate([(t @ z).real, (t @ z).imag]) for t in GEN8]).T
    U, s, Vt = np.linalg.svd(M)
    r = int(np.sum(s > 1e-9*max(1, s.max())))
    return Vt[r:]            # rows: coefficient vectors c (18) with sum c_k GEN8[k] z = 0

def parts(c):
    A = sum(c[k]*T4[k] for k in range(15)); B = sum(c[15+k]*T2[k] for k in range(3)); return A, B

def triple_defect(A):
    ev = np.sort(np.linalg.eigvalsh(A)); return min(ev[2]-ev[0], ev[3]-ev[1])

def test_c(Sb, starts=60):
    """min over stabiliser elements with |B| = 1 of the triple-eigenvalue defect of A"""
    if Sb.shape[0] == 0: return None
    # B-components of the basis
    Bc = Sb[:, 15:]
    if np.linalg.matrix_rank(Bc, tol=1e-9) == 0: return None
    best = np.inf
    def f(x):
        c = x @ Sb; A, B = parts(c); nb = np.linalg.norm(B)
        if nb < 1e-6: return 10.0
        return triple_defect(A/nb)
    for _ in range(starts):
        x0 = rng.normal(size=Sb.shape[0])
        r = minimize(f, x0, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 4000})
        best = min(best, r.fun)
    return best

def CF_in_EZ(Z, trials=200):
    """(d): is there a rank-one colour projector P_c and unit n with (qR = i n.sigma, qL = anything, m = i P_c) in E_Z?
    We test with qL = i n'.sigma free: minimise ||[D, pi(a)]|| over c (colour unit vector), n, n' (sphere)."""
    D = D_of(np.outer(vecZ(Z), vecZ(Z)))
    def a_of(x):
        c = x[:4] + 1j*x[4:8]; c = c/np.linalg.norm(c)
        n = x[8:11]/np.linalg.norm(x[8:11]); n2 = x[11:14]/np.linalg.norm(x[11:14])
        qR = 1j*(n[0]*s1 + n[1]*s2 + n[2]*s3); qL = 1j*(n2[0]*s1 + n2[1]*s2 + n2[2]*s3)
        m = 1j*np.outer(c, c.conj())
        return pi(qR, qL, m)
    def f(x):
        a = a_of(x); return np.linalg.norm(D @ a - a @ D)
    best = np.inf
    for _ in range(trials):
        r = minimize(f, rng.normal(size=14), method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 6000})
        best = min(best, r.fun)
    return best

cases = {
    'rank one (nu_R line)': np.outer(e4[LEP], f2[UP]),
    'Schmidt 2 generic (0.958, 0.287)': np.outer(e4[LEP], f2[UP]) + 0.3*np.outer(e4[0], f2[DN]),
    'Schmidt 2 maximal (equal)': np.outer(e4[LEP], f2[UP]) + np.outer(e4[0], f2[DN]),
}
print("Line arena. Unbroken Lie algebra in su(4)+su(2)_R (PS = +3 for SU(2)_L).")
for nm, Z in cases.items():
    Z = Z.astype(complex)/np.linalg.norm(Z); z = vecZ(Z)
    Sb = stab_basis(z)
    # abelian part: centre of the stabiliser algebra
    mats = [sum(c[k]*GEN8[k] for k in range(18)) for c in Sb]
    n = len(mats)
    Cm = np.zeros((n, n, 64*2))
    # centre: x with [sum x_i X_i, X_j] = 0 for all j
    rows = []
    for j in range(n):
        rows.append(np.array([np.concatenate([(mats[i]@mats[j]-mats[j]@mats[i]).real.ravel(),
                                              (mats[i]@mats[j]-mats[j]@mats[i]).imag.ravel()]) for i in range(n)]).T)
    K = np.vstack(rows)
    sv = np.linalg.svd(K, compute_uv=False) if n else np.array([])
    centre = n - int(np.sum(sv > 1e-9*max(1, sv.max() if len(sv) else 1)))
    rankB = np.linalg.matrix_rank(Sb[:, 15:], tol=1e-9) if n else 0
    tc = test_c(Sb)
    print(f"  {nm:34s} stab dim {n:2d} (PS {n+3:2d}); centre dim {centre}; (a) unbroken u(1): {centre > 0 or n > 0};"
          f" (b) T3R-carrying generators span {rankB} dims; (c) min triple-eigenvalue defect with |B|=1: "
          f"{'none (no B)' if tc is None else '%.2e' % tc}")
print("\n(d) CCM C_F for SOME embedding (min ||[D, a_CF]|| over colour line, n, n'):")
for nm, Z in cases.items():
    Z = Z.astype(complex)/np.linalg.norm(Z)
    print(f"  {nm:34s} min residual = {CF_in_EZ(Z):.2e}")
print("\nReading: (c) = 0 means a colour-blind hypercharge-like unbroken U(1) exists; (d) = 0 means the CCM photon"
      " condition holds for some embedding.")
