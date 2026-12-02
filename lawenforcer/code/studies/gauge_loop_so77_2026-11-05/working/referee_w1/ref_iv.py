"""Referee check C8, input (iv): gauge-box masses of Sigma (15,2,2) and Phi (1,2,2) at the D5 vacuum, own construction.
Leading log: V_4(m_R) = lambda_N N - (L/16pi^2)(3/2) tr M_V^4, so a field X at Delta_R = n_D5 (unit real norm) gets the
real-coordinate mass^2  -(6 L/16pi^2) o, with o an eigenvalue of O_X = sum_AB (M_D5^2)_AB g_A g_B T_A T_B on X (T in the rep
of X). Own generators, own representation of Sigma (Sigma -> m Sigma m^dag on colour, U_L Sigma U_R^dag on weak), colour
classified by the su(3) Casimir of the D5 stabiliser. Couplings at m_R (as the author's estimate)."""
import sys, math, pathlib
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_rg_gw as R
g = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
M2 = R.MV2(R.nD5, g)                         # 21 x 21 at unit real D5 (own)
gv = np.array([g[k] for k, _ in R.GEN])
T4 = R.T4g; T2 = R.T2g; I2 = np.eye(2); I4 = np.eye(4)
# Sigma basis: 15 x 4 complex components X_{A,k} = T4[A] (x) E_k   (Hermitian generators span traceless 4x4)
def act_sigma(kind, T, S):                   # S: (4,4,2,2)
    if kind == '4':
        return np.einsum('ik,kjab->ijab', T, S) - np.einsum('ikab,kj->ijab', S, T)
    if kind == 'L':
        return np.einsum('ac,ijcb->ijab', T, S)
    return -np.einsum('ijac,cb->ijab', S, T)
basis = []
for A in range(15):
    for k in range(4):
        E = np.zeros((2, 2)); E.reshape(-1)[k] = 1
        basis.append(np.sqrt(2) * np.einsum('ij,ab->ijab', T4[A], E))
basis = np.array(basis)                      # orthonormal: tr(T T) = 1/2 -> norm 1
G = np.einsum('kijab,lijab->kl', basis.conj(), basis)
assert np.allclose(G, np.eye(60))
def rep_matrix(kind, T):
    return np.array([[np.vdot(basis[l], act_sigma(kind, T, basis[k])) for k in range(60)] for l in range(60)])
Tm = [rep_matrix(kind, T) for kind, T in R.GEN]
O = sum(M2[a, b] * gv[a] * gv[b] * Tm[a] @ Tm[b] for a in range(21) for b in range(21))
O = 0.5 * (O + O.conj().T)
ev, U = np.linalg.eigh(O)
# su(3) colour: unbroken su(4) generators at D5 (those with zero vector mass and acting on colour only)
U5 = np.array([np.linalg.norm((R.C.t @ R.nD5)[A]) for A in range(21)])
# own: su(3) = generators of su(4) annihilating e_3 (lepton) -> index set from own T4: T e_3 = 0 and e_3^T T = 0
col = [A for A in range(15) if np.abs(T4[A][3, :]).max() < 1e-12 and np.abs(T4[A][:, 3]).max() < 1e-12]
Cc = sum(Tm[A] @ Tm[A] for A in col)
colc = np.real(np.einsum('ik,ij,jk->k', U.conj(), Cc, U))
for Lb in (1e16, 2.435e18):
    L = math.log(Lb / 4.518e13)
    m2 = -6 * L / (16 * math.pi**2) * ev
    print(f'Lb {Lb:.3e}: Sigma coloured min m^2 {m2[colc > 1e-6].min():+.6f}, colour-singlet min {m2[colc <= 1e-6].min():+.6f}, '
          f'octet-like (Casimir 3) {m2[np.abs(colc - 3) < 1e-6].min():+.6f}; Phi: {-6 * L / (16 * math.pi**2) * g["R"]**4 / 2:+.6f}')
print('distinct (o, su(3) Casimir) pairs:', sorted({(round(e, 6), round(c, 4)) for e, c in zip(ev, colc)}))
x, y = g['4']**2, g['R']**2
print(f'analytic: triplet 2x^2 + y^2/2 + xy = {2 * x * x + y * y / 2 + x * y:.6f}, 2x^2 + y^2/2 - xy = {2 * x * x + y * y / 2 - x * y:.6f}, '
      f'singlet 2x^2 + y^2/2 = {2 * x * x + y * y / 2:.6f}, octet x^2/2 + y^2/2 = {x * x / 2 + y * y / 2:.6f}')
