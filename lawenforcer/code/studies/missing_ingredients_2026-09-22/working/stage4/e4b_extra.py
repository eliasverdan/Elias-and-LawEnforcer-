"""E4b: extra checks of the full-seed maximal-commutant statement and of what order one does/does not see."""
from e_common import *
rng = np.random.default_rng(3)
Hnu = np.zeros((8, 8), complex); Hnu[idx(LEP, UP), idx(LEP, UP)] = 1
def Phi_ccm(kq_u, kq_d, knu, ke):
    P = np.zeros((8, 8), complex)
    for i in range(3): P[idx(i, 0), idx(i, 0)] = kq_u[i]; P[idx(i, 1), idx(i, 1)] = kq_d[i]
    P[idx(3, 0), idx(3, 0)] = knu; P[idx(3, 1), idx(3, 1)] = ke
    return P
c = rng.normal(size=4) + 1j*rng.normal(size=4)
cases = {
 'CCM form, colour-universal quark Yukawas': Phi_ccm([c[0]]*3, [c[1]]*3, c[2], c[3]),
 'quark Yukawas differ between colours': Phi_ccm([c[0], 1.3*c[0], c[0]], [c[1]]*3, c[2], c[3]),
 'CCM + colour-octet entry u_R^1 -> u_L^2': Phi_ccm([c[0]]*3, [c[1]]*3, c[2], c[3]) + (lambda P: (P.__setitem__((idx(1, 0), idx(0, 0)), 0.3), P)[1])(np.zeros((8, 8), complex)),
 'CCM + leptoquark entry nu_R -> u_L^1': Phi_ccm([c[0]]*3, [c[1]]*3, c[2], c[3]) + (lambda P: (P.__setitem__((idx(0, 0), idx(3, 0)), 0.3), P)[1])(np.zeros((8, 8), complex)),
 'CCM + charged entry nu_R -> e_L (non-diagonalisable)': Phi_ccm([c[0]]*3, [c[1]]*3, c[2], c[3]) + (lambda P: (P.__setitem__((idx(3, 1), idx(3, 0)), 0.3), P)[1])(np.zeros((8, 8), complex)),
 'lepton Dirac only (k_nu, k_e)': Phi_ccm([0]*3, [0]*3, c[2], c[3]),
}
th = 0.7; U = np.array([[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]], complex)
P = Phi_ccm([c[0]]*3, [c[1]]*3, c[2], c[3]); P[:6, :6] = np.kron(np.eye(3), U) @ P[:6, :6]
cases['quark block SU(2)_L-rotated relative to leptons (charge-misaligned)'] = P
for nm, P in cases.items():
    D = D_full(H=Hnu, Phi=P)
    cf = max(np.linalg.norm(D @ x - x @ D) for x in BCF)
    print("  %-66s commutant %2d | order-one defect wrt A_SM %.1e | [D,C_F] %.1e" % (nm, commutant_dim(D), order_one_defect(D), cf))
