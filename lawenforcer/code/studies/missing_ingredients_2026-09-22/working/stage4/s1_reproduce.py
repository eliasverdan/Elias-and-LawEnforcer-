"""S1: reproduce the KO-6 paper's equalizer dimensions (thm:variational: 24 at rank one, 13 at Schmidt rank two)
and the referee's commutant 24 at the nu_R vacuum, on the Majorana-LINE arena H = z z^T (z = vec Z, Z in M_{4x2}).
Also: order one holds for E_Z itself at rank two (so 'the vacuum is a genuine first-order spectral triple for its own
unbroken algebra' is true for EVERY line); Lie stabilisers for comparison.
"""
from p_common import *

def line(Z):
    z = vecZ(Z); return np.outer(z, z)
cases = {
    'rank one  e_lep x e_up (nu_R line)': np.outer(e4[LEP], f2[UP]),
    'rank one  e_q1 x e_dn (d_R line)': np.outer(e4[0], f2[DN]),
    'rank one  random product c x r': np.outer(np.array([0.3+0.2j, -0.5, 0.1j, 0.8]), np.array([0.6, 0.8j])),
    'Schmidt 2: e_lep e_up + 0.3 e_q1 e_dn': np.outer(e4[LEP], f2[UP]) + 0.3*np.outer(e4[0], f2[DN]),
    'Schmidt 2: maximally entangled (equal)': np.outer(e4[LEP], f2[UP]) + np.outer(e4[0], f2[DN]),
    'Schmidt 2: random Z': np.array([[0.3, 0.1j], [0.2, -0.7], [0.5j, 0.4], [0.9, 0.2]]),
}
print("Line arena H = z z^T.  E_Z = {a in A_PS : [D(zz^T), pi(a)] = 0}  (A_PS real dim %d)" % len(BPS))
for nm, Z in cases.items():
    Z = Z.astype(complex); Z = Z/np.linalg.norm(Z)
    sv = np.linalg.svd(Z, compute_uv=False)
    D = D_of(line(Z))
    E = comm_basis(D)
    d1 = order_one_defect(D, E)
    ls = lie_stab_vec(vecZ(Z))
    lsH, _ = lie_stab_H(line(Z))
    print(f"  {nm:40s} Schmidt {np.round(sv,3)}  dim E_Z = {len(E):2d}   order-one defect on E_Z = {d1:.1e}"
          f"   Lie stab(z) in su4+su2R = {ls} (PS {ls+3}),  of H = {lsH} (PS {lsH+3})")
print("\nExpected (paper thm:variational): 24 on the Segre (rank-one) orbit, 13 on every Schmidt-rank-two line;"
      " referee r4: commutant 24 at the nu_R vacuum.")
