# fh2b_controls.py : controls for fh2_structure.py (added after its run; see CHOICES in the report).  Output: out_fh2b.txt
# Reason: (i) fh2 reported relative smallest singular value exactly 1.000 in every kernel test, which needs a control
# showing the kernel routine can find a kernel; (ii) the k = 9 entry of S4 came out 0 because a relative tolerance
# was applied to a zero matrix (the derivation on Lambda^9 is the trace of ad = 0).
# EXPECTED (written before the first run):
#  K1 control: the kernel of rho_S(rho(J_z)) alone on C^32 has dimension 8 (weights of a rotation on a half-spin
#     module: +-2, +-1, +-1, 0, 0, twice (S8 Prop. scope:prop:vertical (iv)); so 4 zero weights per half, 8 in all).
#  K2 control: common kernel of rho_S on the three rotations: the SO(3)-invariant spinors; fibre = 2 x (spin 2 +
#     spin 1) per half-spin module, no spin 0, so dimension 0.  Common kernel of rho_S(so(V+)) + so(3) of V-: 0.
#  K3 sum over pairs of rho_S(R)^dagger rho_S(R) is a multiple of the identity (explains the ratio 1.000): TRUE or
#     FALSE is reported, no expectation.
#  K4 Lambda^9 m0: the derivation is 0 to machine precision, so the volume element is invariant (dimension 1); it
#     is odd or even under parity / time reflection as det of their action on m0 (reported).
import numpy as np
from fhcommon import *
import fh2_structure as S

out = open('out_fh2b.txt', 'w')


def P(*a):
    print(*a)
    print(*a, file=out)


F, E, pairs, rhoS = S.F, S.E, S.pairs, S.rhoS
rot = S.rhoL[3:]  # (1,2),(1,3),(2,3)
sv = np.linalg.svd(rhoS(rot[0]), compute_uv=False)
P('K1 kernel of rho_S(rho(J_12)) on C^32: dim', int(np.sum(sv < 1e-9 * sv[0])))
P('K2 common kernel of the three rotations:', S.common_kernel([rhoS(r) for r in rot])[0])
ops = [rhoS(F.R(E[i], E[j], 0.5)) for (i, j) in pairs]
Ssum = sum(o.conj().T @ o for o in ops)
P('K3 sum rho_S(R)^dagger rho_S(R) proportional to 1: %s (deviation %.2e, value %.4f)'
  % (np.abs(Ssum - Ssum[0, 0] * np.eye(32)).max() < 1e-9, np.abs(Ssum - Ssum[0, 0] * np.eye(32)).max(), Ssum[0, 0].real))
P('K4 derivation on Lambda^9 m0 = trace of ad on m0: max', '%.1e' % max(abs(np.trace(L)) for L in S.L9),
  '; det of parity on m0: %+.0f ; det of time reflection on m0: %+.0f' % (np.linalg.det(S.Par9), np.linalg.det(S.Tim9)))
out.close()
