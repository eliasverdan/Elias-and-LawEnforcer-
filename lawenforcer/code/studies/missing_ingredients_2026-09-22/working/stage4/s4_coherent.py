"""S4 (P3): coherent-state / classical-order-parameter principles on the line arena z in (4bar,1,2) = C^4 (x) C^2,
H = z z^T.  Quantities at fixed |z| = 1 along the Schmidt family z = cos(t) e_lep f_up + sin(t) e_q1 f_dn:
  |mu(z)|^2      = sum_a <z|T_a|z>^2 over su(4)+su(2)_R (moment map norm; coherent states maximise it),
  Delta C        = C_2 - |mu|^2 (invariant uncertainty, Delbourgo-Fox; coherent states minimise it),
  E_Cas          = sum_a ||T_a.H||^2 (stage-2 Peskin-Preskill/Casimir energy; reproduce 13/2 -> 11/2),
  vector masses  M^2_ab = Re<T_a.H, T_b.H>: number massive, sum m^2, sum m^3 (thermal cubic E-term), sum m^4 (CW),
  sextet fraction ||P_6 H||^2 (the Cartan bilinear: (10,1,3)-only <=> product).
Also: the (4,1,2) scalar potential quartic lam'(sum_a (chi^dag T_a chi)^2) selects product for lam' < 0 and the
entangled (D-flat-most) point for lam' > 0 (sign datum, not kinematics).
"""
from p_common import *
def P6(H):
    Ht = H.reshape(4, 2, 4, 2); return ((Ht - Ht.transpose(2, 1, 0, 3))/2).reshape(8, 8)
C2 = sum(np.real(np.trace(t @ t))/8 for t in GEN8)   # = <z|sum T_a^2|z> (Casimir on the irrep; 15/8 + 3/4)
C2 = np.real(sum((t @ t)[0, 0] for t in GEN8))
print("Casimir C_2 on (4bar,2) (su(4)+su(2)_R, Tr_fund T_a T_b = delta/2): %.4f (expect 15/8 + 3/4 = 2.625)" % C2)
print("  t      Schmidt s2   |mu|^2    DeltaC    E_Cas    sextet  #massive  sum m^2   sum m^3   sum m^4")
for t in (0.0, 0.1, 0.3, 0.5, np.pi/4):
    Z = np.cos(t)*np.outer(e4[LEP], f2[UP]) + np.sin(t)*np.outer(e4[0], f2[DN]); z = vecZ(Z.astype(complex))
    mu2 = sum(np.real(z.conj() @ tt @ z)**2 for tt in GEN8)
    H = np.outer(z, z)
    TH = [tt @ H + H @ tt.T for tt in GEN8]
    Ecas = sum(np.linalg.norm(x)**2 for x in TH)
    M2 = np.array([[np.real(np.vdot(a, b)) for b in TH] for a in TH])
    ev = np.clip(np.linalg.eigvalsh(M2), 0, None); evm = ev[ev > 1e-10]
    print("  %.3f  %.3f        %.4f    %.4f    %.4f   %.3f   %2d        %.4f    %.4f    %.4f" % (
        t, np.sin(t), mu2, C2 - mu2, Ecas, np.linalg.norm(P6(H))**2, len(evm), evm.sum(), (evm**1.5).sum(), (evm**2).sum()))
print("\nReading: product (t=0) maximises |mu|^2 and minimises Delta C (coherent state), has the FEWEST massive vectors (9)"
      " but the LARGEST sum m^2, m^3, m^4 at fixed |z|: gauge CW (+sum m^4 log m^2) prefers entangled; the thermal cubic"
      " term (-T sum m^3) prefers product; the sextet part vanishes exactly at product.")

# (4,1,2) scalar with quartic lam' |mu|^2 at fixed norm: extreme points of |mu|^2 on the unit sphere
rng = np.random.default_rng(3)
vals = []
for _ in range(20000):
    Z = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)); z = vecZ(Z)/np.linalg.norm(Z)
    vals.append(sum(np.real(z.conj() @ tt @ z)**2 for tt in GEN8))
print("\nRandom unit z (20000): |mu|^2 range [%.4f, %.4f]; product 5/8 = %.4f, maximally entangled 1/8 = %.4f" %
      (min(vals), max(vals), 5/8, 1/8))
