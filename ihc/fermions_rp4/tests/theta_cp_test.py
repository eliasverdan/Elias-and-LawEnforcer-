"""
The theta-term item (phi/33 audit) and what Principle O requires of the matter theory.
=====================================================================================
C1  Which symmetry lets a theory live on an unorientable manifold. CRT, which every relativistic theory has,
    continues in Euclidean signature to a rotation by pi: it does not reverse orientation. Putting a theory on
    an unorientable manifold such as RP^4 needs a reflection symmetry R, equivalently (CRT theorem) a time
    reversal T [Witten 2016, 'The parity anomaly on an unorientable manifold'; Harlow-Numasawa 2023: allowing
    unoriented manifolds = gauging R]. For a chiral theory like the SM, R alone is impossible; the candidate is
    CP-type: reflection combined with charge conjugation (complex conjugation of the gauge representations).
C2  The SM gauge and kinetic terms are invariant under that CP for any content (it acts as complex conjugation in
    a suitable basis). CP is broken only by (i) the theta term and (ii) rephasing-invariant phases of the Yukawa
    matrices (the Jarlskog invariant J). So Principle O with SM matter requires J = 0 and theta in {0, pi} in the
    ACTION.
C3  Theta on RP^4: F^F is a twisted density; under the reflection, theta -> -theta, so only theta = 0 or pi is
    allowed (theta is 2pi-periodic). Bundles pulled back from RP^4 have instanton number 0 on the double cover
    (the antipodal map reverses orientation: k -> -k on an invariant bundle).
C4  Data: J from the PDG Wolfenstein fit is non-zero at high significance; theta-bar is bounded by the neutron EDM.
C5  Consequence: CP must be an exact symmetry of the action, broken spontaneously (to give J != 0), with theta-bar
    small after breaking. That is the starting point of Nelson-Barr models (and of the string-theory view that CP
    is a gauge symmetry: Dine-Leigh-MacIntire 1992), not by itself a solution of strong CP: spontaneous breaking
    can feed arg det M into theta-bar unless the Yukawa structure prevents it.
"""
import numpy as np, sympy as sp

print("=" * 78); print(" C3  THETA UNDER A REFLECTION"); print("=" * 78)
th = sp.symbols('theta', real=True); n = sp.symbols('n', integer=True)
# reflection sends the instanton density to minus itself: weight exp(i theta n) -> exp(-i theta n)
allowed = [v for v in [0, sp.pi/4, sp.pi/2, sp.pi, 3*sp.pi/2]
           if all(sp.simplify(sp.exp(sp.I*v*k) - sp.exp(-sp.I*v*k)) == 0 for k in range(-3, 4))]
print(f"  theta values (from a sample) with exp(i theta n) = exp(-i theta n) for all integers n: {allowed}")
print("  => theta in {0, pi} (mod 2 pi). A constant theta needs an orientation otherwise (paper 2, Prop. 5(i) analogue).")

print("\n" + "=" * 78); print(" C4  CP VIOLATION IN THE DATA (approximate PDG values)"); print("=" * 78)
lam, A, rhob, etab = 0.22501, 0.826, 0.1591, 0.3523      # PDG 2024 Wolfenstein fit (approximate, from memory)
s12 = lam; s23 = A*lam**2
z = (rhob + 1j*etab)*np.sqrt(1 - A**2*lam**4)/(np.sqrt(1 - lam**2)*(1 - A**2*lam**4*(rhob + 1j*etab)))
s13e = A*lam**3*z                                         # s13 e^{i delta}
s13 = abs(s13e); delta = np.angle(s13e)
c12, c23, c13 = np.sqrt(1 - s12**2), np.sqrt(1 - s23**2), np.sqrt(1 - s13**2)
e = np.exp(1j*delta)
V = np.array([[c12*c13, s12*c13, s13/e],
              [-s12*c23 - c12*s23*s13*e, c12*c23 - s12*s23*s13*e, s23*c13],
              [s12*s23 - c12*c23*s13*e, -c12*s23 - s12*c23*s13*e, c23*c13]])
J = np.imag(V[0, 1]*V[1, 2]*np.conj(V[0, 2])*np.conj(V[1, 1]))
print(f"  CKM unitarity check |V V^dag - 1|_max = {np.abs(V@V.conj().T - np.eye(3)).max():.1e}")
print(f"  delta_CKM = {delta:.3f} rad;  Jarlskog J = {J:.3e}  (PDG quotes about 3.1e-5)")
dn_lim, dn_per_theta = 1.8e-26, 2.4e-16                    # |d_n| < 1.8e-26 e cm (90% CL); d_n ~ 2.4e-16 theta e cm (QCD estimate, uncertain by ~2)
print(f"  theta-bar < about {dn_lim/dn_per_theta:.1e}  (neutron EDM limit / QCD estimate; both approximate)")

print("\n" + "=" * 78); print(" C5  CONSEQUENCE"); print("=" * 78)
print("  Principle O with Standard-Model matter needs a CP-invariant action: theta in {0, pi}, J = 0 at the level")
print("  of the couplings. The measured J != 0 then has to come from SPONTANEOUS CP breaking. Spontaneous breaking")
print("  does not by itself keep theta-bar below 1e-10: arg det M can be generated at tree level. Nelson-Barr-type")
print("  structures arrange arg det M = 0 after breaking. So Principle O supplies the CP-symmetric starting point")
print("  of the Nelson-Barr route to strong CP, and makes spontaneous CP violation a requirement, not an option.")
print("  It also corrects paper 1, sec. 7.3: CRT alone does not put a chiral, CP-violating theory on RP^4;")
print("  the reflection needed is CP-type, and the explicit CP violation of the SM as usually written forbids it.")
print("  Earlier fermion results (4e, 4f) hold for the CP-symmetric action.")
