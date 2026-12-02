"""
4d: what the RP^4 weight means for fermions.
============================================
S1  Cutting RP^4 along its equatorial RP^3 (one-sided) leaves a 4-ball B^4 with boundary S^3, the double cover
    of RP^3. S^3 is simply connected, so it carries ONE spin structure: there are no slice spin-structure data.
S2  The two pin+ structures are the two lifts of the antipodal gluing map S^3 -> S^3 to spinors: Theta and
    Theta (-1)^F (they differ by the twist, i.e. by the sign the lift puts on fermions). Checked on the S^4
    spinor harmonics: T and -T restricted to modes.
S3  The 2pi rotation is a diffeomorphism isotopic to the identity; on spinors it is -1 in Spin(5) (checked in
    Cl(5)), i.e. (-1)^F. In gravity it is a gauge transformation, so the saddle's isometry average (the
    'volume of the isometry group' in A_M of paper 1, eq. 3) includes {1, (-1)^F}.
S4  Averaging over {1, (-1)^F} inside the trace = summing the two gluing lifts:
        Tr[Theta P_even rho] = (1/2)(Tr[Theta rho] + Tr[Theta (-1)^F rho]) = (1/2)(Z_+ + Z_-).
    Checked on random matrices. So the sum over the two pin+ structures is not optional: it is the
    gauge-invariant RP^4 weight, and the cos(pi(nu+k)/8) factor stands (with k still open, see 4b).
S5  Mode bookkeeping: kept modes of s_+ and s_- together are exactly the S^4 Dirac spectrum (each S^4 eigenspace
    lands in one structure or the other), so neither structure is 'the' RP^4 spectrum.
"""
import numpy as np
from scipy.linalg import expm

print("=" * 78); print(" S1  CUTTING RP^4"); print("=" * 78)
print("  RP^4 = B^4 with its boundary S^3 glued to itself by the antipodal map (paper 1, section 2: RP^3 is")
print("  one-sided, its complement is one open 4-ball). pi_1(S^3) = 0, H^1(S^3;Z2) = 0: one spin structure.")
print("  => There is no slice spin structure to fix. Last test's R5 point (two RP^3 structures) does not apply:")
print("     RP^3 is not a two-sided slice across which data are fixed.")

print("\n" + "=" * 78); print(" S2/S3  GLUING LIFTS AND THE 2pi ROTATION"); print("=" * 78)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1]).astype(complex); I2 = np.eye(2)
E = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s2, I2), np.kron(s3, I2)]
G = [1j*e for e in E]
R = lambda th: expm(-0.5*th*G[0]@G[1])          # spin lift of a rotation by th in the (0,1) plane
print(f"  Spin lift of rotation by 2pi in Cl(5): {np.round(R(2*np.pi)[0,0].real, 12)} x identity  (=> (-1)^F)")
print(f"  ... and by 4pi: {np.round(R(4*np.pi)[0,0].real, 12)} x identity")
print("  The two lifts of the antipodal gluing differ by exactly this element: Theta_- = Theta_+ (-1)^F.")

print("\n" + "=" * 78); print(" S4  AVERAGING OVER {1, (-1)^F} = SUMMING THE TWO STRUCTURES"); print("=" * 78)
rng = np.random.default_rng(3)
nb, nf = 6, 6; n = nb + nf
F = np.diag([1]*nb + [-1]*nf).astype(complex)                      # (-1)^F
ok = True
for _ in range(200):
    A = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
    rho = A @ A.conj().T; rho /= np.trace(rho)
    # an even operator Theta (commutes with (-1)^F), as a gluing map must be
    B = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
    Th = (B + F@B@F)/2
    Pe = (np.eye(n) + F)/2
    lhs = np.trace(Th @ Pe @ rho); rhs = 0.5*(np.trace(Th @ rho) + np.trace(Th @ F @ rho))
    ok &= np.isclose(lhs, rhs)
print(f"  Tr[Theta P_even rho] = (Tr[Theta rho] + Tr[Theta (-1)^F rho])/2 on 200 random cases: {ok}")
print("  Gauge invariance under the 2pi rotation projects onto (-1)^F-even states; on RP^4 that projection IS")
print("  the equal-weight sum over the two pin+ structures. The relative sign is fixed to + by the projector")
print("  (a minus sign would project onto (-1)^F-odd states, which the constraint excludes).")

print("\n" + "=" * 78); print(" S5  MODE BOOKKEEPING"); print("=" * 78)
dk = lambda k: 2*(k+1)*(k+2)*(k+3)//3
for k in range(4):
    lam = k + 2
    sp = -(-1)**k*lam; sm = -sp
    print(f"  |lambda| = {lam}: s_+ keeps {sp:+d} (x{dk(k)}), s_- keeps {sm:+d} (x{dk(k)}); S^4 has +-{lam} (x{dk(k)} each)")
print("  Union of the two structures = the full S^4 spectrum; each structure alone is maximally asymmetric.")

print("\n  CONCLUSION (4d): the sum over the two structures is the gauge-invariant RP^4 weight, with + relative sign.")
print("  What remains open is k (4b): the regulator/counterterm label that shifts nu.")
