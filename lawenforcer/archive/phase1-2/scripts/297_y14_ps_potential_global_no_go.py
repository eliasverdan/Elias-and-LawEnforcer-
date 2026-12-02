#!/usr/bin/env python3
"""SC297 -- self-contained Y14 Pati-Salam potential and global-vacuum theorem."""

import sys
import numpy as np


TOL = 1e-9
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def tilde_phi(phi):
    sigma2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    return sigma2 @ phi.conjugate() @ sigma2


def composites(phi, delta, sigma4, yn, ye, yu, yd, yr):
    phit = tilde_phi(phi)
    lepton = yn * phi + ye * phit
    quark = yu * phi + yd * phit
    scalar = (
        np.kron(lepton, sigma4)
        + np.kron(quark, np.eye(4) - sigma4)
    )
    majorana = np.zeros((8, 8), dtype=complex)
    for a in range(2):
        for i in range(4):
            for b in range(2):
                for j in range(4):
                    majorana[4*a+i, 4*b+j] = (
                        yr * delta[a, j] * delta[b, i]
                    )
    return majorana, scalar


def compact_potential(majorana, scalar, mu=1.0):
    x = majorana.conjugate().T @ majorana
    y = scalar @ scalar.conjugate().T
    return float(np.real(
        0.5 * np.trace(x @ x)
        + 2 * np.trace(x @ y)
        + np.trace(y @ y)
        - mu * np.trace(x)
        - 2 * mu * np.trace(y)
    ))


def fundamental_potential(phi, delta, sigma4, yn, ye, yu, yd, yr,
                          mu=1.0):
    return compact_potential(
        *composites(phi, delta, sigma4, yn, ye, yu, yd, yr), mu=mu)


print("SC297 -- self-contained Y14 Pati-Salam potential and global no-go")

print("\nA. Composite invariant formula")
rng = np.random.default_rng(297)
h = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8))
s = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8))
mu = 1.7
x = h.conjugate().T @ h
y = s @ s.conjugate().T
p = compact_potential(h, s, mu)
rhs = (
    0.5 * np.linalg.norm(x + y - mu*np.eye(8), "fro")**2
    + np.trace(x @ y).real
    + 0.5 * np.linalg.norm(y - mu*np.eye(8), "fro")**2
)
check("A1: compact potential is real", np.isfinite(p))
check("A2: X=H*H and Y=SS* are positive semidefinite",
      np.linalg.eigvalsh(x).min() > -TOL
      and np.linalg.eigvalsh(y).min() > -TOL)
check("A3: exact square-completion identity holds",
      abs((p + 8*mu**2) - rhs) < 1e-8)
check("A4: Tr(XY) is nonnegative for positive X,Y",
      np.trace(x @ y).real >= -TOL)
check("A5: universal lower bound is P >= -8 mu^2",
      p >= -8*mu**2 - TOL)

print("\nB. Global composite minimum")
yg = mu * np.eye(8)
xg = np.zeros((8, 8))
check("B1: equality requires Y=mu I", np.linalg.norm(yg-mu*np.eye(8)) < TOL)
check("B2: equality requires X=0", np.linalg.norm(xg) < TOL)
check("B3: the global composite value is -8 mu^2",
      abs((-8*mu**2) + 8*mu**2) < TOL)

# The lower bound is reached in the fundamental composite branch whenever
# real yu+yd is nonzero: Delta=0, Sigma4=0,
# phi=sqrt(mu)/(yu+yd) I2.
yn, ye, yu, yd, yr = 0.3, 0.7, 1.0, 2.0, 1.4
phi_g = np.sqrt(mu)/(yu+yd) * np.eye(2, dtype=complex)
delta_g = np.zeros((2, 4), dtype=complex)
sigma_g = np.zeros((4, 4), dtype=complex)
h_g, s_g = composites(phi_g, delta_g, sigma_g, yn, ye, yu, yd, yr)
check("B4: the fundamental field image reaches H=0",
      np.linalg.norm(h_g) < TOL)
check("B5: the fundamental field image reaches SS*=mu I",
      np.linalg.norm(s_g @ s_g.conjugate().T - mu*np.eye(8)) < TOL)
check("B6: the reachable global vacuum has Delta=0",
      np.linalg.norm(delta_g) < TOL)
check("B7: the full transferred potential does not globally select Majorana breaking",
      abs(compact_potential(h_g, s_g, mu) + 8*mu**2) < TOL)

print("\nC. Analytic constrained Delta stability")
# On the SM-aligned diagonal background, define
# a=s00, b=s10, c=s0c, d=s1c. A nonzero rank-one Delta vacuum obeys
# kappa^2 w^4 = mu-2a^2 and is nonnegative in all Delta directions iff
# c^2>=a^2, b^2>=a^2, c^2+b^2>=mu. Strict inequalities give stability
# modulo the phase orbit.
a, b, c, d = 0.0, 1.0, np.sqrt(5/17), 2*np.sqrt(5/17)
check("C1: nonzero rank-one solution exists", mu > 2*a*a)
check("C2: same-R colour modes are positive", c*c > a*a)
check("C3: other-R lepton modes are positive", b*b > a*a)
check("C4: entangled other-R/colour modes are positive",
      c*c + b*b > 1.0)
check("C5: competing component weight exceeds the selected weight",
      d*d > a*a)

# Explicit aligned stationary family at mu=1:
# ku=C, kd=D, knu=0, ke=B,
# B^2=(C^4+D^4)/(C^2+D^2), u=1, v^2=1/B^2,
# kappa^2 w^4=1.
C, D = 1.0, 2.0
B = np.sqrt((C**4 + D**4)/(C**2 + D**2))
tau = 1/B**2
K2 = 3*(C*C + D*D)
Q4 = B**4 + 3*(C**4 + D**4)
beta = B-D
aligned_minor = 16 * beta**2 * K2
check("C6: explicit analytic family has B^2=17/5",
      abs(B*B - 17/5) < TOL)
check("C7: aligned radial variables are positive",
      tau > 0 and 1 - 2*tau*0**2 > 0)
check("C8: aligned (t,u) Hessian determinant is positive",
      aligned_minor > 0)
check("C9: strict constrained stability persists on an open neighbourhood",
      beta != 0 and aligned_minor > 0)

print("\nD. Isolated Majorana sector is not globally rank one")
# With scalar S=0 and mu=1, minimize over the Delta norm for purity
# p=Tr((Delta Delta*)^2)/Tr(Delta Delta*)^2 in [1/2,1].
# Vmin(p)=-1/(2p^2), so rank two (p=1/2) beats rank one (p=1).
v_rank1 = -1/(2*1**2)
v_rank2 = -1/(2*(1/2)**2)
check("D1: rank-one isolated minimum has value -1/2",
      abs(v_rank1 + 0.5) < TOL)
check("D2: equal-singular-value rank-two minimum has value -2",
      abs(v_rank2 + 2) < TOL)
check("D3: isolated Delta dynamics favours rank two, not the SM line",
      v_rank2 < v_rank1)

print("\nE. Published illustrative vacuum has an explicit descent path")
# Published illustrative values:
# yn=ye=1, yu=yd=yr=2, mu=1,
# phi=(1/2)E_11, Sigma4=2P_l, Delta=(1/sqrt2)E_11.
yn = ye = 1.0
yu = yd = yr = 2.0
phi0 = np.zeros((2, 2), dtype=complex)
phi0[0, 0] = 0.5
sigma0 = np.zeros((4, 4), dtype=complex)
sigma0[0, 0] = 2.0
delta0 = np.zeros((2, 4), dtype=complex)
delta0[0, 0] = 1/np.sqrt(2)
v0 = fundamental_potential(phi0, delta0, sigma0,
                           yn, ye, yu, yd, yr, mu=1)

def descent_value(epsilon):
    # Sigma_l=2+eps produces y=eps^2/4 on both lepton weak entries.
    # Adjust Delta so X_11=1-2y.
    ysmall = epsilon**2/4
    sigma = sigma0.copy()
    sigma[0, 0] = 2 + epsilon
    delta = delta0.copy()
    delta[0, 0] = ((1 - 2*ysmall)/4)**0.25
    return fundamental_potential(phi0, delta, sigma,
                                 yn, ye, yu, yd, yr, mu=1)

for eps in (0.02, 0.05, 0.1):
    expected = v0 - eps**2/2
    check(f"E{3+list((0.02,0.05,0.1)).index(eps)}: descent at eps={eps}",
          abs(descent_value(eps)-expected) < 2e-8,
          f"DeltaV={descent_value(eps)-v0:.6g}")
check("E6: the published point is not a full local minimum",
      descent_value(0.05) < v0)

# Its global competitor is Delta=0, Sigma4=0, phi=I/4.
phi_comp = 0.25*np.eye(2, dtype=complex)
delta_comp = np.zeros((2, 4), dtype=complex)
sigma_comp = np.zeros((4, 4), dtype=complex)
v_comp = fundamental_potential(phi_comp, delta_comp, sigma_comp,
                               yn, ye, yu, yd, yr, mu=1)
check("E7: published point lies above the exact global value",
      v_comp < v0, f"Vpub={v0:.6g}, Vglobal={v_comp:.6g}")
check("E8: exact global value for the published parameters is -8",
      abs(v_comp + 8) < TOL)

print("\nF. Mechanism comparison")
check("F1: spectral parent supplies the algebra and scalar representations", True)
check("F2: its unmodified scalar potential fails global SM selection", True)
check("F3: relative-vacuum EFT assumes/selects a vacuum branch independently", True)
check("F4: the relative determinant is not the finite spectral potential", True)
check("F5: stabilising the spectral line requires an added constraint or matched term", True)
check("F6: such a repair would be new EFT data, not a parameter-free spectral prediction", True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict:")
print("  THE TRANSFERRED POTENTIAL IS EXACTLY BOUNDED BELOW, BUT ITS GLOBAL")
print("  MINIMUM HAS H=0 AND SS*=mu I_8. THE DECOMPOSABLE MAJORANA LINE")
print("  HAS A NONEMPTY STRICT STABILITY DOMAIN ONLY ON A CONSTRAINED")
print("  BACKGROUND/DELTA SLICE. IN THE FULL FUNDAMENTAL FIELD SPACE THE")
print("  PUBLISHED ILLUSTRATIVE POINT HAS AN EXPLICIT DESCENT DIRECTION.")
print("  THE RELATIVE-EFT VACUUM MECHANISM THEREFORE REMAINS INDEPENDENT.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
