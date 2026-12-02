"""One-loop shift of the plateau height U0 = M^4/(16 beta) (paper 3).

In the Einstein gauge (F = M^2) only fields whose mass depends on Phi can change
the difference U(0) - U(Phi_v) that A_s measures. Phi-independent masses (the
spin-2 partner of the C^2 term, gamma; matter decoupled from Phi) give constants,
which shift the vacuum energy at every Phi equally and are absorbed in today's
Lambda (an observed input in paper 3).

The only Phi-dependent mass is the Weyl vector's, m_w^2 = q^2 (3/2 M^2 + Phi^2/4)
(paper 2, Prop. 10). Its Coleman-Weinberg term, 3 m^4/(64 pi^2) [ln(m^2/mu^2) - 5/6],
is evaluated at the hilltop and at the vacuum Phi_v^2 = M^2/eta and compared with U0.
Also: the C^2 term shifts beta by gamma/6 on de Sitter (paper 2, Prop. 6), and
vanishes on the FRW background (conformally flat).
"""
import numpy as np

M = 1.0
beta = 4.8e8                      # paper 3, eq. (norm)
U0 = M**4 / (16 * beta)
q_over_sqrt_eta = 7.6e-5          # fixed by the dark-matter abundance (paper 3)

def cw(m2, mu2=M**2):
    return 3 * m2**2 / (64 * np.pi**2) * (np.log(m2 / mu2) - 5 / 6)

print("U0 = %.3e M^4,  beta = %.2e" % (U0, beta))
print("\n eta        q          dU_loop/U0 (z = mu/M = 0.1, 1, 10)")
for eta in [1e-6, 1e-5, 1e-4, 1e-3, 2e-3]:
    q = q_over_sqrt_eta * np.sqrt(eta)
    phiv2 = M**2 / eta
    row = []
    for z in [0.1, 1.0, 10.0]:
        mu2 = (z * M)**2
        m0 = q**2 * 1.5 * M**2
        mv = q**2 * (1.5 * M**2 + phiv2 / 4)
        dU = cw(m0, mu2) - cw(mv, mu2)   # change in the hilltop-minus-vacuum height
        row.append(dU / U0)
    print(" %.0e   %.2e   " % (eta, q) + "  ".join("%+.1e" % r for r in row))

# Largest q/sqrt(eta) for which the shift stays below 1% (any eta, z = 1)
for r in [1e-4, 1e-3, 1e-2, 3e-2]:
    eta = 1e-3; q = r * np.sqrt(eta); phiv2 = M**2 / eta
    dU = cw(q**2 * 1.5) - cw(q**2 * (1.5 + phiv2 / 4))
    print("q/sqrt(eta) = %.0e : dU/U0 = %+.1e" % (r, dU / U0))

print("\nC^2 term: beta -> beta + gamma/6 on de Sitter; |gamma| <= 1/4 gives "
      "relative shift <= %.1e" % ((0.25 / 6) / beta))
