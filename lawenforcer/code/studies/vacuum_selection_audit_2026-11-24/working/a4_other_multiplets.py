"""Maximum of the gauge quartic F on the other scalar multiplets of the model, to extend the decuplet theorem to the
whole field space.  Because the vector mass matrix is additive over irreducible fields, tr M^4 is a convex function of
the norm fractions, so its maximum on the full unit sphere sits in a single multiplet.  Here: the maxima on the
bidoublet (1,2,2) and on Sigma = (15,2,2), compared with F(SM) on the triplet, for g_L = g_R.

F is in the normalisation of a1_trm4.py (record's tr M^4 = 4 F).
"""
import sys
import numpy as np
sys.path.insert(0, '.')
from a1_trm4 import su4_generators
from engine import maximise, describe

T4 = su4_generators()
sig = [np.array([[0, 1], [1, 0]], complex) / 2, np.array([[0, -1j], [1j, 0]]) / 2, np.diag([0.5, -0.5]).astype(complex)]
I2 = np.eye(2)

def bidoublet_gens(gL, gR):
    # Phi_{a b}: SU(2)_L on a, SU(2)_R on b (as a doublet; conjugation is immaterial for F)
    return [gL * np.kron(s, I2) for s in sig] + [gR * np.kron(I2, s) for s in sig]

def sigma_gens(g4, gL, gR):
    # Sigma = adjoint of SU(4) (15, as coefficient vector) x (2,2)
    f = np.zeros((15, 15, 15))
    for a in range(15):
        for b in range(15):
            c_ab = T4[a] @ T4[b] - T4[b] @ T4[a]
            for c in range(15):
                f[a, b, c] = np.real(-2j * np.trace(c_ab @ T4[c]))
    ad = [-1j * f[a] for a in range(15)]
    I15 = np.eye(15); I4 = np.eye(4)
    return ([g4 * np.kron(A, I4) for A in ad] + [gL * np.kron(I15, np.kron(s, I2)) for s in sig]
            + [gR * np.kron(I15, np.kron(I2, s)) for s in sig])

for (x, y, lab) in [(0.56809 ** 2, 0.540755 ** 2, 'physical at m_R (t = 0.906)'), (1.0, 3.0, 't = 3'), (1.0, 5.9, 't = 5.9')]:
    g4, gR = np.sqrt(x), np.sqrt(y)
    Fsm = (15 * x * x + 12 * x * y + 6 * y * y) / 4
    print('==', lab, ' F(SM on the triplet) =', Fsm)
    Tb = bidoublet_gens(gR, gR)
    r = maximise(Tb, 4, nstart=20)
    describe(r[0][1], Tb, 'bidoublet maximum')
    print('   ratio to F(SM):', r[0][0] / Fsm)
    Ts = sigma_gens(g4, gR, gR)
    r = maximise(Ts, 60, nstart=24)
    describe(r[0][1], Ts, 'Sigma (15,2,2) maximum')
    print('   ratio to F(SM):', r[0][0] / Fsm, '  end values:', np.unique(np.round([q[0] for q in r], 5)))
