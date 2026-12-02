# vacuum_couplings_lens.py -- exploratory: robustness of the lens-quotient (G3221 below M_KK) m_R prediction
# (1) UV uncertainty: boundary conditions alphaBL^-1 = (1+e1) alpha3^-1 at 1/a and alphaR^-1 = (1+e2) alphaL^-1 at 1/b
# (2) content above m_R: extra light multiplets (one loop, complex scalars unless stated)
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.optimize import brentq
MZ = 91.1876; AEM, S2W, AS = 127.951, 0.23122, 0.1180; MBAR = 2.435e18; PI = math.pi
A1 = 0.6 * AEM * (1 - S2W); A2 = AEM * S2W; A3 = 1 / AS
bSM = (41 / 10, -19 / 6, -7)
run = lambda ainv, b, mu, mu0: ainv - b / (2 * PI) * math.log(mu / mu0)


def predict(b3, bL, bR, bBL, e1=0.0, e2=0.0, b3low=-7):
    # 1/a from alpha3 with b3 above m_R: iterate jointly on (m_R, mu_a, mu_b)
    m = 1e10
    for _ in range(200):
        a3 = lambda mu: run(run(A3, b3low, min(m, mu), MZ), b3, mu, min(m, mu))
        mu_a = math.exp(brentq(lambda l: a3(math.exp(l)) - 4 * PI * MBAR ** 2 / (6 * math.exp(2 * l)), 30, 50))
        aL = lambda mu: run(run(A2, bSM[1], min(m, mu), MZ), bL, mu, min(m, mu))
        mu_b = math.exp(brentq(lambda l: aL(math.exp(l)) - 4 * PI * MBAR ** 2 / (4 * math.exp(2 * l)), 30, 50))

        def g(lm):
            mm = math.exp(lm)
            a3M = run(run(A3, b3low, mm, MZ), b3, mu_a, mm)
            aLb = run(run(A2, bSM[1], mm, MZ), bL, mu_b, mm)
            aR = (1 + e2) * aLb + bR / (2 * PI) * math.log(mu_b / mm)
            aBL = (1 + e1) * a3M + bBL / (2 * PI) * math.log(mu_a / mm)
            return 0.6 * aR + 0.4 * aBL - run(A1, bSM[0], mm, MZ)
        grid = np.linspace(math.log(10.0), math.log(min(mu_a, mu_b)) - 1e-6, 600)
        v = [g(x) for x in grid]
        roots = [brentq(g, grid[i], grid[i + 1]) for i in range(len(grid) - 1) if v[i] * v[i + 1] < 0]
        if not roots:
            return None
        mn = math.exp(roots[0])
        if abs(math.log(mn / m)) < 1e-10:
            break
        m = mn
    return m, mu_a, mu_b, mu_b / mu_a


base = dict(b3=-7, bL=-3, bR=-7 / 3, bBL=11 / 2)
print("minimal LR (bidoublet + Delta_R): m_R, 1/a, 1/b, a/b =", ['%.3e' % x for x in predict(**base)])
print("\n(1) UV boundary uncertainty (e1 on alphaBL = alpha3 at 1/a, e2 on alphaR = alphaL at 1/b):")
for e1, e2 in itertools.product((-0.10, -0.05, 0.0, 0.05, 0.10), (-0.10, 0.0, 0.10)):
    r = predict(**base, e1=e1, e2=e2)
    print("   e1 %+.2f e2 %+.2f: m_R = %s" % (e1, e2, ('%.2e GeV' % r[0]) if r else 'no solution below M_KK'))

print("\n(2) content above m_R (added to minimal LR); delta b = (b3, bL, bR, bBL):")
# per complex scalar: (1/3) T(R) x dim(other); B-L normalised T15 = sqrt(3/8)(B-L): (1/3) * (3/8)(B-L)^2 * dim
adds = {
    'Delta_L (1,3,1,2)': (0, 2 / 3, 0, 1.5),
    'extra bidoublet (1,2,2,0)': (0, 1 / 3, 1 / 3, 0),
    'real triplet T_R (1,1,3,0) (Test J)': (0, 0, 1 / 3, 0),
    'real triplets T_L + T_R': (0, 1 / 3, 1 / 3, 0),
    'complex colour octet (8,1,1,0)': (1, 0, 0, 0),
    '2nd Delta_R (1,1,3,2)': (0, 0, 2 / 3, 1.5),
    'doubly-charged-like singlet (1,1,1,4)': (0, 0, 0, (1 / 3) * (3 / 8) * 16),
    'vectorlike lepton doublets (1,2,1,-1)+(1,1,2,-1) Dirac': (0, 2 / 3, 2 / 3, (2 / 3) * 2 * 2 * (3 / 8)),
}
for name, d in adds.items():
    for n in (1, 2, 4):
        b = dict(b3=base['b3'] + n * d[0], bL=base['bL'] + n * d[1], bR=base['bR'] + n * d[2], bBL=base['bBL'] + n * d[3])
        r = predict(**b)
        print("   %d x %-52s m_R = %s  a/b = %s" % (n, name, ('%.2e' % r[0]) if r else 'none',
                                                      ('%.4f' % r[3]) if r else '-'))
# what (bR, bBL) shift would give m_R = 4.5e13 ?
print("\n(3) required shifts: scan dbBL at dbR = 0 and dbR at dbBL = 0 for m_R = 4.5e13 GeV")
for key in ('bBL', 'bR'):
    for d in np.arange(-6, 12.01, 0.5):
        b = dict(base); b[key] += d
        r = predict(**b)
        if r and r[0] > 4.5e13:
            print("   %s shift >= %+.1f gives m_R = %.2e" % (key, d, r[0])); break
    else:
        print("   %s: no shift in [-6, 12] reaches 4.5e13" % key)
