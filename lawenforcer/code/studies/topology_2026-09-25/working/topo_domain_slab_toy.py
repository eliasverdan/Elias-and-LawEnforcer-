"""topo_domain_slab_toy.py -- the two-region test rotated into a fifth dimension (exploratory toy, not pre-registered).

Inside slab |y| < d: massless 5D fermion with a uniform Majorana coupling sigma on chi1 chi1 (the condensate).
Outside |y| > d: PS-invariant, Gamma-odd 5D Dirac mass m = s_L M (y < -d) and s_R M (y > d):
  kink (s_L, s_R) = (-, +): index 1, one chiral zero mode spread over the slab;
  same (+, +): index 0, no zero mode (both slab ends carry the same bag).
Same Takagi reduction and rank-one-versus-spread test as topo_domain_wall_toy.py (D < 0 means the SM shape wins).
Also prints the analytic flat-4D (bulk) expectation scaled by the slab width, to separate bulk and boundary parts."""
import sys, pathlib, math
HERE = pathlib.Path(__file__).resolve().parent
DEPS = HERE.parents[2] / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))
import numpy as np


def op(N, L, M, d, sig, config):
    a = L / N
    y = (np.arange(N) - N // 2) * a
    sL, sR = config
    m = np.where(y < -d, sL * M, np.where(y > d, sR * M, 0.0))
    # periodic box: the far region |y| ~ L/2 joins s_R M to s_L M; for the kink config that is an antikink far away
    Dm = (np.roll(np.eye(N), 1, axis=1) - np.eye(N)) / a
    Q = Dm + np.diag(m)
    S = np.diag(np.where(np.abs(y) <= d, sig, 0.0))
    return np.block([[S, Q.T], [Q, np.zeros((N, N))]])


def D_of_t(N, L, M, d, c, config, ts):
    K = []
    for s in (0.0, math.sqrt(c), math.sqrt(c / 2)):
        ev = np.linalg.eigvalsh(op(N, L, M, d, s, config))
        K.append(np.exp(-np.outer(ts, ev ** 2)).sum(axis=1))
    return (K[1] - K[0]) - 2 * (K[2] - K[0])


def main():
    print(__doc__.split('\n')[0])
    N, L = 600, 60.0
    ts = np.linspace(0.02, 40.0, 2000)
    c = 0.5
    for config, name in (((-1, 1), 'kink (index 1)'), ((1, 1), 'same sign (index 0)')):
        for M in (1.0, 4.0):
            for d in (0.25, 0.5, 1.0, 2.0, 5.0):
                Dt = D_of_t(N, L, M, d, c, config, ts)
                f3 = np.trapezoid(np.exp(-ts) * Dt / 2, ts)
                f2 = np.trapezoid(np.exp(-ts) * Dt / ts, ts)
                # bulk expectation: 2d * flat single mode (1 - e^{-tc/2})^2 per unit length (chi1 only: one Weyl)
                bulk = 2 * d * (1 - np.exp(-ts * c / 2)) ** 2 / (2 * math.sqrt(math.pi)) * 0 + 0
                neg = ts[Dt < 0]
                print('  %-20s M=%.0f d=%.2f  F=(1+x)^-3: %+.3e  F=(1+x)^-2: %+.3e  D<0 for t in %s -> %s' % (
                    name, M, d, f3, f2, 'none' if neg.size == 0 else '[%.2f, %.2f]' % (neg.min(), neg.max()),
                    'RANK ONE' if (f3 < 0 and f2 < 0) else ('spread' if (f3 > 0 and f2 > 0) else 'mixed')))


if __name__ == '__main__':
    main()
