"""Scoping FUB, case E: the Higgs-Parity coincidence at N families (short; fns_sm imported read-only; fub_sm4's rhs copied).

Usage: py -3.11 fub_hp.py > out/fub_hp_run1_output.txt

Record (SPEC J2, 12 Nov note; higgs_parity_scoping_2026-11-12/NOTE.md): on the two-step line the three-coupling value
of m_R is the zero of c(mu) = 5/alpha_1 - 9/alpha_2 + 4/alpha_3 in the Standard-Model running (1.39e10 GeV at one
loop), and within errors that is where the SM quartic vanishes (3.2e10 at two loops). Higgs Parity predicts the
coincidence; the record has HP-CLOSED (its fermion mediators break K2; the author kept K2 on 12 Nov). So this is a
premise the record has DECLINED. Question here: is the coincidence special to N = 3?

Computed for N = 2..5: mu_c(N), the zero of c(mu) (one loop and two loops, SM running with N families, added
families massless or with a common mass m4), and mu_lam(N), the zero of the quartic (fub_sm4.rhs: two-loop SM with
N families + one-loop added Yukawas). M_t varied by +-0.5 and +-1.0 GeV at N = 2, 3.

NOT BLIND. fub_sm4's run 1 had already printed lam = 0 at 1.9e8 (N = 2), 2.9e10 (N = 3), no zero for a light added
family at N = 4, 5, and 9.8e9 at m4 = 60 GeV, before this script was written.
PRE-REGISTRATION (19 Nov 2026, before the first run of THIS script; what is still open)
  E1. mu_c at one loop is N-independent (complete families shift every 1/alpha equally): 1.39e10 GeV.     (certain)
  E2. mu_c at two loops moves by less than a factor 2 per family.                                          (70 %)
  E3. N = 2: ln(mu_lam / mu_c) = -4 or so; not repaired by M_t within +-1 GeV.                             (75 %)
  E4. N = 4: with massless added fermions no zero; a common mass near 55-60 GeV restores the coincidence; at the
      LEP floor it fails by five decades. So for N >= 4 the coincidence is a one-parameter relation, excluded only
      through EMPIRICAL mass limits; for N = 2 it fails outright.                                           (80 %)
  E5. Classification fixed in advance: conditional on a premise the record has closed (HP), and at N >= 4 MIXED.
"""
import sys, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'family_number_scan_2026-11-11' / 'working'))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import fns_sm as FS


class B:                                              # fub_sm4's constants and rhs, copied verbatim (fub_sm4 has no
    V = 174.104; S4P = math.sqrt(4 * math.pi)         # main guard, so it is not imported)

    @staticmethod
    def fmt(x):
        return '   none  ' if x is None else '%9.3e' % x


K = 16 * math.pi ** 2


def rhs(t, y, N, nadd):
    d = list(FS.beta_sm_N(t, y[:5], N))
    g1, g2, g3, yt, lam = y[:5]
    g12, g22, g32 = g1 * g1, g2 * g2, g3 * g3
    F = np.asarray(y[5:]).reshape(nadd, 4) if nadd else np.zeros((0, 4))
    T4 = float(np.sum(3 * (F[:, 0] ** 2 + F[:, 1] ** 2) + F[:, 2] ** 2 + F[:, 3] ** 2))
    Q4 = float(np.sum(3 * F[:, 0] ** 4 + 3 * F[:, 1] ** 4 + F[:, 2] ** 4 + F[:, 3] ** 4))
    d[3] += yt * T4 / K
    d[4] += (4 * lam * T4 - 2 * Q4) / K
    T = 3 * yt * yt + T4
    out = []
    for (yU, yD, yE, yN) in F:
        out += [yU * (1.5 * (yU ** 2 - yD ** 2) + T - 17 / 20 * g12 - 9 / 4 * g22 - 8 * g32) / K,
                yD * (1.5 * (yD ** 2 - yU ** 2) + T - 1 / 4 * g12 - 9 / 4 * g22 - 8 * g32) / K,
                yE * (1.5 * (yE ** 2 - yN ** 2) + T - 9 / 4 * g12 - 9 / 4 * g22) / K,
                yN * (1.5 * (yN ** 2 - yE ** 2) + T - 9 / 20 * g12 - 9 / 4 * g22) / K]
    return d + out


B.rhs = staticmethod(rhs)

PI = math.pi


def mu_c(N, loops, Mt=FS.MT):
    y0 = FS.sm_init_N(0.126, N, Mt=Mt)[:4]
    s = solve_ivp(lambda t, y: FS.rhs_p04(t, y, N, loops), (math.log(FS.MT), math.log(1e16)), y0, method='DOP853',
                  rtol=1e-12, atol=1e-14, dense_output=True)

    def c(t):
        g = s.sol(t)[:3]; a = 4 * PI / g ** 2
        return 5 * a[0] - 9 * a[1] + 4 * a[2]
    ts = np.linspace(math.log(1e6), math.log(1e16), 300); v = [c(t) for t in ts]
    for a, b, va, vb in zip(ts[:-1], ts[1:], v[:-1], v[1:]):
        if va * vb < 0:
            return math.exp(brentq(c, a, b, xtol=1e-12))
    return None


def mu_lam(N, masses, Mt=FS.MT):
    nadd = len(masses)
    lam0 = 0.12604 - 0.00004 * (Mt - 173.34)
    y0 = FS.sm_init_N(lam0, N, Mt=Mt) + [x / B.V for fam in masses for x in fam]
    ev = lambda t, y: y[4]
    ev.terminal = True
    ev2 = lambda t, y: B.S4P - np.abs(y[3:]).max()
    ev2.terminal = True
    s = solve_ivp(lambda t, y: B.rhs(t, y, N, nadd), (math.log(FS.MT), math.log(1e16)), y0, method='LSODA', rtol=1e-9,
                  atol=1e-12, events=[ev, ev2])
    return math.exp(s.t_events[0][0]) if len(s.t_events[0]) else None


def show(tag, N, masses, Mt=FS.MT):
    c1, c2, l = mu_c(N, 1, Mt), mu_c(N, 2, Mt), mu_lam(N, masses, Mt)
    r = ('ln(mu_lam/mu_c2) %+.2f' % math.log(l / c2)) if (l and c2) else 'no zero of lambda below 1e16'
    print('%-46s mu_c 1L %s  2L %s | mu_lam %s | %s' % (tag, B.fmt(c1), B.fmt(c2), B.fmt(l), r), flush=True)
    return c2, l


print('case E: three-coupling scale mu_c and the quartic zero mu_lam (GeV)')
for N in (2, 3):
    for dM in (0.0, -1.0, -0.5, 0.5, 1.0):
        show('N = %d, M_t = %.2f' % (N, FS.MT + dM), N, [], FS.MT + dM)
# M_t that would repair N = 2
try:
    f = lambda Mt: math.log((mu_lam(2, [], Mt) or 1e16) / mu_c(2, 2, Mt))
    Mt2 = brentq(f, 172.0, 180.0, xtol=1e-3)
    print('N = 2: the coincidence would need M_t = %.2f GeV (data: 172.57 +- 0.3)' % Mt2)
except Exception as e:
    print('N = 2: no M_t in [172, 180] repairs it (%r)' % e)
for N in (4, 5):
    show('N = %d, added families massless' % N, N, [(1e-3,) * 4] * (N - 3))
for m4 in (40, 50, 55, 60, 65, 70):
    show('N = 4, common m4 = %d' % m4, 4, [(m4,) * 4])
show('N = 4, LEP floor (100, 100, 100.8, 45)', 4, [(100, 100, 100.8, 45)])
show('N = 4, leptons at floor, quarks 1 GeV', 4, [(1, 1, 100.8, 45)])
try:
    g = lambda m: math.log((mu_lam(4, [(m,) * 4]) or 1e16) / mu_c(4, 2))
    m4s = brentq(g, 45.0, 75.0, xtol=1e-2)
    print('N = 4: the coincidence holds at a common mass m4 = %.1f GeV (below the LEP charged-lepton floor 100.8)' % m4s)
except Exception as e:
    print('N = 4: no common mass in [45, 75] restores it (%r)' % e)
print('done')
