"""Scoping FUB, case B: can a sequential fourth (fifth) family with masses be carried through the desert to m_R(N)?

Usage: py -3.11 fub_sm4.py > out/fub_sm4_run1_output.txt

Question. Reading N of the record has the Standard Model alone between the weak scale and m_R (a "desert"), with
the SM quartic slightly negative at m_R and the vacuum long-lived (GL NOTE: lambda(m_R) = -0.009, margin 0.015).
An added chiral family gets its masses from the same Higgs doublet, so its Yukawa couplings are m/174 GeV. Do the
quartic and the Yukawas survive to m_R(N) when the added family is as light as DIRECT searches allow?
The Higgs-production exclusion of a fourth family (gg -> h enhanced ~9x) is NOT used here.

Method (independent short script; only fns_sm.py is imported, read-only, for the N-family SM beta functions):
  state (g1, g2, g3, y_t, lambda, then for each added family y_U, y_D, y_E, y_NU)
  SM part: fns_sm.beta_sm_N(N) (two-loop, N families in the gauge and two-loop terms).
  Added-family Yukawas at ONE loop:  T4 = sum over added families of 3 (yU^2 + yD^2) + yE^2 + yNU^2
    16pi^2 dy_t/dt     += y_t T4
    16pi^2 dlam/dt     += 4 lam T4 - 2 sum (3 yU^4 + 3 yD^4 + yE^4 + yNU^4)
    16pi^2 dyU/dt = yU [3/2 (yU^2 - yD^2) + T - 17/20 g1^2 - 9/4 g2^2 - 8 g3^2],  T = 3 y_t^2 + T4
    16pi^2 dyD/dt = yD [3/2 (yD^2 - yU^2) + T -  1/4 g1^2 - 9/4 g2^2 - 8 g3^2]
    16pi^2 dyE/dt = yE [3/2 (yE^2 - yNU^2) + T - 9/4 g1^2 - 9/4 g2^2]
    16pi^2 dyNU/dt = yNU [3/2 (yNU^2 - yE^2) + T - 9/20 g1^2 - 9/4 g2^2]         (g1 GUT-normalised)
  Start at M_t = 172.57 GeV with y = m / 174.104 (tree level; no threshold corrections; the added family is active
  from M_t up, even when heavier: this UNDERSTATES its effect below its mass and is immaterial for the verdict).
  Conventions: V = lam |H|^4, m_h^2 = 2 lam v^2 (lam(M_t) = 0.12604, the record's value: m_h is DATA).
  Events: (LP) a Yukawa or lam reaches sqrt(4 pi); (Z) lam = 0; (META) lam < -0.065 / (1 - 0.01 ln(v / mu)), the
  textbook zero-temperature lifetime bound (Isidori-Ridolfi-Strumia form; NOT the record's own lifetime criterion).
  PASS = no LP and no META event below m_R(N) (m_R(N) from fns_sm.matching, two-loop gauge).

Direct lower limits used (EMPIRICAL; quoted from memory of PDG listings, not re-read today):
  charged lepton > 100.8 GeV (LEP); neutral lepton > 45.0 (stable, Dirac, Z width) or 90.3 GeV (unstable Dirac, LEP);
  quarks: > ~100 GeV model-independent (LEP), > ~350 GeV (Tevatron), > ~700 GeV (LHC 7-8 TeV chiral searches).

PRE-REGISTRATION (19 Nov 2026, before the first run)
  Q1. Control N = 3: lam(m_R) = -0.009 to -0.015, no META event below m_R.                                (95 %)
  Q2. N = 4 with all four added fermions at one common mass m4: the largest m4 that PASSES is 70-110 GeV.
      I cannot say before computing on which side of LEP's 100.8 GeV it falls.
  Q3. N = 4 at the LEP-only floor (U = D = 100, E = 100.8, NU = 45): FAIL 60 %.
  Q4. N = 4 with quarks at 350 GeV or 700 GeV: FAIL, META within two decades of the weak scale (97 %); at 700 GeV
      the starting Yukawa (4.0) is already above sqrt(4 pi) = 3.54.
  Q5. N = 5 fails wherever N = 4 fails, and its largest passing common mass is lower.
  Q6. Classification fixed in advance: any failure here is MIXED = a structural condition (the desert to m_R with a
      long-lived vacuum and perturbative Yukawas) times EMPIRICAL mass limits. It is generic to every model with a
      desert above the weak scale and is not a derivation of three.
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

K = 16 * math.pi ** 2; V = 174.104; VEW = 246.22; S4P = math.sqrt(4 * math.pi)
LAM0 = 0.12604 - 0.00004 * (FS.MT - 173.34)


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


def meta_bound(t):
    return -0.065 / (1 - 0.01 * math.log(VEW / math.exp(t)))


def run(N, masses, mu_top=None):
    """masses: list of (mU, mD, mE, mNU) for the N - 3 added families. Returns a dict of event scales."""
    nadd = len(masses)
    assert nadd == max(N - 3, 0)
    m = FS.matching(N)
    mR = FS.MR3 * m['mR'] / FS.matching(3)['mR']
    y0 = FS.sm_init_N(LAM0, N) + [x / V for fam in masses for x in fam]
    if max(abs(v) for v in y0[3:]) >= S4P:
        return dict(N=N, mR=mR, start_nonpert=True, LP=FS.MT, PASS=False)
    ev_lp = lambda t, y: S4P - np.abs(y[3:]).max()
    ev_lp.terminal = True
    ev_z = lambda t, y: y[4]
    ev_m = lambda t, y: y[4] - meta_bound(t)
    top = mu_top or 1e19
    s = solve_ivp(lambda t, y: rhs(t, y, N, nadd), (math.log(FS.MT), math.log(top)), y0, method='LSODA', rtol=1e-9,
                  atol=1e-12, events=[ev_lp, ev_z, ev_m], dense_output=True)
    f = lambda e: (math.exp(e[0]) if len(e) else None)
    LP, Z, ME = f(s.t_events[0]), f(s.t_events[1]), f(s.t_events[2])
    tR = math.log(mR)
    lam_mR = float(s.sol(tR)[4]) if s.t[-1] >= tR else None
    ok = (LP is None or LP > mR) and (ME is None or ME > mR)
    return dict(N=N, mR=mR, LP=LP, Z=Z, META=ME, lam_mR=lam_mR, PASS=bool(ok), y_mR=(s.sol(tR)[3:].tolist() if lam_mR
                                                                                  is not None else None))


def fmt(x):
    return '   none  ' if x is None else '%9.3e' % x


def line(tag, r):
    print('%-44s N=%d m_R %.3e | lam=0 at %s | META at %s | LP at %s | lam(m_R) %s | %s'
          % (tag, r['N'], r['mR'], fmt(r.get('Z')), fmt(r.get('META')), fmt(r.get('LP')),
             ('%+.4f' % r['lam_mR']) if r.get('lam_mR') is not None else '  n/a  ', 'PASS' if r['PASS'] else 'FAIL'),
          flush=True)


print('case B: sequential added families through the desert (events in GeV)')
print('--- controls')
line('N = 2 (lightest family removed; gauge only)', run(2, []))
r3 = run(3, []); line('N = 3 (the Standard Model)', r3)
print('--- N = 4, one common mass m4 for (U, D, E, NU)')
for m4 in (20, 40, 60, 70, 80, 90, 100, 110, 120, 150, 200, 350, 500, 700):
    line('m4 = %d GeV' % m4, run(4, [(m4,) * 4]))


def passes(N, m4):
    return run(N, [(m4,) * 4] * (N - 3))['PASS']


def edge(N):
    lo, hi = 5.0, 400.0
    assert passes(N, lo) and not passes(N, hi)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if passes(N, mid):
            lo = mid
        else:
            hi = mid
    return lo


e4 = edge(4)
print('largest passing common mass, N = 4: %.1f GeV' % e4)
print('--- N = 4, direct-search floors')
line('LEP floor: U=D=100, E=100.8, NU=45', run(4, [(100, 100, 100.8, 45)]))
line('LEP floor: U=D=100, E=100.8, NU=90.3', run(4, [(100, 100, 100.8, 90.3)]))
line('leptons only heavy: U=D=1, E=100.8, NU=45', run(4, [(1, 1, 100.8, 45)]))
line('Tevatron: U=D=350, E=100.8, NU=90.3', run(4, [(350, 350, 100.8, 90.3)]))
line('LHC: U=D=700, E=100.8, NU=90.3', run(4, [(700, 700, 100.8, 90.3)]))
# quark edge with leptons at the LEP floor
lo, hi = 1.0, 400.0
if run(4, [(lo, lo, 100.8, 45)])['PASS']:
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if run(4, [(mid, mid, 100.8, 45)])['PASS']:
            lo = mid
        else:
            hi = mid
    print('largest passing common quark mass with (E, NU) = (100.8, 45): %.1f GeV' % lo)
else:
    print('with (E, NU) = (100.8, 45) no quark mass passes (leptons alone fail)')
# lepton edge with massless-ish quarks
lo, hi = 1.0, 600.0
for _ in range(40):
    mid = 0.5 * (lo + hi)
    if run(4, [(1, 1, mid, mid)])['PASS']:
        lo = mid
    else:
        hi = mid
print('largest passing common lepton mass with quarks at 1 GeV: %.1f GeV' % lo)
print('--- T0-type relation for the added family (Dirac neutrino mass = up-type mass, leptons = down-type at m_R is')
print('    NOT imposed here; the floors above are weaker than any such relation)')
print('--- N = 5, one common mass for both added families')
for m4 in (20, 40, 60, 80, 100):
    line('m4 = m5 = %d GeV' % m4, run(5, [(m4,) * 4] * 2))
e5 = edge(5)
print('largest passing common mass, N = 5: %.1f GeV' % e5)
print('--- sensitivity of the N = 4 edge to the lifetime criterion: PASS redefined as lam(mu) > -0.03 and > -0.10')
for cut in (-0.03, -0.10):
    lo, hi = 5.0, 400.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        y0 = FS.sm_init_N(LAM0, 4) + [mid / V] * 4
        mR = run(4, [(mid,) * 4])['mR']
        ev = lambda t, y: y[4] - cut
        ev.terminal = True
        ev2 = lambda t, y: S4P - np.abs(y[3:]).max()
        ev2.terminal = True
        s = solve_ivp(lambda t, y: rhs(t, y, 4, 1), (math.log(FS.MT), math.log(mR)), y0, method='LSODA', rtol=1e-9,
                      atol=1e-12, events=[ev, ev2])
        if s.status == 0:
            lo = mid
        else:
            hi = mid
    print('  cut %.2f: largest passing common mass %.1f GeV' % (cut, lo))
print('done')
