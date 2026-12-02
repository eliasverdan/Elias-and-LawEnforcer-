"""lsa_job2_diag_n1.py -- recorded diagnostic for Job 2 (not a protocol check; cannot change a verdict): why N1's
second-derivative sub-check (F_B'' = f to 1e-6 by Richardson finite differences, h = 0.02) missed its tolerance.

Replays N1's members exactly (the same seeded generator, the same call order as lsa_job2_lorentzian_lock.py) and,
for every (member, x) of N1:
 (a) the Richardson finite-difference F_B'' at h in {0.04, 0.02, 0.01, 0.005, 0.0025}, against f;
 (b) the analytic proper-time second derivative, int phi(t) e^{-itx} dt by the Fourier-weight quadrature, against f
     computed independently (closed form for R; the shifted-grid FFT for S).
"""
import sys, pathlib, math, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import lsa_common as L
L.startup(__file__, imports=['lsa_job2_lorentzian_lock.py'])
import numpy as np
from scipy.integrate import quad

say = L.say
T0 = time.time()
rng = np.random.default_rng(20260926)


def member_R():
    K = int(rng.integers(1, 4))
    terms = []
    for _ in range(K):
        n = int(rng.integers(2, 5))
        a = complex(rng.uniform(0.3, 3.0), rng.uniform(-2.0, 2.0))
        w = complex(rng.normal(), rng.normal())
        terms.append((w, n, a))
    return dict(kind='R', terms=terms)


def member_S():
    K = int(rng.integers(1, 4))
    terms = []
    for _ in range(K):
        n = int(rng.integers(2, 5))
        a = complex(rng.uniform(0.3, 3.0), rng.uniform(-2.0, 2.0))
        b = float(rng.uniform(0.01, 0.3))
        w = complex(rng.normal(), rng.normal())
        terms.append((w, n, a, b))
    return dict(kind='S', terms=terms)


def member_S_N1():
    m = member_S()
    m['terms'] = [(w, n, a, float(rng.uniform(0.2, 0.3))) for (w, n, a, b) in m['terms']]
    return m


def fourier(mem, x, power):
    """int_0^inf t^power-scaled phi(t) e^{-itx} dt term by term: power = -2 gives -F_B, power = 0 gives f."""
    tot = 0j
    for term in mem['terms']:
        if mem['kind'] == 'R':
            w, n, a = term; b = 0.0
        else:
            w, n, a, b = term

        def h(t, n=n, a=a, b=b):
            if t <= 0.0:
                return 1.0 if (n + power == 0 and b == 0.0) else 0.0
            return t ** (n + power) * math.exp(-a.real * t - (b / t if b > 0 else 0.0))
        om = a.imag + x
        if abs(om) > 1e-14:
            c = quad(h, 0, np.inf, weight='cos', wvar=abs(om), limlst=200, limit=2000)[0]
            sn = math.copysign(1.0, om) * quad(h, 0, np.inf, weight='sin', wvar=abs(om), limlst=200, limit=2000)[0]
        else:
            c, sn = quad(h, 0, np.inf, limit=2000)[0], 0.0
        tot += w * complex(c, -sn)
    return tot


def F_B(mem, x):
    return -fourier(mem, x, -2)


NFFT, DT = 2 ** 21, 1e-3
TGRID = np.arange(NFFT) * DT


def f_indep(mem, x):
    if mem['kind'] == 'R':
        return sum(w * math.factorial(n) / (a + 1j * x) ** (n + 1) for (w, n, a) in mem['terms'])
    t = np.maximum(TGRID, 1e-300)
    ph = np.zeros(NFFT, complex)
    for (w, n, a, b) in mem['terms']:
        with np.errstate(over='ignore', under='ignore', divide='ignore'):
            ph += w * t ** n * np.exp(-a * t - b / t)
    ph[0] = 0.0
    return complex(DT * np.sum(ph * np.exp(-1j * TGRID * x)))


XS = [-3.0, -2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 3.0]
HS = [0.04, 0.02, 0.01, 0.005, 0.0025]
rows = []
worst = {h: 0.0 for h in HS}
worst_best = 0.0
worst_analytic = 0.0
for fam, maker, nmem in (('R', member_R, 20), ('S', member_S_N1, 20)):
    for i in range(nmem):
        mem = maker()
        for x in XS:
            if fam == 'S' and x not in (-3.0, -1.0, 0.0, 1.0, 3.0):
                continue
            fx = f_indep(mem, x)
            errs = {}
            for h in HS:
                d2 = lambda hh: (F_B(mem, x + hh) - 2 * F_B(mem, x) + F_B(mem, x - hh)) / hh ** 2
                d2r = (4 * d2(h / 2) - d2(h)) / 3
                errs[h] = abs(d2r - fx) / max(abs(fx), 1e-12)
                worst[h] = max(worst[h], errs[h])
            best = min(errs.values())
            worst_best = max(worst_best, best)
            an = fourier(mem, x, 0)
            ea = abs(an - fx) / max(abs(fx), 1e-12)
            worst_analytic = max(worst_analytic, ea)
            tmax = max(term[1] / term[2].real for term in mem['terms'])
            rows.append(dict(fam=fam, member=i, x=x, errs=errs, best=best, analytic=ea, t_scale=tmax))
say('Richardson F_B\'\' against f, largest relative error over N1\'s rows, by step h: %s'
    % {h: '%.2e' % worst[h] for h in HS})
say('   (the run used h = 0.02: %.2e) ; best over h, worst row: %.2e' % (worst[0.02], worst_best))
bad = sorted(rows, key=lambda r: -r['errs'][0.02])[:6]
for r in bad:
    say('   worst rows at h = 0.02: %s member %d, x = %+.1f, t-scale n/Re a = %.1f ; errors by h %s'
        % (r['fam'], r['member'], r['x'], r['t_scale'], {h: '%.1e' % e for h, e in r['errs'].items()}))
say('analytic proper-time second derivative int phi e^{-itx} dt against the independent f (closed form R, FFT S): '
    'largest relative difference %.2e' % worst_analytic)
L.save_json('lsa_job2_diag_n1.json', dict(worst_by_h=worst, worst_best=worst_best, worst_analytic=worst_analytic,
                                          rows=rows))
say('done, %.0f s' % (time.time() - T0))
