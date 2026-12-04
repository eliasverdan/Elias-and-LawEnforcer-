"""Referee check 2: re-draw psl_run.py's recorded scan (same seed and sampling, own code; partner coefficient from
claim D's closed formula, which T-D and ref_check1 verified), and for every partner-stable radial minimum evaluate the
record's gauge form factor pi_f(q) = 4 int_0^1 xi(1-xi) f(xi(1-xi) q) dxi (restatement lem:formfactor) on
q in [0, 4 r^4] (p <= 2 m_R of the 16) and on [0, 4 yB^2 r^4] (p <= 2 m_R of the added sector).
thm:lock's ghost criterion is pi_f < 0 at some p <= 2 m_R.
"""
import pathlib
import numpy as np
from scipy.optimize import brentq

out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

xg, wg = np.polynomial.legendre.leggauss(200); xi = 0.5*(xg+1); wi = 0.5*wg
def make(pc):
    p = np.polynomial.Polynomial(pc); dp = p.deriv()
    f = lambda u: np.exp(-u)*(p(u)-dp(u))
    gp = lambda x: -np.exp(-x)*p(x)
    P = p + p.deriv(1) + p.deriv(2) + p.deriv(3)
    g = lambda x: np.exp(-x)*P(x)
    return p, f, gp, g
def pif(f, q):
    q = np.atleast_1d(q)[:, None]; k = xi*(1-xi)
    return 4*np.sum(wi*k*f(k*q), axis=1)

rs_ = np.random.default_rng(20251025)
rgrid = np.linspace(0.02, 3.0, 3001)
tried = stable = 0; ghost16 = ghostB = 0; healthy = []
minpis = []
for k in range(600):
    eps = 10**rs_.uniform(-2.5, 0); dl = rs_.uniform(-eps*0.99, 2); a = rs_.uniform(0, 8); b = rs_.uniform(0, 5)
    pc = (eps, -dl, a, -b); p, f, gp, g = make(pc)
    phi0 = p(0) - p.deriv()(0); phi2 = p(0)
    if not (phi0 > 0 and phi2 > 0):
        continue
    for (yB, c) in ((1.5, 3.0), (2.0, 4.0), (1.3, 6.0)):
        h = lambda r: gp(r**4) + yB**2*gp(yB**2*r**4)
        hv = h(rgrid)
        rs = [brentq(h, rgrid[i], rgrid[i+1]) for i in range(len(rgrid)-1) if hv[i] < 0 <= hv[i+1]]
        if not rs:
            continue
        Vr = lambda r: g(r**4) + g(yB**2*r**4)
        r = min(rs, key=Vr)
        tried += 1
        d2 = 2*r*r*(2*gp(0)*(1 + yB**2*(1-c/2)**2) + (c*c/2)*yB**2*gp(yB**2*r**4))
        if d2 > 1e-8:
            stable += 1
            q16 = np.linspace(0, 4*r**4, 400); qB = np.linspace(0, 4*yB**2*r**4, 800)
            m16 = pif(f, q16).min(); mB = pif(f, qB).min()
            minpis.append(m16)
            ghost16 += m16 < 0; ghostB += mB < 0
            if m16 >= 0:
                healthy.append((pc, yB, c, r, d2, m16, mB))
say('scan re-drawn: radial minima tried %d, partner-stable %d (%.1f%%)  [psl run-1 log: 1773, 716]' % (tried, stable, 100*stable/max(tried, 1)))
say('partner-stable points with pi_f < 0 somewhere on [0, 4 r^4] (p <= 2 m_R of the 16): %d of %d' % (ghost16, stable))
say('partner-stable points with pi_f < 0 somewhere on [0, 4 yB^2 r^4]: %d of %d' % (ghostB, stable))
if minpis:
    say('largest min_{q<=4r^4} pi_f among partner-stable points: %.4g' % max(minpis))
for e in healthy[:10]:
    say('  ghost-free on [0,4r^4]:', e)
pathlib.Path(__file__).with_suffix('.out.txt').write_text('\n'.join(out) + '\n', encoding='utf-8')
