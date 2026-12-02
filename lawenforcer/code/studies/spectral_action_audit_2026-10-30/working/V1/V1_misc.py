"""V1_misc.py -- verifier V1, item 5 (F-1, L-4, L-8, L-9). Own code; the record's RNG sequence is replayed, not imported.

F-1  Sharp cutoff f = theta(1 - u): along a ray D_F -> t D_F the exact density sum_i F(t^2 lambda_i) is flat once every
     nonzero t^2 lambda_i >= 1 (F' = 0 there), although f > 0 near zero. CONTROL: heat kernel, strictly decreasing.
L-4  Cone points: for X with singular values (s1, s2), the Takagi values of H(X) are (s1^2, s2^2, s1 s2, s1 s2) and the
     m-vector is their squares. Is the Job 2 vector (1, r^2, r, r) the m-vector of SOME cone point? CONTROL: the Takagi
     vector itself is not the m-vector of the cone point with the same singular-value ratio.
L-8  Sign-changing admissible f = e^-u - B e^{-kappa u}: a radial stationary point F'(m*) = 0 at m* > 0 exists, i.e.
     prop:notree needs f >= 0. CONTROL: f >= 0 has none.
L-9  Replay of orch_lock_check.py's 40 draws (seed 20260922, same order of rng.uniform calls); count the cutoffs that
     change sign on [0, inf); recount the rank-one-preferred cases with own V and pi_f code.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

def say(*a):
    print(*a, flush=True)

# ------------------------------------------------------------------ F-1
lam = np.array([0.3, 0.7, 1.9, 0.0, 0.0])         # eigenvalues of D_F^2/Lambda^2 at t = 1 (two zeros)
def F_sharp(m): return np.where(m < 1.0, 0.5 * (1.0 - m) ** 2, 0.0)
def F_heat(m): return np.exp(-m)
def dens(Ff, t): return Ff(t * t * lam).sum()
ts = np.linspace(0.2, 3.0, 2801)
d_sharp = np.gradient(np.array([dens(F_sharp, t) for t in ts]), ts)
d_heat = np.gradient(np.array([dens(F_heat, t) for t in ts]), ts)
tstar = 1.0 / np.sqrt(lam[lam > 0].min())
flat = ts[np.abs(d_sharp) < 1e-12]
say('F-1: sharp cutoff: density derivative exactly 0 for t >= %.4f (all nonzero t^2 lambda >= 1; predicted %.4f); '
    'max |d/dt| beyond = %.1e' % (flat.min(), tstar, np.abs(d_sharp[ts > tstar + 1e-3]).max()))
say('     -> "strictly decreasing whenever D_F != 0 and f > 0 near zero" is FALSE for this f >= 0 (f = 1 near 0).')
say('     CONTROL heat kernel: max d/dt = %.3e < 0 everywhere: %s' % (d_heat.max(), d_heat.max() < 0))

# ------------------------------------------------------------------ L-4
def composite(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2 * I + a, 2 * J + b] = X[J, a] * X[I, b]
    return H
for r in (0.5, 1.0):
    v = np.array([1.0, r * r, r, r]); v = v / v.sum()             # Job 2's 'cone y/x = r' (lsa_job2 l.170-172)
    found = None
    for s in (r, np.sqrt(r)):                                       # singular-value ratio r, or sqrt(r)
        X = np.zeros((4, 2), complex); X[3, 0] = 1.0; X[0, 1] = s
        sig = np.sort(np.linalg.svd(composite(X), compute_uv=False))[::-1][:4]
        m = sig ** 2; m = m / m.sum()
        match = np.allclose(np.sort(m), np.sort(v), atol=1e-12)
        say('L-4: Job 2 vector y/x = %.1f  %s ; cone point with singular ratio %.4f: m = %s  -> equal: %s'
            % (r, np.round(np.sort(v)[::-1], 6), s, np.round(np.sort(m)[::-1], 6), match))
say('     -> (1, r^2, r, r) is the m-vector of the cone point with singular-value ratio sqrt(r) (= Q-eigenvalue ratio r);'
    ' at r = 1 both readings coincide. CONTROL: with singular ratio r = 0.5 it does NOT match (printed above).')

# ------------------------------------------------------------------ L-8
for (B, ka) in [(0.4, 0.5), (0.8, 2.0)]:
    f = lambda u: np.exp(-u) - B * np.exp(-ka * u)
    Fp = lambda m: -(np.exp(-m) - B / ka * np.exp(-ka * m))        # F'(m) = -int_m^inf f
    ms = np.linspace(0.0, 10.0, 100001)
    sgn = np.sign(Fp(ms))
    roots = ms[1:][sgn[1:] != sgn[:-1]]
    say('L-8: f = e^-u - %.1f e^-%.1fu (f(0) = %.2f): radial stationary points F\'(m) = 0 at m = %s'
        % (B, ka, f(0.0), np.round(roots, 4) if roots.size else 'none'))
say('     predicted m* = ln(B/kappa)/(kappa - 1) = %.4f for (0.4, 0.5). CONTROL f = e^-u: F\'(m) = -e^-m < 0, no root.'
    % (np.log(0.4 / 0.5) / (0.5 - 1.0)))

# ------------------------------------------------------------------ L-9
rng = np.random.default_rng(20260922)
M = 0.3
draws = []
for trial in range(40):
    if trial % 2 == 0:
        A = rng.uniform(0.5, 6.0); c = rng.uniform(0.0, M); w = rng.uniform(0.02, 0.3)
        draws.append(('dip', (A, c, w)))
    else:
        A = rng.uniform(0.5, 3.0); k = rng.uniform(2.0, 40.0)
        draws.append(('osc', (A, k)))

def make(kind, p):
    if kind == 'dip':
        A, c, w = p
        return lambda v: np.exp(-v) - A * np.exp(-((v - c) / w) ** 2)
    A, k = p
    return lambda v: np.exp(-v) * (1 + A * np.cos(k * v))

def min_on_halfline(f, kind, p):
    if kind == 'osc':
        A, k = p
        return 1.0 - A if A > 1 else 0.0     # analytic: sign change iff A > 1 (cos k v = -1 at v = pi/k)
    vv = np.linspace(0.0, 3.0, 300001)
    y = f(vv); i = int(np.argmin(y))
    res = minimize_scalar(f, bounds=(max(0.0, vv[i] - 0.01), vv[i] + 0.01), method='bounded',
                          options=dict(xatol=1e-12))
    return min(y[i], res.fun)

def Gf(f, m, vmax=60.0):
    return quad(lambda v: (v - m) * f(v), m, vmax, limit=400)[0]
def pif(f, q):
    return quad(lambda x: 4 * x * (1 - x) * f(x * (1 - x) * q), 0, 1, limit=200)[0]

n_sc = 0; n_pref = 0; n_pref_sc = 0; n_viol = 0
for j, (kind, p) in enumerate(draws):
    f = make(kind, p)
    mn = min_on_halfline(f, kind, p)
    sc = mn < -1e-12
    n_sc += sc
    g0 = Gf(f, 0.0); Vr = Gf(f, M) + 3 * g0
    best = min(Vr - sum(Gf(f, s) for s in M * np.array([pp * pp, pp * (1 - pp), pp * (1 - pp), (1 - pp) ** 2]))
               for pp in np.linspace(0.02, 0.5, 25))
    pmin = min(pif(f, q) for q in np.linspace(1e-3, 4 * M, 80))
    pref = best < -1e-9
    n_pref += pref; n_pref_sc += (pref and sc); n_viol += (pref and pmin >= 0)
    say('  draw %2d %-3s %-34s min f = %+.4f  sign-changing %-5s  rank-one preferred %-5s  min pi = %+.3e'
        % (j, kind, str(tuple(np.round(p, 4))), mn, sc, pref, pmin))
say('L-9: sign-changing cutoffs among the 40 draws: %d (non-negative: %d). Rank-one preferred: %d (all sign-changing: %s);'
    ' counterexamples (preferred with pi >= 0): %d' % (n_sc, 40 - n_sc, n_pref, n_pref == n_pref_sc, n_viol))
