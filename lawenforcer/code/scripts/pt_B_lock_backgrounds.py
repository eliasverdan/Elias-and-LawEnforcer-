"""Test B of RESULTS_2026-09-24_predictive_tests.md: the lock theorem beyond flat space and constant fields.

B.1  Completely monotone (CM) cutoffs on curved/compact backgrounds: the Majorana-shape energy must stay
     Schur-convex (theorem; numerical verification on S^4 and S^1_L x R^3 with twists).
B.2  Sign-changing / non-CM admissible cutoffs: scan for healthy cutoffs (flat form factor pi_f >= 0 on [0,4M])
     whose curved-background shape energy prefers rank one (a "flip").
B.3  Instanton suppression factor (recorded).

Units: Lambda = 1.  Spectral action density per mode: F_bg(m) = sum over the D_bg^2 spectrum of f(lambda + m),
so the H-dependent energy is V(m) = sum_k F_bg(m_k) (each Takagi value counted once; overall factors drop out).
Delta V = V(rank one) - V(spread) at fixed norm sum_k m_k = M; a flip is Delta V < 0.
"""
import sys, hashlib, json, math
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / '_deps'))
import numpy as np
from scipy import integrate, special

PROTO = HERE.parent / 'RESULTS_2026-09-24_predictive_tests.md'
MARK = b'(Results follow below; nothing above this line was edited after the run.)'
raw = PROTO.read_bytes()
pref = hashlib.sha256(raw[:raw.index(MARK) + len(MARK)]).hexdigest()
print('frozen prefix sha256 =', pref)
assert pref == '6d106cca5e7200e1b4d12f935cba4a6e525da9da4d2ee31b926265f08836413f', 'protocol changed'
print('source sha256 =', hashlib.sha256(Path(__file__).read_bytes()).hexdigest())

# ------------------------------------------------------------------ cutoffs
def make_osc(A, w):
    f = lambda u: np.exp(-u) * (1 + A * np.cos(w * u))
    G32 = special.gamma(1.5)
    def G(Mm):  # int_0^inf sqrt(u) f(u+M) du, closed form
        Mm = np.asarray(Mm, float)
        c = G32 * (1 - 1j * w) ** (-1.5)
        return np.exp(-Mm) * (G32 + A * np.real(np.exp(1j * w * Mm) * c))
    return dict(name=f'osc(A={A},w={w})', f=f, G=G, cm=(A == 0))

def make_two(B, k):
    f = lambda u: np.exp(-u) - B * np.exp(-k * u)
    G32 = special.gamma(1.5)
    G = lambda Mm: G32 * (np.exp(-np.asarray(Mm, float)) - B * k ** (-1.5) * np.exp(-k * np.asarray(Mm, float)))
    return dict(name=f'two(B={B},k={k})', f=f, G=G, cm=False)

def make_cm_list():
    G32 = special.gamma(1.5)
    heat = dict(name='CM heat e^-u', f=lambda u: np.exp(-u), G=lambda Mm: G32 * np.exp(-np.asarray(Mm, float)), cm=True)
    poly = dict(name='CM (1+u)^-3', f=lambda u: (1 + u) ** -3.0, G=lambda Mm: (np.pi / 8) * (1 + np.asarray(Mm, float)) ** -1.5, cm=True)
    mix = dict(name='CM (e^-u+e^-3u)/2', f=lambda u: 0.5 * (np.exp(-u) + np.exp(-3 * u)),
               G=lambda Mm: 0.5 * G32 * (np.exp(-np.asarray(Mm, float)) + 3 ** -1.5 * np.exp(-3 * np.asarray(Mm, float))), cm=True)
    return [heat, poly, mix]

CUTS = make_cm_list()
CUTS += [make_osc(A, w) for A in (0.25, 0.5, 0.75, 1.0, 1.25) for w in (0.5, 1, 2, 3, 4, 6)]
CUTS += [make_two(B, k) for B in (0.2, 0.5, 0.8) for k in (0.3, 0.5, 2, 4)]

# flat gauge form factor pi_f(q) = 4 int_0^1 xi(1-xi) f(xi(1-xi) q) dxi
XI, WXI = np.polynomial.legendre.leggauss(200)
XI = 0.5 * (XI + 1); WXI = 0.5 * WXI
def pi_f(f, q):
    s = XI * (1 - XI)
    return 4 * np.sum(WXI * s * f(np.outer(np.atleast_1d(q), s)), axis=1)

def healthy(f, Mn):
    q = np.linspace(0, 4 * Mn, 401)
    return bool(np.min(pi_f(f, q)) >= 0)

# ------------------------------------------------------------------ spreads at fixed norm M (8 modes)
def spreads(Mn):
    out = []
    for k in range(2, 9):
        out.append((f'equal over {k}', np.r_[np.full(k, Mn / k), np.zeros(8 - k)]))
    for r in (0.1, 0.3, 0.5, 1.0):  # cone: Takagi values x^2, y^2, xy, xy -> m = squares, normalised to M
        x, y = 1.0, r
        m = np.array([x ** 4, y ** 4, x * x * y * y, x * x * y * y]); m = m * Mn / m.sum()
        out.append((f'cone y/x={r}', np.r_[m, np.zeros(4)]))
    return out

# ------------------------------------------------------------------ backgrounds
def dV_from_density(fam, Mn, mprime):
    """fam(m) -> density per mode; returns V(rank one) - V(m') with the difference taken mode by mode."""
    f0 = fam(0.0)
    return (fam(Mn) - f0) - sum(fam(mk) - f0 for mk in mprime if mk > 0)

def flat_density(cut):
    f = cut['f']
    def F(m):  # int_0^inf u f(u+m) du
        return integrate.quad(lambda u: u * f(u + m), 0, np.inf, limit=400, epsabs=1e-15, epsrel=1e-13)[0]
    return F

def s4_density(cut, aL):
    """Round S^4 of radius a (a*Lambda = aL): D^2 eigenvalues (n+2)^2/a^2, multiplicity (4/3)(n+1)(n+2)(n+3)."""
    f = cut['f']; eps = 1.0 / aL ** 2
    nmax = int(60 * aL) + 200
    n = np.arange(nmax, dtype=float)
    lam = (n + 2) ** 2 * eps
    d = (4.0 / 3.0) * (n + 1) * (n + 2) * (n + 3)
    norm = 1.5 * eps ** 2   # (3 eps^2 / 2): large-aL limit -> flat F(m)
    tail_ok = f(lam[-1]) * d[-1]
    def F(m):
        return norm * np.sum(d * f(lam + m))
    return F

def circle_density(cut, LL, theta):
    """S^1_L x R^3, fermion twist theta: F_L(m) = (1/L) sum_k G(p_k^2 + m) / pi^2, p_k = (2 pi k + theta)/L.
    Normalised so that L -> infinity gives the flat F(m)."""
    G = cut['G']
    kmax = int(40 * LL) + 400
    k = np.arange(-kmax, kmax + 1, dtype=float)
    p2 = ((2 * np.pi * k + theta) / LL) ** 2
    # (1/L) sum_k -> int dp0/(2pi); flat F(m) = (1/(4pi^2)) int u f(u+m) du * 4 ... we normalise numerically below
    def F(m):
        return np.sum(G(p2 + m)) / LL
    return F

def circle_norm(cut):
    """Normalisation so that the L -> infinity circle density equals the flat F(m) = int u f(u+m) du:
    (1/L) sum_k G(p_k^2+m) -> int dp0/(2pi) G(p0^2+m) = (1/pi) int_0^inf G(p^2+m) dp; and
    int_0^inf G(p^2+m) dp = int sqrt(u) f(u+m) ... = (pi/4)*2/... handled numerically."""
    G = cut['G']
    val = integrate.quad(lambda p: G(p * p), 0, np.inf, limit=400)[0] / np.pi
    F = flat_density(cut)
    return F(0.0) / val

# ------------------------------------------------------------------ run
AL = (1, 2, 3, 5, 10, 30, 100)
NORMS = (1e-3, 1e-2, 0.1, 0.3)
THETAS = (0.0, np.pi / 2, np.pi)
REC = dict(controls={}, B1={}, B2={}, B3={})

print('\n=== Control K-B1: flat space, healthy cutoffs never flip (lock theorem) ===')
flat_viol = 0; flat_tests = 0
for cut in CUTS:
    Ff = flat_density(cut)
    for Mn in NORMS:
        if not healthy(cut['f'], Mn):
            continue
        for lab, mp in spreads(Mn):
            dv = dV_from_density(Ff, Mn, mp); flat_tests += 1
            if dv < -1e-14 * max(1.0, abs(Ff(0.0))):
                flat_viol += 1; print('  FLAT FLIP (would contradict theorem):', cut['name'], Mn, lab, dv)
print(f'  healthy flat tests: {flat_tests}, flips: {flat_viol}')
REC['controls']['flat_tests'] = flat_tests; REC['controls']['flat_flips'] = flat_viol

print('\n=== Control K-B2: S^4 and circle densities approach flat as a*Lambda, L*Lambda -> infinity ===')
for cut in CUTS[:2]:
    Ff = flat_density(cut)
    for aL in (10, 100, 300):
        Fs = s4_density(cut, aL)
        print(f'  {cut["name"]:18s} S4 aL={aL:4d}: F(0.1)/F_flat(0.1) = {Fs(0.1) / Ff(0.1):.6f}')
    cn = circle_norm(cut)
    for LL in (10, 100):
        Fc = circle_density(cut, LL, 0.0)
        print(f'  {cut["name"]:18s} circle L={LL:4d}: F(0.1)/F_flat(0.1) = {cn * Fc(0.1) / Ff(0.1):.6f}')

print('\n=== B.1: completely monotone cutoffs on S^4 and S^1 x R^3 (theorem: no flip anywhere) ===')
b1_flips = []
for cut in [c for c in CUTS if c['cm']]:
    for aL in AL:
        Fs = s4_density(cut, aL)
        for Mn in NORMS:
            worst = min(dV_from_density(Fs, Mn, mp) for _, mp in spreads(Mn))
            if worst < 0: b1_flips.append((cut['name'], 'S4', aL, Mn, worst))
    cn = circle_norm(cut)
    for LL in AL:
        for th in THETAS:
            Fc = circle_density(cut, LL, th)
            for Mn in NORMS:
                worst = min(dV_from_density(Fc, Mn, mp) for _, mp in spreads(Mn))
                if worst < 0: b1_flips.append((cut['name'], f'S1 th={th:.3f}', LL, Mn, worst))
print(f'  CM flips found: {len(b1_flips)}')
for x in b1_flips[:20]: print('   ', x)
REC['B1']['cm_flips'] = len(b1_flips)

print('\n=== B.2: non-CM admissible cutoffs, healthy at the given norm; flips on S^4 and S^1 x R^3 ===')
flips = []
healthy_count = 0
for cut in [c for c in CUTS if not c['cm']]:
    cn = circle_norm(cut)
    for Mn in NORMS:
        if not healthy(cut['f'], Mn):
            continue
        healthy_count += 1
        for aL in AL:
            Fs = s4_density(cut, aL)
            vals = [(dV_from_density(Fs, Mn, mp), lab) for lab, mp in spreads(Mn)]
            worst = min(vals)
            if worst[0] < 0: flips.append((cut['name'], 'S4', aL, Mn, worst[1], worst[0]))
        for LL in AL:
            for th in THETAS:
                Fc = circle_density(cut, LL, th)
                vals = [(dV_from_density(Fc, Mn, mp), lab) for lab, mp in spreads(Mn)]
                worst = min(vals)
                if worst[0] < 0: flips.append((cut['name'], f'S1 th={th:.3f}', LL, Mn, worst[1], worst[0]))
print(f'  healthy (cutoff, norm) pairs: {healthy_count}; flips: {len(flips)}')
for x in flips: print('   FLIP', x)
s4 = [x[2] for x in flips if x[1] == 'S4']; s1 = [x[2] for x in flips if x[1].startswith('S1')]
min_s4 = max(s4) if s4 else None; min_s1 = max(s1) if s1 else None
print(f'  largest a*Lambda with a healthy flip on S^4: {min_s4}; largest L*Lambda with a healthy flip on S^1: {min_s1}')
closed = all(x[2] < 10 for x in flips)
print('  B.2 decision (frozen rule: CLOSED if no healthy flip at aL >= 10 and LL >= 10):', 'CLOSED' if closed else 'OPEN')
REC['B2'] = dict(healthy_pairs=healthy_count, flips=[list(map(str, x)) for x in flips], max_aL_flip=min_s4, max_LL_flip=min_s1,
                 decision='CLOSED' if closed else 'OPEN')

print('\n=== B.3: instanton suppression ===')
for g in (0.50, 0.528, 0.55):
    print(f'  g = {g}: exp(-8 pi^2/g^2) = {math.exp(-8 * math.pi ** 2 / g ** 2):.3e}')

(HERE.parent / 'results' / 'pt_B_lock_backgrounds.json').write_text(json.dumps(REC, indent=2, default=str), encoding='utf-8')
print('\nwritten results/pt_B_lock_backgrounds.json')
