"""Referee W5C, item 4: the consequences (w5/w5c_effect.py), checked with code that is not W5C's.

A. W4's N3 (involutive relation alpha_4 = alpha_L imposed at the cutoff; two-loop PS running below M_b, one loop with
   b + Delta b above; f = sqrt2 M_b/g, g^2 = (g4^2 + gL^2)/2 at M_b; cutoff 4 pi f or 4 pi f/sqrt24). Own two-loop B
   (the W5 referee's, identical to W5's C0a matrix), own integration, a 600-point grid over the frozen range [m_R, M_U]
   for every sign change. Delta b = c (4, 6, 6) for c = 3.5 (control: S3, S4), -0.5 (control: W5 referee), -2.5 (class
   N), and the frozen kappa drift (protocol s.5, kappa in [0.8, 1.2] in the script's convention): c = -1.9 and -3.1.
B. O4b spot checks with the W5 referee's own running (working/referee_w5/ref_common.py: closed-form one-loop gauge
   running with the step, hand-derived Yukawa betas, LSODA quartic flow with an event function, own GW assembly;
   reused W1 pieces as listed there), imported read-only (python -B). M_b = 8.6312e14, lambda_N = 300.
   - M_WR at Lambda_b = 5.5077e15 (2.5 f), 6.5e15 and 7.6905e15 (3.5 f) for four cases, c = -2.5, against W5C's JSON;
   - the threshold Lambda_b* (smallest Lambda_b with a D5 crossing above m_R), by bisection, in units of f;
   - the same threshold for c = -1.9 and -3.1 (kappa drift), for the cases that cross first."""
import sys, math, json, pathlib, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]
T0 = time.time()
def log(*a): print(f'[{time.time() - T0:7.1f} s]', *a, flush=True)
PI = math.pi; KK = 16 * PI * PI
MR, G0, YT = 4.518000e13, np.array([0.568090, 0.540755, 0.540755]), 0.458480
T_REAL = np.array([4.0, 6.0, 6.0])
OUT = {}

# ---------------------------------------------------------------- A. N3
b = np.array([14 / 3, -11 / 3, -11 / 3])
B = np.array([[1759 / 6, 153 / 2, 153 / 2], [765 / 2, 584 / 3, 3.0], [765 / 2, 3.0, 584 / 3]])
def rhs(t, y):
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = -b * g**3 / KK + g**3 * (B @ g2 - 4.0 * yt * yt) / KK**2
    dyt = yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / KK
    return np.array([*dg, dyt])
sol = solve_ivp(rhs, (math.log(MR), math.log(3e16)), [*G0, YT], method='Radau', rtol=1e-11, atol=1e-14, dense_output=True)
def at(mu): return sol.sol(math.log(mu))[:3]
tU = brentq(lambda t: sol.sol(t)[0] - sol.sol(t)[1], math.log(MR), math.log(5e15), xtol=1e-13)
MU = math.exp(tU); gU = float(sol.sol(tU)[0])
log(f'A. control: two-loop M_U = {MU:.5e} (W5C 8.6312e14), g_U = {gU:.5f} (W5C 0.55552)')
OUT['M_U'] = MU; OUT['g_U'] = gU
def mismatch(x, ba, nda):
    Mb = math.exp(x); g4, gL, gR = at(Mb); g = math.sqrt(0.5 * (g4**2 + gL**2)); f = math.sqrt(2) * Mb / g
    Lam = 4 * PI * f / (math.sqrt(24) if nda else 1.0); L = math.log(Lam / Mb)
    return (4 * PI / g4**2 + ba[0] / (2 * PI) * L) - (4 * PI / gL**2 + ba[1] / (2 * PI) * L), Lam
OUT['N3'] = {}
for c in (3.5, -0.5, -2.5, -1.9, -3.1):
    ba = b[:2] + c * T_REAL[:2]
    for nda in (False, True):
        xs = np.linspace(math.log(MR), math.log(MU), 600); vs = [mismatch(x, ba, nda)[0] for x in xs]
        roots = [brentq(lambda x: mismatch(x, ba, nda)[0], xs[i], xs[i + 1], xtol=1e-13)
                 for i in range(len(xs) - 1) if vs[i] * vs[i + 1] < 0]
        tag = f'c = {c:+.2f}, {"4 pi f/sqrt24" if nda else "4 pi f"}'
        if roots:
            s = [(math.exp(r), mismatch(r, ba, nda)[1]) for r in roots]
            log(f'A. {tag:24s}: b_above = ({ba[0]:+.3f}, {ba[1]:+.3f}); M_b = ' +
                ', '.join(f'{m:.5e} = {m / MR:.4f} m_R (Lambda {L:.4e})' for m, L in s))
            OUT['N3'][tag] = [dict(M_b=m, M_b_over_mR=m / MR, Lambda=L) for m, L in s]
        else:
            log(f'A. {tag:24s}: b_above = ({ba[0]:+.3f}, {ba[1]:+.3f}); NO root in [m_R, M_U] '
                f'(mismatch {min(vs):+.3f} .. {max(vs):+.3f})')
            OUT['N3'][tag] = None
json.dump(OUT, open(HERE / 'ref_effect_check_output.json', 'w'), indent=1)

# ---------------------------------------------------------------- B. O4b spot checks (W5 referee's running)
sys.path.insert(0, str(ROOT / 'working' / 'referee_w5'))
import ref_common as rc
Mb3 = 8.6312e14; fA = math.sqrt(2) * Mb3 / gU
LU, LUs = math.sqrt(2 * PI) * fA, 3.5 * fA
log(f'B. M_b = {Mb3:.4e}, f = {fA:.4e} (W5C 2.1973e15), Lambda_U = {LU:.4e} (W5C 5.5077e15), soft {LUs:.4e} (W5C 7.6905e15)')
W5C = json.load(open(ROOT / 'w5' / 'w5c_effect_output.json'))['O4b']['rows']
def w5c_val(case, L):
    row = W5C[f'class N|{case[0]:g}|{case[1]}']
    key = min(row, key=lambda k: abs(math.log(float(k) / L)))
    v = row[key]['l300']
    return (v['MWR'] / MR if v.get('MWR') else None) if v['cross'] else 'no crossing'
def mwr(case, c, Lb):
    up = rc.UpRun(rc.f0_of(*case), Mb=Mb3, db=c * T_REAL, loops=1, t_end=math.log(3e16))
    r = rc.flow(up, Lb, 300.0)
    if not r['crossing']:
        return None, r
    if r['MWR'] is None:                       # crossing with B <= 0 (no GW minimum): counts as a crossing
        return float('nan'), r
    return r['MWR']['mu*'] / MR, r
OUT['O4b'] = {}
cases = [(1e-5, 'H'), (0.3, 'H'), (0.5681, 'S'), (0.5681, 'D')]
for case in cases:
    for Lb in (LU, 6.5e15, LUs):
        m, r = mwr(case, -2.5, Lb)
        ref = w5c_val(case, Lb)
        log(f'B. c = -2.5 {str(case):14s} Lambda_b = {Lb:.4e} ({Lb / fA:.3f} f): own M_WR/m_R = '
            + (f'{m:.4f}' if m else f'no crossing (lambda_D5(m_R) = {r["lam_end"]:+.5f}, min {r["lam_min"]:+.5f})')
            + f'; W5C: {ref if isinstance(ref, str) else f"{ref:.4f}"}')
        OUT['O4b'][f'-2.5|{case}|{Lb:.4e}'] = m
def threshold(case, c, lo=4.0e15, hi=2.0e16):
    has = lambda L: mwr(case, c, L)[0] is not None
    if has(lo): return lo, 'crosses already at lower bracket'
    if not has(hi): return None, 'no crossing up to upper bracket'
    for _ in range(14):
        mid = math.sqrt(lo * hi)
        if has(mid): hi = mid
        else: lo = mid
    return hi, mwr(case, c, hi)[0]
OUT['threshold'] = {}
for c, cs in ((-2.5, [(1e-5, 'S'), (1e-5, 'H'), (1e-5, 'D'), (0.5681, 'S'), (0.5681, 'D')]),
              (-1.9, [(1e-5, 'S'), (1e-5, 'H'), (1e-5, 'D'), (0.5681, 'D')]),
              (-3.1, [(1e-5, 'S'), (1e-5, 'H'), (0.5681, 'D')]),
              (3.5, [(1e-5, 'H')]), (-0.5, [(1e-5, 'H')])):
    for case in cs:
        Ls, m = threshold(case, c)
        if Ls is None:
            log(f'B. threshold c = {c:+.2f} {str(case):14s}: {m}')
        else:
            log(f'B. threshold c = {c:+.2f} {str(case):14s}: Lambda_b* = {Ls:.4e} = {Ls / fA:.3f} f '
                f'({"within" if Ls <= LUs else "ABOVE"} the soft 3.5 f; {"within" if Ls <= LU else "above"} Lambda_U = 2.507 f); '
                f'M_WR there = {m if isinstance(m, str) else f"{m:.4f} m_R"}')
        OUT['threshold'][f'{c}|{case}'] = dict(Lambda_star=Ls, in_f=(Ls / fA if Ls else None))
json.dump(OUT, open(HERE / 'ref_effect_check_output.json', 'w'), indent=1, default=str)
log('done')
