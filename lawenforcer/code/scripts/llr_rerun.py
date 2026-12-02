"""llr_rerun.py -- the frozen protocol RESULTS_2026-09-26_lorentzian_lock_rerun.md (prefix b706dfe9...8e10): Job 2 of
RESULTS_2026-09-26_lorentzian_spectral_action.md rerun with an analytic second-derivative check (N1') and a fresh seed
(20260927) for every verdict-bearing sample; controls C1-C3 reproduce Job 2's recorded numbers.

The functions marked COPIED are copied verbatim from lsa_job2_lorentzian_lock.py (which executes on import); they use
the module-level name `rng`, which this script rebinds to the replay stream (seed 20260926) or the fresh stream
(seed 20260927). The functions marked NEW are `fourier` and `f_indep` (as lsa_job2_diag_n1.py) and `F_A_prime`.

Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):  python llr_rerun.py > ../results/llr_rerun_run1_output.txt
"""
import sys, pathlib, math, time, json, traceback
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import llr_common as L
L.startup(__file__, imports=['lsa_job2_lorentzian_lock.py', 'lsa_job2_diag_n1.py'])
import numpy as np
from scipy.integrate import quad
from scipy.optimize import nnls
from scipy.interpolate import CubicSpline

say = L.say
T0 = time.time()
rec = dict(controls={}, checks={}, recorded={}, crashes={})
JOB2 = json.loads((L.RESULTS / 'lsa_job2.json').read_text(encoding='utf-8'))
THETAS = [k * math.pi / 4 for k in range(8)]
MS = [3e-4, 1e-2, 0.3, 1.0, 3.0]
GLx, GLw = np.polynomial.legendre.leggauss(200)
XI = 0.5 * (GLx + 1)
WXI = 0.5 * GLw
rng = None                      # rebound below: the replay stream (20260926) or the fresh stream (20260927)


def run_part(name, fn):
    say('\n================ %s ================' % name)
    try:
        return fn()
    except Exception:
        tb = traceback.format_exc()
        say('CRASH in %s:\n%s' % (name, tb))
        rec['crashes'][name] = tb
        return None


# ======================================================================================================================
# COPIED from lsa_job2_lorentzian_lock.py (verbatim)
# ======================================================================================================================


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


def phi(mem, t):
    t = np.asarray(t, float)
    out = np.zeros_like(t, dtype=complex)
    for term in mem['terms']:
        if mem['kind'] == 'R':
            w, n, a = term
            out += w * t ** n * np.exp(-a * t)
        else:
            w, n, a, b = term
            with np.errstate(over='ignore', under='ignore'):
                out += w * t ** n * np.exp(-a * t - b / np.maximum(t, 1e-300))
    return out


TU = np.linspace(math.log(1e-4), math.log(160.0), 12001)
TT = np.exp(TU)
DTU = TU[1] - TU[0]


def f_eval(mem, x):
    """f(x) = int_0^inf phi(t) e^{-itx} dt: closed form for R, quadrature for S (vectorised over x)."""
    x = np.asarray(x, float)
    if mem['kind'] == 'R':
        out = np.zeros_like(x, dtype=complex)
        for (w, n, a) in mem['terms']:
            out += w * math.factorial(n) / (a + 1j * x) ** (n + 1)
        return out
    ph = phi(mem, TT) * TT                                   # dt = t du
    out = np.empty(x.shape, complex)
    flat = x.ravel()
    res = np.empty(flat.shape, complex)
    for i0 in range(0, flat.size, 256):
        xs = flat[i0:i0 + 256]
        E = np.exp(-1j * np.outer(xs, TT))
        vals = E * ph[None, :]
        res[i0:i0 + 256] = (vals[:, 1:] + vals[:, :-1]).sum(axis=1) * DTU / 2
    out[...] = res.reshape(x.shape)
    return out


class Fgrid:
    """f on [-M, M] (fine grid, spline) for the S family; closed form for R."""

    def __init__(self, mem, M):
        self.mem = mem
        if mem['kind'] == 'S':
            xs = np.linspace(-M, M, 4001)
            fv = f_eval(mem, xs)
            self.sr = CubicSpline(xs, fv.real)
            self.si = CubicSpline(xs, fv.imag)

    def __call__(self, x):
        if self.mem['kind'] == 'R':
            return f_eval(self.mem, x)
        x = np.asarray(x, float)
        return self.sr(x) + 1j * self.si(x)


def K_of(u, M, mp):
    u = np.asarray(u, float)
    return (M - u) - sum(np.maximum(m - u, 0.0) for m in mp)


def dV(fg, theta, M, mp, reflect=False, nodes=64):
    """int_0^M g_theta(+-u) K(u) du (piecewise Gauss-Legendre between the kinks of K)."""
    xs, ws = np.polynomial.legendre.leggauss(nodes)
    brk = sorted(set([0.0, M] + [m for m in mp if 0 < m < M]))
    tot = 0.0; scl = 0.0
    for a, b in zip(brk[:-1], brk[1:]):
        u = 0.5 * (b - a) * xs + 0.5 * (a + b)
        wgt = 0.5 * (b - a) * ws
        fv = fg(-u if reflect else u)
        gv = np.real(1j * np.exp(1j * theta) * fv)
        Kv = K_of(u, M, mp)
        tot += float(np.sum(wgt * gv * Kv))
        scl += float(np.sum(wgt * np.abs(gv) * Kv))
    return tot, scl


def pi_min(fg, theta_list, M, nq=400):
    """min over q in [0, 4M] of pi_g(q) = 4 int_0^1 xi(1-xi) g(xi(1-xi) q) dxi, for each theta."""
    q = np.linspace(0.0, 4 * M, nq)
    arg = np.outer(q, XI * (1 - XI))                       # nq x 200
    fv = fg(arg.ravel()).reshape(arg.shape)
    out = []
    for th in theta_list:
        gv = np.real(1j * np.exp(1j * th) * fv)
        pv = 4 * (gv * (XI * (1 - XI))[None, :] * WXI[None, :]).sum(axis=1)
        out.append(float(pv.min()))
    return out


def pi_at(fg, theta, q):
    q = np.atleast_1d(np.asarray(q, float))
    arg = np.outer(q, XI * (1 - XI))
    fv = fg(arg.ravel()).reshape(arg.shape)
    gv = np.real(1j * np.exp(1j * theta) * fv)
    return 4 * (gv * (XI * (1 - XI))[None, :] * WXI[None, :]).sum(axis=1)


def spreads(M):
    sp = {}
    for k in (2, 3, 4, 8):
        sp['equal%d' % k] = [M / k] * k
    for r in (0.5, 1.0):
        v = np.array([1.0, r * r, r, r]); v = v / v.sum() * M
        sp['cone y/x=%.1f' % r] = list(v)
    rs = np.random.default_rng(7)
    for j in range(3):
        v = rs.dirichlet(np.ones(8)); sp['dirichlet%d' % j] = list(v / v.sum() * M)
    return sp


def fresnel_1d(c, delta):
    """int_{-inf}^{inf} exp((c - delta) p^2) dp = int_0^inf w^{-1/2} e^{-delta w} e^{i Im(c) w} dw (c = +-i t):
    QAGS on [0, 1] (integrable w^{-1/2}) and QAWF (Fourier weight) on [1, inf)."""
    om = c.imag
    f0c = lambda w: w ** -0.5 * math.exp(-delta * w) * math.cos(om * w)
    f0s = lambda w: w ** -0.5 * math.exp(-delta * w) * math.sin(om * w)
    re = quad(f0c, 0, 1, limit=500, epsabs=1e-14, epsrel=1e-13)[0]
    im = quad(f0s, 0, 1, limit=500, epsabs=1e-14, epsrel=1e-13)[0]
    h = lambda w: w ** -0.5 * math.exp(-delta * w)
    re += quad(h, 1, np.inf, weight='cos', wvar=abs(om), limlst=200, limit=2000)[0]
    im += math.copysign(1.0, om) * quad(h, 1, np.inf, weight='sin', wvar=abs(om), limlst=200, limit=2000)[0]
    return complex(re, im)


_FCACHE = {}


def f_scalar(mem, v):
    """f(v) for one member; closed form for R, QAWF with the combined frequency for S (memoised)."""
    if mem['kind'] == 'R':
        return complex(f_eval(mem, np.array([v]))[0])
    key = (id(mem), float(v))
    if key in _FCACHE:
        return _FCACHE[key]
    val = 0j
    for (w, n, a, b) in mem['terms']:
        h = lambda t, n=n, a=a, b=b: t ** n * math.exp(-a.real * t - b / t) if t > 0 else 0.0
        om = a.imag + v
        if abs(om) > 1e-14:
            c = quad(h, 0, np.inf, weight='cos', wvar=abs(om), limlst=200, limit=2000)[0]
            sn = math.copysign(1.0, om) * quad(h, 0, np.inf, weight='sin', wvar=abs(om), limlst=200, limit=2000)[0]
        else:
            c, sn = quad(h, 0, np.inf, limit=2000)[0], 0.0
        val += w * complex(c, -sn)
    _FCACHE[key] = val
    return val


NFFT = 2 ** 21
DT_FFT = 1e-3
T_FFT = np.arange(NFFT) * DT_FFT                            # t in [0, 2097), phi negligible beyond ~160
DV_FFT = 2 * math.pi / (NFFT * DT_FFT)


def F_A(mem, x):
    """F_f(x) = int_x^inf (v - x) f(v) dv.
    R: adaptive quadrature of the closed-form f.
    S (run 3): f on the shifted grid v_k = x + k dv by the trapezoid rule in t evaluated with one FFT
    (f(x + k dv) = dt * FFT[phi(t_j) e^{-i t_j x}]_k, spectrally accurate for phi smooth and flat at both ends), then
    Simpson in v over [x, x + 3000] (the tail beyond is below 1e-10 for b >= 0.2)."""
    if mem['kind'] == 'R':
        fr = lambda v: float(np.real((v - x) * f_scalar(mem, v)))
        fi = lambda v: float(np.imag((v - x) * f_scalar(mem, v)))
        re = quad(fr, x, np.inf, limit=4000, epsabs=1e-13, epsrel=1e-11)[0]
        im = quad(fi, x, np.inf, limit=4000, epsabs=1e-13, epsrel=1e-11)[0]
        return complex(re, im)
    ph = phi(mem, np.maximum(T_FFT, 1e-300))
    ph[0] = 0.0
    fk = DT_FFT * np.fft.fft(ph * np.exp(-1j * T_FFT * x))  # f(x + k dv), k = 0..NFFT-1
    K = int(3000.0 / DV_FFT)
    K -= K % 2
    y = np.arange(K + 1) * DV_FFT * fk[:K + 1]              # (v - x) f(v)
    wts = np.ones(K + 1); wts[1:-1:2] = 4.0; wts[2:-1:2] = 2.0
    return complex(np.sum(wts * y) * DV_FFT / 3.0)


def F_B(mem, x):
    """F_f(x) = -int_0^inf phi(t) t^{-2} e^{-itx} dt, term by term, with the combined frequency Im(a) + x.
    (Run 2: the integrand is guarded at t = 0, where QAWF evaluates the endpoint; negative frequencies are handled
    by |omega| and the sign of the sine part.)"""
    tot = 0j
    for term in mem['terms']:
        if mem['kind'] == 'R':
            w, n, a = term
            b = 0.0
        else:
            w, n, a, b = term

        def h(t, n=n, a=a, b=b):
            if t <= 0.0:
                return 1.0 if (n == 2 and b == 0.0) else 0.0
            return t ** (n - 2) * math.exp(-a.real * t - (b / t if b > 0 else 0.0))
        om = a.imag + x
        if abs(om) > 1e-14:
            c = quad(h, 0, np.inf, weight='cos', wvar=abs(om), limlst=200, limit=2000)[0]
            sn = math.copysign(1.0, om) * quad(h, 0, np.inf, weight='sin', wvar=abs(om), limlst=200, limit=2000)[0]
        else:
            c, sn = quad(h, 0, np.inf, limit=2000)[0], 0.0
        tot += -w * complex(c, -sn)
    return tot


def member_S_N1():
    m = member_S()
    m['terms'] = [(w, n, a, float(rng.uniform(0.2, 0.3))) for (w, n, a, b) in m['terms']]
    return m


def mu_equal(s, M, k):
    """mu(s) = s^{3/2} g(s), g(s) = (2M/pi) int_{max(s, M/k)}^M u^{-2} (u - s)^{-1/2} du, closed form."""
    s = np.asarray(s, float)
    def A(u, s):
        return np.sqrt(np.maximum(u - s, 0.0)) / (s * u) + s ** -1.5 * np.arctan(np.sqrt(np.maximum(u - s, 0.0) / s))
    lo = np.maximum(s, M / k)
    gs = (2 * M / math.pi) * (A(M, s) - A(lo, s))
    return s ** 1.5 * gs


# ======================================================================================================================
# NEW: the analytic derivatives and the independent f
# ======================================================================================================================


def fourier(mem, x, power):
    """int_0^inf t^power-scaled phi(t) e^{-itx} dt term by term (as lsa_job2_diag_n1.py): power = -2 gives -F_B,
    power = -1 gives F_B'/i, power = 0 gives the analytic F_B'' (= f by Lemma W)."""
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


def f_indep(mem, x):
    """f(x) independently: closed form for R; the trapezoid rule on t_j = j*1e-3, j < 2^21, for S (as the diagnostic)."""
    if mem['kind'] == 'R':
        return sum(w * math.factorial(n) / (a + 1j * x) ** (n + 1) for (w, n, a) in mem['terms'])
    t = np.maximum(T_FFT, 1e-300)
    ph = np.zeros(NFFT, complex)
    for (w, n, a, b) in mem['terms']:
        with np.errstate(over='ignore', under='ignore', divide='ignore'):
            ph += w * t ** n * np.exp(-a * t - b / t)
    ph[0] = 0.0
    return complex(DT_FFT * np.sum(ph * np.exp(-1j * T_FFT * x)))


def F_A_prime(mem, x):
    """F_A'(x) = -int_x^inf f(v) dv: adaptive quadrature of the closed form (R); shifted-grid FFT and Simpson (S)."""
    if mem['kind'] == 'R':
        re = quad(lambda v: float(np.real(f_scalar(mem, v))), x, np.inf, limit=4000, epsabs=1e-13, epsrel=1e-11)[0]
        im = quad(lambda v: float(np.imag(f_scalar(mem, v))), x, np.inf, limit=4000, epsabs=1e-13, epsrel=1e-11)[0]
        return -complex(re, im)
    ph = phi(mem, np.maximum(T_FFT, 1e-300))
    ph[0] = 0.0
    fk = DT_FFT * np.fft.fft(ph * np.exp(-1j * T_FFT * x))
    K = int(3000.0 / DV_FFT)
    K -= K % 2
    y = fk[:K + 1]
    wts = np.ones(K + 1); wts[1:-1:2] = 4.0; wts[2:-1:2] = 2.0
    return -complex(np.sum(wts * y) * DV_FFT / 3.0)


XS = [-3.0, -2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 3.0]
XS_S = (-3.0, -1.0, 0.0, 1.0, 3.0)


def n1_rows(mems, with_d1=False):
    """N1 quantities for a list of (fam, member): F_A vs F_B, and the analytic F_B'' vs the independent f."""
    rows = []
    wAB, wF2, wD1 = 0.0, 0.0, 0.0
    for fam, mem in mems:
        for x in XS:
            if fam == 'S' and x not in XS_S:
                continue
            a_ = F_A(mem, x)
            b_ = F_B(mem, x)
            rel = abs(a_ - b_) / max(abs(b_), 1e-12)
            f2 = fourier(mem, x, 0)
            fi = f_indep(mem, x)
            rel2 = abs(f2 - fi) / max(abs(fi), 1e-12)
            row = dict(fam=fam, x=x, F_A=a_, F_B=b_, rel_AB=rel, F2_analytic=f2, f_indep=fi, rel_F2=rel2)
            wAB, wF2 = max(wAB, rel), max(wF2, rel2)
            rows.append(row)
    return rows, wAB, wF2


# ======================================================================================================================
# controls C1-C3 and the recorded R-N1 (replay stream, seed 20260926)
# ======================================================================================================================
REPLAY = {}


def part_controls():
    global rng
    out = {}
    # C1: N0 reproduced
    ok0 = True
    worst_rep = 0.0
    n0 = {}
    for t in (0.5, 1.0, 2.0):
        deltas = [0.032, 0.016, 0.008, 0.004, 0.002, 0.001]
        vals = [fresnel_1d(1j * t, d) * fresnel_1d(-1j * t, d) ** 3 for d in deltas]
        A = np.vander(np.array(deltas), len(deltas), increasing=True)
        coef = np.linalg.solve(A, np.array(vals))
        extrap = complex(coef[0])
        target = -1j * math.pi ** 2 / t ** 2
        rel = abs(extrap - target) / abs(target)
        recd = JOB2['checks']['N0']['rows'][str(t)]['extrapolated']
        rep = abs(extrap - complex(recd[0], recd[1])) / abs(target)
        worst_rep = max(worst_rep, rep)
        ok0 &= rel < 1e-6
        n0[t] = dict(extrapolated=extrap, rel=rel, vs_job2=rep)
        say('  C1 t = %.1f: extrapolated %s, rel %.1e (tol 1e-6) ; against Job 2 %.1e (tol 1e-12)'
            % (t, np.round(extrap, 10), rel, rep))
    c1 = bool(ok0 and worst_rep < 1e-12)
    out['C1'] = dict(rows=n0, ok=c1)
    rec['checks']['N0'] = dict(rows=n0, ok=bool(ok0))
    say('C1 (N0 reproduced): %s' % ('PASS' if c1 else 'FAIL'))
    # the replay stream: Job 2's N1 draws, then scan member 0
    rng = np.random.default_rng(20260926)
    R20 = [member_R() for _ in range(20)]
    S20 = [member_S_N1() for _ in range(20)]
    mem0 = member_R()
    REPLAY.update(R=R20, S=S20)
    # C2: the scan reproduced on member 0
    th = THETAS[6]
    fg = Fgrid(mem0, 0.3)
    pm = pi_min(fg, [th], 0.3)[0]
    sp = spreads(0.3)
    worst2 = 0.0
    got = {}
    for ex in JOB2['N3']['examples'][:3]:
        d, _ = dV(fg, th, 0.3, sp[ex['spread']], reflect=True)
        got[ex['spread']] = d
        worst2 = max(worst2, abs(d - ex['dV_refl']) / abs(ex['dV_refl']), abs(pm - ex['pi_min']) / abs(ex['pi_min']))
    c2 = bool(worst2 < 1e-10 and all(ex['member'] == 0 and ex['M'] == 0.3 for ex in JOB2['N3']['examples'][:3]))
    say('C2 (scan reproduced, member 0, M = 0.3, theta = 3pi/2): reflected dV %s, pi_min %.15f ; largest relative '
        'difference from Job 2 %.1e (tol 1e-10) -> %s' % ({k: round(v, 15) for k, v in got.items()}, pm, worst2,
                                                           'PASS' if c2 else 'FAIL'))
    out['C2'] = dict(dV=got, pi_min=pm, worst=worst2, ok=c2)
    # C3: N1 rows reproduced for the first three R members at x = -3, 0, 3
    worst3 = 0.0
    rowsJ = JOB2['checks']['N1']['rows']['R']
    for m in range(3):
        for j, x in ((0, -3.0), (4, 0.0), (8, 3.0)):
            r = rowsJ[m * 9 + j]
            assert abs(r['x'] - x) < 1e-12
            a_ = F_A(R20[m], x); b_ = F_B(R20[m], x)
            fa = complex(*r['F_A']); fb = complex(*r['F_B'])
            worst3 = max(worst3, abs(a_ - fa) / abs(fa), abs(b_ - fb) / abs(fb))
    c3 = bool(worst3 < 1e-10)
    say('C3 (N1 rows reproduced, three R members x three points): largest relative difference %.1e (tol 1e-10) -> %s'
        % (worst3, 'PASS' if c3 else 'FAIL'))
    out['C3'] = dict(worst=worst3, ok=c3)
    rec['controls'].update(out)
    return all(v['ok'] for v in out.values())


def part_RN1():
    rows, wAB, wF2 = n1_rows([('R', m) for m in REPLAY['R']] + [('S', m) for m in REPLAY['S']])
    say('R-N1 (Job 2\'s own N1 members, replayed): largest |F_A - F_B|/|F_B| %.2e (Job 2: 5.97e-9) ; largest analytic '
        '|F_B\'\' - f|/|f| %.2e (the diagnostic: 1.93e-8) ; %d evaluations' % (wAB, wF2, len(rows)))
    rec['recorded']['R-N1'] = dict(worst_AB=wAB, worst_F2=wF2, rows=rows)


# ======================================================================================================================
# the fresh stream (seed 20260927): N1', N2 / N3, N2b ; recorded R-D1
# ======================================================================================================================
FRESH = {}


def part_N1p():
    global rng
    rng = np.random.default_rng(20260927)
    mems = [('R', member_R()) for _ in range(20)]
    mems += [('S', member_S_N1()) for _ in range(20)]
    FRESH['n1'] = mems
    t1 = time.time()
    rows, wAB, wF2 = n1_rows(mems)
    ok = wAB < 1e-7 and wF2 < 1e-6
    say('N1\': largest |F_A - F_B|/|F_B| = %.2e (tol 1e-7) ; largest analytic |F_B\'\' - f|/|f| = %.2e (tol 1e-6) ; '
        '%d evaluations, %.0f s -> %s' % (wAB, wF2, len(rows), time.time() - t1, 'PASS' if ok else 'FAIL'))
    rec['checks']['N1p'] = dict(worst_AB=wAB, worst_F2=wF2, ok=bool(ok), rows=rows)
    return ok


def part_N2():
    t2 = time.time()
    members = [member_R() for _ in range(400)] + [member_S() for _ in range(100)]
    FRESH['members'] = members
    counts = dict(cases=0, preferred=0, counterexamples=0, refl_preferred=0, refl_gap=0)
    cex = []
    gap_examples = []
    by_M = {M: dict(cases=0, preferred=0, counterexamples=0, refl_gap=0) for M in MS}
    for im, mem in enumerate(members):
        for M in MS:
            fg = Fgrid(mem, M)
            pmins = pi_min(fg, THETAS, M)
            sp = spreads(M)
            for it, th in enumerate(THETAS):
                healthy = pmins[it] >= 0.0
                for name, mp in sp.items():
                    d, scl = dV(fg, th, M, mp)
                    counts['cases'] += 1; by_M[M]['cases'] += 1
                    pref = d < -1e-12 * max(scl, 1e-300)
                    if pref:
                        counts['preferred'] += 1; by_M[M]['preferred'] += 1
                        if healthy:
                            counts['counterexamples'] += 1; by_M[M]['counterexamples'] += 1
                            cex.append(dict(member=im, kind=mem['kind'], M=M, theta=th, spread=name, dV=d, scale=scl,
                                            pi_min=pmins[it]))
                    dr, sclr = dV(fg, th, M, mp, reflect=True)
                    if dr < -1e-12 * max(sclr, 1e-300):
                        counts['refl_preferred'] += 1
                        if healthy:
                            counts['refl_gap'] += 1; by_M[M]['refl_gap'] += 1
                            if len(gap_examples) < 5:
                                gap_examples.append(dict(member=im, kind=mem['kind'],
                                                         terms=[list(map(str, t)) for t in mem['terms']],
                                                         M=M, theta=th, spread=name, dV_refl=dr, pi_min=pmins[it]))
        if (im + 1) % 100 == 0:
            say('  members %d/%d: cases %d, rank-one preferred %d, counterexamples %d ; reflected: preferred %d, with a '
                'healthy form factor %d (%.0f s)' % (im + 1, len(members), counts['cases'], counts['preferred'],
                                                     counts['counterexamples'], counts['refl_preferred'],
                                                     counts['refl_gap'], time.time() - t2))
    recheck = []
    for c in cex[:50]:
        mem = members[c['member']]
        fg = Fgrid(mem, c['M'])
        q = np.linspace(0.0, 4 * c['M'], 4001)
        pv = pi_at(fg, c['theta'], q)
        d, scl = dV(fg, c['theta'], c['M'], spreads(c['M'])[c['spread']], nodes=200)
        recheck.append(dict(c, pi_min_fine=float(pv.min()), dV_fine=d))
    confirmed = [r for r in recheck if r['pi_min_fine'] >= 0 and r['dV_fine'] < -1e-12 * r['scale']]
    say('N2: cases %d ; rank-one preferred %d ; counterexamples (preferred with pi_g >= 0 on [0, 4M]) %d ; confirmed at '
        'high resolution %d ; by M: %s ; %.0f s'
        % (counts['cases'], counts['preferred'], counts['counterexamples'], len(confirmed),
           {str(M): (v['preferred'], v['counterexamples']) for M, v in by_M.items()}, time.time() - t2))
    say('N3 (recorded): reflected arena, rank-one preferred %d ; of these with a healthy form factor on [0, 4M] (the '
        'gap) %d ; by M: %s' % (counts['refl_preferred'], counts['refl_gap'], {str(M): v['refl_gap'] for M, v in by_M.items()}))
    for ex in gap_examples[:3]:
        say('   gap example: %s' % ex)
    rec['checks']['N2'] = dict(counts=counts, by_M={str(k): v for k, v in by_M.items()}, counterexamples=cex[:50],
                               recheck=recheck, confirmed=len(confirmed))
    rec['N3'] = dict(refl_preferred=counts['refl_preferred'], gap=counts['refl_gap'],
                     by_M={str(M): v['refl_gap'] for M, v in by_M.items()}, examples=gap_examples)
    return len(confirmed)


def part_N2b():
    members = FRESH['members']
    worst_id = 0.0
    id_rows = []
    xs128, ws128 = np.polynomial.legendre.leggauss(128)
    for j in range(50):
        mem = members[int(rng.integers(0, 400))]
        th = THETAS[int(rng.integers(0, 8))]
        M = MS[int(rng.integers(0, 5))]
        k = (2, 3, 4, 8)[int(rng.integers(0, 4))]
        fg = Fgrid(mem, M)
        d, scl = dV(fg, th, M, [M / k] * k, nodes=128)
        tot = 0.0
        for a, b in ((0.0, M / k), (M / k, M)):
            th_n = 0.5 * math.pi * (xs128 + 1)
            w_n = 0.5 * math.pi * ws128
            s = a + (b - a) * np.sin(th_n / 2) ** 2
            ds = (b - a) * 0.5 * np.sin(th_n)
            tot += float(np.sum(w_n * ds * mu_equal(s, M, k) * pi_at(fg, th, 4 * s)))
        rel = abs(tot - d) / max(scl, 1e-300)
        worst_id = max(worst_id, rel)
        id_rows.append(dict(M=M, k=k, theta=th, dV=d, identity=tot, rel=rel))
    worst_nnls = 0.0
    for M in MS:
        for k in (2, 3, 4, 8):
            sg = np.linspace(0.0, M, 201)
            ug = np.linspace(M / 400, M * (1 - 1 / 400), 300)
            Amat = np.zeros((ug.size, sg.size))
            xs16, ws16 = np.polynomial.legendre.leggauss(16)
            for i, u in enumerate(ug):
                for jj in range(sg.size):
                    val = 0.0
                    for (a, b) in ((sg[jj - 1] if jj > 0 else None, sg[jj]), (sg[jj], sg[jj + 1] if jj < sg.size - 1 else None)):
                        if a is None or b is None:
                            continue
                        lo = max(a, u)
                        if lo >= b:
                            continue
                        t_lo, t_hi = math.sqrt(lo - u), math.sqrt(b - u)
                        tau = 0.5 * (t_hi - t_lo) * xs16 + 0.5 * (t_hi + t_lo)
                        wt = 0.5 * (t_hi - t_lo) * ws16
                        s = u + tau ** 2
                        hat = (s - a) / (b - a) if b == sg[jj] else (b - s) / (b - a)
                        val += float(np.sum(wt * hat * (u / (2 * s ** 1.5)) * 2.0))
                    Amat[i, jj] = val
            Kv = K_of(ug, M, [M / k] * k)
            mu, res = nnls(Amat, Kv)
            worst_nnls = max(worst_nnls, float(np.linalg.norm(Amat @ mu - Kv) / np.linalg.norm(Kv)))
    ok2b = worst_id < 1e-6 and worst_nnls < 1e-3
    say('N2b: identity with the analytic Abel weight, 50 fresh cases: largest relative difference %.2e (tol 1e-6) ; '
        'NNLS representation of K: largest relative residual %.2e (tol 1e-3) -> %s'
        % (worst_id, worst_nnls, 'PASS' if ok2b else 'FAIL'))
    rec['checks']['N2b'] = dict(worst_identity=worst_id, worst_nnls=worst_nnls, ok=bool(ok2b), rows=id_rows)
    return ok2b


def part_RD1():
    worst = 0.0
    rows = []
    for fam, mem in FRESH['n1']:
        for x in XS:
            if fam == 'S' and x not in XS_S:
                continue
            fa1 = F_A_prime(mem, x)
            fb1 = 1j * fourier(mem, x, -1)
            rel = abs(fa1 - fb1) / max(abs(fb1), 1e-12)
            worst = max(worst, rel)
            rows.append(dict(fam=fam, x=x, FA1=fa1, FB1=fb1, rel=rel))
    say('R-D1 (recorded): analytic F_B\' against F_A\' = -int_x^inf f dv on the fresh N1\' members: largest relative '
        'difference %.2e ; %d evaluations' % (worst, len(rows)))
    rec['recorded']['R-D1'] = dict(worst=worst, rows=rows)


ctrl = run_part('controls C1-C3 (replay stream, seed 20260926)', part_controls)
run_part('R-N1 (recorded): Job 2\'s N1 members', part_RN1)
n1p = run_part('N1\': the Euclidean side of Lemma W on fresh members (seed 20260927)', part_N1p)
nconf = run_part('N2 (verdict) and N3 (recorded): the fresh scan', part_N2)
n2b = run_part('N2b: the lock identity (fresh cases)', part_N2b)
run_part('R-D1 (recorded): the first derivative', part_RD1)

ok0 = rec['checks'].get('N0', {}).get('ok', False)
if rec['crashes'] or not ctrl or not (ok0 and n1p and n2b) or nconf is None:
    label = 'INCONCLUSIVE (%s)' % ('a crash' if rec['crashes'] else 'a control or check failed')
elif nconf > 0:
    label = 'LOCK BROKEN'
else:
    label = 'LOCK HOLDS (Lorentzian)'
rec['label'] = label
L.save_json('llr_rerun.json', rec)
say('\nVERDICT: %s' % label)
say('SUMMARY: controls %s ; N0 %s, N1\' %s, N2b %s ; N2 confirmed counterexamples %s of %s rank-one-preferred cases ; '
    'N3 gap %s ; crashes %s ; %.0f s'
    % (ctrl, ok0, n1p, n2b, nconf, rec['checks'].get('N2', {}).get('counts', {}).get('preferred'),
       rec.get('N3', {}).get('gap'), list(rec['crashes']), time.time() - T0))
