# Referee Q (19 Nov 2026): independent core. Written from the formulas in the reports, not from the agents' code.
# Conventions as REPORT_Q3 section 1: left rotations from M M^dagger, V = U_u^dagger U_d, masses ascending.
import numpy as np
from scipy.optimize import least_squares
import warnings
warnings.filterwarnings("ignore")
np.seterr(all="ignore")

DATA = {
 'M_Z':  dict(m=[1.27e-3, 0.619, 171.7, 2.9e-3, 0.055, 2.89, 0.48657e-3, 0.102718, 1.74624],
              V=[0.2250, 0.0411, 0.00370], J=3.1e-5),
 '2e16': dict(m=[0.48e-3, 0.235, 74.0, 1.14e-3, 0.022, 1.0, 0.4696e-3, 0.09914, 1.6856],
              V=[0.2250, 0.0360, 0.00325], J=2.4e-5),
}
SIG13 = np.array([0.30, 0.05, 0.03, 0.15, 0.10, 0.03, 0.03, 0.03, 0.03, 0.01, 0.04, 0.08, 0.08])
N13 = ['m_u', 'm_c', 'm_t', 'm_d', 'm_s', 'm_b', 'm_e', 'm_mu', 'm_tau', 'Vus', 'Vcb', 'Vub', 'J']
QIDX = [0, 1, 2, 3, 4, 5, 9, 10, 11, 12]          # the ten quark observables inside the 13


def tgt(scale):
    d = DATA[scale]
    return np.array(d['m'] + d['V'] + [d['J']])


def V2(a0, a1, a2, c):
    return np.array([[a2, a1, c], [a1, a0, 0], [c, 0, 0]], dtype=complex)


def left(M):
    H = M @ M.conj().T
    if not np.all(np.isfinite(H)):
        return np.full(3, 1e-300), np.eye(3, dtype=complex)
    try:
        w, W = np.linalg.eigh(H)
    except np.linalg.LinAlgError:
        return np.full(3, 1e-300), np.eye(3, dtype=complex)
    return np.sqrt(np.abs(w)), W


def ckm(Wu, Wd):
    V = Wu.conj().T @ Wd
    J = np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1]))
    return np.abs([V[0, 1], V[1, 2], V[0, 2]]), J


def obs13(Mu, Md, Me):
    mu, Wu = left(Mu); md, Wd = left(Md); me, _ = left(Me)
    v, J = ckm(Wu, Wd)
    return np.concatenate([mu, md, me, v, [J]])


def res13(o, t, idx=None):
    r = np.empty(13)
    with np.errstate(all='ignore'):
        r[:12] = np.log(np.maximum(o[:12], 1e-300) / t[:12]) / SIG13[:12]
    r[12] = (abs(o[12]) - t[12]) / (SIG13[12] * t[12])
    r[~np.isfinite(r)] = 1e4
    r = np.clip(r, -1e4, 1e4)
    return r if idx is None else r[idx]


def real_v2_exact(m3, signs, u, rng=None):
    """Real V2 (a0,a1,a2,c) with singular values m3; signed eigenvalues signs*m3; u in (0,1) picks t = a0 in the
    admissible set. a1^2 = -p(t)/t, c^2 = -e3/t, a2 = e1 - t, p the characteristic polynomial. Returns None if u falls
    outside the admissible set (the set is a union of intervals between roots; we sample log-uniformly in |t|)."""
    lam = np.array(m3) * np.array(signs)
    e1 = lam.sum(); e3 = lam.prod()
    s = -np.sign(e3)
    lo, hi = np.log(1e-6 * abs(lam).min()), np.log(abs(lam).max())
    t = s * np.exp(lo + u * (hi - lo))
    q = -np.prod(t - lam) / t
    if q < 0:
        return None
    return np.array([t, np.sqrt(q), e1 - t, np.sqrt(-e3 / t)])


def multistart(fun, starts, keep=10, method='lm', max_nfev=4000, verbose=None):
    """least squares from every start; returns sorted list of (chi2, x)."""
    out = []
    for i, x0 in enumerate(starts):
        try:
            if method == 'lm':
                s = least_squares(fun, x0, method='lm', x_scale='jac', max_nfev=max_nfev)
            else:
                s = least_squares(fun, x0, method='trf', x_scale='jac', max_nfev=max_nfev)
            out.append((2 * s.cost, s.x))
        except Exception as e:
            continue
        if verbose and (i + 1) % verbose == 0:
            b = min(o[0] for o in out)
            print(f'  start {i+1}: best {b:.4f}', flush=True)
    out.sort(key=lambda z: z[0])
    return out[:keep] if keep else out


def polish(fun, x, rounds=3):
    best = (np.sum(fun(x) ** 2), x)
    for _ in range(rounds):
        for meth in ('trf', 'lm'):
            try:
                s = least_squares(fun, best[1], method=meth, x_scale='jac', max_nfev=20000, xtol=1e-14, ftol=1e-14,
                                  gtol=1e-14)
                if 2 * s.cost < best[0]:
                    best = (2 * s.cost, s.x)
            except Exception:
                pass
    return best


def hop(fun, x, rng, n=200, scale=0.3, verbose=None):
    """basin hopping in the fitter's coordinates (multiplicative kicks are natural since coordinates are logs/phases)."""
    best = (np.sum(fun(x) ** 2), np.array(x))
    cur = best
    for i in range(n):
        k = cur[1] + rng.normal(scale=scale * rng.choice([0.1, 0.3, 1.0, 3.0]), size=len(x)) * (rng.random(len(x)) < 0.5)
        try:
            s = least_squares(fun, k, method='lm', x_scale='jac', max_nfev=3000)
        except Exception:
            continue
        c = 2 * s.cost
        if c < cur[0] or rng.random() < np.exp(-(c - cur[0]) / 2.0):
            cur = (c, s.x)
        if c < best[0]:
            best = (c, s.x)
            if verbose:
                print(f'  hop {i}: {c:.5f}', flush=True)
    return best
