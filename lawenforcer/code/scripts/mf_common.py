"""mf_common.py -- Test MF4 (RESULTS_2026-11-30_testMF4_modular_weight4.md; first written for the withdrawn MF-PR draft):
Pati-Salam with modular A4 (level 3) flavour symmetry under the construction's parity P, on the benchmark's light
doublet. Forms W2 (weight-2 Yukawas; excluded by the s2 >= s1/2 bound) and W4 (weight-4 Yukawas; the MF4 primary).

Model (protocol sec. 1):
  F = (4,2,1), F^c = (4bar,1,2): both A4 triplets of weight 1 (P maps one to the other).
  Phi (1,2,2), Sigma (15,2,2), Delta_R: trivial A4 singlets of weight 0 (P maps Phi -> Phi^dag: a real representation).
  Each Dirac coupling matrix (Phi, Phi~, Sigma, Sigma~) = a M_S(Y(tau)) + i b M_A(Y(tau)), a, b real (P with tau -> -tau*);
  Majorana: c M_S(Y(tau)), c real; type II M_L = s_II (v_t / w) M_R-matrix ... (sec. 1.4).
  Y = (Y1, Y2, Y3) the weight-2 level-3 triplet (Feruglio 2017), T-diagonal basis.
Uses Test Y's data_at and observables_from (ty_common, unchanged).
"""
import math
import pathlib
import sys
import time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ty_common as T  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

OMEGA = np.exp(2j * np.pi / 3)
KQ = 1.0 / math.sqrt(12.0)
VH = T.VH
NQ = 80                                    # terms of the E2 q-series (|q|^(1/3) <= 0.351 at Im tau >= 0.5: term 80 ~ 1e-34)


# ------------------------------------------------------------------------------------------- modular forms (sec. 1.2)
def _sigma1(n):
    s = np.zeros(n + 1)
    for d in range(1, n + 1):
        s[d::d] += d
    return s


SIG1 = _sigma1(NQ)
NN = np.arange(NQ + 1)


def E2(tau):
    """Eisenstein E2(tau) = 1 - 24 sum sigma1(n) q^n, q = exp(2 pi i tau) (array tau)."""
    tau = np.asarray(tau, complex)
    q = np.exp(2j * np.pi * tau)[..., None]
    return 1.0 - 24.0 * np.sum(SIG1[1:] * q ** NN[1:], axis=-1)


def Y2(tau):
    """The A4 weight-2 triplet (Y1, Y2, Y3) via eta'/eta = (i pi / 12) E2 (Feruglio 1706.08749 eq. 3.12 ff.)."""
    tau = np.asarray(tau, complex)
    e = [E2((tau + k) / 3.0) for k in range(3)]
    e3 = E2(3.0 * tau)
    y1 = -(e[0] + e[1] + e[2] - 27.0 * e3) / 24.0
    y2 = (e[0] + OMEGA ** 2 * e[1] + OMEGA * e[2]) / 12.0
    y3 = (e[0] + OMEGA * e[1] + OMEGA ** 2 * e[2]) / 12.0
    return np.stack([y1, y2, y3], axis=-1)


RHO_S = np.array([[-1, 2, 2], [2, -1, 2], [2, 2, -1]], float) / 3.0
RHO_T = np.diag([1.0, OMEGA, OMEGA ** 2])


def Y4(tau):
    """Weight-4 forms: singlets 1, 1' and triplet 3 (Feruglio eq. 3.17 products)."""
    y = Y2(tau)
    y1, y2, y3 = y[..., 0], y[..., 1], y[..., 2]
    s1 = y1 ** 2 + 2 * y2 * y3
    s1p = y3 ** 2 + 2 * y1 * y2
    t = np.stack([y1 ** 2 - y2 * y3, y3 ** 2 - y1 * y2, y2 ** 2 - y1 * y3], axis=-1)
    return s1, s1p, t


# ------------------------------------------------------------------------------------------- A4 structures (sec. 1.3)
def MS(y):
    """Symmetric invariant F^T M F^c from (3 x 3)_{3S} . Y (T-diagonal basis; singlet 1 = x1y1 + x2y3 + x3y2)."""
    y1, y2, y3 = y[..., 0], y[..., 1], y[..., 2]
    M = np.zeros(y.shape[:-1] + (3, 3), complex)
    # (3x3)_3S = (2a1b1 - a2b3 - a3b2, 2a3b3 - a1b2 - a2b1, 2a2b2 - a1b3 - a3b1); singlet s.Y = s1 Y1 + s2 Y3 + s3 Y2
    M[..., 0, 0] = 2 * y1
    M[..., 1, 1] = 2 * y2
    M[..., 2, 2] = 2 * y3
    M[..., 0, 1] = M[..., 1, 0] = -y3
    M[..., 0, 2] = M[..., 2, 0] = -y2
    M[..., 1, 2] = M[..., 2, 1] = -y1
    return M


def MA(y):
    """Antisymmetric invariant from (3 x 3)_{3A} . Y."""
    y1, y2, y3 = y[..., 0], y[..., 1], y[..., 2]
    M = np.zeros(y.shape[:-1] + (3, 3), complex)
    M[..., 0, 1], M[..., 1, 0] = y3, -y3
    M[..., 0, 2], M[..., 2, 0] = -y2, y2
    M[..., 1, 2], M[..., 2, 1] = y1, -y1
    return M


M1 = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], complex)        # (3 x 3) -> 1
M1pp = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]], complex)      # (3 x 3) -> 1'' (pairs with a 1' form)


def invariant_check(n=20, seed=3):
    """K-MF1(b): F^T M F^c invariant under (F, F^c) -> rho(g) (F, F^c), Y -> rho(g) Y for g = S, T, for MS, MA, M1."""
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(n):
        y = rng.normal(size=3) + 1j * rng.normal(size=3)
        f, fc = rng.normal(size=3) + 1j * rng.normal(size=3), rng.normal(size=3) + 1j * rng.normal(size=3)
        for R in (RHO_S, RHO_T):
            for build in (MS, MA):
                a = f @ build(y) @ fc
                b = (R @ f) @ build(R @ y) @ (R @ fc)
                worst = max(worst, abs(a - b))
            a = f @ M1 @ fc
            b = (R @ f) @ M1 @ (R @ fc)
            worst = max(worst, abs(a - b))
    return worst


# ------------------------------------------------------------------------------------------- benchmark light doublet
def light_doublet():
    """H_b's stored light state (Test SR0 sec. 2): tanb, u = (Phi_u, Sigma_u), d = (Phi_d, Sigma_d)."""
    import json
    rec = json.loads((T.SR / "studies/strip_predictions_sp_2026-11-28/working/out/rec_Hb.json")
                     .read_text())['s2']['final']['lowE']
    tb, u, d = rec['tb'], rec['u'], rec['d']
    cb = 1.0 / math.sqrt(1.0 + tb * tb)
    sb = tb * cb
    return np.array([cb * u[0], cb * u[1], sb * d[0], sb * d[1]])     # (h0, h1, h2, h3), real


H_LIGHT = light_doublet()
assert np.allclose(H_LIGHT, [0.87130, 0.000535, 0.013644, -0.490564], atol=1e-5), H_LIGHT   # protocol sec. 0.2

# ------------------------------------------------------------------------------------------- the model (sec. 1.4)
C0 = 1e-7          # asinh crossover for couplings
CW = 1e-4
TAU_RE = (-0.5, 0.5)
TAU_IM = (0.5, 4.0)
YUK_MAX = math.sqrt(4 * math.pi)


class ModelMF:
    """Parameter vector (form 'W2', tilde=True): x[0:8] couplings (a, b) for Phi, Phi~, Sigma, Sigma~ (asinh, scale C0);
    x[8] Majorana coupling c (asinh); x[9] z_t (v_t logistic in the BAU-S band); x[10] Re tau; x[11] Im tau.
    tilde=False: the Phi~, Sigma~ couplings are absent (their coordinates flat). form 'W4' (variant): F, F^c weight 2;
    weight-4 forms: each Dirac matrix = a1 M1 Y_1 + a2 M1pp Y_1' + aS MS(Y_3) + i bA MA(Y_3); Majorana = c1 M1 Y_1 +
    c2 M1pp Y_1' + c3 MS(Y_3) (P: singlet and symmetric couplings real, antisymmetric imaginary)."""

    def __init__(self, form='W2', tilde=True, typeII=True, sII=-1.0, thbar0=True, ordering=None):
        self.form, self.tilde, self.typeII, self.sII, self.thbar0 = form, tilde, typeII, sII, thbar0
        self.cfg = dict(form=form, tilde=tilde, typeII=typeII, sII=sII, thbar0=thbar0)
        self.nd = 2 if form == 'W2' else 4            # couplings per Dirac matrix
        self.nm = 1 if form == 'W2' else 3            # Majorana couplings
        self.n = 4 * self.nd + self.nm + 3
        self.i_zt = 4 * self.nd + self.nm
        self.i_tau = self.i_zt + 1
        lb = np.full(self.n, -math.asinh(10.0 / C0))
        ub = -lb
        lb[self.i_zt], ub[self.i_zt] = -25.0, 25.0
        lb[self.i_tau], ub[self.i_tau] = TAU_RE
        lb[self.i_tau + 1], ub[self.i_tau + 1] = TAU_IM
        self.lb, self.ub = lb, ub
        self.flat = [] if tilde else list(range(self.nd, 2 * self.nd)) + list(range(3 * self.nd, 4 * self.nd))
        self.n_eff = self.n - len(self.flat) - (0 if typeII else 1)

    def clip(self, x):
        span = self.ub - self.lb
        return np.clip(x, self.lb + 1e-9 * span, self.ub - 1e-9 * span)

    def tau(self, x):
        return complex(x[self.i_tau], x[self.i_tau + 1])

    def structures(self, tau):
        # cache: the finite-difference Jacobian varies the couplings at fixed tau (speed only; exact)
        key = (float(np.real(tau)), float(np.imag(tau)))
        c = getattr(self, '_cache', None)
        if c is not None and c[0] == key:
            return c[1]
        out = self._structures(tau)
        self._cache = (key, out)
        return out

    def _structures(self, tau):
        if self.form == 'W2':
            y = Y2(tau)
            return [MS(y), 1j * MA(y)], [MS(y)]
        s1, s1p, t = Y4(tau)
        return [M1 * s1, M1pp * s1p, MS(t), 1j * MA(t)], [M1 * s1, M1pp * s1p, MS(t)]

    def matrices(self, x):
        x = np.asarray(x, float).copy()
        x[self.flat] = 0.0
        cpl = C0 * np.sinh(x[:4 * self.nd + self.nm])
        dstr, mstr = self.structures(self.tau(x))
        mats = []
        for k in range(4):                                     # Phi, Phi~, Sigma, Sigma~
            c = cpl[k * self.nd:(k + 1) * self.nd]
            mats.append(sum(ci * Si for ci, Si in zip(c, dstr)))
        Yp, Ypt, Ys, Yst = mats
        cm = cpl[4 * self.nd:]
        f = sum(ci * Si for ci, Si in zip(cm, mstr))
        h0, h1, h2, h3 = H_LIGHT
        Mu = VH * (h0 * Yp + h2 * Ypt + KQ * (h1 * Ys + h3 * Yst))
        Md = VH * (h2 * Yp + h0 * Ypt + KQ * (h3 * Ys + h1 * Yst))
        Me = VH * (h2 * Yp + h0 * Ypt - 3 * KQ * (h3 * Ys + h1 * Yst))
        MD = VH * (h0 * Yp + h2 * Ypt - 3 * KQ * (h1 * Ys + h3 * Yst))
        lo, hi = math.log(T.VT_BAND[0]), math.log(T.VT_BAND[1])
        vt = math.exp(lo + (hi - lo) * 0.5 * (1.0 + math.tanh(0.5 * x[self.i_zt])))
        MR = T.W * f
        try:
            mI = -MD @ np.linalg.inv(MR) @ MD.T
        except np.linalg.LinAlgError:
            mI = -MD @ np.linalg.pinv(MR) @ MD.T
        mL = self.sII * vt * f if self.typeII else np.zeros((3, 3), complex)
        # perturbativity (sec. 1.5): Dirac couplings matrices <= sqrt(4 pi), Majorana <= f_max (largest singular value)
        smax = [np.linalg.svd(m, compute_uv=False)[0] for m in mats]
        sf = np.linalg.svd(f, compute_uv=False)[0]
        viol = sum(max(0.0, s - YUK_MAX) / YUK_MAX for s in smax) + max(0.0, sf - T.FMAX) / T.FMAX
        # tree-level strong-CP angle (protocol sec. 1.5): theta_QCD = 0 by P, so thetabar = -arg det(M_u M_d)
        sgn_u = np.linalg.slogdet(Mu)[0]
        sgn_d = np.linalg.slogdet(Md)[0]
        thbar = float(-np.angle(sgn_u * sgn_d))
        return dict(Mu=Mu, Md=Md, Me=Me, MD=MD, MR=MR, mlight=mL + mI, mL=mL, mI=mI, f=f, vt=vt, viol=viol,
                    Yp=Yp, Ypt=Ypt, Ys=Ys, Yst=Yst, tau=self.tau(x), thbar=thbar)

    def observables(self, x, ordering):
        mm = self.matrices(x)
        obs, ext = T.observables_from(mm['Mu'][None], mm['Md'][None], mm['Me'][None], mm['mlight'][None], ordering)
        return obs[0], ext, mm


PEN = 1000.0
VIOL_MAX = 0.01
FAIL_RES = 1e3
SIG_TH = 1e-4        # rad: the thetabar = 0 residual (sec. 1.5)
TH_MAX = 1e-3        # rad: admissible only if |thetabar| <= TH_MAX (when the constraint is on)


def residuals(model, x, data, target=None):
    try:
        with np.errstate(all='ignore'):
            obs, ext, mm = model.observables(x, data['ordering'])
            R = (obs - data['vals']) / data['sig']
            if data.get('logmass'):          # plant construction only (sec. 5): masses in log space
                R[:9] = (np.log(np.maximum(obs[:9], 1e-300)) - np.log(data['vals'][:9])) / data['sig_ln']
            k = T.K_CKM_DELTA
            R[k] = (np.mod(obs[k] - data['vals'][k] + math.pi, 2 * math.pi) - math.pi) / data['sig'][k]
            out = list(R) + [PEN * mm['viol']]
            if model.thbar0:
                out.append(mm['thbar'] / SIG_TH)
            if target is not None:
                name, val, scale = target
                tv = float(T.target_value(name, ext, data['run']['R_kappa'])[0])
                dv = (np.mod(tv - val + 180.0, 360.0) - 180.0) if name == 'delta' else (tv - val)
                out.append(dv / scale)
            out = np.array(out, float)
        if not np.all(np.isfinite(out)):
            raise ValueError
        return out
    except (np.linalg.LinAlgError, ValueError, FloatingPointError):
        return np.full(T.NOBS + 1 + (1 if model.thbar0 else 0) + (1 if target is not None else 0), FAIL_RES)


def evaluate(model, x, data, target=None):
    r = residuals(model, x, data, target)
    chi2 = float(np.sum(r[:T.NOBS] ** 2))
    try:
        with np.errstate(all='ignore'):
            obs, ext, mm = model.observables(x, data['ordering'])
            rec = dict(x=np.asarray(x, float), chi2=chi2, total=float(np.sum(r ** 2)), viol=float(mm['viol']),
                       max_pull=float(np.max(np.abs(r[:T.NOBS]))), takagi=float(ext['takagi_res'][0]),
                       thbar=mm['thbar'], th_ok=(not model.thbar0) or abs(mm['thbar']) <= TH_MAX)
            if target is not None:
                rec['achieved'] = float(T.target_value(target[0], ext, data['run']['R_kappa'])[0])
        if not (math.isfinite(rec['chi2']) and math.isfinite(rec['viol'])):
            raise ValueError
    except Exception:          # referee S4: a failing point is recorded, never raised into pool.map
        rec = dict(x=np.asarray(x, float), chi2=math.inf, total=math.inf, viol=math.inf, max_pull=math.inf,
                   takagi=1.0, achieved=float('nan'), thbar=float('nan'), th_ok=False)
    return rec


def admissible(rec):
    return rec['viol'] <= VIOL_MAX and rec['takagi'] < 1e-8 and rec.get('th_ok', True)


def fit_one(args):
    cfg, data, x0, target, nfev = args
    model = ModelMF(**cfg)
    x0 = model.clip(np.asarray(x0, float))
    try:
        r = least_squares(lambda x: residuals(model, x, data, target), x0, bounds=(model.lb, model.ub),
                          method='trf', x_scale='jac', max_nfev=nfev, ftol=1e-10, xtol=1e-10, gtol=1e-10)
        x = r.x
    except Exception:
        x = x0
    return evaluate(model, x, data, target)


def start(model, rng):
    """Random start (sec. 3.2): couplings log-uniform in [1e-6, 3] with random signs; c log-uniform in [1e-4, 1.5];
    z_t ~ N(0, 2); tau uniform in the box."""
    x = np.zeros(model.n)
    nd4 = 4 * model.nd
    x[:nd4] = np.arcsinh(np.exp(rng.uniform(math.log(1e-6), math.log(3.0), nd4)) * rng.choice([-1, 1], nd4) / C0)
    x[nd4:nd4 + model.nm] = np.arcsinh(np.exp(rng.uniform(math.log(1e-4), math.log(1.5), model.nm))
                                        * rng.choice([-1, 1], model.nm) / C0)
    x[model.i_zt] = rng.normal(0, 2)
    x[model.i_tau] = rng.uniform(*TAU_RE)
    x[model.i_tau + 1] = math.exp(rng.uniform(math.log(TAU_IM[0]), math.log(TAU_IM[1])))
    x[model.flat] = 0.0
    return model.clip(x)


def perturb(model, x, rng, scale):
    y = x + scale * rng.normal(size=model.n)
    y[model.i_tau] = x[model.i_tau] + 0.1 * scale * rng.normal()
    y[model.i_tau + 1] = x[model.i_tau + 1] * math.exp(0.1 * scale * rng.normal())
    if rng.uniform() < 0.25:                                   # sign flip of one coupling
        i = int(rng.integers(4 * model.nd + model.nm))
        y[i] = -y[i]
    y[model.flat] = 0.0
    return model.clip(y)


BUDGET = dict(n_starts=600, nfev1=300, keep=20, moves=10, rounds_min=3, rounds_max=6, nfev2=800, polish=10,
              nfev3=4000, scales=(0.05, 0.2, 0.5, 1.0))


def distinct(recs, k, key='total'):
    out = []
    for r in sorted(recs, key=lambda r: r[key]):
        if any(abs(r[key] - o[key]) <= 1e-6 * max(1.0, abs(o[key])) and np.max(np.abs(r['x'] - o['x'])) < 1e-3
               for o in out):
            continue
        out.append(r)
        if len(out) >= k:
            break
    return out


def search(pool, model, data, seed, budget=BUDGET, target=None, seeds_x=None, log=print):
    t0 = time.time()
    rng = np.random.default_rng(seed)
    x0s = [start(model, rng) for _ in range(budget['n_starts'])] + [model.clip(s) for s in (seeds_x or [])]
    recs = pool.map(fit_one, [(model.cfg, data, x, target, budget['nfev1']) for x in x0s], chunksize=8)
    best = distinct(recs, budget['keep'])
    log('    S1: %d starts, best total %.4g (chi2 %.4g), %.0f s' % (len(x0s), best[0]['total'], best[0]['chi2'],
                                                                   time.time() - t0))
    hist = [best[0]['total']]
    for rd in range(budget['rounds_max']):
        x1 = [perturb(model, r['x'], rng, budget['scales'][j % len(budget['scales'])]) for r in best
              for j in range(budget['moves'])]
        new = pool.map(fit_one, [(model.cfg, data, x, target, budget['nfev2']) for x in x1], chunksize=8)
        best = distinct(best + new, budget['keep'])
        hist.append(best[0]['total'])
        log('    S2 round %d: best total %.4g (chi2 %.4g), %.0f s' % (rd + 1, best[0]['total'], best[0]['chi2'],
                                                                     time.time() - t0))
        if rd + 1 >= budget['rounds_min'] and len(hist) >= 3 and hist[-3] - hist[-1] < max(0.05, 0.01 * hist[-1]):
            break
    pol = pool.map(fit_one, [(model.cfg, data, r['x'], target, budget['nfev3']) for r in best[:budget['polish']]],
                   chunksize=1)
    allr = distinct(best + pol, budget['keep'])
    adm = [r for r in allr if admissible(r)]
    capped = len(hist) - 1 >= budget['rounds_max'] and len(hist) >= 3 and hist[-3] - hist[-1] >= max(0.05, 0.01 * hist[-1])
    return dict(best_admissible=(min(adm, key=lambda r: r['chi2']) if adm else None), top=adm, elapsed=time.time() - t0,
                capped=capped, history=hist)


def synthetic_target(data, ordering, rng):
    """A generic hierarchical target (referee M5; protocol sec. 5): masses and mixings drawn from broad generic ranges
    (log-uniform hierarchies), NOT the measured values; errors = the real data's relative errors."""
    lu = lambda a, b: math.exp(rng.uniform(math.log(a), math.log(b)))
    mt = rng.uniform(50, 150); mb = rng.uniform(0.5, 2.0); mtau = rng.uniform(0.8, 3.0)
    mc = mt * lu(1e-3, 1e-2); mu = mt * lu(1e-6, 1e-4)
    ms = mb * lu(1e-2, 5e-2); md = ms * lu(2e-2, 1e-1)
    mmu = mtau * lu(2e-2, 1e-1); me = mmu * lu(1e-3, 1e-2)
    vals = np.array(data['vals'], float).copy()
    names = T.OBS_NAMES
    new = dict(u=mu, c=mc, t=mt, d=md, s=ms, b=mb, e=me, mu=mmu, tau=mtau, ckm_s12=rng.uniform(0.1, 0.35),
               ckm_s23=lu(0.01, 0.08), ckm_s13=lu(1e-3, 1e-2), ckm_delta=rng.uniform(0, 2 * math.pi),
               s12sq=rng.uniform(0.25, 0.4), s13sq=rng.uniform(0.015, 0.03), s23sq=rng.uniform(0.4, 0.6))
    for k, v in new.items():
        vals[names.index(k)] = v
    for k in ('dm21', 'dm3l'):
        vals[names.index(k)] *= rng.uniform(0.7, 1.4)
    rel = np.abs(np.asarray(data['sig']) / np.asarray(data['vals']))
    sig = np.abs(vals) * rel
    sig[T.K_CKM_DELTA] = data['sig'][T.K_CKM_DELTA]
    return dict(data, vals=vals, sig=sig, ordering=ordering)


def label(c2):
    return 'GOOD' if c2 <= 4 else ('ACCEPTABLE' if c2 <= 9 else 'POOR')


def profile(pool, model, data, name, grid, seeds_x, seed, n_fresh=6, nfev=800, log=print):
    """Test Y sec. 3.3: each grid value imposed by a target residual (scale 0.5 deg / 0.005 dec); on target within
    2 deg / 0.02 dec; starts = seeds + neighbour + fresh; two sweeps."""
    scale = 0.5 if name == 'delta' else 0.005
    tol = 2.0 if name == 'delta' else 0.02
    rng = np.random.default_rng(seed)
    pts = {q: dict(q=q, chi2=math.inf, has_adm=False, x=None, best_obj=None, best_tot=math.inf) for q in grid}
    order = list(grid)
    for sweep in (order, order[::-1]):
        prev = None
        for q in sweep:
            x0s = list(seeds_x) + [start(model, rng) for _ in range(n_fresh)]
            if prev is not None:
                x0s.append(prev)
            if pts[q]['x'] is not None:
                x0s.append(pts[q]['x'])
            if pts[q]['best_obj'] is not None:
                x0s.append(pts[q]['best_obj'])
            recs = pool.map(fit_one, [(model.cfg, data, x, (name, q, scale), nfev) for x in x0s], chunksize=1)
            for r in recs:
                ok = admissible(r) and abs((((r['achieved'] - q + 180) % 360) - 180) if name == 'delta'
                                           else (r['achieved'] - q)) <= tol
                if ok and r['chi2'] < pts[q]['chi2']:
                    pts[q].update(chi2=r['chi2'], has_adm=True, x=r['x'])
            bo = min(recs, key=lambda r: r['total'])
            if bo['total'] < pts[q]['best_tot']:
                pts[q].update(best_obj=bo['x'], best_tot=bo['total'])
            prev = pts[q]['x'] if pts[q]['x'] is not None else bo['x']
    return [dict(q=float(q), chi2=pts[q]['chi2'], has_adm=pts[q]['has_adm'],
                 x=(None if pts[q]['x'] is None else pts[q]['x'].tolist())) for q in grid]
