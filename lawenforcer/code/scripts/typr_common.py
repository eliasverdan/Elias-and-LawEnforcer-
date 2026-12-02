"""typr_common.py -- Test Y-PR (RESULTS_2026-11-29_testYPR_parity_yukawa.md): the P-Y-R model on Test Y's frozen engine.

Import AFTER ty_common (`import ty_common as T; import typr_common`). This module patches the ty_common module object in
place, so every Test Y function the Y-PR scripts call uses:
  - this test's protocol, marker and frozen-prefix hash (not Test Y's);
  - its own dry-run output folder;
  - ModelPR in place of T.Model.
ty_common.py itself is not edited (it is Test Y's frozen engine, sha256 recorded in Test Y's run record).

ModelPR = Test Y's Model with the reality conditions of the construction's generalised parity P (Phi -> Phi^dag,
Sigma -> Sigma^dag, Delta_R <-> Delta_L; Dirac family matrices Hermitian, F_L = F_R^*):
  - VEV ratios real (Test Y's variant R: arg r = Im s = Im t_* = 0);
  - Y126 real symmetric:      Im F = 0   (symmetric + Hermitian);
  - Y120 imaginary antisymm.: Re G = 0   (antisymmetric + Hermitian).
The masked coordinates are flat. Effective parameters: V2 19 (H 3, F 6, G 3, r 1, s 1, t 3, z_v 1, z_t 1).
With F real, Test Y's holomorphic type-II relation M_L ~ F coincides with P's M_L ~ F^* (Test Y protocol sec. 1.2).
"""
import pathlib
import numpy as np
import ty_common as T

PROTO_PR = T.SR / 'RESULTS_2026-11-29_testYPR_parity_yukawa.md'
EXPECTED_SHA_PR = '51485eb6bd94bf8442c5c21f1f7be02db5259f9b165329644919126ad068a3a7'
DRY_OUT_PR = T.SR / "studies/test_ypr_2026-11-29/dry"

T.PROTO = PROTO_PR
T.EXPECTED_SHA = EXPECTED_SHA_PR
if T.DRY:
    T.OUT = DRY_OUT_PR

# coordinate masks (Test Y protocol sec. 3.1 layout: F entries interleaved Re, Im at 3..14; G at 21..26)
IM_F = [3 + 2 * k + 1 for k in range(6)]          # Im F_k
RE_G = [21 + 2 * k for k in range(3)]             # Re G_k
FLAT_VEV = [16, 18, 28, 30, 32]                   # arg r, Im s, Im t_u, Im t_e, Im t_D (flat under real_vev)
_BaseModel = T.Model


class ModelPR(_BaseModel):
    """P-Y-R: Test Y's Model with real VEV ratios, real Y126 and imaginary Y120 (see module docstring)."""

    def __init__(self, form='V2', **kw):
        # cfg carries pr=True so that a worker process that rebuilt Test Y's base Model from cfg would fail loudly
        # (unexpected keyword) instead of silently fitting the wrong model.
        kw.pop('pr', None)
        kw['real_vev'] = True
        super().__init__(form, **kw)
        self.cfg['pr'] = True
        self.mask = list(IM_F) + (list(RE_G) if form == 'V2' else [])
        self.flat = self.mask + [k for k in FLAT_VEV if k < self.n]   # every flat coordinate (14 for V2)


T.Model = ModelPR
NPAR_EFF = {'V2': 19, 'V1': 13}


# ---------------------------------------------------------------------------------- signed H (protocol sec. 1.2, 3.1)
# Under P the basis freedom that keeps Y10, Y126 real and Y120 imaginary is O(3), not U(3): Y10 diagonalises to REAL
# SIGNED entries, and making them positive would need a rephasing that makes F and G complex. So H_ii carries a sign.
# Coordinate: H_ii = sign(x) * H_LO * expm1(|x|), continuous through 0, |H_ii| <= 100 GeV for |x| <= X_H.
H_LO = 1e-10
X_H = float(np.log1p(100.0 / H_LO))


def h_of_x(x):
    return np.sign(x) * H_LO * np.expm1(np.abs(x))


def x_of_h(h):
    return np.sign(h) * np.log1p(np.abs(h) / H_LO)


_orig_init = ModelPR.__init__


def _init_signed(self, form='V2', **kw):
    _orig_init(self, form, **kw)
    self.lb[0:3], self.ub[0:3] = -X_H, X_H


ModelPR.__init__ = _init_signed


def _matrices_signed_window(self, X):
    """Signed H, with the feasibility window (Test Y sec. 1.3) evaluated on |H_ii| instead of exp(x)."""
    X = np.array(np.atleast_2d(X), dtype=float, copy=True)
    X[:, self.mask] = 0.0
    h = h_of_x(X[:, 0:3])
    Xw = X.copy()
    Xw[:, 0:3] = np.log(np.maximum(np.abs(h), 1e-300))   # the base class sees |H| (window, sum rule, H itself)
    out = _BaseModel.matrices(self, Xw)
    Hs = np.zeros_like(out['H'])
    Hs[:, [0, 1, 2], [0, 1, 2]] = h
    dH = Hs - out['H']
    e3 = (slice(None), None, None)
    r = out['r']
    if self.typeI:
        # M_D enters the type-I term: recompute it with the signed H
        MD = out['MD'] + r[e3] * dH
        try:
            Finv = np.linalg.inv(out['F'])
        except np.linalg.LinAlgError:
            Finv = np.stack([np.linalg.pinv(f) for f in out['F']])
        mI = -out['cI'][e3] * (MD @ Finv @ np.swapaxes(MD, -1, -2))
    else:
        MD = out['MD'] + r[e3] * dH
        mI = out['mI']
    out.update(H=Hs, Md=out['Md'] + dH, Me=out['Me'] + dH, Mu=out['Mu'] + r[e3] * dH, MD=MD, mI=mI,
               mlight=out['mL'] + mI)
    return out


ModelPR.matrices = _matrices_signed_window


# ---------------------------------------------------------------------------------- starts (protocol sec. 3.2)
_orig_start_random = T.start_random


def start_random_pr(model, rng):
    """Test Y's random start, with H's sign drawn uniformly per entry (magnitudes unchanged)."""
    x = _orig_start_random(model, rng)
    hmag = np.exp(x[0:3])
    x[0:3] = x_of_h(hmag * rng.choice([-1.0, 1.0], 3))
    x[model.flat] = 0.0          # referee S1: flat coordinates held at 0
    return model.clip(x)


def start_informed_pr(model, data, rng):
    """P-Y-R informed start: Hermitian M_d = W diag(+-m_d) W^dag and M_e = W' diag(+-m_e) W'^dag (W' = W Q, Q Haar with
    probability 1/4, else near one), random eigenvalue signs. Real parts give H + F = Re M_d, H - 3F = Re M_e, so
    H0 = (3 Re M_d + Re M_e)/4 is real symmetric: O(3)-diagonalised to signed H, F = O^T F0 O (real). G = i Im M_d in the
    same basis (imaginary antisymmetric). s, t, r, z as in Test Y's informed start."""
    m = data['run']['masses']
    Dd = np.array([m['d'], m['s'], m['b']]) * rng.choice([-1.0, 1.0], 3)
    De = np.array([m['e'], m['mu'], m['tau']]) * rng.choice([-1.0, 1.0], 3)
    Wd = T.haar_unitary(rng)
    Q = T.haar_unitary(rng) if rng.uniform() < 0.25 else T.unitary_near_one(rng, 10 ** rng.uniform(-2.5, 0.3))
    We = Wd @ Q
    Md = Wd @ np.diag(Dd) @ Wd.conj().T
    Me = We @ np.diag(De) @ We.conj().T
    H0 = 0.25 * (3 * Md.real + Me.real)
    F0m = 0.25 * (Md.real - Me.real)
    w, O = np.linalg.eigh(H0)
    F = O.T @ F0m @ O
    Gi = O.T @ Md.imag @ O                       # real antisymmetric; G = i * Gi
    x = np.zeros(model.n)
    x[0:3] = x_of_h(np.clip(w, -100.0, 100.0))
    for k, (i, j) in enumerate(T.IDX_SYM):
        x[3 + 2 * k] = np.arcsinh(F[i, j] / T.F0)
    s = float(np.exp(rng.uniform(np.log(1e-2), np.log(1e2)))) * rng.choice([-1.0, 1.0])
    x[17] = np.arcsinh(s / T.S0)
    tu = 0.0
    if model.form == 'V2':
        for k, (i, j) in enumerate(T.IDX_ASY):
            x[22 + 2 * k] = np.arcsinh(Gi[i, j] * rng.uniform(0.0, 1.0) / T.F0)
        tt = [float(np.exp(rng.uniform(np.log(1e-2), np.log(1e2)))) * rng.choice([-1.0, 1.0]) for _ in range(3)]
        for k in range(3):
            x[27 + 2 * k] = np.arcsinh(tt[k] / T.S0)
        tu = tt[0]
    Gm = np.zeros((3, 3), complex)
    if model.form == 'V2':
        for k, (i, j) in enumerate(T.IDX_ASY):
            Gm[i, j] = 1j * T.F0 * np.sinh(x[22 + 2 * k])
            Gm[j, i] = -Gm[i, j]
    smax = float(np.linalg.svd(np.diag(w) + s * F + tu * Gm, compute_uv=False)[0])
    x[15] = np.log(max(m['t'] / max(smax, 1e-300), 1e-3))
    x[19:21] = rng.normal(0.0, 2.0, 2)
    return model.clip(x)


T.start_random = start_random_pr
T.start_informed = start_informed_pr

_orig_perturb = T.perturb


def perturb_pr(model, x, rng, scale):
    """Test Y's basin-hopping move with the flat coordinates held at 0 (referee S1), so that physically identical
    fits are identical in parameter space and the de-duplication of sec. 3.2 sees them as duplicates."""
    y = _orig_perturb(model, x, rng, scale)
    y[model.flat] = 0.0
    if SIGN_FLIP and rng.uniform() < P_FLIP:
        # sign-flip move (pre-freeze K-3 finding): a Gaussian step cannot cross H_ii = 0 in practice, so with
        # probability P_FLIP one H_ii (chosen uniformly) changes sign, magnitude kept
        i = int(rng.integers(3))
        y[i] = -y[i]
    return model.clip(y)


SIGN_FLIP = True
P_FLIP = 0.25

# Budgets (protocol sec. 3.2): Test Y's, with twice the S1 starts. Pre-freeze K-3 at Test Y's 800 starts recovered 10 of
# 12 plants (both misses IO fitter-built); with the sign-flip move 9627 was recovered at 800 and 9623 at 1600.
T.BUDGET_PRIMARY = dict(T.BUDGET_PRIMARY, n_starts=1600)
T.BUDGET_VARIANT = dict(T.BUDGET_VARIANT, n_starts=800)


T.perturb = perturb_pr

_orig_startup = T.startup


def _startup(name, script_file):
    ctx = _orig_startup(name, script_file)
    here = pathlib.Path(__file__).resolve().parent
    for f in ('typr_common.py', 'typr_controls.py', 'typr_run.py'):
        if f not in ctx['source_sha256']:
            ctx['source_sha256'][f] = T.sha_file(here / f)
            T.say('source_sha256 %s = %s' % (f, ctx['source_sha256'][f]))
    T.say('Test Y-PR: protocol %s ; model ModelPR (P-Y-R, %s effective parameters for V2)' % (PROTO_PR.name,
                                                                                              NPAR_EFF['V2']))
    return ctx


T.startup = _startup


def kpr_hermiticity(n=400, seed=97):
    """K-PR (protocol sec. 5): at random points M_u, M_d, M_e, M_D are Hermitian, Y126 is real, Y120 is imaginary, and
    the masked coordinates are flat. Required for the controls record to pass."""
    T.hdr('K-PR: P-Y-R structure at %d random points (Hermitian Dirac matrices; real F; imaginary G; flat masks)' % n)
    rng = np.random.default_rng(seed)
    m = ModelPR('V2')
    X = m.lb + (m.ub - m.lb) * rng.uniform(0.2, 0.8, size=(n, m.n))
    X[:, 0:3] = x_of_h(10 ** rng.uniform(-6, 0.5, size=(n, 3)) * rng.choice([-1, 1], size=(n, 3)))
    X[:, 3:15] = np.arcsinh(10 ** rng.uniform(-6, 0, size=(n, 12)) * rng.choice([-1, 1], size=(n, 12)) / T.F0)
    X[:, 21:27] = np.arcsinh(10 ** rng.uniform(-6, -1, size=(n, 6)) * rng.choice([-1, 1], size=(n, 6)) / T.F0)
    mm = m.matrices(X)
    herm = max(float(np.max(np.abs(mm[k] - np.conj(np.swapaxes(mm[k], -1, -2)))))
               / max(float(np.max(np.abs(mm[k]))), 1e-300) for k in ('Mu', 'Md', 'Me', 'MD'))
    imF = float(np.max(np.abs(mm['F'].imag)))
    reG = float(np.max(np.abs(mm['G'].real)))
    X2 = X.copy()
    X2[:, m.mask] = rng.normal(0, 3, size=(n, len(m.mask)))
    X2[:, FLAT_VEV] = rng.normal(0, 3, size=(n, len(FLAT_VEV)))   # arg r, Im s, Im t: flat under real_vev
    mm2 = m.matrices(X2)
    flat = max(float(np.max(np.abs(mm2[k] - mm[k]))) for k in ('Mu', 'Md', 'Me', 'MD', 'mlight'))
    ok = herm < 1e-12 and imF == 0.0 and reG == 0.0 and flat == 0.0
    T.say('  max relative anti-Hermitian part %.2e ; max |Im F| %.1e ; max |Re G| %.1e ; flatness %.1e -> %s'
          % (herm, imF, reG, flat, 'PASS' if ok else 'FAIL'))
    return dict(ok=bool(ok), herm=herm, imF=imF, reG=reG, flat=flat, n=n)
