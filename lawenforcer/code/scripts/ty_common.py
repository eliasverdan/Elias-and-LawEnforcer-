"""ty_common.py -- shared code for Test Y (a declared Spin(10)-factorised Yukawa tensor at the programme's scales).

Protocol: SR/RESULTS_2026-10-11_testY_declared_yukawa.md. EXPECTED_SHA below is 'TO_BE_FROZEN' until the protocol is
frozen; real runs refuse to start until then. Dry runs: environment TY_DRY=1, writing only to
SR/notes/test_y_2026-10-11/dry/. Nothing runs at import time except the sys.path set-up and the environment pins.

CONVENTIONS (protocol sec. 1.2)
- All-left-handed Weyl fields. A Dirac-type mass term is psi^T M chi (rows: the doublet, columns: the singlet); a
  Majorana term is (1/2) nu^T m nu.
- For psi^T M chi with psi = U psi', chi = U_chi chi': U^T M U_chi diagonal. From the SVD M = W S X^dag, U = conj(W).
  CKM = U_u^dag U_d and PMNS = U_e^dag U_nu, with U_nu^T m U_nu = diag(m_i) (Takagi), columns ordered by mass label.
- Data running (sec. 2.2) uses the Dirac form Qbar Y_u u_R Htilde, M = Y v/sqrt2, with the SM matrix RGEs; the
  extracted observables are convention-independent.
- P-Y mass matrices at the matching scale (V2; V1 has G = 0 and t_u = t_e = t_D = 0):
      M_d = H + F + G,   M_u = r (H + s F + t_u G),   M_e = H - 3F + t_e G,   M_D = r (H - 3 s F + t_D G),
      M_nuc = (w / v126) F,   M_L = sII (v_t / v126) F,   m_light = M_L - M_D M_nuc^{-1} M_D^T.
  H real non-negative diagonal (basis choice), F complex symmetric, G complex antisymmetric; r, s, t_* complex.
  In the scale-free variants c_I = v126/w and c_II = sII v_t/v126 are free instead (sec. 1.4).

PARAMETER VECTOR (u-space; sec. 3.1). V1 has 21 entries:
  0-2   a_i = ln H_ii
  3-14  asinh(Re F_k / F0), asinh(Im F_k / F0) for k = 00, 01, 02, 11, 12, 22
  15    ln |r|          16  arg r
  17-18 asinh(Re s / S0), asinh(Im s / S0)
  19    z_v (v126 in its window, or c_I)       20  z_t (v_t in its band, or |c_II|)
V2 appends 21-26 asinh(Re G_k / F0), asinh(Im G_k / F0) for k = 01, 02, 12, and 27-32 the same maps of t_u, t_e, t_D
with S0.
"""
import os
import sys
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parent
_DEPS = SR / 'scripts' / '_deps'
if _DEPS.exists() and str(_DEPS) not in sys.path:
    sys.path.insert(0, str(_DEPS))
ENV_PINS = dict(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
for _k, _v in ENV_PINS.items():
    os.environ[_k] = _v
sys.dont_write_bytecode = True


def _no_power_throttling():
    """Opt this process (only) out of Windows execution-speed power throttling; False if not available."""
    try:
        import ctypes

        class _PPTS(ctypes.Structure):
            _fields_ = [('Version', ctypes.c_ulong), ('ControlMask', ctypes.c_ulong), ('StateMask', ctypes.c_ulong)]
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetProcessInformation.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_ulong]
        k.SetProcessInformation.restype = ctypes.c_int
        st = _PPTS(1, 0x1, 0x0)
        return bool(k.SetProcessInformation(k.GetCurrentProcess(), 4, ctypes.byref(st), ctypes.sizeof(st)))
    except Exception:
        return False


POWER_THROTTLING_OFF = _no_power_throttling()

import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import platform  # noqa: E402
import argparse  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402
from concurrent.futures.process import BrokenProcessPool  # noqa: E402

import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

PROTO = SR / 'RESULTS_2026-10-11_testY_declared_yukawa.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '568ad03301732edaf1b22065c73d25652de75af68913e092b7b05b939a4be70f'
DRY = os.environ.get('TY_DRY', '') == '1'
RESULTS = SR / 'results'
OUT = (SR / "studies/test_y_2026-10-11/dry") if DRY else RESULTS
EXPECTED_EXE = __import__("sys").executable
EXPECTED_VERSIONS = dict(python='3.12.14', numpy='2.5.3', scipy='1.18.1')

INPUT_PINS = {
    'results/bau_sign_run_run1.json': 'f7aa7064ab284dde56ff42a79890525230159e7379b0c320c1bd22d57f4a3636',
    'scripts/bau_common.py': '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da',
}

# ------------------------------------------------------------------------------------------------ frozen inputs

MZ = 91.1876
VEW = 246.21965                      # GeV; M = Y v/sqrt2
VH = VEW / math.sqrt(2.0)            # 174.104 GeV
# Gauge couplings at M_Z (PDG 2024): alpha_s, alpha_em^-1 (MS-bar), sin^2 theta_W (MS-bar)
ALPHA_S = 0.1180
ALPHA_EM_INV = 127.951
SIN2W = 0.23122
LAMBDA_MZ = 0.1293                   # m_h = 125.20 GeV at tree level; enters the running only at two loops and kappa

# Running masses at M_Z, full SM, MS-bar (Huang, Zhou, PRD 103 (2021) 016010): value, 1-sigma
MASS_MZ = {
    'u': (1.23e-3, 0.21e-3), 'c': (0.620, 0.017), 't': (168.26, 0.75),
    'd': (2.67e-3, 0.19e-3), 's': (53.16e-3, 4.61e-3), 'b': (2.839, 0.026),
    'e': (0.48307e-3, 0.00045e-3), 'mu': (101.766e-3, 0.023e-3), 'tau': (1.72856, 0.00028),
}
# Huang-Zhou values at 1e12 GeV (control K-1 only), with their alpha_s
MASS_1E12_HZ = {
    'u': 0.56e-3, 'c': 0.283, 't': 85.07, 'd': 1.24e-3, 's': 24.76e-3, 'b': 1.194,
    'e': 0.48388e-3, 'mu': 101.936e-3, 'tau': 1.73194,
}
ALPHA_S_HZ = 0.1179
# CKM, PDG 2024 eq. (12.28): sin theta_12, sin theta_23, sin theta_13 (symmetrised errors), delta (rad)
CKM = {'s12': (0.22501, 0.00068), 's23': (0.04183, 0.00074), 's13': (0.003732, 0.0000875), 'delta': (1.147, 0.026)}
# NuFIT 6.0 (arXiv:2410.05380, Table 1): (best fit, symmetrised 1 sigma); dm2 in eV^2, dm2_3l signed
NUFIT = {
    ('NO', 'SK'): {'s12sq': (0.308, 0.0115), 's13sq': (0.02215, 0.00057), 's23sq': (0.470, 0.015),
                   'dm21': (7.49e-5, 0.19e-5), 'dm3l': (2.513e-3, 0.020e-3), 'delta_deg': 212.0},
    ('NO', 'noSK'): {'s12sq': (0.307, 0.0115), 's13sq': (0.02195, 0.00056), 's23sq': (0.561, 0.0135),
                     'dm21': (7.49e-5, 0.19e-5), 'dm3l': (2.534e-3, 0.024e-3), 'delta_deg': 177.0},
    ('IO', 'SK'): {'s12sq': (0.308, 0.0115), 's13sq': (0.02231, 0.00056), 's23sq': (0.550, 0.0135),
                   'dm21': (7.49e-5, 0.19e-5), 'dm3l': (-2.484e-3, 0.020e-3), 'delta_deg': 274.0},
    ('IO', 'noSK'): {'s12sq': (0.308, 0.0115), 's13sq': (0.02224, 0.000565), 's23sq': (0.562, 0.0135),
                     'dm21': (7.49e-5, 0.19e-5), 'dm3l': (-2.510e-3, 0.0245e-3), 'delta_deg': 285.0},
}
# Theory floors (protocol sec. 2.3); FLOORS_TIGHT is variant F1
FLOORS = dict(mass=0.02, ckm_angle=0.02, ckm_delta=0.05, dm2=0.01)
FLOORS_TIGHT = dict(mass=0.01, ckm_angle=0.01, ckm_delta=0.026, dm2=0.01)

# Programme scales (protocol sec. 1.3), typed from bau_common.py IN (pinned) and the BAU-S record (pinned)
MR = 45179895474961.92               # m_R (GeV)
W = 118155675007304.02               # w = sqrt2 m_R / g_R (GeV); M_nuc = w Y126
FMAX = 1.588199082971082             # f_max(m_R): largest admissible eigenvalue of Y126
ETA_RECORD = 0.7674424660487358      # bau_common IN['eta'] (cross-check of R_kappa only)
MD_RECORD = (0.000534035622776648, 0.26028980354231895, 79.82319316226037)   # IN['MD'] (cross-check only)
VT_BAND = (3.271816833369664e-11, 1.0082780113566181e-10)   # BAU-S sign_ranges H1 u H2, strict passes, vt > 0
VT_WIDE = (1e-13, 1e-8)              # variant T-W
CI_FREE = (1e-22, 1e-8)              # scale-free variants: c_I = v126/w
CII_FREE = (1e-16, 1e-4)             # |c_II| = v_t/v126
YUK_PERT = math.sqrt(4.0 * math.pi)  # perturbativity bound for Y10 and Y120 (VEV sum rule)

# Search budgets (protocol sec. 3.2); N_WORKERS processes (results do not depend on it)
N_WORKERS = 11
# S2 runs at least rounds2 rounds and at most rounds2_max; after the minimum it stops once the best objective has
# improved over the last two rounds by less than max(conv2_abs, conv2_rel x its value) (sec. 3.2)
BUDGET_PRIMARY = dict(n_starts=800, nfev1=300, frac_informed=0.5, k2=20, p2=10, rounds2=3, rounds2_max=12,
                      conv2_abs=0.05, conv2_rel=0.01, scales2=(0.05, 0.2, 0.5, 1.0), nfev2=600, k3=10, nfev3=3000)
BUDGET_VARIANT = dict(BUDGET_PRIMARY, n_starts=400, rounds2=2, rounds2_max=6)
PROFILE_BUDGET = dict(n_seeds=10, n_fresh=6, nfev=600)

F0 = 1e-7                            # GeV: linear-to-log crossover of the sinh map for F and G entries
S0 = 1e-4                            # the same for s and the t's
PI16 = 16.0 * math.pi ** 2

# ------------------------------------------------------------------------------------------------ logging / guard


def say(*a):
    print(' '.join(str(x) for x in a), flush=True)


def hdr(s):
    say('=' * 118)
    say(s)


class _Tee:
    def __init__(self, stream, fh):
        self._stream, self._fh = stream, fh

    def write(self, s):
        self._stream.write(s)
        self._fh.write(s)
        return len(s)

    def flush(self):
        self._stream.flush()
        self._fh.flush()

    def isatty(self):
        return False

    def __getattr__(self, k):
        return getattr(self._stream, k)


def abort(msg, code=2):
    say('ABORT: ' + msg)
    sys.exit(code)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix_hash():
    if not PROTO.exists():
        return None, -1
    data = PROTO.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    return hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest(), n


def out_path(name):
    p = (OUT / name).resolve()
    if p.parent != OUT.resolve():
        abort('refusing to write outside %s: %s' % (OUT, p), 5)
    if DRY and p.parent == RESULTS.resolve():
        abort('a dry run must not write into SR/results', 5)
    return p


def _under_deps(modfile):
    f = os.path.normcase(os.path.abspath(str(modfile)))
    return f.startswith(os.path.normcase(str(_DEPS)) + os.sep)


def runtime_check():
    out = {}
    py = platform.python_version()
    exe_ok = os.path.normcase(os.path.normpath(sys.executable)) == os.path.normcase(os.path.normpath(EXPECTED_EXE))
    out['python'] = dict(version=py, ok=(py == EXPECTED_VERSIONS['python']), executable=sys.executable,
                         executable_matches=exe_ok)
    for name, mod in (('numpy', np), ('scipy', scipy)):
        out[name] = dict(version=mod.__version__, file=mod.__file__, from_deps=_under_deps(mod.__file__),
                         ok=(mod.__version__ == EXPECTED_VERSIONS[name]) and _under_deps(mod.__file__))
    out['env'] = dict(ok=all(os.environ.get(k) == v for k, v in ENV_PINS.items()),
                      value=' '.join('%s=%s' % (k, os.environ.get(k)) for k in ENV_PINS))
    out['pass'] = all(v['ok'] for v in out.values() if isinstance(v, dict))
    return out


def startup(name, script_file):
    """K-0 at start-up: prefix hash, runtime, input pins, source hashes. Opens the log (tee)."""
    if not DRY and EXPECTED_SHA == 'TO_BE_FROZEN':
        abort('EXPECTED_SHA is TO_BE_FROZEN: only dry runs (TY_DRY=1) are allowed', 5)
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    run = int(args.run)
    OUT.mkdir(parents=True, exist_ok=True)
    log_path = out_path('ty_%s_run%d_output.txt' % (name, run))
    if log_path.exists():
        abort('%s exists; failed runs are kept: rerun with a new --run N' % log_path, 3)
    fh = open(log_path, 'w', encoding='ascii', errors='backslashreplace', newline='\n', buffering=1)
    sys.stdout = _Tee(sys.stdout, fh)
    sys.stderr = _Tee(sys.stderr, fh)
    hdr('Test Y -- ty_%s -- run %d -- started %s%s' % (name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
                                                      ' -- DRY RUN (pre-freeze)' if DRY else ''))
    say('log: %s' % log_path)
    rt = runtime_check()
    say('runtime: python %s (%s; expected exe %s), numpy %s (deps %s), scipy %s (deps %s), %s -> %s'
        % (rt['python']['version'], sys.executable, rt['python']['executable_matches'], rt['numpy']['version'],
           rt['numpy']['from_deps'], rt['scipy']['version'], rt['scipy']['from_deps'], rt['env']['value'],
           'PASS' if rt['pass'] else 'FAIL'))
    say('platform %s ; power throttling off: %s' % (platform.platform(), POWER_THROTTLING_OFF))
    h, nmark = prefix_hash()
    say('protocol %s: %s' % (PROTO.name, 'missing' if nmark == -1 else 'marker occurrences %d' % nmark))
    say('frozen_prefix_sha256 = %s ; EXPECTED_SHA = %s' % (h, EXPECTED_SHA))
    prefix_ok = bool(h is not None and EXPECTED_SHA != 'TO_BE_FROZEN' and h == EXPECTED_SHA)
    say('frozen_prefix_check = %s' % ('PASS' if prefix_ok else ('NOT FROZEN (dry run)' if DRY else 'FAIL')))
    if not prefix_ok and not DRY:
        abort('frozen prefix hash differs from EXPECTED_SHA (K-0)', 2)
    if not rt['pass'] and not DRY:
        abort('runtime pins fail (K-0)', 2)
    pins_ok = True
    inputs = {}
    for f, exp in INPUT_PINS.items():
        p = SR / f
        got = sha_file(p) if p.exists() else None
        ok = got == exp
        inputs[f] = dict(sha256=got, expected=exp, ok=bool(ok))
        pins_ok &= bool(ok)
        say('%-34s sha256 = %s -> %s' % (f, got, 'PASS' if ok else 'FAIL'))
    if not pins_ok:
        abort('a pinned input record differs (K-0)', 3)
    shas = {}
    for f in (pathlib.Path(script_file).resolve(), pathlib.Path(__file__).resolve()):
        shas[f.name] = sha_file(f)
        say('source_sha256 %s = %s' % (f.name, shas[f.name]))
    return dict(name=name, run=run, log_path=str(log_path), prefix=h, prefix_ok=prefix_ok, inputs=inputs,
                pins_ok=bool(pins_ok), runtime=rt, source_sha256=shas, t0=time.time())


def save(ctx, obj):
    p = out_path('ty_%s_run%d.json' % (ctx['name'], ctx['run']))
    obj = dict(obj)
    obj.update(dict(run=ctx['run'], frozen_prefix_sha256=ctx['prefix'], inputs=ctx['inputs'], runtime=ctx['runtime'],
                    source_sha256=ctx['source_sha256'], elapsed_s=time.time() - ctx['t0'], dry_run=DRY,
                    written=time.strftime('%Y-%m-%d %H:%M:%S')))
    p.write_bytes(json.dumps(_jsonable(obj), indent=1).encode('utf-8'))
    say('written: %s' % p)


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        if np.iscomplexobj(o):
            return {'re': _jsonable(o.real.tolist()), 'im': _jsonable(o.imag.tolist())}
        return _jsonable(o.tolist())
    if isinstance(o, (complex, np.complexfloating)):
        return {'re': float(o.real), 'im': float(o.imag)}
    if isinstance(o, np.floating):
        return _jsonable(float(o))
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, float) and not math.isfinite(o):
        return str(o)
    return o


def vt_band_from_record():
    """The v_t band re-read from the pinned BAU-S record (K-0 cross-check of VT_BAND)."""
    d = json.loads((SR / 'results' / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
    sr = d['sign_ranges']
    lo = min(sr['H1']['vt'][0], sr['H2']['vt'][0])
    hi = max(sr['H1']['vt'][1], sr['H2']['vt'][1])
    return lo, hi, int(sr['H1']['n_vt_neg']) + int(sr['H2']['n_vt_neg'])

# ------------------------------------------------------------------------------------------------ linear algebra


def ckm_standard(s12, s23, s13, delta):
    """PDG standard parameterisation."""
    c12, c23, c13 = math.sqrt(1 - s12 ** 2), math.sqrt(1 - s23 ** 2), math.sqrt(1 - s13 ** 2)
    e = np.exp(-1j * delta)
    return np.array([
        [c12 * c13, s12 * c13, s13 * e],
        [-s12 * c23 - c12 * s23 * s13 / e, c12 * c23 - s12 * s23 * s13 / e, s23 * c13],
        [s12 * s23 - c12 * c23 * s13 / e, -c12 * s23 - s12 * c23 * s13 / e, c23 * c13]], dtype=complex)


def mixing_batch(V):
    """(s12, s23, s13, delta in [0, 2pi)) of unitary matrices V (..., 3, 3) in the PDG convention (rephasing-invariant)."""
    s13 = np.minimum(np.abs(V[..., 0, 2]), 1.0)
    c13 = np.sqrt(np.maximum(1.0 - s13 ** 2, 1e-300))
    s12 = np.minimum(np.abs(V[..., 0, 1]) / c13, 1.0)
    s23 = np.minimum(np.abs(V[..., 1, 2]) / c13, 1.0)
    c12 = np.sqrt(np.maximum(1 - s12 ** 2, 0.0))
    c23 = np.sqrt(np.maximum(1 - s23 ** 2, 0.0))
    J = (V[..., 0, 1] * V[..., 1, 2] * np.conj(V[..., 0, 2]) * np.conj(V[..., 1, 1])).imag
    den = c12 * s12 * c23 * s23 * c13 ** 2 * s13
    ok = den > 1e-300
    dsafe = np.where(ok, den, 1.0)
    sd = J / dsafe
    cd = (np.abs(V[..., 1, 0]) ** 2 - s12 ** 2 * c23 ** 2 - c12 ** 2 * s23 ** 2 * s13 ** 2) / \
        np.where(ok, 2 * s12 * c12 * s23 * c23 * s13, 1.0)
    d = np.where(ok, np.mod(np.arctan2(sd, cd), 2 * math.pi), 0.0)
    return s12, s23, s13, d


def mixing_params(V):
    s12, s23, s13, d = mixing_batch(np.asarray(V)[None])
    return float(s12[0]), float(s23[0]), float(s13[0]), float(d[0])


def left_rotation(M):
    """For psi^T M chi, batched: (masses ascending (..., 3), U = conj(W) (..., 3, 3) with columns in that order)."""
    W, S, Xh = np.linalg.svd(M)                 # S descending
    return S[..., ::-1], np.conj(W[..., ::-1])


def takagi(m):
    """For complex symmetric m (..., 3, 3): (d ascending, U, relative residual) with U^T m U = diag(d), d >= 0."""
    m = 0.5 * (m + np.swapaxes(m, -1, -2))
    Hm = np.conj(np.swapaxes(m, -1, -2)) @ m
    ev, V = np.linalg.eigh(Hm)                  # ascending
    D = np.swapaxes(V, -1, -2) @ m @ V
    dg = np.diagonal(D, axis1=-2, axis2=-1)
    ph = np.exp(-0.5j * np.angle(dg))
    U = V * ph[..., None, :]
    d = np.abs(dg)
    T = np.swapaxes(U, -1, -2) @ m @ U
    off = np.max(np.abs(T - d[..., :, None] * np.eye(3)), axis=(-2, -1))
    res = off / np.maximum(np.max(d, axis=-1), 1e-300)
    return d, U, res


def haar_unitary(rng, n=3):
    z = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / math.sqrt(2.0)
    q, r = np.linalg.qr(z)
    dg = np.diagonal(r)
    return q * (dg / np.abs(dg))[None, :]


def unitary_near_one(rng, eps):
    A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    A = 0.5 * (A + A.conj().T)
    ev, V = np.linalg.eigh(A)
    return (V * np.exp(1j * eps * ev)[None, :]) @ V.conj().T

# ------------------------------------------------------------------------------------------------ SM running


def _gauge_mz(alpha_s=ALPHA_S):
    e2 = 4 * math.pi / ALPHA_EM_INV
    gY = math.sqrt(e2 / (1 - SIN2W))
    g2 = math.sqrt(e2 / SIN2W)
    g3 = math.sqrt(4 * math.pi * alpha_s)
    return math.sqrt(5.0 / 3.0) * gY, g2, g3


B1 = np.array([41 / 10, -19 / 6, -7.0])
B2 = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12.0], [11 / 10, 9 / 2, -26.0]])
CY = np.array([[17 / 10, 1 / 2, 3 / 2], [3 / 2, 3 / 2, 1 / 2], [2.0, 2.0, 0.0]])


def _pack(g, Yu, Yd, Ye, lam, lnk):
    return np.concatenate([g, Yu.real.ravel(), Yu.imag.ravel(), Yd.real.ravel(), Yd.imag.ravel(),
                           Ye.real.ravel(), Ye.imag.ravel(), [lam, lnk]])


def _unpack(y):
    g = y[0:3]

    def m(i):
        return (y[3 + 18 * i:12 + 18 * i] + 1j * y[12 + 18 * i:21 + 18 * i]).reshape(3, 3)
    return g, m(0), m(1), m(2), y[57], y[58]


def _rhs(t, y, two_loop_yukawa=True):
    g, Yu, Yd, Ye, lam, lnk = _unpack(y)
    g1, g2, g3 = g
    Hu, Hd, He = Yu @ Yu.conj().T, Yd @ Yd.conj().T, Ye @ Ye.conj().T
    tu, td, te = np.trace(Hu).real, np.trace(Hd).real, np.trace(He).real
    T = 3 * tu + 3 * td + te
    g2v = g ** 2
    dg = (B1 * g ** 3 + g ** 3 * (B2 @ g2v - CY @ np.array([tu, td, te])) / PI16) / PI16
    I = np.eye(3)
    a1, a2, a3 = g1 ** 2, g2 ** 2, g3 ** 2
    b1u = 1.5 * (Hu - Hd) + (T - 17 / 20 * a1 - 9 / 4 * a2 - 8 * a3) * I
    b1d = 1.5 * (Hd - Hu) + (T - 1 / 4 * a1 - 9 / 4 * a2 - 8 * a3) * I
    b1e = 1.5 * He + (T - 9 / 4 * a1 - 9 / 4 * a2) * I
    if two_loop_yukawa:
        # two-loop terms (Arason et al., PRD 46 (1992) 3945; Luo, Wang, Xiao, PRD 67 (2003) 065019), lambda_A = 2 lambda
        # (V = lambda (H^dag H)^2). Y4(S) coefficients already contain the colour factor: for the top they give
        # y_t^3 (393/80 g1^2 + 225/16 g2^2 + 36 g3^2) and gamma_H^(2) contains 20 g3^2 y_t^2 (cf. 80 g3^2 lambda y_t^2
        # in beta_lambda).
        lA = 2.0 * lam
        chi4 = 9 / 4 * (3 * np.trace(Hu @ Hu).real + 3 * np.trace(Hd @ Hd).real + np.trace(He @ He).real
                        - 2 / 3 * np.trace(Hu @ Hd).real)
        Y4 = ((17 / 20 * a1 + 9 / 4 * a2 + 8 * a3) * tu + (1 / 4 * a1 + 9 / 4 * a2 + 8 * a3) * td
              + 3 / 4 * (a1 + a2) * te)
        univ = (-chi4 + 1.5 * lA ** 2 + 2.5 * Y4) * I
        b2u = (1.5 * Hu @ Hu - Hu @ Hd - 0.25 * Hd @ Hu + 11 / 4 * Hd @ Hd + T * (5 / 4 * Hd - 9 / 4 * Hu)
               + univ - 2 * lA * (3 * Hu + Hd)
               + (223 / 80 * a1 + 135 / 16 * a2 + 16 * a3) * Hu - (43 / 80 * a1 - 9 / 16 * a2 + 16 * a3) * Hd
               + (1187 / 600 * a1 ** 2 - 9 / 20 * a1 * a2 + 19 / 15 * a1 * a3 - 23 / 4 * a2 ** 2 + 9 * a2 * a3
                  - 108 * a3 ** 2) * I)
        b2d = (1.5 * Hd @ Hd - Hd @ Hu - 0.25 * Hu @ Hd + 11 / 4 * Hu @ Hu + T * (5 / 4 * Hu - 9 / 4 * Hd)
               + univ - 2 * lA * (3 * Hd + Hu)
               + (187 / 80 * a1 + 135 / 16 * a2 + 16 * a3) * Hd - (79 / 80 * a1 - 9 / 16 * a2 + 16 * a3) * Hu
               + (-127 / 600 * a1 ** 2 - 27 / 20 * a1 * a2 + 31 / 15 * a1 * a3 - 23 / 4 * a2 ** 2 + 9 * a2 * a3
                  - 108 * a3 ** 2) * I)
        b2e = (1.5 * He @ He - 9 / 4 * T * He + univ - 6 * lA * He
               + (387 / 80 * a1 + 135 / 16 * a2) * He
               + (1371 / 200 * a1 ** 2 + 27 / 20 * a1 * a2 - 23 / 4 * a2 ** 2) * I)
        b1u = b1u + b2u / PI16
        b1d = b1d + b2d / PI16
        b1e = b1e + b2e / PI16
    dYu = (b1u @ Yu) / PI16
    dYd = (b1d @ Yd) / PI16
    dYe = (b1e @ Ye) / PI16
    gp2 = 0.6 * g1 ** 2
    tr4 = 3 * np.trace(Hu @ Hu).real + 3 * np.trace(Hd @ Hd).real + np.trace(He @ He).real
    dlam = (24 * lam ** 2 + 4 * lam * T - 2 * tr4 - 3 * lam * (3 * g2 ** 2 + gp2)
            + 3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + gp2) ** 2)) / PI16
    dlnk = (4 * lam - 3 * g2 ** 2 + 2 * T) / PI16
    return _pack(dg, dYu, dYd, dYe, dlam, dlnk)


def run_sm(masses, ckm, mu_to, alpha_s=ALPHA_S, lam0=LAMBDA_MZ, two_loop_yukawa=True):
    """Run from M_Z (MS-bar masses in GeV, CKM (s12, s23, s13, delta)) to mu_to. Returns a dict with masses at mu_to,
    the CKM parameters there, the gauge couplings and R_kappa = kappa(mu_to)/kappa(M_Z) (flavour-universal)."""
    V = ckm_standard(*ckm)
    Yu = np.diag([masses['u'], masses['c'], masses['t']]).astype(complex) / VH
    Yd = (V @ np.diag([masses['d'], masses['s'], masses['b']])).astype(complex) / VH
    Ye = np.diag([masses['e'], masses['mu'], masses['tau']]).astype(complex) / VH
    y0 = _pack(np.array(_gauge_mz(alpha_s)), Yu, Yd, Ye, lam0, 0.0)
    sol = solve_ivp(_rhs, (math.log(MZ), math.log(mu_to)), y0, method='DOP853', rtol=1e-10, atol=1e-13,
                    args=(two_loop_yukawa,))
    if not sol.success:
        raise RuntimeError('SM running failed: %s' % sol.message)
    g, Yu, Yd, Ye, lam, lnk = _unpack(sol.y[:, -1])

    def dirac(Y):
        U, S, Vh = np.linalg.svd(Y * VH)
        o = np.argsort(S)
        return S[o], U[:, o]
    su, Uu = dirac(Yu)
    sd, Ud = dirac(Yd)
    se, _ = dirac(Ye)
    Vck = Uu.conj().T @ Ud
    out = dict(u=su[0], c=su[1], t=su[2], d=sd[0], s=sd[1], b=sd[2], e=se[0], mu=se[1], tau=se[2])
    s12, s23, s13, dl = mixing_params(Vck)
    return dict(masses={k: float(v) for k, v in out.items()}, ckm=(s12, s23, s13, dl), g=g.tolist(), lam=float(lam),
                R_kappa=float(math.exp(lnk)))

# ------------------------------------------------------------------------------------------------ data at the matching scale


MASS_KEYS = ['u', 'c', 't', 'd', 's', 'b', 'e', 'mu', 'tau']
OBS_NAMES = MASS_KEYS + ['ckm_s12', 'ckm_s23', 'ckm_s13', 'ckm_delta', 's12sq', 's13sq', 's23sq', 'dm21', 'dm3l']
K_CKM_DELTA = OBS_NAMES.index('ckm_delta')
NOBS = len(OBS_NAMES)


def data_at(mu, ordering='NO', nufit='SK', floors=None, two_loop_yukawa=True):
    """Observables and sigmas at mu (masses in GeV, dm2 in GeV^2 at mu), and the running record."""
    fl = FLOORS if floors is None else floors
    central = {k: v[0] for k, v in MASS_MZ.items()}
    run = run_sm(central, (CKM['s12'][0], CKM['s23'][0], CKM['s13'][0], CKM['delta'][0]), mu,
                 two_loop_yukawa=two_loop_yukawa)
    vals, sig = [], []
    for k in MASS_KEYS:
        m = run['masses'][k]
        rel = MASS_MZ[k][1] / MASS_MZ[k][0]
        vals.append(m)
        sig.append(m * max(rel, fl['mass']))
    s12, s23, s13, dl = run['ckm']
    for x, key in ((s12, 's12'), (s23, 's23'), (s13, 's13')):
        rel = CKM[key][1] / CKM[key][0]
        vals.append(x)
        sig.append(x * max(rel, fl['ckm_angle']))
    vals.append(dl)
    sig.append(max(CKM['delta'][1], fl['ckm_delta']))
    nf = NUFIT[(ordering, nufit)]
    rk2 = run['R_kappa'] ** 2
    for key in ('s12sq', 's13sq', 's23sq'):
        vals.append(nf[key][0])
        sig.append(nf[key][1])
    for key in ('dm21', 'dm3l'):
        v = nf[key][0] * rk2 * 1e-18
        vals.append(v)
        sig.append(max(nf[key][1] * rk2 * 1e-18, abs(v) * fl['dm2']))
    return dict(vals=np.array(vals), sig=np.array(sig), run=run, ordering=ordering, nufit=nufit, mu=float(mu),
                floors=dict(fl), two_loop_yukawa=bool(two_loop_yukawa))

# ------------------------------------------------------------------------------------------------ the model


IDX_SYM = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
IDX_ASY = [(0, 1), (0, 2), (1, 2)]
_SI = np.array([i for i, j in IDX_SYM])
_SJ = np.array([j for i, j in IDX_SYM])
_AI = np.array([i for i, j in IDX_ASY])
_AJ = np.array([j for i, j in IDX_ASY])
NPAR = {'V1': 21, 'V2': 33}
TARGETS = ('delta', 'logml', 'logmbb')


def _sig(z):
    return 0.5 * (1.0 + np.tanh(0.5 * z))




class Model:
    """P-Y mass matrices, batched over parameter vectors X (B, n). scales: 'programme' (w fixed, v126 in its
    feasibility window, v_t in vt_band) or 'free' (c_I and |c_II| free in CI_FREE and CII_FREE). real_vev: the VEV
    ratios r, s, t_* real (variant R; the unused coordinates are flat). sumrule / vmax_factor: the upper end of the
    v126 window (variant S-W: no sum rule for the 10 and 120 doublets and a factor 3)."""

    def __init__(self, form='V2', scales='programme', w=W, fmax=FMAX, sII=-1.0, typeI=True, typeII=True,
                 vt_band=VT_BAND, real_vev=False, sumrule=True, vmax_factor=1.0):
        self.cfg = dict(form=form, scales=scales, w=w, fmax=fmax, sII=sII, typeI=typeI, typeII=typeII,
                        vt_band=tuple(vt_band), real_vev=real_vev, sumrule=sumrule, vmax_factor=vmax_factor)
        self.form, self.scales, self.w, self.fmax, self.sII = form, scales, w, fmax, sII
        self.typeI, self.typeII, self.vt_band = typeI, typeII, tuple(vt_band)
        self.real_vev, self.sumrule, self.vmax_factor = real_vev, sumrule, vmax_factor
        self.n = NPAR[form]
        lb = np.empty(self.n)
        ub = np.empty(self.n)
        uf = math.asinh(100.0 / F0)
        us = math.asinh(1e4 / S0)
        ut = math.asinh(1e5 / S0)
        lb[0:3], ub[0:3] = math.log(1e-10), math.log(100.0)
        lb[3:15], ub[3:15] = -uf, uf
        lb[15], ub[15] = math.log(1e-3), math.log(1e5)
        lb[16], ub[16] = -8.0, 8.0
        lb[17:19], ub[17:19] = -us, us
        lb[19:21], ub[19:21] = -25.0, 25.0
        if form == 'V2':
            lb[21:27], ub[21:27] = -uf, uf
            lb[27:33], ub[27:33] = -ut, ut
        self.lb, self.ub = lb, ub

    def clip(self, x):
        span = self.ub - self.lb
        return np.clip(x, self.lb + 1e-9 * span, self.ub - 1e-9 * span)

    def matrices(self, X):
        X = np.atleast_2d(X)
        B = X.shape[0]
        h = np.exp(X[:, 0:3])
        H = np.zeros((B, 3, 3), complex)
        H[:, [0, 1, 2], [0, 1, 2]] = h
        fv = F0 * np.sinh(X[:, 3:15])
        fc = fv[:, 0::2] + 1j * fv[:, 1::2]
        F = np.zeros((B, 3, 3), complex)
        F[:, _SI, _SJ] = fc
        F[:, _SJ, _SI] = fc
        r = np.exp(X[:, 15] + 1j * (0.0 if self.real_vev else X[:, 16]))
        sv = S0 * np.sinh(X[:, 17:19])
        s = sv[:, 0] + (0.0 if self.real_vev else 1j * sv[:, 1])
        G = np.zeros((B, 3, 3), complex)
        tu = np.zeros(B, complex)
        te = np.zeros(B, complex)
        tD = np.zeros(B, complex)
        if self.form == 'V2':
            gv = F0 * np.sinh(X[:, 21:27])
            gc = gv[:, 0::2] + 1j * gv[:, 1::2]
            G[:, _AI, _AJ] = gc
            G[:, _AJ, _AI] = -gc
            tv = S0 * np.sinh(X[:, 27:33])
            im = 0.0 if self.real_vev else 1j
            tu = tv[:, 0] + im * tv[:, 1]
            te = tv[:, 2] + im * tv[:, 3]
            tD = tv[:, 4] + im * tv[:, 5]
        e3 = (slice(None), None, None)
        Md = H + F + G
        Mu = r[e3] * (H + s[e3] * F + tu[e3] * G)
        Me = H - 3 * F + te[e3] * G
        MD = r[e3] * (H - 3 * s[e3] * F + tD[e3] * G)
        sF = np.linalg.svd(F, compute_uv=False)[:, 0]
        viol = np.zeros(B)
        if self.scales == 'programme':
            # VEV feasibility (protocol sec. 1.3): Y10, Y120 <= sqrt(4 pi), Y126 <= f_max, and the doublet sum rule
            v10 = np.max(h, axis=1) / YUK_PERT
            room2 = VH ** 2 - (v10 ** 2 * (1 + np.abs(r) ** 2) if self.sumrule else 0.0)
            if self.form == 'V2' and self.sumrule:
                c120 = np.linalg.svd(G, compute_uv=False)[:, 0] / YUK_PERT
                room2 = room2 - c120 ** 2 * (np.abs(3 + te) ** 2 + np.abs(1 - te) ** 2 + np.abs(r) ** 2
                                             * (np.abs(3 * tu + tD) ** 2 + np.abs(tu - tD) ** 2)) / 16.0
            vmin = sF / self.fmax
            vmax = self.vmax_factor * np.sqrt(np.maximum(room2, 0.0) / (1 + np.abs(r * s) ** 2))
            feas = vmax - vmin
            v126 = np.where(feas > 0, vmin + np.maximum(feas, 0.0) * _sig(X[:, 19]), np.maximum(vmin, 1e-300))
            # relative violation of the window, plus the sum-rule excess when the window has closed completely
            # (room2 < 0), so that the measure keeps increasing there (referee S3)
            viol = np.maximum(0.0, -feas) / np.maximum(vmin, 1e-300) + np.maximum(0.0, -room2) / VH ** 2
            lo, hi = math.log(self.vt_band[0]), math.log(self.vt_band[1])
            vt = np.exp(lo + (hi - lo) * _sig(X[:, 20]))
            cI = v126 / self.w
            cII = self.sII * vt / v126
        else:
            lo, hi = math.log(CI_FREE[0]), math.log(CI_FREE[1])
            cI = np.exp(lo + (hi - lo) * _sig(X[:, 19]))
            lo, hi = math.log(CII_FREE[0]), math.log(CII_FREE[1])
            cII = self.sII * np.exp(lo + (hi - lo) * _sig(X[:, 20]))
            v126 = cI * self.w
            vt = np.abs(cII) * v126
            vmin = vmax = feas = np.full(B, np.nan)
        mL = cII[e3] * F if self.typeII else np.zeros((B, 3, 3), complex)
        if self.typeI:
            try:
                Finv = np.linalg.inv(F)
            except np.linalg.LinAlgError:
                Finv = np.stack([np.linalg.pinv(f) for f in F])
            mI = -cI[e3] * (MD @ Finv @ np.swapaxes(MD, -1, -2))
        else:
            mI = np.zeros((B, 3, 3), complex)
        return dict(Mu=Mu, Md=Md, Me=Me, MD=MD, F=F, H=H, G=G, mlight=mL + mI, mL=mL, mI=mI, v126=v126, vt=vt,
                    cI=cI, cII=cII, vmin=vmin, vmax=vmax, feas=feas, viol=viol, r=r, s=s, tu=tu, te=te, tD=tD,
                    M3=sF / np.maximum(cI, 1e-300))

    def observables(self, X, ordering='NO'):
        """obs (B, 18) and extras for parameter vectors X (B, n)."""
        mm = self.matrices(X)
        obs, ext = observables_from(mm['Mu'], mm['Md'], mm['Me'], mm['mlight'], ordering)
        ext.update(viol=mm['viol'], mm=mm)
        return obs, ext


def observables_from(Mu, Md, Me, mlight, ordering='NO'):
    """The 18 observables (B, 18) and extras from mass matrices (B, 3, 3) at the matching scale (sec. 1.2)."""
    su, Uu = left_rotation(Mu)
    sd, Ud = left_rotation(Md)
    se, Ue = left_rotation(Me)
    Vck = np.conj(np.swapaxes(Uu, -1, -2)) @ Ud
    c12, c23, c13, cdl = mixing_batch(Vck)
    d, Un, tres = takagi(mlight)
    perm = [0, 1, 2] if ordering == 'NO' else [1, 2, 0]   # IO: m3 lightest
    mnu = d[:, perm]
    Un = Un[:, :, perm]
    U = np.conj(np.swapaxes(Ue, -1, -2)) @ Un
    p12, p23, p13, pdl = mixing_batch(U)
    dm21 = mnu[:, 1] ** 2 - mnu[:, 0] ** 2
    dm3l = (mnu[:, 2] ** 2 - mnu[:, 0] ** 2) if ordering == 'NO' else (mnu[:, 2] ** 2 - mnu[:, 1] ** 2)
    mbb = np.abs(np.sum(U[:, 0, :] ** 2 * mnu, axis=1))
    obs = np.column_stack([su, sd, se, c12, c23, c13, cdl, p12 ** 2, p13 ** 2, p23 ** 2, dm21, dm3l])
    ext = dict(mnu=mnu, mbb=mbb, dpmns=pdl, takagi_res=tres, U=U, Vck=Vck)
    return obs, ext


def target_value(name, ext, RK):
    """Profile quantities at low energy: delta_PMNS in degrees, log10 m_lightest and log10 m_bb in eV."""
    if name == 'delta':
        return np.degrees(ext['dpmns'])
    if name == 'logml':
        return np.log10(np.maximum(np.min(ext['mnu'], axis=1) / RK * 1e9, 1e-300))
    if name == 'logmbb':
        return np.log10(np.maximum(ext['mbb'] / RK * 1e9, 1e-300))
    raise ValueError(name)


PEN_SCALE = 1000.0         # feasibility penalty: residual 1000 x the window violation (sec. 1.3)
VIOL_MAX = 0.01            # admissible: violation <= 1 % ...
TAKAGI_MAX = 1e-8          # ... and a Takagi residual below 1e-8 (numerical guard, sec. 3.1)
FAIL_RES = 1e3             # residual given to a row whose linear algebra fails


def residuals_batch(model, X, data, target=None):
    """Residual matrix (B, 18 + 1 [+ 1]): data pulls, feasibility penalty, optional profile target
    (name, value, scale). A row whose linear algebra fails gets residuals FAIL_RES."""
    X = np.atleast_2d(X)
    try:
        return _residuals_batch(model, X, data, target)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError):
        rows = []
        for x in X:
            try:
                rows.append(_residuals_batch(model, x[None, :], data, target)[0])
            except (np.linalg.LinAlgError, ValueError, FloatingPointError):
                rows.append(np.full(NOBS + 1 + (1 if target is not None else 0), FAIL_RES))
        return np.vstack(rows)


def _residuals_batch(model, X, data, target):
    with np.errstate(all='ignore'):
        obs, ext = model.observables(X, data['ordering'])
    with np.errstate(all='ignore'):
        R = (obs - data['vals'][None, :]) / data['sig'][None, :]
        dd = np.mod(obs[:, K_CKM_DELTA] - data['vals'][K_CKM_DELTA] + math.pi, 2 * math.pi) - math.pi
        R[:, K_CKM_DELTA] = dd / data['sig'][K_CKM_DELTA]
        cols = [R, (PEN_SCALE * ext['viol'])[:, None]]
        if target is not None:
            name, val, scale = target
            tv = target_value(name, ext, data['run']['R_kappa'])
            dv = (np.mod(tv - val + 180.0, 360.0) - 180.0) if name == 'delta' else (tv - val)
            cols.append((dv / scale)[:, None])
        out = np.hstack(cols)
    bad = ~np.all(np.isfinite(out), axis=1)
    if np.any(bad):
        out[bad] = FAIL_RES
    return out


def _wrap_cols(model, data, target):
    """Columns holding wrapped angles, with their wrap period in residual units."""
    cols = [(K_CKM_DELTA, 2 * math.pi / data['sig'][K_CKM_DELTA])]
    if target is not None and target[0] == 'delta':
        cols.append((NOBS + 1, 360.0 / target[2]))
    return cols


def jacobian(model, x, data, target=None, rel=1e-6):
    """Central-difference Jacobian of the residuals at x, evaluated as one batch of 2n points. A column whose
    difference involves a failed row (residuals FAIL_RES) is set to zero."""
    n = len(x)
    h = rel * np.maximum(1.0, np.abs(x))
    X = np.repeat(x[None, :], 2 * n, axis=0)
    X[np.arange(n), np.arange(n)] += h
    X[n + np.arange(n), np.arange(n)] -= h
    R = residuals_batch(model, X, data, target)
    failed = np.all(R == FAIL_RES, axis=1)
    dR = R[:n] - R[n:]
    for c, per in _wrap_cols(model, data, target):
        dR[:, c] = np.mod(dR[:, c] + 0.5 * per, per) - 0.5 * per
    dR[failed[:n] | failed[n:]] = 0.0
    J = (dR / (2 * h)[:, None]).T
    J[~np.isfinite(J)] = 0.0
    return J


def admissible(rec):
    return rec['viol'] <= VIOL_MAX and rec.get('takagi_res', 0.0) < TAKAGI_MAX


def fit_one(model, data, x0, target=None, max_nfev=600, tol=1e-10):
    """One bounded trust-region least-squares fit from x0. Returns a compact record (with the Takagi residual, and the
    achieved profile value when a target is set)."""
    x0 = model.clip(np.asarray(x0, float))

    def fun(x):
        return residuals_batch(model, x[None, :], data, target)[0]

    def jac(x):
        return jacobian(model, x, data, target)
    err = None
    try:
        sol = least_squares(fun, x0, jac=jac, bounds=(model.lb, model.ub), method='trf', x_scale='jac',
                            max_nfev=max_nfev, ftol=tol, xtol=tol, gtol=tol)
        x, nfev, status = sol.x, int(sol.nfev), int(sol.status)
    except Exception as exc:                                    # recorded in the fit record, never silent
        x, nfev, status, err = x0, 0, -99, repr(exc)[:200]
    r = residuals_batch(model, x[None, :], data, target)[0]
    chi2 = float(np.sum(r[:NOBS] ** 2))
    rec = dict(x=x, chi2=chi2, total=float(np.sum(r ** 2)), viol=float(r[NOBS] / PEN_SCALE), nfev=nfev,
               status=status, max_pull=float(np.max(np.abs(r[:NOBS]))), error=err, takagi_res=1.0,
               achieved=float('nan'))
    with np.errstate(all='ignore'):
        try:
            obs, ext = model.observables(x[None, :], data['ordering'])
            rec['takagi_res'] = float(ext['takagi_res'][0]) if np.isfinite(ext['takagi_res'][0]) else 1.0
            if target is not None:
                rec['achieved'] = float(target_value(target[0], ext, data['run']['R_kappa'])[0])
        except (np.linalg.LinAlgError, ValueError):
            pass
    return rec

# ------------------------------------------------------------------------------------------------ starts


def start_random(model, rng):
    """Log-uniform magnitudes and uniform phases over wide ranges (sec. 3.2)."""
    x = np.zeros(model.n)
    x[0:3] = rng.uniform(math.log(1e-6), math.log(3.0), 3)
    mag = np.exp(rng.uniform(math.log(1e-6), math.log(3.0), 12))
    x[3:15] = np.arcsinh(mag * rng.choice([-1.0, 1.0], 12) / F0)
    x[15] = rng.uniform(math.log(1.0), math.log(1e3))
    x[16] = rng.uniform(-math.pi, math.pi)
    smag = math.exp(rng.uniform(math.log(1e-2), math.log(1e2)))
    sph = rng.uniform(-math.pi, math.pi)
    x[17], x[18] = np.arcsinh(smag * math.cos(sph) / S0), np.arcsinh(smag * math.sin(sph) / S0)
    x[19:21] = rng.normal(0.0, 2.0, 2)
    if model.form == 'V2':
        gm = np.exp(rng.uniform(math.log(1e-6), math.log(1.0), 6))
        x[21:27] = np.arcsinh(gm * rng.choice([-1.0, 1.0], 6) / F0)
        for k in range(3):
            tm = math.exp(rng.uniform(math.log(1e-2), math.log(1e2)))
            tp = rng.uniform(-math.pi, math.pi)
            x[27 + 2 * k], x[28 + 2 * k] = np.arcsinh(tm * math.cos(tp) / S0), np.arcsinh(tm * math.sin(tp) / S0)
    return model.clip(x)


def start_informed(model, data, rng):
    """M_d and M_e with the data's masses at mu and random unitaries W_d, W_e = W_d Q (Q near one with a log-uniform
    angle scale, or Haar); H and F solved from M_d = H + F, M_e = H - 3F; |r| from m_t (sec. 3.2)."""
    m = data['run']['masses']
    Dd = np.array([m['d'], m['s'], m['b']])
    De = np.array([m['e'], m['mu'], m['tau']])
    Wd = haar_unitary(rng)
    Q = haar_unitary(rng) if rng.uniform() < 0.25 else unitary_near_one(rng, 10 ** rng.uniform(-2.5, 0.3))
    We = Wd @ Q
    Md = np.conj(Wd) @ np.diag(Dd) @ Wd.conj().T
    Me = np.conj(We) @ np.diag(De) @ We.conj().T
    H0 = 0.25 * (3 * Md + Me)
    F0m = 0.25 * (Md - Me)
    h, U, _ = takagi(H0[None])
    h, U = h[0], U[0]
    F = U.T @ F0m @ U
    x = np.zeros(model.n)
    x[0:3] = np.log(np.maximum(h, 1e-10))
    for k, (i, j) in enumerate(IDX_SYM):
        x[3 + 2 * k], x[4 + 2 * k] = np.arcsinh(F[i, j].real / F0), np.arcsinh(F[i, j].imag / F0)
    smag = math.exp(rng.uniform(math.log(1e-2), math.log(1e2)))
    sph = rng.uniform(-math.pi, math.pi)
    s = smag * complex(math.cos(sph), math.sin(sph))
    x[17], x[18] = np.arcsinh(s.real / S0), np.arcsinh(s.imag / S0)
    G = np.zeros((3, 3), complex)
    tu = 0.0
    if model.form == 'V2':
        gm = np.exp(rng.uniform(math.log(1e-6), math.log(0.1), 6)) * rng.choice([-1.0, 1.0], 6)
        for k, (i, j) in enumerate(IDX_ASY):
            G[i, j] = gm[2 * k] + 1j * gm[2 * k + 1]
            G[j, i] = -G[i, j]
            x[21 + 2 * k], x[22 + 2 * k] = np.arcsinh(gm[2 * k] / F0), np.arcsinh(gm[2 * k + 1] / F0)
        tt = []
        for k in range(3):
            tm = math.exp(rng.uniform(math.log(1e-2), math.log(1e2)))
            tp = rng.uniform(-math.pi, math.pi)
            tt.append(tm * complex(math.cos(tp), math.sin(tp)))
            x[27 + 2 * k], x[28 + 2 * k] = np.arcsinh(tt[-1].real / S0), np.arcsinh(tt[-1].imag / S0)
        tu = tt[0]
    smax = float(np.linalg.svd(np.diag(h) + s * F + tu * G, compute_uv=False)[0])
    x[15] = math.log(max(m['t'] / max(smax, 1e-300), 1e-3))
    x[16] = rng.uniform(-math.pi, math.pi)
    x[19:21] = rng.normal(0.0, 2.0, 2)
    return model.clip(x)


def make_starts(model, data, n, seed, frac_informed=0.5):
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        if rng.uniform() < frac_informed:
            out.append(start_informed(model, data, rng))
        else:
            out.append(start_random(model, rng))
    return out


def perturb(model, x, rng, scale):
    """Basin-hopping move (sec. 3.2): Gaussian steps of size 'scale' in u-space (log H, asinh-mapped entries, ln|r|,
    z) and 'scale' x pi in arg r."""
    y = x + scale * rng.normal(size=len(x))
    y[16] = x[16] + scale * math.pi * rng.normal()
    return model.clip(y)

# ------------------------------------------------------------------------------------------------ parallel fitting


def _worker_init():
    import faulthandler
    faulthandler.enable()


def _fit_task(args):
    cfg, data, x0s, target, max_nfev = args
    model = Model(**cfg)
    out = []
    for x0 in x0s:
        rec = fit_one(model, data, x0, target, max_nfev)
        rec['x'] = rec['x'].tolist()
        out.append(rec)
    return out


def _failed_task(args):
    """The records of a task whose worker died (status -98; never admissible)."""
    cfg, data, x0s, target, max_nfev = args
    return [dict(x=np.asarray(x0, float).tolist(), chi2=math.inf, total=math.inf, viol=math.inf, nfev=0, status=-98,
                 max_pull=math.inf, error='worker died', takagi_res=1.0, achieved=float('nan')) for x0 in x0s]


def fit_many(pool, model, data, x0s, target=None, max_nfev=600, chunk=4):
    """Fits from every start in x0s (order preserved; results do not depend on the pool size)."""
    tasks = [(model.cfg, data, [np.asarray(x) for x in x0s[i:i + chunk]], target, max_nfev)
             for i in range(0, len(x0s), chunk)]
    res = pool.map(_fit_task, tasks, _failed_task) if pool is not None else [_fit_task(t) for t in tasks]
    out = [r for part in res for r in part]
    for r in out:
        r['x'] = np.array(r['x'])
    return out


class Pool:
    """A process pool that survives worker deaths (protocol sec. 3.2). A broken pool is restarted and its batch
    repeated once; if it breaks again, the batch is run task by task and a task that kills its worker is recorded as
    failed fits (status -98). Every event is logged; the fits are deterministic per start. Workers enable
    faulthandler, so a fatal error prints its traceback to stderr."""

    def __init__(self, workers):
        self.workers = workers
        self.restarts = 0
        self.failed_tasks = 0
        self.ex = self._new() if workers > 1 else None

    def _new(self):
        return ProcessPoolExecutor(max_workers=self.workers, initializer=_worker_init)

    def _restart(self):
        self.restarts += 1
        try:
            self.ex.shutdown(wait=False, cancel_futures=True)
        except Exception:
            pass
        self.ex = self._new()

    def map(self, fn, tasks, on_fail=None):
        if self.ex is None:
            return [fn(t) for t in tasks]
        for attempt in range(2):
            try:
                return list(self.ex.map(fn, tasks))
            except BrokenProcessPool as exc:
                say('  WARNING: the worker pool broke (%s); restarting it (attempt %d)' % (exc, attempt + 1))
                self._restart()
        say('  WARNING: running the batch of %d tasks one by one' % len(tasks))
        out = []
        for t in tasks:
            try:
                out.append(self.ex.submit(fn, t).result())
            except BrokenProcessPool:
                self.failed_tasks += 1
                say('  WARNING: a task killed its worker; its fits are recorded as failed (status -98)')
                self._restart()
                if on_fail is None:
                    raise
                out.append(on_fail(t))
        return out

    def shutdown(self):
        if self.ex is not None:
            self.ex.shutdown()


def make_pool(workers):
    return Pool(workers)


def distinct_best(recs, k, key='total', tol=1e-6):
    """The k best records by key, skipping near-duplicates (same key value within tol, relative)."""
    srt = sorted([r for r in recs if math.isfinite(r[key])], key=lambda r: r[key])
    out = []
    for r in srt:
        if any(abs(r[key] - q[key]) <= tol * max(1.0, abs(q[key])) and np.allclose(r['x'], q['x'], atol=1e-3)
               for q in out):
            continue
        out.append(r)
        if len(out) >= k:
            break
    return out


def global_search(pool, model, data, budget, seed, log=True):
    """Stages S1 (multistart), S2 (basin hopping around the best), S3 (polish) of protocol sec. 3.2."""
    t0 = time.time()
    starts = make_starts(model, data, budget['n_starts'], seed, budget.get('frac_informed', 0.5))
    s1 = fit_many(pool, model, data, starts, None, budget['nfev1'])
    allrecs = list(s1)
    best1 = distinct_best(s1, budget['k2'])
    if log:
        say('    S1: %d starts, best total %.6g (data %.6g), %.0f s'
            % (len(s1), best1[0]['total'], best1[0]['chi2'], time.time() - t0))
    rng = np.random.default_rng(seed + 7919)
    pool2 = list(best1)
    hist = [best1[0]['total']]
    for rnd in range(budget.get('rounds2_max', budget['rounds2'])):
        if rnd >= budget['rounds2'] and len(hist) >= 3:
            gain = hist[-3] - hist[-1]
            if gain < max(budget.get('conv2_abs', 0.0), budget.get('conv2_rel', 0.0) * hist[-1]):
                break
        x0s = []
        for r in pool2[:budget['k2']]:
            for j in range(budget['p2']):
                sc = budget['scales2'][j % len(budget['scales2'])]
                x0s.append(perturb(model, r['x'], rng, sc))
        s2 = fit_many(pool, model, data, x0s, None, budget['nfev2'])
        pool2 = distinct_best(pool2 + s2, budget['k2'])
        hist.append(pool2[0]['total'])
        if log:
            say('    S2 round %d: %d moves, best total %.6g (data %.6g), %.0f s'
                % (rnd + 1, len(s2), pool2[0]['total'], pool2[0]['chi2'], time.time() - t0))
        allrecs.extend(s2)
    s3 = fit_many(pool, model, data, [r['x'] for r in pool2[:budget['k3']]], None, budget['nfev3'])
    allrecs.extend(s3)
    final = distinct_best(pool2 + s3, budget['k2'])
    # the job result: the lowest-chi2 admissible fit over all stages (sec. 3.2); the admissible top list seeds the
    # profiles
    top_adm = distinct_best([r for r in allrecs if admissible(r)], budget['k2'], key='chi2')
    if log:
        say('    S3: best total %.6g (data %.6g, max pull %.3f, viol %.2e), %.0f s'
            % (final[0]['total'], final[0]['chi2'], final[0]['max_pull'], final[0]['viol'], time.time() - t0))
        if top_adm:
            say('    best admissible over all stages: chi2 %.6g (max pull %.3f, viol %.2e, Takagi %.1e)'
                % (top_adm[0]['chi2'], top_adm[0]['max_pull'], top_adm[0]['viol'], top_adm[0]['takagi_res']))
        else:
            say('    no admissible fit in any stage')
    s1_sorted = sorted(r['total'] for r in s1)
    return dict(best=final[0], top=final, top_admissible=top_adm, best_admissible=(top_adm[0] if top_adm else None),
                n_failed=sum(1 for r in allrecs if r['status'] == -98), s2_history=hist,
                s2_capped=bool(len(hist) >= 3 and len(hist) - 1 >= budget.get('rounds2_max', budget['rounds2'])
                               and hist[-3] - hist[-1] >= max(budget.get('conv2_abs', 0.0),
                                                              budget.get('conv2_rel', 0.0) * hist[-1])),
                s1_quantiles=[s1_sorted[int(q * (len(s1_sorted) - 1))] for q in (0.0, 0.01, 0.1, 0.5)],
                elapsed_s=time.time() - t0)

# ------------------------------------------------------------------------------------------------ reporting


def summary(model, x, data):
    x = np.asarray(x, float)
    obs, ext = model.observables(x[None, :], data['ordering'])
    r = residuals_batch(model, x[None, :], data)[0]
    mm = ext['mm']
    RK = data['run']['R_kappa']
    mnu_low = ext['mnu'][0] / RK
    nL = float(np.linalg.norm(mm['mL'][0]))
    nI = float(np.linalg.norm(mm['mI'][0]))
    # heavy neutrinos (reported, referee N5): masses and the estimate sum_i (Y'^dag Y')_ii ln(mu/M_i)/16pi^2 of the
    # thresholds below the matching scale, Y' = M_D U_N / v in the heavy mass basis
    Mnuc = mm['F'][0] / max(float(mm['cI'][0]), 1e-300)
    Mh, UN, _ = takagi(Mnuc[None])
    Yp = mm['MD'][0] @ UN[0] / VH
    yy = np.real(np.sum(np.abs(Yp) ** 2, axis=0))
    thr = float(np.sum(yy * np.maximum(0.0, np.log(data['mu'] / np.maximum(Mh[0], 1e-300)))) / PI16)
    # basis-change stability (reported, referee N6)
    U3 = haar_unitary(np.random.default_rng(12345))
    rot = lambda M: (U3.T @ M[0] @ U3)[None]
    o2, e2 = observables_from(rot(mm['Mu']), rot(mm['Md']), rot(mm['Me']), rot(mm['mlight']), data['ordering'])
    dif = np.abs(o2[0] - obs[0]) / np.maximum(np.abs(obs[0]), 1e-300)
    dif[K_CKM_DELTA] = abs((o2[0, K_CKM_DELTA] - obs[0, K_CKM_DELTA] + math.pi) % (2 * math.pi) - math.pi)
    stab = float(np.max(dif))
    return dict(chi2=float(np.sum(r[:NOBS] ** 2)), viol=float(ext['viol'][0]),
                heavy_masses_GeV=Mh[0].tolist(), threshold_estimate=thr, basis_stability=stab,
                pulls={n: float(v) for n, v in zip(OBS_NAMES, r[:NOBS])},
                max_pull=float(np.max(np.abs(r[:NOBS]))), obs={n: float(v) for n, v in zip(OBS_NAMES, obs[0])},
                delta_pmns_deg=float(np.degrees(ext['dpmns'][0])), mnu_low_eV=(mnu_low * 1e9).tolist(),
                m_lightest_low_eV=float(np.min(mnu_low) * 1e9), sum_mnu_low_eV=float(np.sum(mnu_low) * 1e9),
                mbb_low_eV=float(ext['mbb'][0] / RK * 1e9), v126=float(mm['v126'][0]), vt=float(mm['vt'][0]),
                cI=float(mm['cI'][0]), cII=float(mm['cII'][0]), M3=float(mm['M3'][0]),
                vwindow=[float(mm['vmin'][0]), float(mm['vmax'][0])],
                typeII_share=float(nL / max(nL + nI, 1e-300)), takagi_res=float(ext['takagi_res'][0]),
                r=complex(mm['r'][0]), s=complex(mm['s'][0]), x=x.tolist())


def fit_label(c2, max_pull):
    """Fit quality (protocol sec. 4.1)."""
    if c2 <= 4.0 and max_pull < 2.0:
        return 'GOOD'
    if c2 <= 9.0 and max_pull < 3.0:
        return 'ACCEPTABLE'
    return 'POOR'


PROFILE_SPEC = dict(delta=dict(scale=0.5, tol=2.0, seed_offset=0),
                    logml=dict(scale=0.005, tol=0.02, seed_offset=100000),
                    logmbb=dict(scale=0.005, tol=0.02, seed_offset=200000))


def _on_target(name, r, q):
    return math.isfinite(r['achieved']) and abs(_tdiff(name, r['achieved'], q)) <= PROFILE_SPEC[name]['tol']


def profile(pool, model, data, name, grid, seeds, n_fresh, seed, max_nfev):
    """Profile chi2 (data part) along a target, in two sweeps (up, then down; sec. 3.3). Two records are kept per grid
    value: 'adm', the admissible on-target fit with the lowest data chi2 (what the allowed sets read), and 'cont', the
    fit with the lowest objective (the continuation point when no admissible on-target fit exists). Starts at each
    value: the seeds, the neighbour's point, the value's own records, and n_fresh new starts with seeds
    seed + offset(name) + a running counter."""
    spec = PROFILE_SPEC[name]
    rng_seed = seed + spec['seed_offset']
    adm, cont = {}, {}
    for order in (list(range(len(grid))), list(range(len(grid)))[::-1]):
        prev = None
        for gi in order:
            q = float(grid[gi])
            x0s = [np.asarray(s_) for s_ in seeds]
            if prev is not None:
                x0s.append(prev)
            for book in (adm, cont):
                if gi in book:
                    x0s.append(book[gi]['x'])
            x0s += make_starts(model, data, n_fresh, rng_seed)
            rng_seed += 1
            recs = fit_many(pool, model, data, x0s, (name, q, spec['scale']), max_nfev)
            ok = [r for r in recs if _on_target(name, r, q) and admissible(r)]
            if ok:
                b = min(ok, key=lambda r: r['chi2'])
                if gi not in adm or b['chi2'] < adm[gi]['chi2']:
                    adm[gi] = b
            c = min(recs, key=lambda r: r['total'])
            if gi not in cont or c['total'] < cont[gi]['total']:
                cont[gi] = c
            prev = adm[gi]['x'] if gi in adm else cont[gi]['x']
    out = []
    for gi in range(len(grid)):
        a = adm.get(gi)
        c = cont[gi]
        out.append(dict(q=float(grid[gi]), has_adm=a is not None, chi2=(a['chi2'] if a else math.inf),
                        achieved=(a or c)['achieved'], viol=(a or c)['viol'], takagi_res=(a or c)['takagi_res'],
                        max_pull=(a or c)['max_pull'], x=np.asarray((a or c)['x']).tolist(),
                        cont_total=c['total'], cont_chi2=c['chi2']))
    return out


def _tdiff(name, a, b):
    return ((a - b + 180.0) % 360.0 - 180.0) if name == 'delta' else (a - b)


def allowed_set(prof, chi2_cut):
    """Grid values with an admissible on-target fit whose data chi2 is <= chi2_cut (sec. 3.3)."""
    return [p['q'] for p in prof if p['has_adm'] and p['chi2'] <= chi2_cut]


def verify_set(pool, model, data, name, grid, prof, chi2_cut, base_seeds, seed, max_nfev=1500, log=True):
    """Widening pass for a candidate SHARP set (sec. 3.3, referee M4). Every grid value adjacent to the allowed set
    (circularly for delta; gaps included) is re-fitted from the base seeds, the solutions at all allowed values and two
    perturbations of each (scales 0.05 and 0.3), at max_nfev 1500. Values that become allowed are added and the pass
    repeats until it adds nothing. Returns (the final allowed values, a record of the passes)."""
    spec = PROFILE_SPEC[name]
    circ = name == 'delta'
    n = len(grid)
    allowed = {i for i, p in enumerate(prof) if p['has_adm'] and p['chi2'] <= chi2_cut}
    sols = {i: np.asarray(prof[i]['x']) for i in allowed}
    rng = np.random.default_rng(seed + spec['seed_offset'] + 50000)
    passes = []
    while allowed:
        nb = set()
        for i in allowed:
            for j in (i - 1, i + 1):
                if circ:
                    j %= n
                if 0 <= j < n and j not in allowed:
                    nb.add(j)
        if not nb:
            break
        starts = [np.asarray(b_) for b_ in base_seeds] + list(sols.values())
        starts += [perturb(model, x, rng, sc) for x in list(sols.values()) for sc in (0.05, 0.3)]
        new = {}
        for j in sorted(nb):
            q = float(grid[j])
            recs = fit_many(pool, model, data, starts, (name, q, spec['scale']), max_nfev)
            ok = [r for r in recs if _on_target(name, r, q) and admissible(r)]
            if ok:
                b = min(ok, key=lambda r: r['chi2'])
                if b['chi2'] <= chi2_cut:
                    new[j] = b
        passes.append(dict(tried=[float(grid[j]) for j in sorted(nb)], added=[float(grid[j]) for j in sorted(new)],
                           n_starts=len(starts)))
        if log:
            say('    verify %s: tried %s, added %s (%d starts each)'
                % (name, passes[-1]['tried'], passes[-1]['added'], len(starts)))
        if not new:
            break
        for j, b in new.items():
            allowed.add(j)
            sols[j] = b['x']
    return sorted(float(grid[i]) for i in allowed), passes


def mbb_osc_range(ordering, nufit, ml_lo, ml_hi, npts=2001):
    """[inf, sup] of m_bb (eV) over m_lightest in [ml_lo, ml_hi] (eV) and free Majorana phases, with NuFIT 6.0
    central angles and splittings (oscillation data alone; referee M2)."""
    nf = NUFIT[(ordering, nufit)]
    s12, s13 = nf['s12sq'][0], nf['s13sq'][0]
    w = np.array([(1 - s12) * (1 - s13), s12 * (1 - s13), s13])
    ml = np.exp(np.linspace(math.log(ml_lo), math.log(ml_hi), npts))
    if ordering == 'NO':
        m = np.stack([ml, np.sqrt(ml ** 2 + nf['dm21'][0]), np.sqrt(ml ** 2 + nf['dm3l'][0])], axis=1)
    else:
        m2 = np.sqrt(ml ** 2 - nf['dm3l'][0])
        m = np.stack([np.sqrt(m2 ** 2 - nf['dm21'][0]), m2, ml], axis=1)
    a = w[None, :] * m
    hi = np.sum(a, axis=1)
    lo = np.maximum(0.0, 2 * np.max(a, axis=1) - hi)
    return float(np.min(lo)), float(np.max(hi))


def mbb_osc_set(ordering, nufit, logml_values, grid, tol=0.02, half_step=0.125):
    """Grid values of log10 m_bb reachable by oscillation data alone over the model's m_lightest set, widened by half a
    grid step on each side (sec. 4.2 (c))."""
    if not logml_values:
        return []
    lo, hi = mbb_osc_range(ordering, nufit, 10 ** (min(logml_values) - half_step),
                           10 ** (max(logml_values) + half_step))
    return [float(q) for q in grid if 10 ** (q + tol) >= lo and 10 ** (q - tol) <= hi]
