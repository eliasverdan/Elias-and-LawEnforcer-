"""dip_common.py -- shared module of Test DIP (sec. 12 "dip_common.py" of the frozen protocol
SR/RESULTS_2026-09-28_declared_input_predictions.md, frozen prefix sha256 2ac9f5c7...0690).

Written 28 Sep 2026 after the freeze and before any run.  Nothing here runs at import time except the sys.path set-up
and the import of pt_engine, which must precede numpy (rule 3).  dip_controls.py, dip_structure.py and dip_run.py
call startup() first.  Every function returns plain dicts / arrays; the calling scripts print the labels.

Sections (protocol references in brackets)
  0  paths, frozen hashes, runtime versions                                          [rules 1, 3-5; K0]
  1  run context: tee logger, seeds, JSON writer, control gate                        [rules 2, 5, 10, 12 order]
  2  frozen inputs                                                                    [sec. 0.4, 0.5]
  3  engine wrappers: SM trajectory, parity root (tree / V7), eta, s, U set, PS contents, PS running, Lambda, f_max
                                                                                      [1.3, 1.6, B1-B3, 5.1; K1, K7]
  4  neutrino core: PMNS / CKM, spectra, m_bb, Casas-Ibarra, seesaw arithmetic, T0, T2, K6
                                                                                      [B6, 5.1, 5.2; K2, K5, K6, K8]
  5  heavy vectors on the M2 and M3 carriers                                          [S4, K3]
  6  B4 counterfactual rate formulas                                                  [sec. 2 D2]
  7  scalar-sector helpers re-implemented from NOTES/theory_gauge.py, theory_scalars.py (su(n) generators,
     (10,3) and (6,1) bases, I_MM)                                                    [K11(b), S2, S5]
  8  finite geometry: fst_check2 import, abstract CC basis (NOTES/theory_symmetry.py), FiniteGeometry (J_+, J_-,
     gamma_F, chi_+-, pi(A_F), U_F, U_PQ, U(aL,aR), U_fam, u_F, P, charges, PS generators), menu projector Pi and
     orthonormal menu bases, Lorentzian menu, CC-ansatz D_F, S1(i) spans              [S1, S3(a), S6, S9; K4, K9, K13]
  9  commutant_dim (restatement_checks3.py l.13-55, nf parameterised)                 [S7]
 10  S3(d) light-doublet routine and its parametrisations                            [S3(d), K11]

Re-implemented code (rule 3; full sha256 of each source checked by K0): theory_symmetry.py (abstract basis, U(aL,aR),
parity, pi_rep), theory_gauge.py (su_n_gens, gens_on_C8, sym_basis_103, sym_basis_61, vec_mass_matrix),
theory_scalars.py (I_MM and its multilinear vertex coefficient), inv_family_menu_check.py (menu with families, J = J_S
(x) conj, family index s*nf + f), theory_seesaw.py (pmns, ckm conventions), restatement_checks3.py l.13-55
(commutant_dim).  Every "IMPLEMENTATION CHOICE" (where the protocol is silent) is marked in a comment.
"""
import sys
import os
import pathlib

# ------------------------------------------------------------------------------------------------------------------
# pt_engine FIRST (rule 3): it inserts SR/scripts/_deps at sys.path[0]; a numpy imported earlier would be the stray
# global numpy 2.3.5 of the runtime.
# ------------------------------------------------------------------------------------------------------------------
_SCRIPTS = pathlib.Path(__file__).resolve().parent
_DEPS = _SCRIPTS / '_deps'
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))
if 'numpy' in sys.modules:
    _npf = os.path.normcase(os.path.abspath(str(getattr(sys.modules['numpy'], '__file__', ''))))
    if not _npf.startswith(os.path.normcase(str(_DEPS))):
        raise ImportError('dip_common: numpy was imported before pt_engine (from %s); rule 3 requires pt_engine to be '
                          'the first import' % _npf)
import pt_engine as E  # noqa: E402

import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import argparse  # noqa: E402
import itertools  # noqa: E402
import platform  # noqa: E402
import collections  # noqa: E402
import numpy as np  # noqa: E402
import scipy  # noqa: E402
import scipy.linalg  # noqa: E402
import scipy.sparse  # noqa: E402
import scipy.sparse.csgraph  # noqa: E402
from scipy.integrate import solve_ivp, quad  # noqa: E402
from scipy.optimize import brentq, minimize  # noqa: E402
import sympy  # noqa: E402
import mpmath  # noqa: E402

PI = math.pi
SQ2 = math.sqrt(2.0)
K1 = 1.0 / (16.0 * PI * PI)

# ==================================================================================================================
# 0. paths, frozen hashes, runtime versions (rules 1, 3-5; control K0)
# ==================================================================================================================
SCRIPTS = _SCRIPTS
SR = SCRIPTS.parent
REPO = SR.parent
RESULTS = SR / 'results'
SCRATCH = RESULTS / 'dip_scratch'
NOTES = SR / "studies/declared_predictions_2026-09-28"
PROTO = SR / 'RESULTS_2026-09-28_declared_input_predictions.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_PREFIX_SHA = '0dcfbbcf9d1f52ce94903341338ac9c3414f5bcfddb13b24fd2ea6fff7741c72'
EXPECTED_EXE = __import__("sys").executable
EXPECTED_VERSIONS = dict(python='3.12.14', numpy='2.5.3', scipy='1.18.1', sympy='1.14.0', mpmath='1.3.0')

# rules 3-4: (role, path as stated in the protocol, full sha256).  K0 checks every one of these.
FROZEN_FILES = (
    ('imported', 'SR/scripts/pt_engine.py', '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777'),
    ('imported', 'SR/scripts/fst_check2.py', '6b63e0f92261a907f84b442d0d062028f9f623367e32e046a0488c6008c6bddc'),
    ('imported (by fst_check2)', 'SR/scripts/fst_check.py',
     'ed164ab5fdcd610b23febf44d19cf9e69fbb7aab91ed7cb5832e3e48e9feb81f'),
    ('re-implemented', 'archive/papers/restatement_paper/checks/restatement_checks3.py',
     'fcd79d662a545889679f8596ccecbb265fe5b90ec5f00e81417b03625f7aeea4'),
    ('re-implemented', 'NOTES/theory_scalars.py', '5725f7702bf6afd1dc2852471d97bf0f3175a1ba44bbc8fbe05f02eb06e60424'),
    ('re-implemented', 'NOTES/theory_symmetry.py', '87d7ad0ee75e09b39d50a00c1f3403373b053d9d2a66c286898102f02130dce0'),
    ('re-implemented', 'NOTES/theory_gauge.py', '8271c924a76d5caeff7d1b3ce3b1319d62f427d53074fcd4cfa46ebe8ba0757e'),
    ('re-implemented', 'NOTES/inv_family_menu_check.py',
     '3eed55305c84711ac93bec571446a725bf0ed5eab14bd2e625478bf04f2ee8dc'),
    ('re-implemented (T0 conventions)', 'NOTES/theory_seesaw.py',
     '4e33263b2713044a6a03e47783cbd9bc81b134a1b79e929ba01cbb6f44045c3a'),
    ('read', 'SR/results/jl_fits.json', '7f3330b36d86ccd3fed741a2ea7f4f421f5d38d7e8db8e881b00312377ca3798'),
    ('read', 'SR/results/pt_A_run.json', 'bc260edda2fb0d765e5009d6b4ba663ff035c85d5705657dc422a75531ffc44d'),
    ('read', 'NOTES/data_sheet_orchestrator.txt', '06d1e74fb5a219fe37e16166b67d7581216f67e70d07521bf952b32e2c40b497'),
)
# K0: "the two 'not imported' files and the cited K8 reference are recorded, not checked"
RECORDED_FILES = (
    ('not imported (recorded)', 'SR/scripts/fst_check3.py',
     '23f862de01e78e3a6a20e05c05831880d1c879cbf3fb3b9ebc37306cb47530c3'),
    ('not imported (recorded)', 'SR/scripts/jl_common.py',
     '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69'),
    ('cited K8 reference (recorded)', 'NOTES/referee_k8_grid_check_run1_output.txt',
     '637cfc004404da0ed1dbc5b7399406be9749cab7df0f7f0580e2496368d4b95c'),
)


def resolve(rel):
    """Path as stated in the protocol (SR/..., NOTES/..., or repository-relative) -> absolute path."""
    if rel.startswith('SR/'):
        return SR / rel[3:]
    if rel.startswith('NOTES/'):
        return NOTES / rel[6:]
    return REPO / rel


def sha256_file(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def protocol_prefix_hash(path=PROTO):
    """Rule 1 (the pt_engine.protocol_hash rule): sha256 of data[:index(MARKER) + len(MARKER)].
    Returns (hexdigest or None, number of marker occurrences)."""
    data = pathlib.Path(path).read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest(), n


def _under_deps(modfile):
    f = os.path.normcase(os.path.abspath(str(modfile)))
    return f.startswith(os.path.normcase(str(_DEPS)) + os.sep)


def runtime_versions():
    """Rule 5 / K0: versions and load locations.  IMPLEMENTATION CHOICE: the pass criterion is the Python version and
    the four package versions loaded from SR/scripts/_deps; the interpreter path is recorded (match printed) but does
    not enter the pass flag."""
    out = {}
    py = platform.python_version()
    exe = os.path.normcase(os.path.normpath(sys.executable))
    out['python'] = dict(version=py, expected=EXPECTED_VERSIONS['python'], ok=(py == EXPECTED_VERSIONS['python']),
                         executable=sys.executable,
                         executable_matches_rule5=(exe == os.path.normcase(os.path.normpath(EXPECTED_EXE))))
    for name in ('numpy', 'scipy', 'sympy', 'mpmath'):
        m = sys.modules[name]
        ok = (m.__version__ == EXPECTED_VERSIONS[name]) and _under_deps(m.__file__)
        out[name] = dict(version=m.__version__, expected=EXPECTED_VERSIONS[name], file=m.__file__,
                         from_deps=_under_deps(m.__file__), ok=ok)
    out['pass'] = all(v['ok'] for k, v in out.items() if isinstance(v, dict))
    return out


def k0_check(log=print):
    """Control K0: prefix hash (rule 1, marker unique), full sha256 of every file of rules 3-4 (imported,
    re-implemented, read), recorded-only files, runtime versions (rule 5).  Returns a dict with key 'pass'."""
    h, n = protocol_prefix_hash()
    pref_ok = (n == 1 and h == EXPECTED_PREFIX_SHA)
    log('K0 prefix: marker occurrences = %d ; sha256 = %s ; expected %s -> %s'
        % (n, h, EXPECTED_PREFIX_SHA, 'MATCH' if pref_ok else 'MISMATCH'))
    rows, ok = [], pref_ok
    for role, rel, want in FROZEN_FILES:
        p = resolve(rel)
        got = sha256_file(p) if p.exists() else None
        st = 'MISSING' if got is None else ('MATCH' if got == want else 'MISMATCH')
        ok &= (st == 'MATCH')
        rows.append(dict(role=role, path=rel, expected=want, sha256=got, status=st))
        log('K0 %-32s %-60s %s %s' % (role, rel, got, st))
    rec = []
    for role, rel, want in RECORDED_FILES:
        p = resolve(rel)
        got = sha256_file(p) if p.exists() else None
        rec.append(dict(role=role, path=rel, stated=want, sha256=got, matches_stated=(got == want)))
        log('K0 %-32s %-60s %s (recorded; matches stated value: %s)' % (role, rel, got, got == want))
    ver = runtime_versions()
    for k, v in ver.items():
        if isinstance(v, dict):
            log('K0 runtime %-7s %s (expected %s) %s ok=%s' % (k, v['version'], v['expected'],
                                                             v.get('file', v.get('executable')), v['ok']))
    log('K0 interpreter %s ; equals the rule-5 path: %s' % (ver['python']['executable'],
                                                          ver['python']['executable_matches_rule5']))
    ok &= ver['pass']
    log('K0: %s' % ('PASS' if ok else 'FAIL'))
    return dict(prefix=dict(sha256=h, markers=n, ok=pref_ok), files=rows, recorded=rec, versions=ver, **{'pass': ok})


# ==================================================================================================================
# 1. run context: tee logger, seeds, JSON writer, control gate
# ==================================================================================================================
SEED_BASE = 20260928
CHECK_ORDER = tuple(['K%d' % i for i in range(14)] + ['S%d' % i for i in range(1, 11)]
                    + ['B%d' % i for i in range(1, 11)])        # rule 5: K0 = 0, ..., K13 = 13, S1 = 14, ..., B10 = 33
CONTROL_NAMES = tuple('K%d' % i for i in range(14))
# seeds named explicitly in the protocol
SEED_S1I = 20260928              # S1(i) (and K13(a), which uses the S1(i) (P) datum)
SEED_S3D = 20260928 + 3          # S3(d)
SEED_S5 = 20260928 + 5           # S5(ii)
SEED_T0_HAAR = 20260928 + 7      # T0 Haar-random V_L draws


def default_seed(label):
    """Rule 5: a check that names no seed uses default_rng(20260928 + k), k its position in K0-K13, S1-S10, B1-B10."""
    return SEED_BASE + CHECK_ORDER.index(label)


def make_rng(label=None, seed=None, log=print):
    """default_rng with the rule-5 seed of `label` (or the explicitly named `seed`); the seed is always printed."""
    if seed is None:
        seed = default_seed(label)
    log('seed: default_rng(%d)%s' % (seed, '' if label is None else ' for %s' % label))
    return np.random.default_rng(seed)


class _Tee:
    """Writes to the console stream and to the run log (rule 2: SR/results/dip_<name>_runN_output.txt)."""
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


def say(*a):
    print(*a, flush=True)


def hdr(title):
    say('\n' + '=' * 118 + '\n' + title + '\n' + '=' * 118)


def abort(msg, code=2):
    say('ABORT: ' + msg)
    try:
        sys.stdout.flush()
    finally:
        sys.exit(code)


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        if np.iscomplexobj(o):
            return {'re': o.real.tolist(), 'im': o.imag.tolist()}
        return o.tolist()
    if isinstance(o, (complex, np.complexfloating)):
        return {'re': float(o.real), 'im': float(o.imag)}
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, (bool, int, float, str)) or o is None:
        return o
    if isinstance(o, pathlib.Path):
        return str(o)
    if scipy.sparse.issparse(o):
        return 'sparse matrix %s' % (o.shape,)
    return str(o)


def write_json(name, run, obj):
    """Rule 2: SR/results/dip_<name>.json plus the per-run copy dip_<name>_runN.json (identical content)."""
    rec = dict(obj)
    rec.setdefault('script', 'dip_%s.py' % name)
    rec['run'] = int(run)
    rec['frozen_prefix_sha256'] = EXPECTED_PREFIX_SHA
    rec['written'] = time.strftime('%Y-%m-%d %H:%M:%S')
    txt = json.dumps(_jsonable(rec), indent=1)
    paths = [RESULTS / ('dip_%s.json' % name), RESULTS / ('dip_%s_run%d.json' % (name, run))]
    for p in paths:
        p.write_text(txt, encoding='utf-8')
    say('JSON written: %s' % ', '.join(str(p.name) for p in paths))
    return paths


def require_controls(run, log=print):
    """Rule-12 order: dip_structure and dip_run abort if results/dip_controls.json of the same run series records a
    failed control.  Schema expected from dip_controls.py: {'run': N, 'all_pass': bool, 'controls': {'K0': {'pass':
    bool, ...}, ..., 'K13': {...}}}.  IMPLEMENTATION CHOICE: 'same run series' = the same --run N (dip_controls.json
    must carry run == N; the per-run copy dip_controls_runN.json, if present, must agree); a missing record, a missing
    control or a record of another run also aborts."""
    p = RESULTS / 'dip_controls.json'
    if not p.exists():
        abort('results/dip_controls.json not found: run dip_controls.py --run %d first' % run)
    rec = json.loads(p.read_text(encoding='utf-8'))
    if rec.get('run') != run:
        abort('results/dip_controls.json records run %s, not run %d' % (rec.get('run'), run))
    pr = RESULTS / ('dip_controls_run%d.json' % run)
    if pr.exists():
        rec2 = json.loads(pr.read_text(encoding='utf-8'))
        if rec2.get('controls') != rec.get('controls') or rec2.get('all_pass') != rec.get('all_pass'):
            abort('dip_controls.json and dip_controls_run%d.json disagree' % run)
    ctrl = rec.get('controls', {})
    missing = [k for k in CONTROL_NAMES if k not in ctrl]
    failed = [k for k in CONTROL_NAMES if k in ctrl and ctrl[k].get('pass') is not True]
    log('control gate (run %d): all_pass = %s ; missing = %s ; failed = %s' % (run, rec.get('all_pass'), missing, failed))
    if rec.get('all_pass') is not True or missing or failed:
        abort('dip_controls.json of run %d records a failed or missing control: the run series is BROKEN (rule 10)' % run)
    return rec


class RunContext:
    """Returned by startup(): name, run, log path, K0 record, a record dict filled by the script, save()."""
    def __init__(self, name, run, script_file, log_path, k0):
        self.name, self.run, self.script_file, self.log_path, self.k0 = name, run, script_file, log_path, k0
        self.t0 = time.time()
        self.record = dict(name=name, run=run, K0=k0)

    say = staticmethod(say)
    hdr = staticmethod(hdr)

    def rng(self, label=None, seed=None):
        return make_rng(label, seed, say)

    def elapsed(self):
        return time.time() - self.t0

    def save(self, extra=None):
        if extra:
            self.record.update(extra)
        self.record['elapsed_s'] = self.elapsed()
        return write_json(self.name, self.run, self.record)


def startup(name, script_file, argv=None, gate_controls=None):
    """Start-up of every DIP script (rules 1-5).
    - parses --run N (default 1);
    - creates SR/results/dip_scratch/ and opens the log SR/results/dip_<name>_runN_output.txt, teeing stdout and
      stderr into it.  IMPLEMENTATION CHOICE: an existing log of the same name and run is never overwritten (rule 2,
      'failed runs kept'): the script aborts and asks for a new N;
    - recomputes the frozen prefix hash (rule 1, marker exactly once) and aborts on mismatch;
    - runs K0 (hashes of rules 3-4, runtime versions of rule 5) and prints the source hashes of the script and of
      dip_common;
    - gate: for name != 'controls' (or gate_controls=True) the script aborts if dip_controls.json of this run
      records a failed control (rule-12 order).  IMPLEMENTATION CHOICE: a later script also aborts if its own K0
      fails (a frozen input changed after the controls ran); dip_controls records a K0 failure as a failed control
      instead of aborting."""
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:] if argv is None else argv)
    run = args.run
    RESULTS.mkdir(exist_ok=True)
    SCRATCH.mkdir(parents=True, exist_ok=True)
    log_path = RESULTS / ('dip_%s_run%d_output.txt' % (name, run))
    if log_path.exists():
        print('ABORT: %s exists; failed runs are kept (rule 2): rerun with a new --run N' % log_path, flush=True)
        sys.exit(3)
    fh = open(log_path, 'w', encoding='utf-8', newline='\n', buffering=1)
    sys.stdout = _Tee(sys.stdout, fh)
    sys.stderr = _Tee(sys.stderr, fh)
    hdr('Test DIP -- dip_%s.py -- run %d -- started %s' % (name, run, time.strftime('%Y-%m-%d %H:%M:%S')))
    say('log: %s' % log_path)
    say('python %s (%s)' % (platform.python_version(), sys.executable))
    h, n = protocol_prefix_hash()
    say('frozen_prefix_sha256 = %s (marker occurrences %d)' % (h, n))
    if n != 1 or h != EXPECTED_PREFIX_SHA:
        abort('frozen prefix hash mismatch or marker not unique (rule 1): expected %s' % EXPECTED_PREFIX_SHA)
    say('frozen_prefix_check = PASS')
    k0 = k0_check(say)
    for f in (script_file, __file__):
        p = pathlib.Path(f).resolve()
        say('source_sha256 %s = %s (recorded)' % (p.name, sha256_file(p)))
    ctx = RunContext(name, run, script_file, log_path, k0)
    if gate_controls is None:
        gate_controls = (name != 'controls')
    if gate_controls:
        if not k0['pass']:
            abort('K0 fails in dip_%s (frozen inputs or runtime differ from the controls run)' % name)
        ctx.record['control_gate'] = require_controls(run, say).get('all_pass')
    return ctx


# ==================================================================================================================
# 2. frozen inputs (sec. 0.4, 0.5)
# ==================================================================================================================
INPUTS = dict(E.INPUTS)            # M_t 172.57 +- 0.29, M_h 125.20 +- 0.11, alpha_s 0.1180 +- 0.0009, M_W, M_Z, v
V_EW = 246.22
MPL_RED = 2.435e18                 # Mbar_Pl
# Test LR central record (jl_fits.json, fits['LR|central']), as copied in sec. 0.4
LR_CENTRAL = dict(mR=4.51803e13, Lambda=1.34519e15, g=0.534471, yps_m=(0.568073, 0.540744, 0.540744))
# Test A central record (pt_A_run.json, central), used only by K2
A_CENTRAL = dict(y_nu_MN=0.689579, M_N=1.484469e14, eta_W=0.727671, m_nu3_min=0.070656)
# drafting values (NOTES/edit_numbers_run1_output.txt; expectations, not inputs)
DRAFTING = dict(mR=4.51799e13, g2=0.540761, g3=0.568100, yt=0.45848, lam=-0.00855, mR_V7=4.6182e13,
                eta_MZ=0.7674, eta_Mt=0.7821, w_M2=1.18156e14, Lambda_1loop=1.4352e15, g_1loop=0.57353,
                Lambda_2loop=1.3527e15, g_2loop=0.58081, fmax_cf85=1.5882, fmax_cf4=2.1275, fmax_sqrt2pi=1.4723,
                cap=1.8765e14, s=0.9045)
# quark and CKM inputs of card T0 (Xing-Zhang-Zhou 2008, from memory; used only as ratios)
QUARKS_T0 = dict(m_u=1.27e-3, m_c=0.619, m_t=171.7)
R_U = QUARKS_T0['m_u'] / QUARKS_T0['m_t']
R_C = QUARKS_T0['m_c'] / QUARKS_T0['m_t']
CKM_PARAMS = dict(s12=0.2250, s23=0.0418, s13=0.00369, delta=1.14)
# hadronic inputs of B4 (sec. 0.4)
HADRONIC = dict(W0=0.131, m_p=0.938272, m_pi0=0.134977, A_R=1.25, nnbar_ME=1e-4)
# IMPLEMENTATION CHOICE (the protocol names no unit constants): hbar and the year as in NOTES/orch_b4_direct.py
HBAR_GEV_S = 6.582119569e-25
YEAR_S = 3.15576e7

# D1 / D1' (NuFIT 6.0, IC24 with SK-atm): central values and 3-sigma ranges
OSC_NO = dict(s12=0.308, s13=0.02215, s23=0.470, delta_deg=212.0, dm21=7.49e-5, dm31=2.513e-3)
OSC_IO = dict(s12=0.308, s13=0.02231, s23=0.550, delta_deg=274.0, dm21=7.49e-5, dm32=-2.484e-3)
OSC_NO_3S = dict(s12=(0.275, 0.345), s13=(0.02030, 0.02388), s23=(0.435, 0.585), delta_deg=(124.0, 364.0),
                 dm21=(6.92e-5, 8.05e-5), dm31=(2.451e-3, 2.578e-3))
OSC_IO_3S = dict(dm32=(-2.547e-3, -2.421e-3), dm21=(6.92e-5, 8.05e-5))
# data rows used for scoring (sec. 0.5)
DATA = dict(
    D1=dict(central=OSC_NO, three_sigma=OSC_NO_3S, CL='1s/3s as published'),
    D1p=dict(central=OSC_IO, three_sigma=OSC_IO_3S, CL='as published'),
    D2p=dict(m_lightest_max=0.023, Sigma_NO=0.103, Sigma_IO=0.132, CL='95 %'),      # PRIMARY for 3-nu predictions
    D2=dict(Sigma_max=0.0642, CL='95 %'),                                             # REPORTED (prior mixing)
    D3=dict(Sigma_max=0.163, CL='95 %'),                                              # secondary
    D4=dict(Sigma_max=0.053, CL='95 %'),                                              # INADMISSIBLE (K12)
    D5=dict(Sigma_max=0.12, CL='95 %'),                                               # reported only
    D6=dict(T12_yr=3.8e26, mbb_min=0.028, mbb_max=0.122, CL='90 %'),
    D7=dict(tau_p_epi0_yr=2.4e34, CL='90 %'),
    D8=dict(tau_p_nuK_yr=5.9e33, CL='90 %'),
    D9=dict(tau_nnbar_s=4.7e8, ILL_s=0.86e8, CL='90 %'),
    D10=dict(dn_ecm=1.8e-26, thetabar=1e-10, CL='90 %'),
    D12=dict(M_WR_min=6e3, M_Zp_min=5e3, M_LQ_min=2e3, KL_coeff=1.28e6, CL='90 %'),  # M_X > g4(m_R) x 1.28e6 GeV
    D13=dict(Gmu_CMB=1.5e-7, Gmu_LVK_A=4e-15, Gmu_LVK_other=(1e-11, 1e-10), Gmu_NANOGrav=1e-10),
    D14=dict(M_N1_DI=(5e8, 2e9), M_N1_flag=1e9, eta_B=6.1e-10),
)
DISCRIM_FACTOR = 10.0             # sec. 1.4 (RV-100 is reported only)
FUTURE_REACH = dict(HyperK_epi0_yr=1e35, DUNE_nuK_yr=1e34, ESS_nnbar_s=(1e9, 1e10), n2EDM_ecm=1e-27,
                    mbb_next=(9e-3, 20e-3), sigma_Sigma_next=(0.015, 0.02))


def read_lr_record(key='LR|central'):
    """jl_fits.json fits[key] (full precision): mR, Lambda, g, yps_m[:3] = (g4, gL, gR) at m_R."""
    d = json.loads((RESULTS / 'jl_fits.json').read_text(encoding='utf-8'))
    f = d['fits'][key]
    ym = f['yps_m']
    return dict(mR=float(f['mR']), Lambda=float(f['Lambda']), g=float(f['g']), g4=float(ym[0]), gL=float(ym[1]),
                gR=float(ym[2]))


def read_pt_A_central():
    """pt_A_run.json central neutrino record (full precision), for K2."""
    d = json.loads((RESULTS / 'pt_A_run.json').read_text(encoding='utf-8'))
    nu = d['central']['neutrino']
    return dict(y_nu_MN=float(nu['y_nu_MN']), M_N=float(nu['M_N']), eta_W=float(nu['eta_W']),
                m_nu3_min=float(nu['m_nu3_min_eV']))


# ==================================================================================================================
# 3. engine wrappers
# ==================================================================================================================
QUAD = dict(limit=200, epsabs=1e-13, epsrel=1e-11)      # the engine's quad settings (pt_engine.diagnostics)
T_HIGH = math.log(1e17)                                  # upper end of the SM run


class SMTraj:
    """SM running from Buttazzo couplings at mu = M_t (engine buttazzo_couplings, sm_rhs with `loops`), dense in
    both directions: up to 1e17 GeV and down to M_Z.  IMPLEMENTATION CHOICE: two dense segments starting exactly at
    M_t (the drafting scripts integrated M_t -> M_Z -> 1e16 as one piece; the difference is ~1e-11)."""
    def __init__(self, loops=2, Mt=None, alphas=None, Mh=None, MW=None, t_high=T_HIGH):
        self.loops = loops
        self.Mt = INPUTS['Mt'] if Mt is None else Mt
        self.alphas = INPUTS['alphas'] if alphas is None else alphas
        self.Mh = INPUTS['Mh'] if Mh is None else Mh
        self.MW = INPUTS['MW'] if MW is None else MW
        self.c = E.buttazzo_couplings(self.Mt, self.Mh, self.alphas, self.MW)
        self.y0 = [self.c['g1'], self.c['g2'], self.c['g3'], self.c['yt'], self.c['lam']]
        self.t0 = math.log(self.Mt)
        self.tZ = math.log(INPUTS['MZ'])
        self.up = E.integrate(E.sm_rhs, self.t0, t_high, self.y0, args=(loops, False), dense=True)
        self.dn = E.integrate(E.sm_rhs, self.t0, self.tZ, self.y0, args=(loops, False), dense=True)

    def __call__(self, t):
        """[g1, g2, g3, y_t, lambda] at t = ln(mu/GeV) (scalar t)."""
        return self.up.sol(t) if t >= self.t0 else self.dn.sol(t)

    def many(self, ts):
        ts = np.asarray(ts, float)
        out = np.empty((5, len(ts)))
        hi = ts >= self.t0
        if hi.any():
            out[:, hi] = self.up.sol(ts[hi])
        if (~hi).any():
            out[:, ~hi] = self.dn.sol(ts[~hi])
        return out


def _parity_G(traj, t):
    y = traj(t)
    return 1.0 / y[0] ** 2 - 0.6 / y[1] ** 2 - 0.4 / y[2] ** 2


def v7_ps_couplings(g2, g3):
    """Sec. 1.6 V7: PS couplings from the SM ones by 1/g4^2 = 1/g3^2 - d3, 1/gR^2 = 1/g2^2 - d2, with (d1, d2, d3) =
    v7_shifts(g4, gR, 'composite') evaluated on those couplings (fixed-point iteration, as NOTES/edit_numbers.py)."""
    i4, iR = 1.0 / g3 ** 2, 1.0 / g2 ** 2
    it, conv = 0, float('nan')
    for it in range(1, 51):
        d1, d2, d3 = E.v7_shifts(1.0 / math.sqrt(i4), 1.0 / math.sqrt(iR), 'composite')
        i4n, iRn = 1.0 / g3 ** 2 - d3, 1.0 / g2 ** 2 - d2
        conv = abs(i4n - i4) + abs(iRn - iR)
        i4, iR = i4n, iRn
        if conv < 1e-15:
            break
    g4, gR = 1.0 / math.sqrt(i4), 1.0 / math.sqrt(iR)
    d = E.v7_shifts(g4, gR, 'composite')
    return g4, gR, d, dict(inner_iterations=it, inner_change=conv)


def parity_root(traj, v7=False, bracket=(1e11, 1e16), xtol=1e-13):
    """B1 / sec. 1.6: parity scale m_R = root of 1/g1^2 - 0.6/g2^2 - 0.4/g3^2 = 0 on the SM trajectory (tree
    matching; gL = gR = g2, g4 = g3), or with V7 on the root of ... = d1 - 0.6 d2 - 0.4 d3 with the d's of
    v7_ps_couplings, iterated to 1e-12 in ln m_R.  Returns SM couplings at m_R and the PS couplings (g4, gL, gR)."""
    lo, hi = math.log(bracket[0]), math.log(bracket[1])
    tR = brentq(lambda t: _parity_G(traj, t), lo, hi, xtol=xtol)
    info = dict(v7=bool(v7), outer_iterations=0, last_dt=0.0)
    if v7:
        tt = tR
        dt = float('nan')
        for k in range(1, 61):
            g1, g2, g3 = traj(tt)[:3]
            g4, gR, d, _ = v7_ps_couplings(g2, g3)
            dd = d[0] - 0.6 * d[1] - 0.4 * d[2]
            tn = brentq(lambda t: _parity_G(traj, t) - dd, lo, hi, xtol=xtol)
            dt = abs(tn - tt)
            tt = tn
            info['outer_iterations'] = k
            if dt < 1e-12:
                break
        info['last_dt'] = dt
        tR = tt
    y = traj(tR)
    g1, g2, g3, yt, lam = [float(v) for v in y]
    if v7:
        g4, gR, d, inner = v7_ps_couplings(g2, g3)
        info.update(inner)
        info['d'] = tuple(float(x) for x in d)
        info['residual'] = float(_parity_G(traj, tR) - (d[0] - 0.6 * d[1] - 0.4 * d[2]))
        gL = gR
    else:
        g4, gL, gR = g3, g2, g2
        info['residual'] = float(_parity_G(traj, tR))
    return dict(tR=tR, mR=math.exp(tR), g1=g1, g2=g2, g3=g3, yt=yt, lam=lam, g4=float(g4), gL=float(gL),
                gR=float(gR), info=info)


def eta_factor(traj, tR, to='MZ'):
    """D7: eta = kappa(to)/kappa(m_R) = exp(-int_{t_to}^{t_R} gamma dt), gamma = pt_engine.sm_weinberg_gamma(g2, y_t,
    lambda) (one-loop SM Weinberg running) along the trajectory `traj` (the engine's Test A convention runs to M_Z).
    to in {'MZ', 'Mt'}."""
    t_lo = traj.tZ if to == 'MZ' else traj.t0

    def gam(t):
        y = traj(t)
        return E.sm_weinberg_gamma(y[1], y[3], y[4])
    pieces = [(t_lo, traj.t0), (traj.t0, tR)] if t_lo < traj.t0 else [(t_lo, tR)]
    I = sum(quad(gam, a, b, **QUAD)[0] for a, b in pieces)
    return math.exp(-I)


def yt_suppression(traj, tR):
    """Sec. 5.1: s = exp(-(3/2) int_{M_t}^{m_R} y_t^2 dt / 16 pi^2) (one-loop Yukawa-ratio running)."""
    I = quad(lambda t: traj(t)[3] ** 2, traj.t0, tR, **QUAD)[0]
    return math.exp(-1.5 * K1 * I)


def sm_lambda_profile(traj, tR, n=4001):
    """B8: SM quartic on [M_t, m_R]: zero crossings (brentq-refined), mu_inst (first crossing), min lambda."""
    ts = np.linspace(traj.t0, tR, n)
    lam = traj.many(ts)[4]
    idx = np.where(np.diff(np.sign(lam)) != 0)[0]
    cross = [math.exp(brentq(lambda t: traj(t)[4], ts[i], ts[i + 1], xtol=1e-12)) for i in idx]
    i = int(np.argmin(lam))
    return dict(crossings_GeV=cross, mu_inst=(cross[0] if cross else float('nan')), lam_min=float(lam[i]),
                mu_lam_min=math.exp(ts[i]), lam_mR=float(traj(tR)[4]))


# U set (sec. 1.6): one-at-a-time points from the primary point (SM-side points; T0-only points are in sec. 4)
SM_U_POINTS = (
    ('primary', dict()),
    ('SM loops 1', dict(loops=1)),
    ('SM loops 3', dict(loops=3)),
    ('alpha_s +1 sigma', dict(alphas=INPUTS['alphas'] + INPUTS['salphas'])),
    ('alpha_s -1 sigma', dict(alphas=INPUTS['alphas'] - INPUTS['salphas'])),
    ('M_t +1 sigma', dict(Mt=INPUTS['Mt'] + INPUTS['sMt'])),
    ('M_t -1 sigma', dict(Mt=INPUTS['Mt'] - INPUTS['sMt'])),
    ('V7', dict(v7=True)),
)


def sm_point(loops=2, Mt=None, alphas=None, v7=False, label=None):
    """SM side of one U point: trajectory, parity root (tree or V7), eta to M_Z and M_t, s, lambda profile.
    IMPLEMENTATION CHOICE: eta and s are evaluated along the trajectory of the point itself (for 'SM loops 1/3' the
    1- or 3-loop trajectory) up to that point's m_R."""
    traj = SMTraj(loops=loops, Mt=Mt, alphas=alphas)
    r = parity_root(traj, v7=v7)
    r.update(label=label, loops=loops, Mt=traj.Mt, alphas=traj.alphas, v7=bool(v7))
    r['eta_MZ'] = eta_factor(traj, r['tR'], 'MZ')
    r['eta_Mt'] = eta_factor(traj, r['tR'], 'Mt')
    r['s'] = yt_suppression(traj, r['tR'])
    r['lambda_profile'] = sm_lambda_profile(traj, r['tR'])
    r['traj'] = traj
    return r


def point_summary(pt):
    """JSON-able copy of an sm_point / ps_run dict (drops trajectory objects)."""
    return {k: v for k, v in pt.items() if k not in ('traj', 'sol')}


def carrier_w(mR, gR, carrier='M2'):
    """w from M_WR = m_R: M2 (Delta_R (10,1,3)): M_WR = gR w/sqrt2 -> w = sqrt2 m_R/gR; M3 ((4,1,2) composite
    carrier): M_WR = gR w/2 -> w = 2 m_R/gR."""
    return (SQ2 if carrier == 'M2' else 2.0) * mR / gR


def sin2w_mR(g4, gL, gR):
    """sin^2 theta_W(m_R) of the massless U(1): 1/gY^2 = 1/gR^2 + (2/3)/g4^2 (theory_gauge.py)."""
    gY2 = 1.0 / (1.0 / gR ** 2 + (2.0 / 3.0) / g4 ** 2)
    return gY2 / (gY2 + gL ** 2)


# ---- PS contents (complex multiplets (r4, rL, rR, multiplicity), pt_engine.ps_gauge_coeffs convention) ----------
MENU_LR = [('1', '2', '2', 1), ('15', '2', '2', 1), ('6', '1', '1', 2), ('10', '1', '3', 1), ('10', '3', '1', 1)]
MIN_LR = [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1)]                  # Phi + Delta_R + Delta_L
COMP_LR = [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1)]                   # Test LR's LR0
TESTLR_CONTENT = [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1), ('1', '1', '3', 0.5),
                  ('1', '3', '1', 0.5), ('15', '1', '1', 0.5)]                            # K7 (theory_lambda.py)
VM3_CONTENT = [('1', '2', '2', 1), ('15', '2', '2', 1), ('6', '1', '1', 2), ('4', '1', '2', 1), ('4', '2', '1', 1)]
VNOP_CONTENT = [('1', '2', '2', 1), ('15', '2', '2', 1), ('6', '1', '1', 1), ('10', '1', '3', 1)]
CONTENTS = {'MENU-LR': MENU_LR, 'MIN-LR': MIN_LR, 'COMP-LR': COMP_LR, 'TESTLR': TESTLR_CONTENT,
            'V-M3': VM3_CONTENT, 'V-noP': VNOP_CONTENT}


def content_dict(scalars):
    """Rule 3: the ps_rhs content dict built explicitly: dict(scalars, b, bab from ps_gauge_coeffs(FERMIONS_PS,
    scalars), c4s=0, cRs=0, a44=0, a4R=0, aRR=0, hRR=0) (the six dummy keys enter no beta for has_s = False)."""
    b, bab = E.ps_gauge_coeffs(E.FERMIONS_PS, scalars)
    return dict(scalars=list(scalars), b=b, bab=bab, c4s=0.0, cRs=0.0, a44=0.0, a4R=0.0, aRR=0.0, hRR=0.0)


def ps_params(scalars, loops=2):
    """ps_rhs parameters of sec. 1.3: has_N = True, has_s = False (so f = 0 inside ps_rhs), quartics frozen."""
    return dict(gl=loops, content=content_dict(scalars), has_s=False, has_N=True, freeze_quartics=True)


def lambda_one_loop_analytic(scalars, mR, g4, gL):
    """theory_lambda.py: ln(Lambda/m_R) = 2 pi (1/alpha4 - 1/alphaL)(m_R) / (b4 - bL); g(Lambda) from alpha4."""
    b, _ = E.ps_gauge_coeffs(E.FERMIONS_PS, scalars)
    a4, aL = 4 * PI / g4 ** 2, 4 * PI / gL ** 2
    L = 2 * PI * (a4 - aL) / (b[0] - b[1])
    return dict(Lambda=mR * math.exp(L), g=math.sqrt(4 * PI / (a4 - b[0] / (2 * PI) * L)), b=b, L=L)


def ps_run(scalars, mR, g4, gL, gR, yt, ynu=None, loops=2, t_end=None, ngrid=4001):
    """B2: PS gauge running (ps_rhs, `loops` = 1 or 2) from mu = m_R with y_nu(m_R) = y_t(m_R) (default), has_N =
    True, has_s = False, quartics frozen; Lambda is the first scale with g4 = gL.  IMPLEMENTATION CHOICE: the run
    extends to ln(Mbar_Pl) + 2 and stops at a gauge coupling of 20 (blow-up); 'gmax' is the largest of (g4, gL, gR)
    on [m_R, Lambda] (or on the whole run if there is no unification) on a 4001-point grid plus the ends."""
    ynu = yt if ynu is None else ynu
    tR = math.log(mR)
    t_end = math.log(MPL_RED) + 2.0 if t_end is None else t_end
    P = ps_params(scalars, loops)
    y0 = [g4, gL, gR, yt, ynu, 0.0, 0.0, 0.0, 0.0]

    def ev_unif(t, y, *a):
        return y[0] - y[1]
    ev_unif.terminal = True
    ev_unif.direction = 0

    def ev_blow(t, y, *a):
        return 20.0 - max(abs(y[0]), abs(y[1]), abs(y[2]))
    ev_blow.terminal = True
    ev_blow.direction = -1
    sol = E.integrate(E.ps_rhs, tR, t_end, y0, args=(P,), dense=True, events=[ev_unif, ev_blow])
    unified = len(sol.t_events[0]) > 0
    blown = len(sol.t_events[1]) > 0
    tL = float(sol.t_events[0][0]) if unified else None
    t_top = tL if unified else float(sol.t[-1])
    tt = np.linspace(tR, t_top, ngrid)
    Y = sol.sol(tt)
    gmax_each = [float(max(np.max(Y[k]), Y[k, 0], Y[k, -1])) for k in range(3)]
    out = dict(scalars=list(scalars), b=P['content']['b'].tolist(), loops=loops, mR=mR, tR=tR, unified=unified,
               blowup=blown, tL=tL, Lambda=(math.exp(tL) if unified else None),
               g_Lambda=(float(sol.sol(tL)[0]) if unified else None), gmax=max(gmax_each), gmax_each=gmax_each,
               start=dict(g4=g4, gL=gL, gR=gR, yt=yt, ynu=ynu), t_top=t_top, sol=sol)
    if unified:
        yL = sol.sol(tL)
        out['at_Lambda'] = dict(g4=float(yL[0]), gL=float(yL[1]), gR=float(yL[2]), yt=float(yL[3]), ynu=float(yL[4]))
    return out


F_CEIL = math.sqrt(4 * PI)
F_CEIL_2PI = math.sqrt(2 * PI)


def f_max(ps, cf=8.5, ceiling=F_CEIL, rtol=1e-12, atol=1e-14):
    """B3 / D6: f_max(m_R) = the largest f(m_R) with f(mu) <= ceiling on [m_R, Lambda] for the engine-normalised f
    (M_N = f w), 16 pi^2 df/dt = f (c_f f^2 + 2 y_nu^2 - 45/4 g4^2 - 9/2 gR^2), gauge couplings and y_nu(mu) from the
    PS trajectory `ps` (ps_run output).  Primary method: forward shooting (max of f over the interval, 2001 points and
    the ends) with brentq in f(m_R) (xtol 1e-12); cross-check: backward integration from f(Lambda) = ceiling and a
    monotonicity check (both printed; the forward value is the one returned as 'f_max')."""
    if not ps['unified']:
        raise ValueError('f_max: no unification scale on this trajectory')
    sol, tR, tL = ps['sol'], ps['tR'], ps['tL']

    def rhs(t, y):
        g4, gL, gR, yt, yn = sol.sol(t)[:5]
        return [K1 * y[0] * (cf * y[0] ** 2 + 2 * yn ** 2 - 45.0 / 4.0 * g4 ** 2 - 4.5 * gR ** 2)]

    def ev(t, y):
        return y[0] - 50.0
    ev.terminal = True

    def fpeak(f0):
        r = solve_ivp(rhs, (tR, tL), [f0], method='DOP853', rtol=rtol, atol=atol, dense_output=True, events=ev)
        if r.status != 0:
            return 1e9
        return float(max(np.max(r.sol(np.linspace(tR, tL, 2001))[0]), r.y[0, -1]))
    fm = brentq(lambda f0: fpeak(f0) - ceiling, 0.2, 5.0, xtol=1e-12)
    rb = solve_ivp(rhs, (tL, tR), [ceiling], method='DOP853', rtol=rtol, atol=atol, dense_output=True)
    fs = rb.sol(np.linspace(tR, tL, 2001))[0]
    return dict(f_max=fm, f_max_backward=float(rb.y[0, -1]), monotone=bool(np.all(np.diff(fs) > 0)), cf=cf,
                ceiling=ceiling, Lambda=ps['Lambda'])


def seesaw_arith(y, MN, eta, v=V_EW):
    """K2 / B6 / T0 unit convention: m = y^2 v^2 eta / (2 M_N), returned in eV (M_N in GeV)."""
    return y * y * v * v * eta / (2.0 * MN) * 1e9


# ==================================================================================================================
# 4. neutrino core: PMNS, CKM, spectra, m_bb, Casas-Ibarra, T0, T2, K6
# ==================================================================================================================
def pmns(s12sq, s13sq, s23sq, delta, a21=0.0, a31=0.0):
    """Standard parametrisation times diag(1, e^{i a21/2}, e^{i a31/2}) (NOTES/theory_seesaw.py convention, verbatim).
    The light matrix is m_nu = U* diag(m) U^dag."""
    s12, s13, s23 = math.sqrt(s12sq), math.sqrt(s13sq), math.sqrt(s23sq)
    c12, c13, c23 = math.sqrt(1 - s12sq), math.sqrt(1 - s13sq), math.sqrt(1 - s23sq)
    e = np.exp(-1j * delta)
    U = np.array([[c12 * c13, s12 * c13, s13 * e],
                  [-s12 * c23 - c12 * s23 * s13 / e, c12 * c23 - s12 * s23 * s13 / e, s23 * c13],
                  [s12 * s23 - c12 * c23 * s13 / e, -c12 * s23 - s12 * c23 * s13 / e, c23 * c13]])
    return U @ np.diag([1, np.exp(1j * a21 / 2), np.exp(1j * a31 / 2)])


def ckm():
    """V_CKM in the standard parametrisation, s12 = 0.2250, s23 = 0.0418, s13 = 0.00369, delta = 1.14 rad
    (theory_seesaw.ckm: pmns() with squared sines)."""
    p = CKM_PARAMS
    return pmns(p['s12'] ** 2, p['s13'] ** 2, p['s23'] ** 2, p['delta'])


def osc(order, **over):
    """D1 (NO) / D1' (IO) central parameters, with one-at-a-time overrides (e.g. osc('NO', s12=0.275))."""
    d = dict(OSC_NO if order == 'NO' else OSC_IO)
    d.update(over)
    return d


def osc_3sigma_extremes():
    """Sec. 1.6 T0 U points: the D1 3-sigma extremes of s12^2, s23^2, delta, Dm21^2, Dm31^2 one at a time (s13^2
    central), NO: 10 (label, params) pairs."""
    out = []
    for k in ('s12', 's23', 'delta_deg', 'dm21', 'dm31'):
        for side, v in zip(('lo', 'hi'), OSC_NO_3S[k]):
            out.append(('D1 %s %s = %g' % (k, side, v), osc('NO', **{k: v})))
    return out


def light_masses(order, ml, P=None):
    """Low-energy masses (m1, m2, m3) in eV: NO m1 = ml, m2 = sqrt(ml^2 + dm21), m3 = sqrt(ml^2 + dm31);
    IO m3 = ml, m2 = sqrt(ml^2 - dm32) (dm32 < 0), m1 = sqrt(m2^2 - dm21)."""
    P = osc(order) if P is None else P
    if order == 'NO':
        return np.array([ml, math.sqrt(ml ** 2 + P['dm21']), math.sqrt(ml ** 2 + P['dm31'])])
    m2 = math.sqrt(ml ** 2 - P['dm32'])
    return np.array([math.sqrt(m2 ** 2 - P['dm21']), m2, ml])


def sigma_nu(order, ml, P=None):
    return float(light_masses(order, ml, P).sum())


def u_pmns(order, P=None, a21=0.0, a31=0.0):
    P = osc(order) if P is None else P
    return pmns(P['s12'], P['s13'], P['s23'], math.radians(P['delta_deg']), a21, a31)


def mbb(order, ml, a21, a31, P=None):
    """Light-exchange m_bb = |sum_i U_ei^2 m_i| (eV) with the Majorana phases of the point."""
    U = u_pmns(order, P, a21, a31)
    return float(abs(np.sum(U[0] ** 2 * light_masses(order, ml, P))))


def mbb_extremes(order, ml, P=None):
    """Analytic min/max of m_bb over the Majorana phases at fixed ml: max = sum |U_ei|^2 m_i,
    min = max(0, 2 max_i |U_ei|^2 m_i - sum)."""
    U = u_pmns(order, P)
    t = np.abs(U[0]) ** 2 * light_masses(order, ml, P)
    return float(max(0.0, 2 * t.max() - t.sum())), float(t.sum())


def k6_numbers(P_NO=None, P_IO=None):
    """K6: Sigma_min(NO), Sigma_min(IO), Sigma(NO, m1 = 0.023), Sigma(IO, m3 = 0.023) (eV, D1 central)."""
    return dict(Sigma_min_NO=sigma_nu('NO', 0.0, P_NO), Sigma_min_IO=sigma_nu('IO', 0.0, P_IO),
                Sigma_NO_0023=sigma_nu('NO', 0.023, P_NO), Sigma_IO_0023=sigma_nu('IO', 0.023, P_IO))


# ---- Casas-Ibarra (B6(a), K5) -----------------------------------------------------------------------------------
def casas_ibarra(U, m_mR, M, R=None, v=V_EW):
    """Y_nu with m_nu(m_R) = -(v^2/2) Y diag(M)^-1 Y^T = U* diag(m_mR) U^dag (the T0 sign convention
    M_R = -M_D^T m_nu^-1 M_D, M_D = Y v/sqrt2):  Y = (sqrt2/v) i U* diag(sqrt m) R diag(sqrt M), R complex orthogonal
    (R = 1 for B6(a)).  m_mR and M in GeV."""
    R = np.eye(3) if R is None else R
    return (SQ2 / v) * 1j * U.conj() @ np.diag(np.sqrt(m_mR)) @ R @ np.diag(np.sqrt(M))


def seesaw_light(Y, MR, v=V_EW):
    """Type-I light matrix m_nu = -(v^2/2) Y MR^-1 Y^T (GeV)."""
    return -(v * v / 2.0) * Y @ np.linalg.inv(MR) @ Y.T


def random_complex_orthogonal(rng, scale=1.0):
    """exp(A) with A complex antisymmetric (entries scale x (N(0,1) + i N(0,1))): a complex orthogonal matrix (K5)."""
    A = scale * (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3)))
    A = A - A.T
    return scipy.linalg.expm(A)


def b6a_point(order, ml, a21, a31, cap, eta, w, P=None, v=V_EW):
    """B6(a): (F, Y_nu) by Casas-Ibarra with R = 1 and M = s cap (0.01, 0.1, 1), s = min(1, 0.81/max_i(2 cap c_i
    m_i(m_R)/v^2)), m_i(m_R) = m_i/eta.  Checks: round trip (<= 1e-10), every singular value of Y_nu <= 1,
    M_N3 <= cap.  F = diag(M)/w (engine normalisation M_N = f w)."""
    c = np.array([0.01, 0.1, 1.0])
    m = light_masses(order, ml, P) * 1e-9 / eta
    s = min(1.0, 0.81 / float(np.max(2 * cap * c * m / v ** 2)))
    M = s * cap * c
    U = u_pmns(order, P, a21, a31)
    Y = casas_ibarra(U, m, M, v=v)
    target = U.conj() @ np.diag(m) @ U.conj().T
    back = seesaw_light(Y, np.diag(M), v)
    rt = float(np.linalg.norm(back - target) / np.linalg.norm(target))
    svY = np.linalg.svd(Y, compute_uv=False)
    ok = (rt <= 1e-10) and bool(np.all(svY <= 1.0)) and (M.max() <= cap * (1 + 1e-15))
    return dict(order=order, ml=ml, a21=a21, a31=a31, s=s, M=M, F=np.diag(M) / w, round_trip=rt,
                sv_Y=svY, max_sv_Y=float(svY.max()), M_N3=float(M.max()), cap=cap, ok=ok)


# ---- card T0 (sec. 5.1) -----------------------------------------------------------------------------------------
T0_GRID = np.logspace(-6, -1, 400)          # the 400-point log grid in [1e-6, 0.1] eV (= 10^(-6 + 5k/399))
T0_NM = dict(xatol=1e-7, fatol=1e-3, maxiter=2000)
T0_U_FACTORS = dict(r_u=(0.6, 1.4), r_c=(0.85, 1.15))     # sec. 1.6: r_u x (1 +- 0.4), r_c x (1 +- 0.15)
T0_FMAX_VARIANTS = dict(one=1.0, sqrt2pi_ceiling=None, sqrt4pi_at_mR=F_CEIL)   # sqrt2pi value from B3 (1.4723)


def haar_unitary(rng, n=3):
    """Haar-random U(n) (QR of a complex Ginibre matrix with the phase fix of Mezzadri)."""
    Z = (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) / SQ2
    Q, R = np.linalg.qr(Z)
    d = np.diag(R)
    return Q * (d / np.abs(d))[None, :]


def t0_dirac(pt, VL, r_u=R_U, r_c=R_C, v=V_EW):
    """Sec. 5.1: m_t(m_R) = y_t(m_R) v/sqrt2, m_q(m_R) = r_q s m_t(m_R), M_D = V_L^dag diag(m_u, m_c, m_t) V_L.
    pt: sm_point dict (keys yt, s).  VL: 3x3 unitary (V_CKM primary)."""
    mtR = pt['yt'] * v / SQ2
    mD = np.array([r_u * pt['s'] * mtR, r_c * pt['s'] * mtR, mtR])
    return VL.conj().T @ np.diag(mD) @ VL, mD


class T0AcceptedSet:
    """Accumulates the accepted set A = {points with sigma_max(M_R) <= cap} (sec. 5.1 outputs).  IMPLEMENTATION
    CHOICE: A consists of the (m_lightest grid) x (phase grid) points with sigma_max <= cap plus, at each m_lightest,
    the polished phase minimum if it is accepted."""
    def __init__(self, order, cap, P):
        self.order, self.cap, self.P = order, cap, P
        self.n = 0
        self.n_N1_ge_1e9 = 0
        self.MN_min = np.full(3, np.inf)
        self.MN_max = np.full(3, -np.inf)
        self.mbb_D2p = [np.inf, -np.inf]           # m_lightest < 0.023 eV
        self.mbb_D2 = [np.inf, -np.inf]            # Sigma < 0.0642 eV (reported)
        self.accepted_ml = []

    def add(self, ml, sv, Umat, m_low):
        acc = sv[:, 0] <= self.cap
        if not acc.any():
            return 0
        s = sv[acc]
        self.n += int(acc.sum())
        self.n_N1_ge_1e9 += int(np.sum(s[:, 2] >= 1e9))
        MN = s[:, ::-1]                             # (M_N1, M_N2, M_N3)
        self.MN_min = np.minimum(self.MN_min, MN.min(axis=0))
        self.MN_max = np.maximum(self.MN_max, MN.max(axis=0))
        mb = np.abs(np.einsum('ni,i->n', Umat[acc][:, 0, :] ** 2, m_low))
        if ml < DATA['D2p']['m_lightest_max']:
            self.mbb_D2p = [min(self.mbb_D2p[0], mb.min()), max(self.mbb_D2p[1], mb.max())]
        if m_low.sum() < DATA['D2']['Sigma_max']:
            self.mbb_D2 = [min(self.mbb_D2[0], mb.min()), max(self.mbb_D2[1], mb.max())]
        if not self.accepted_ml or self.accepted_ml[-1] != ml:
            self.accepted_ml.append(float(ml))
        return int(acc.sum())

    def summary(self):
        fin = lambda x: [float(v) if np.isfinite(v) else None for v in x]
        return dict(n_points=self.n, frac_M_N1_ge_1e9=(self.n_N1_ge_1e9 / self.n if self.n else None),
                    M_N_min=fin(self.MN_min), M_N_max=fin(self.MN_max), mbb_range_D2p=fin(self.mbb_D2p),
                    mbb_range_D2=fin(self.mbb_D2), accepted_ml=self.accepted_ml,
                    ml_min_accepted_grid=(min(self.accepted_ml) if self.accepted_ml else None))


class T0Setting:
    """One T0 setting (sec. 5.1): ordering, M_D, eta, cap, oscillation parameters, phase grid size, number of
    polishes.  M_R = -M_D^T m_nu(m_R)^-1 M_D with m_nu(m_R) = U* diag(m) U^dag / eta; heavy masses = singular values."""
    def __init__(self, order, MD, eta, cap, P=None, ngrid=90, npol=5, label=''):
        self.order, self.MD, self.eta, self.cap, self.label = order, MD, eta, cap, label
        self.P = osc(order) if P is None else P
        self.ngrid, self.npol = ngrid, npol
        self.U0 = pmns(self.P['s12'], self.P['s13'], self.P['s23'], math.radians(self.P['delta_deg']))
        a = np.linspace(0, 2 * PI, ngrid, endpoint=False)
        A21, A31 = np.meshgrid(a, a, indexing='ij')
        self.A21, self.A31 = A21.ravel(), A31.ravel()
        self.n_eval = 0

    def MR_batch(self, ml, a21, a31):
        m = light_masses(self.order, ml, self.P) * 1e-9 / self.eta        # GeV at m_R
        a21, a31 = np.atleast_1d(a21), np.atleast_1d(a31)
        ph = np.stack([np.ones_like(a21), np.exp(1j * a21 / 2), np.exp(1j * a31 / 2)], axis=-1)
        U = self.U0[None, :, :] * ph[:, None, :]
        minv = np.einsum('nij,j,nkj->nik', U, 1.0 / m, U)                  # m_nu(m_R)^-1 = U diag(1/m) U^T
        MR = -np.einsum('ji,njk,kl->nil', self.MD, minv, self.MD)         # -M_D^T m^-1 M_D
        return MR, U

    def sv(self, ml, a21, a31):
        MR, U = self.MR_batch(ml, a21, a31)
        return np.linalg.svd(MR, compute_uv=False), U

    def min_phase(self, ml, collect=None):
        """min over the Majorana phases of sigma_max(M_R): ngrid x ngrid grid and Nelder-Mead polish (xatol 1e-7,
        fatol 1e-3, maxiter 2000) from the best npol grid points."""
        self.n_eval += 1
        sv, U = self.sv(ml, self.A21, self.A31)
        s = sv[:, 0]
        best = np.argsort(s)[:self.npol]
        out, arg = float(s[best[0]]), (float(self.A21[best[0]]), float(self.A31[best[0]]))
        f = lambda x: float(self.sv(ml, np.array([x[0]]), np.array([x[1]]))[0][0, 0])
        for i in best:
            r = minimize(f, [self.A21[i], self.A31[i]], method='Nelder-Mead', options=T0_NM)
            if r.fun < out:
                out, arg = float(r.fun), (float(r.x[0]), float(r.x[1]))
        if collect is not None:
            m_low = light_masses(self.order, ml, self.P)
            collect.add(ml, sv, U, m_low)
            if out <= self.cap and out < float(s[best[0]]):
                svp, Up = self.sv(ml, np.array([arg[0]]), np.array([arg[1]]))
                collect.add(ml, svp, Up, m_low)
        return out, arg

    def g(self, ml, collect=None):
        """g(m) = ln(min over phases of sigma_max(M_R) / cap)."""
        return math.log(self.min_phase(ml, collect)[0] / self.cap)


def t0_first_accepted_index(setting, grid=T0_GRID, log=None):
    """K8: first accepted point of the 400-point grid, located by bisection over the grid index (each point with the
    full phase grid and polish).  Returns (k or None, evaluations)."""
    gv = {}

    def G(k):
        if k not in gv:
            gv[k] = setting.g(grid[k])
        return gv[k]
    lo, hi = 0, len(grid) - 1
    if G(hi) > 0:
        return None, gv
    if G(lo) <= 0:
        return 0, gv
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if G(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return hi, gv


def _t0_refine(setting, a, b):
    """brentq in log10 m with tolerance 1e-4 on g(m), bracket [a, b] eV (g(a) > 0 >= g(b))."""
    r = brentq(lambda x: setting.g(10.0 ** x), math.log10(a), math.log10(b), xtol=1e-4)
    return 10.0 ** r


def t0_full_grid(setting, collect=True, log=None):
    """Sec. 5.1 primary settings: g on the 400-point grid (phase grid + polish at each m_lightest), accepted set."""
    coll = T0AcceptedSet(setting.order, setting.cap, setting.P) if collect else None
    gvals = []
    t0 = time.time()
    for k, ml in enumerate(T0_GRID):
        gvals.append(setting.g(ml, coll))
    acc = [k for k, gv in enumerate(gvals) if gv <= 0]
    out = dict(g=gvals, accepted_idx=acc, first_accepted=(acc[0] if acc else None), seconds=time.time() - t0,
               accepted_set=(coll.summary() if coll else None))
    if log:
        log('  T0 %s full 400-point grid: first accepted index %s (m = %s eV), %d accepted grid values [%.0f s]'
            % (setting.label, out['first_accepted'], (T0_GRID[acc[0]] if acc else None), len(acc), out['seconds']))
    return out


def t0_mmin(setting, grid_result=None, log=None):
    """Sec. 5.1 bisection with its failure modes.
    - bracket: the first accepted grid point and the grid point below it where a grid exists (grid_result from
      t0_full_grid), [1e-6, 0.1] eV otherwise;
    - g(0.1 eV) > 0 (or no accepted grid point): accepted set empty, status 'empty' (the setting counts as excluded);
    - g(1e-6 eV) <= 0 (or grid index 0 accepted): status '<1e-6';
    - after the root: 6 log-spaced points on each side in [1e-6, 0.999 m_min] and [1.001 m_min, 0.1] eV; a point
      below accepted or a point above rejected -> the full 400-point grid is (re-)run, m_min := the brentq-refined
      first accepted grid point (IMPLEMENTATION CHOICE: 'refined' = brentq between it and the grid point below), and
      the setting is flagged NON-MONOTONE."""
    t0 = time.time()
    rec = dict(label=setting.label, order=setting.order, eta=setting.eta, cap=setting.cap, ngrid=setting.ngrid,
               npol=setting.npol, P=setting.P, non_monotone=False)
    n0 = setting.n_eval
    if grid_result is not None:
        k = grid_result['first_accepted']
        if k is None:
            rec.update(status='empty', m_min=None)
        elif k == 0:
            rec.update(status='<1e-6', m_min=float(T0_GRID[0]))
        else:
            rec.update(status='ok', bracket=(float(T0_GRID[k - 1]), float(T0_GRID[k])))
    else:
        g_hi = setting.g(0.1)
        if g_hi > 0:
            rec.update(status='empty', m_min=None, g_01=g_hi)
        else:
            g_lo = setting.g(1e-6)
            if g_lo <= 0:
                rec.update(status='<1e-6', m_min=1e-6, g_1e6=g_lo)
            else:
                rec.update(status='ok', bracket=(1e-6, 0.1))
    if rec['status'] == 'ok':
        m = _t0_refine(setting, *rec['bracket'])
        below = np.logspace(-6, math.log10(0.999 * m), 6)
        above = np.logspace(math.log10(1.001 * m), -1, 6)
        gb = [setting.g(x) for x in below]
        ga = [setting.g(x) for x in above]
        rec['check_below'] = list(zip(below.tolist(), gb))
        rec['check_above'] = list(zip(above.tolist(), ga))
        if any(x <= 0 for x in gb) or any(x > 0 for x in ga):
            rec['non_monotone'] = True
            if grid_result is None:
                grid_result = t0_full_grid(setting, collect=True, log=log)
                rec['grid'] = dict(first_accepted=grid_result['first_accepted'],
                                   accepted_set=grid_result['accepted_set'])
            k = grid_result['first_accepted']
            if k is None:
                rec.update(status='empty', m_min=None)
            elif k == 0:
                rec.update(status='<1e-6', m_min=float(T0_GRID[0]))
            else:
                m = _t0_refine(setting, T0_GRID[k - 1], T0_GRID[k])
        if rec['status'] == 'ok':
            rec['m_min'] = m
    if rec.get('m_min') is not None:
        rec['Sigma_at_m_min'] = sigma_nu(setting.order, rec['m_min'], setting.P)
    rec['evaluations'] = setting.n_eval - n0
    rec['seconds'] = time.time() - t0
    if log:
        log('  T0 %-44s %s: status %s ; m_lightest,min = %s eV ; Sigma = %s eV ; NON-MONOTONE = %s ; %d g-evaluations '
            '[%.0f s]' % (setting.label, setting.order, rec['status'], rec.get('m_min'), rec.get('Sigma_at_m_min'),
                          rec['non_monotone'], rec['evaluations'], rec['seconds']))
    return rec


# ---- card T2 (sec. 5.2, D11) ------------------------------------------------------------------------------------
def t2_bands(eta, fmax, w, P_NO=None, P_IO=None, ml_max=0.023, npts=2301):
    """Ratio bands M_Ni/M_Nj = m_i/m_j over m_lightest in [0, ml_max] (D2'), the ceiling condition
    v_L >= m_heaviest(m_R)/f_max, w/v_L <= f_max w/m_heaviest(m_R), M_N(heaviest) <= f_max w, and the heavy mixing
    matrix (U_PMNS at the given parameters; exact only for a Hermitian charged-lepton mass matrix, D11)."""
    ml = np.linspace(0.0, ml_max, npts)
    out = {}
    for order, P, pairs in (('NO', P_NO, ((0, 2), (1, 2), (0, 1))), ('IO', P_IO, ((2, 1), (0, 1), (2, 0)))):
        Pp = osc(order) if P is None else P
        M = np.array([light_masses(order, x, Pp) for x in ml])
        bands = {}
        for i, j in pairs:
            r = M[:, i] / M[:, j]
            bands['M_N%d/M_N%d' % (i + 1, j + 1)] = (float(r.min()), float(r.max()))
        ceil = {}
        for x in (0.0, ml_max):
            mh = float(light_masses(order, x, Pp).max()) / eta          # eV at m_R
            ceil['m_lightest=%g' % x] = dict(m_heaviest_mR_eV=mh, v_L_min_eV=mh / fmax,
                                              w_over_vL_max=fmax * w / (mh * 1e-9), M_N_heaviest_max=fmax * w)
        out[order] = dict(bands=bands, ceiling=ceil, heavy_mixing=u_pmns(order, Pp), params=Pp)
    return out


# ==================================================================================================================
# 5. heavy vectors (S4, K3); re-implemented from NOTES/theory_gauge.py
# ==================================================================================================================
def su_n_gens(n):
    """Hermitian generators of su(n), Tr(T_a T_b) = delta/2 (theory_gauge.py verbatim); for n = 4 the last one is
    T15 = diag(1,1,1,-3)/(2 sqrt 6)."""
    g = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; g.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; g.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1.0
        m[k, k] = -k
        m *= 1.0 / math.sqrt(2 * k * (k + 1))
        g.append(m)
    return g


T4 = su_n_gens(4)
T2 = su_n_gens(2)


def gens_on_C8():
    """theory_gauge.gens_on_C8: the 21 generators of su4 + su2_L + su2_R on C^4 (x) C^2_R (su2_L acts trivially);
    colour index 0,1,2 quarks, 3 lepton; weak index 0 = T3R = +1/2.  Returns (generators, group labels)."""
    I4, I2 = np.eye(4), np.eye(2)
    G, grp = [], []
    for t in T4:
        G.append(np.kron(t, I2)); grp.append('4')
    for t in T2:
        G.append(np.zeros((8, 8), complex)); grp.append('L')
    for t in T2:
        G.append(np.kron(I4, t)); grp.append('R')
    return G, grp


def sym_basis_103():
    """theory_gauge.sym_basis_103 (verbatim): orthonormal (Re Tr A^dag B) basis of the (10,3) subspace of
    Sym^2(C^8), symmetric in colour and in weak index separately; 30 elements, labels (i, j, a, b)."""
    basis, labs = [], []

    def e(i, a):
        v = np.zeros(8, complex); v[2 * i + a] = 1.0; return v
    for i in range(4):
        for j in range(i, 4):
            for a in range(2):
                for b in range(a, 2):
                    M = np.zeros((8, 8), complex)
                    for (ii, jj) in {(i, j), (j, i)}:
                        for (aa, bb) in {(a, b), (b, a)}:
                            M += np.outer(e(ii, aa), e(jj, bb))
                    M = 0.5 * (M + M.T)
                    M /= math.sqrt(np.real(np.trace(M.conj().T @ M)))
                    basis.append(M); labs.append((i, j, a, b))
    return basis, labs


def sym_basis_61():
    """theory_gauge.sym_basis_61 (verbatim): orthonormal basis of the (6,1) subspace (antisymmetric in colour and in
    weak index); 6 elements."""
    basis, labs = [], []
    eps = np.array([[0, 1], [-1, 0]], complex)
    for i in range(4):
        for j in range(i + 1, 4):
            C = np.zeros((4, 4), complex); C[i, j] = 1; C[j, i] = -1
            M = np.kron(C, eps)
            M /= math.sqrt(np.real(np.trace(M.conj().T @ M)))
            basis.append(M); labs.append((i, j))
    return basis, labs


def vec_mass_matrix(tv, couplings):
    """theory_gauge.vec_mass_matrix: M^2_ab = 2 g_a g_b Re <T_a v, T_b v> (tv = list of T_a v)."""
    n = len(tv)
    M = np.zeros((n, n))
    for a in range(n):
        for b in range(a, n):
            M[a, b] = M[b, a] = 2 * couplings[a] * couplings[b] * np.real(np.vdot(tv[a], tv[b]))
    return M


def heavy_vectors(carrier, g4, gL, gR, w=1.0, tol=1e-9):
    """S4: explicit 21 generators on the carrier and the vector mass matrix at the nu_R-line vev.
    M2: Delta_R in the (10,3) part of Sym^2(C^8), H -> T H + H T^T, <H> = (w/sqrt2) e_nu e_nu^T;
    M3: C^4 (x) C^2 (4,1,2), v -> T v, <v> = (w/sqrt2) e_nu.
    Massive states are identified by generator content (W_R: su2_R only; X: su4 only; Z': mixed)."""
    G8, grp = gens_on_C8()
    couplings = [g4] * 15 + [gL] * 3 + [gR] * 3
    enu = np.zeros(8, complex); enu[6] = 1.0
    if carrier == 'M3':
        v = (w / SQ2) * enu
        tv = [T @ v for T in G8]
    elif carrier == 'M2':
        B103, _ = sym_basis_103()
        to_vec = lambda H: np.array([np.trace(Bk.conj().T @ H) for Bk in B103])
        H0 = (w / SQ2) * np.outer(enu, enu)
        tv = [to_vec(T @ H0 + H0 @ T.T) for T in G8]
    else:
        raise ValueError(carrier)
    M2 = vec_mass_matrix(tv, couplings)
    ev, U = np.linalg.eigh(M2)
    scale = max(1.0, float(ev.max()))
    massless = int(np.sum(ev <= tol * scale))
    kinds = collections.defaultdict(list)
    for k in range(len(ev)):
        if ev[k] <= tol * scale:
            continue
        wv = U[:, k] ** 2
        s4 = sum(wv[i] for i in range(21) if grp[i] == '4')
        sR = sum(wv[i] for i in range(21) if grp[i] == 'R')
        kind = 'W_R' if sR > 1 - 1e-9 else ('X' if s4 > 1 - 1e-9 else 'Zp')
        kinds[kind].append(math.sqrt(ev[k]))
    out = dict(carrier=carrier, w=w, n_massless=massless, n_massive=len(ev) - massless,
               counts={k: len(v) for k, v in kinds.items()}, masses_sorted=np.sqrt(np.clip(np.sort(ev), 0, None)))
    for k in ('W_R', 'X', 'Zp'):
        vals = kinds.get(k, [])
        out['M_' + ('WR' if k == 'W_R' else k)] = float(np.mean(vals)) if vals else float('nan')
        out['spread_' + k] = float(np.ptp(vals)) if vals else float('nan')
    out['ratio_X_WR'] = out['M_X'] / out['M_WR']
    out['ratio_Zp_WR'] = out['M_Zp'] / out['M_WR']
    return out


def heavy_vectors_vs_engine(carrier, g4, gL, gR, mR):
    """K3: explicit masses at the engine's w versus pt_engine.heavy_spectrum ('general' for M2, 'composite' for M3)."""
    cname = 'general' if carrier == 'M2' else 'composite'
    hs = E.heavy_spectrum(g4, gR, 1.0, 1.0, mR, cname)
    ex = heavy_vectors(carrier, g4, gL, gR, hs['w'])
    rel = {k: abs(ex[k] / hs[k] - 1.0) for k in ('M_WR', 'M_X', 'M_Zp')}
    return dict(carrier=carrier, engine={k: hs[k] for k in ('w', 'M_WR', 'M_X', 'M_Zp')}, explicit=ex, rel=rel,
                max_rel=max(rel.values()), n_massless=ex['n_massless'], n_massive=ex['n_massive'])


# ==================================================================================================================
# 6. B4 counterfactual rates (sec. 2 D2, frozen formulas; inputs sec. 0.4)
# ==================================================================================================================
def gamma_p_epi0(C):
    """Gamma(p -> e+ pi0) = [m_p/(32 pi)] (1 - m_pi0^2/m_p^2)^2 W0^2 A_R^2 |C|^2 (GeV), C in GeV^-2."""
    h = HADRONIC
    return h['m_p'] / (32 * PI) * (1 - (h['m_pi0'] / h['m_p']) ** 2) ** 2 * (h['W0'] * h['A_R']) ** 2 * abs(C) ** 2


def tau_p_years(C):
    return HBAR_GEV_S / gamma_p_epi0(C) / YEAR_S


def C_route1(yy, M_S):
    """Route 1: one complex S_R with the F-invariant and the F-violating Yukawa: C = y y'/M_S^2."""
    return yy / M_S ** 2


def C_route2(yy, M_low, Lam):
    """Route 2 at its admissible maximum (th = pi/4, M_1 = M_low, M_2 = Lambda): C = (y y'/2)(1/M_low^2 - 1/Lambda^2)."""
    return yy / 2.0 * (1.0 / M_low ** 2 - 1.0 / Lam ** 2)


def tau_nnbar_s(lam_MM, f, w, M6, ME=None):
    """n-nbar: delta m = lambda_MM w f^3 |<nbar|O|n>| / M_6^6 (GeV), tau = hbar/delta m (s)."""
    ME = HADRONIC['nnbar_ME'] if ME is None else ME
    return HBAR_GEV_S / (lam_MM * w * f ** 3 * ME / M6 ** 6)


# ==================================================================================================================
# 7. scalar-sector helpers re-implemented from NOTES/theory_scalars.py (I_MM, section (E))
# ==================================================================================================================
GENS_C8_R = [np.kron(t, np.eye(2)) for t in T4] + [np.kron(np.eye(4), t) for t in T2]   # su4 + su2_R on C^8
_EPS4 = np.zeros((4, 4, 4, 4))
for _p in itertools.permutations(range(4)):
    _EPS4[_p] = np.linalg.det(np.eye(4)[list(_p)])
_EPS2 = np.array([[0, 1], [-1, 0]], complex)


def imm(H):
    """theory_scalars.py (E), verbatim: I_MM = eps_ijkl eps_mnpq tr2(D_im D_jn D_kp D_lq), D = Delta eps (SU(2)_R),
    H an 8x8 symmetric matrix on C^4 (x) C^2 (index 2 i + a)."""
    h = H.reshape(4, 2, 4, 2)
    D = np.einsum('iamb,bc->imac', h, _EPS2)
    return np.einsum('ijkl,mnpq,imab,jnbc,kpcd,lqda->', _EPS4, _EPS4, D, D, D, D, optimize=True)


def sym_component(i, a, j, b):
    """theory_scalars.comp: the normalised symmetric component (i a)(j b) of Sym^2(C^8)."""
    v1 = np.zeros(8, complex); v1[2 * i + a] = 1
    v2 = np.zeros(8, complex); v2[2 * j + b] = 1
    M = np.outer(v1, v2) + np.outer(v2, v1)
    return M / np.linalg.norm(M)


def imm_vertex_coefficient():
    """theory_scalars.py (E): multilinear coefficient of <nu_R nu_R>(u_R u_R)(d_R d_R)(d_R d_R) [colours 01, 12, 02]
    in I_MM (run2 value 5.6569)."""
    Hs = [sym_component(3, 0, 3, 0), sym_component(0, 0, 1, 0), sym_component(1, 1, 2, 1), sym_component(0, 1, 2, 1)]
    tot = 0
    for signs in itertools.product((1, -1), repeat=4):
        tot += np.prod(signs) * imm(sum(s * Hk for s, Hk in zip(signs, Hs)))
    return abs(tot / (16 * 24) * 24)


def random_group_element_C8(rng):
    """exp(i G), G a random real combination of the su4 + su2_R generators on C^8 (theory_scalars (E) convention);
    acts on Sym^2(C^8) as H -> U H U^T."""
    G = sum(rng.normal() * T for T in GENS_C8_R)
    return scipy.linalg.expm(1j * G)


# ==================================================================================================================
# 8. finite geometry
# ==================================================================================================================
_F2 = None


def import_fst_check2(scratch=None, log=print):
    """Rule 3: import SR/scripts/fst_check2.py unchanged with the working directory set to SR/results/dip_scratch/
    (its last line writes fst_state.npy into the cwd), restored afterwards; its module-level prints are import-time
    output (they go through the tee into the log); the sha256 of the written file is printed; it is never read.
    `scratch` overrides the directory (unit tests only)."""
    global _F2
    if _F2 is not None:
        return _F2
    scratch = SCRATCH if scratch is None else pathlib.Path(scratch)
    scratch.mkdir(parents=True, exist_ok=True)
    already = 'fst_check2' in sys.modules
    cwd = os.getcwd()
    log('--- fst_check2 import (cwd -> %s); import-time output follows ---' % scratch)
    try:
        os.chdir(scratch)
        import fst_check2 as F2
    finally:
        os.chdir(cwd)
    log('--- end of fst_check2 import-time output (cwd restored to %s) ---' % cwd)
    f = scratch / 'fst_state.npy'
    log('fst_state.npy in %s: %s%s' % (scratch, ('sha256 ' + sha256_file(f)) if f.exists() else 'not present',
                                      ' (module was already imported)' if already else ''))
    _F2 = F2
    return F2


# ---- abstract CC basis (re-implemented from NOTES/theory_symmetry.py) ------------------------------------------
SECT = (('p', 'L'), ('p', 'R'), ('a', 'L'), ('a', 'R'))
SECT_NAMES = ('pL', 'pR', 'aL', 'aR')
# chirality signs (chi_+, chi_-) of each sector: chi_+ = +1 particles ("4" sector), chi_- = +1 on L
SECTOR_SIGNS = {'pL': (1, 1), 'pR': (1, -1), 'aL': (-1, 1), 'aR': (-1, -1)}


def abstract_idx(s, chi, c, al):
    """theory_symmetry.idx: sector (s, chi) x colour c (3 = lepton) x weak al (0 = T3 = +1/2)."""
    return SECT.index((s, chi)) * 8 + 2 * c + al


def quat(v):
    """theory_symmetry.quat: (a, b, c, d) -> a 1 + b i sigma3 + c i sigma2 + d i sigma1 (a quaternion)."""
    a, b, c, d = v
    return np.array([[a + 1j * b, c + 1j * d], [-c + 1j * d, a - 1j * b]])


QUAT_BASIS = [quat(v) for v in np.eye(4)]


def abstract_pi_rep(m, qL, qR):
    """theory_symmetry.pi_rep: CC PS bimodule; particles carry q_L / q_R on the weak index, antiparticles carry m on
    the colour index."""
    P = np.zeros((32, 32), complex)
    I4, I2 = np.eye(4), np.eye(2)
    blocks = {('p', 'L'): np.kron(I4, qL), ('p', 'R'): np.kron(I4, qR),
              ('a', 'L'): np.kron(m, I2), ('a', 'R'): np.kron(m, I2)}
    for k, (s, chi) in enumerate(SECT):
        P[8 * k:8 * k + 8, 8 * k:8 * k + 8] = blocks[(s, chi)]
    return P


def _abstract_one_family():
    N = 32
    Jm = np.zeros((N, N))
    for (s, chi) in SECT:
        s2 = 'a' if s == 'p' else 'p'
        for c in range(4):
            for al in range(2):
                Jm[abstract_idx(s2, chi, c, al), abstract_idx(s, chi, c, al)] = 1.0
    sect_of = [SECT[k // 8] for k in range(N)]
    colour = np.array([(k % 8) // 2 for k in range(N)])
    weak = np.array([k % 2 for k in range(N)])
    gam = np.diag([{('p', 'L'): 1, ('p', 'R'): -1, ('a', 'L'): -1, ('a', 'R'): 1}[sect_of[k]] for k in range(N)]
                  ).astype(complex)
    chi_p = np.diag([1.0 if sect_of[k][0] == 'p' else -1.0 for k in range(N)]).astype(complex)
    chi_m = (gam @ chi_p).real.astype(complex)
    Pm = np.zeros((N, N), complex)
    for s in ('p', 'a'):
        for c in range(4):
            for al in range(2):
                Pm[abstract_idx(s, 'R', c, al), abstract_idx(s, 'L', c, al)] = 1
                Pm[abstract_idx(s, 'L', c, al), abstract_idx(s, 'R', c, al)] = 1
    Z4, Z2 = np.zeros((4, 4)), np.zeros((2, 2))
    basis = []
    for r_ in range(4):
        for c_ in range(4):
            for z in (1.0, 1j):
                m = np.zeros((4, 4), complex); m[r_, c_] = z
                basis.append(abstract_pi_rep(m, Z2, Z2))
    basis += [abstract_pi_rep(Z4, q, Z2) for q in QUAT_BASIS]
    basis += [abstract_pi_rep(Z4, Z2, q) for q in QUAT_BASIS]
    Jc = lambda X: Jm @ np.conj(X) @ Jm.T
    su4 = [abstract_pi_rep(T, Z2, Z2) - Jc(abstract_pi_rep(T, Z2, Z2)) for T in T4]
    suL = [abstract_pi_rep(Z4, T, Z2) - Jc(abstract_pi_rep(Z4, T, Z2)) for T in T2]
    suR = [abstract_pi_rep(Z4, Z2, T) - Jc(abstract_pi_rep(Z4, Z2, T)) for T in T2]
    BLc = np.array([1 / 3, 1 / 3, 1 / 3, -1.0])
    sgn = np.array([1.0 if sect_of[k][0] == 'p' else -1.0 for k in range(N)])
    Q_BL = np.diag(sgn * BLc[colour]).astype(complex)
    t3 = np.where(weak == 0, 0.5, -0.5)
    isR = np.array([sect_of[k][1] == 'R' for k in range(N)])
    T3R = np.diag(np.where(isR, sgn * t3, 0.0)).astype(complex)
    T3L = np.diag(np.where(~isR, sgn * t3, 0.0)).astype(complex)
    return dict(name='abstract', C=Jm.astype(complex), gamma=gam, chi_p=chi_p, chi_m=chi_m, P=Pm, basis_AF=basis,
                gens=dict(su4=su4, suL=suL, suR=suR),
                charges=dict(F=chi_p.copy(), PQ=gam.copy(), BL=Q_BL, T3L=T3L, T3R=T3R),
                u_F=lambda b: abstract_pi_rep(np.exp(-1j * b) * np.eye(4), np.eye(2), np.eye(2)),
                pi=abstract_pi_rep, labels=dict(sector=[SECT_NAMES[k // 8] for k in range(N)], colour=colour,
                                                 weak=weak))


def _fst_one_family(F2):
    """One-family data in the fst_check2 basis: J_+ = C o conj (F2.C, rs[+1]), gamma_F = F2.chi, chi_+ = F2.chi_p,
    chi_- = F2.chi_m, pi(A_F) basis F2.basis_AF (40), P = Gamma6 Gamma7 Gamma8 (F2.Gam[6] @ Gam[7] @ Gam[8], as LR.1).
    PS generators (Hermitian): su4 = i x/sqrt2 (x in F2.so6, so that sum T^2 = C2_su4 = 15/8 on the 4), su2_L,R = i x
    (x in F2.suL, F2.suR).  Charges: F = chi_+; PQ = gamma_F; B-L = -(2/3)(h1 + h2 + h3), h_k = -i (1/2) g6[2k]
    g6[2k+1] (x) 1_4 the so(6) Cartan (lepton = the (+++) colour weight: B-L = -1 on particles); T3R, T3L = i x for the
    diagonal elements of F2.suR, F2.suL (their natural sign).  nu_R := the state with chi_+ = +1, chi_- = -1,
    B-L = -1, T3R = +1/2 (IMPLEMENTATION CHOICE of the weight labelling; it matches the abstract basis)."""
    I4 = np.eye(4)
    su4 = [1j * x / SQ2 for x in F2.so6]
    suL = [1j * x for x in F2.suL]
    suR = [1j * x for x in F2.suR]
    h = [-0.5j * np.kron(F2.g6[2 * k] @ F2.g6[2 * k + 1], I4) for k in range(3)]
    Q_BL = -(2.0 / 3.0) * sum(h)

    def diag_gen(lst):
        d = [g for g in lst if np.max(np.abs(g - np.diag(np.diag(g)))) < 1e-12]
        if len(d) != 1:
            raise RuntimeError('fst basis: expected exactly one diagonal su(2) generator, found %d' % len(d))
        return d[0]
    T3R = diag_gen(suR)
    T3L = diag_gen(suL)
    chp = np.real(np.diag(F2.chi_p))
    qbl = np.real(np.diag(Q_BL))
    if not (np.allclose(np.sort(qbl[chp > 0]), [-1.0] * 4 + [1 / 3] * 12, atol=1e-12)
            and np.allclose(np.sort(qbl[chp < 0]), [-1 / 3] * 12 + [1.0] * 4, atol=1e-12)
            and np.max(np.abs(Q_BL - np.diag(np.diag(Q_BL)))) < 1e-14):
        raise RuntimeError('fst basis: B-L operator does not have the expected spectrum')
    return dict(name='fst', C=np.array(F2.C, complex), gamma=np.array(F2.chi, complex),
                chi_p=np.array(F2.chi_p, complex), chi_m=np.array(F2.chi_m, complex),
                P=F2.Gam[6] @ F2.Gam[7] @ F2.Gam[8], basis_AF=[np.array(b, complex) for b in F2.basis_AF],
                gens=dict(su4=su4, suL=suL, suR=suR),
                charges=dict(F=np.array(F2.chi_p, complex), PQ=np.array(F2.chi, complex), BL=Q_BL, T3L=T3L, T3R=T3R),
                u_F=lambda b: F2.pi_CC(np.exp(-1j * b) * np.eye(8), np.eye(4)), pi=F2.pi_CC, labels=None)


_ONE = {}


def one_family(name):
    if name not in _ONE:
        if name == 'abstract':
            _ONE[name] = _abstract_one_family()
        elif name == 'fst':
            if _F2 is None:
                raise RuntimeError('call import_fst_check2() before building the fst geometry')
            _ONE[name] = _fst_one_family(_F2)
        else:
            raise ValueError(name)
    return _ONE[name]


class FiniteGeometry:
    """H_F = S (x) C^{N_f} (index s*nf + f), J = J_S (x) complex conjugation (matrix C (x) 1), pi(A_F) acting
    trivially on the family index (inv_family_menu_check.py convention).  Basis 'fst' (fst_check2) or 'abstract'
    (theory_symmetry).  The menu is the image of the orthogonal projector Pi(X) = (Y + J Y J^-1)/2, Y the Hermitian
    part of (X - gamma_F X gamma_F)/2 (sec. 12 linear-algebra plan); menu elements are stored by the real coordinates
    beta(X) = sqrt2 (Re, Im) of their (gamma=+1, gamma=-1) block, an isometry from Hermitian odd operators to
    R^{2 n+ n-}; the orthonormal menu basis is a sparse matrix Q (dim x 2 n+ n-) with orthonormal rows."""

    def __init__(self, name, nf):
        one = one_family(name)
        self.name, self.nf, self.n = name, nf, 32 * nf
        self.one = one
        I = np.eye(nf)
        k = lambda A: np.kron(A, I)
        self.C = k(one['C'])
        self.Cinv = k(np.linalg.inv(one['C']))
        self.gamma, self.chi_p, self.chi_m, self.P = k(one['gamma']), k(one['chi_p']), k(one['chi_m']), k(one['P'])
        self.basis_AF = np.array([k(b) for b in one['basis_AF']])
        self.gens = {key: [k(g) for g in lst] for key, lst in one['gens'].items()}
        self.charges = {key: k(Q) for key, Q in one['charges'].items()}
        self.family = np.tile(np.arange(nf), 32)
        for nm, A in (('gamma_F', self.gamma), ('chi_+', self.chi_p), ('chi_-', self.chi_m)):
            if np.max(np.abs(A - np.diag(np.diag(A)))) > 0:
                raise RuntimeError('%s is not diagonal in the %s basis' % (nm, name))
        self.gdiag = np.real(np.diag(self.gamma))
        self.cpd = np.real(np.diag(self.chi_p))
        self.cmd = np.real(np.diag(self.chi_m))
        self.Pp = np.where(self.gdiag > 0.5)[0]
        self.Pm = np.where(self.gdiag < -0.5)[0]
        self.npl, self.nmi = len(self.Pp), len(self.Pm)
        self.nb = self.npl * self.nmi
        self.CJm = self.gamma @ self.C                       # J_- = gamma_F J_+ (matrix gamma_F C)
        self.CJm_inv = np.linalg.inv(self.CJm)
        self._menu = None

    # ---- real structures, algebra, symmetries ----
    def J(self, X):
        """J X J^-1 = C conj(X) C^-1 (J_+; X may be a stack (m, n, n))."""
        return self.C @ np.conj(X) @ self.Cinv

    def Jminus(self, X):
        """J_- X J_-^-1 with J_- = gamma_F J_+ (matrix gamma_F C)."""
        return self.CJm @ np.conj(X) @ self.CJm_inv

    def Jvec(self, v):
        return self.C @ np.conj(v)

    def rand_alg(self, rng):
        """Random element of pi(A_F): real N(0,1) combination of the 40 basis elements."""
        return np.tensordot(rng.standard_normal(len(self.basis_AF)), self.basis_AF, axes=1)

    def u_F_alg(self, b):
        """u = (e^{-ib} 1_4, 1, 1) in U(A_F), represented on H_F (S1(b), K9)."""
        return np.kron(self.one['u_F'](b), np.eye(self.nf))

    def Ad(self, u):
        """Ad(u) = u J u J^-1."""
        return u @ self.J(u)

    def U_LR(self, aL, aR):
        """theory_symmetry U(aL, aR): phases (e^{i aL}, e^{i aR}, e^{-i aL}, e^{-i aR}) on (pL, pR, aL, aR)."""
        ph = self.cpd * np.where(self.cmd > 0, aL, aR)
        return np.diag(np.exp(1j * ph))

    def U_F(self, b):
        """U_F(b) = U(b, b) = exp(i b chi_+)."""
        return np.diag(np.exp(1j * b * self.cpd))

    def U_PQ(self, g):
        """U_PQ(g) = U(g, -g) = exp(i g gamma_F)."""
        return np.diag(np.exp(1j * g * self.gdiag))

    def U_fam(self, theta=1.0, family=0):
        """K13(a): e^{i theta} on the particle states of `family`, e^{-i theta} on their J-images, 1 elsewhere."""
        ph = np.where(self.family == family, theta * self.cpd, 0.0)
        return np.diag(np.exp(1j * ph))

    def sector_mask(self, sector):
        cp, cm = SECTOR_SIGNS[sector]
        return (self.cpd * cp > 0.5) & (self.cmd * cm > 0.5)

    def block(self, X, target, source):
        """Block (target <- source) of X, sectors 'pL', 'pR', 'aL', 'aR' (fixed by chi_+ and chi_-)."""
        return X[np.ix_(np.where(self.sector_mask(target))[0], np.where(self.sector_mask(source))[0])]

    def nu_R_vector(self):
        """One-family nu_R particle state: chi_+ = +1, chi_- = -1, B-L = -1, T3R = +1/2 (unique)."""
        one = self.one
        cp, cm = np.real(np.diag(one['chi_p'])), np.real(np.diag(one['chi_m']))
        bl, t3 = np.real(np.diag(one['charges']['BL'])), np.real(np.diag(one['charges']['T3R']))
        idx = np.where((cp > 0.5) & (cm < -0.5) & (np.abs(bl + 1) < 1e-9) & (np.abs(t3 - 0.5) < 1e-9))[0]
        if len(idx) != 1:
            raise RuntimeError('nu_R state not unique in the %s basis: %s' % (self.name, idx))
        e = np.zeros(32, complex)
        e[idx[0]] = 1.0
        return e

    def d5_block(self, F=None, hermitian=True):
        """The D5 (nu_R nu_R, Majorana-right) block with e = nu_R and F symmetric nf x nf (default 1).
        hermitian=True: kron(|J e><e|, F) + h.c. (odd, Hermitian, J-real: a menu element);
        hermitian=False: the block A = kron(|J e><e|, F) alone (aR <- pR), the object whose charges S1(g) prints
        (operator_charge(Q, A) = Q(J e) - Q(e); the h.c. part carries the opposite charge)."""
        F = np.eye(self.nf) if F is None else np.asarray(F)
        e = self.nu_R_vector()
        Je = self.one['C'] @ np.conj(e)
        A = np.kron(np.outer(Je, e.conj()), F)
        return A + A.conj().T if hermitian else A

    # ---- the menu projector Pi and its orthonormal basis ----
    def herm(self, X):
        return 0.5 * (X + np.conj(np.swapaxes(X, -1, -2)))

    def menu_pi(self, X):
        """Pi(X) = (Y + J Y J^-1)/2, Y = Hermitian part of (X - gamma_F X gamma_F)/2 (gamma_F diagonal)."""
        g = self.gdiag
        Y = 0.5 * (X - g[:, None] * X * g[None, :])
        Y = self.herm(Y)
        return 0.5 * (Y + self.J(Y))

    def menu_trace(self, batch=256):
        """Sec. 12: the menu dimension as the trace of Pi over the odd elementary basis (E_rc and i E_rc for every
        (r, c) with gamma_F(r) = -gamma_F(c)), <e, Pi(e)> = Re Tr(e^dag Pi(e))."""
        rs = np.concatenate([np.repeat(self.Pp, self.nmi), np.repeat(self.Pm, self.npl)])
        cs = np.concatenate([np.tile(self.Pm, self.npl), np.tile(self.Pp, self.nmi)])
        tot = 0.0
        for unit in (1.0, 1j):
            for i0 in range(0, len(rs), batch):
                r, c = rs[i0:i0 + batch], cs[i0:i0 + batch]
                m = len(r)
                X = np.zeros((m, self.n, self.n), complex)
                X[np.arange(m), r, c] = unit
                Y = self.menu_pi(X)
                tot += float(np.sum(np.real(np.conj(unit) * Y[np.arange(m), r, c])))
        return tot

    def beta(self, X):
        """Real coordinates of the Hermitian odd part of X: sqrt2 (Re, Im) of B = (X_{+-} + X_{-+}^dag)/2
        (shape (2 n+ n-,) or (m, 2 n+ n-))."""
        Xpm = X[..., self.Pp[:, None], self.Pm[None, :]]
        Xmp = X[..., self.Pm[:, None], self.Pp[None, :]]
        B = 0.5 * (Xpm + np.conj(np.swapaxes(Xmp, -1, -2)))
        flat = B.reshape(B.shape[:-2] + (self.nb,))
        return SQ2 * np.concatenate([flat.real, flat.imag], axis=-1)

    def from_beta(self, b):
        """Inverse of beta on Hermitian odd operators: iota(b) = [[0, B], [B^dag, 0]]/sqrt2."""
        b = np.asarray(b)
        single = (b.ndim == 1)
        b = np.atleast_2d(b)
        B = (b[:, :self.nb] + 1j * b[:, self.nb:]).reshape(len(b), self.npl, self.nmi) / SQ2
        X = np.zeros((len(b), self.n, self.n), complex)
        X[:, self.Pp[:, None], self.Pm[None, :]] = B
        X[:, self.Pm[:, None], self.Pp[None, :]] = np.conj(np.swapaxes(B, -1, -2))
        return X[0] if single else X

    def build_menu(self, log=None, batch=256, drop=1e-14):
        """Orthonormal menu basis (once per basis and N_f).  The matrix P_B of Pi on beta-space is built column by
        column by applying menu_pi to iota(e_k) for every (+,-)-block elementary coordinate e_k; entries below `drop`
        are discarded (their maximum is recorded); P_B splits into small connected components (C is monomial in both
        bases), each diagonalised exactly; the eigenvectors of eigenvalue 1 are the rows of Q.  Diagnostics:
        symmetry and idempotency of P_B, max |lambda (1 - lambda)|, orthonormality of Q, trace of P_B, and the literal
        trace of Pi over the odd elementary basis (menu_trace)."""
        if self._menu is not None:
            return self._menu
        t0 = time.time()
        Dn = 2 * self.nb
        rows, cols, vals = [], [], []
        maxdrop = 0.0
        for k0 in range(0, Dn, batch):
            ks = np.arange(k0, min(k0 + batch, Dn))
            m = len(ks)
            unit = np.where(ks < self.nb, 1.0 + 0j, 1j)
            kk = ks % self.nb
            i, j = kk // self.nmi, kk % self.nmi
            r, c = self.Pp[i], self.Pm[j]
            X = np.zeros((m, self.n, self.n), complex)
            X[np.arange(m), r, c] = unit / SQ2
            X[np.arange(m), c, r] = np.conj(unit) / SQ2
            bcol = self.beta(self.menu_pi(X))                   # (m, Dn): column ks of P_B
            big = np.abs(bcol) > drop
            if (~big).any():
                maxdrop = max(maxdrop, float(np.max(np.abs(bcol[~big]))))
            ii, jj = np.nonzero(big)
            rows.append(jj); cols.append(ks[ii]); vals.append(bcol[ii, jj])
        rows, cols, vals = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
        PB = scipy.sparse.csr_matrix((vals, (rows, cols)), shape=(Dn, Dn))
        sym_err = float(abs(PB - PB.T).max()) if PB.nnz else 0.0
        idem_err = float(abs(PB @ PB - PB).max()) if PB.nnz else 0.0
        trPB = float(PB.diagonal().sum())
        ncomp, lab = scipy.sparse.csgraph.connected_components(abs(PB) + abs(PB.T), directed=False)
        order = np.argsort(lab, kind='stable')
        bounds = np.flatnonzero(np.diff(lab[order])) + 1
        comps = np.split(order, bounds)
        qr, qc, qv = [], [], []
        nrow, lam_err, maxcomp = 0, 0.0, 0
        PBd = PB.toarray()
        bysize = collections.defaultdict(list)
        for idx in comps:
            bysize[len(idx)].append(idx)
        for L in sorted(bysize):                      # components of equal size diagonalised as one stack
            maxcomp = max(maxcomp, L)
            I = np.array(bysize[L])                   # (ncomp_L, L)
            Pc = PBd[I[:, :, None], I[:, None, :]]
            Pc = 0.5 * (Pc + np.swapaxes(Pc, 1, 2))
            lam, V = np.linalg.eigh(Pc)
            lam_err = max(lam_err, float(np.max(np.abs(lam * (1 - lam)))))
            for ci in range(len(I)):
                for t in np.where(lam[ci] > 0.5)[0]:
                    v = V[ci, :, t]
                    nz = np.abs(v) > 1e-15
                    qr.append(np.full(int(nz.sum()), nrow)); qc.append(I[ci][nz]); qv.append(v[nz])
                    nrow += 1
        del PBd
        Q = scipy.sparse.csr_matrix((np.concatenate(qv), (np.concatenate(qr), np.concatenate(qc))), shape=(nrow, Dn))
        orth = float(abs(Q @ Q.T - scipy.sparse.identity(nrow)).max())
        tr_lit = self.menu_trace(batch)
        self._menu = dict(Q=Q, dim=nrow, trace_Pi_odd=tr_lit, trace_PB=trPB, sym_err=sym_err, idem_err=idem_err,
                          eig_err=lam_err, orth_err=orth, max_dropped=maxdrop, components=int(ncomp),
                          largest_component=int(maxcomp), seconds=time.time() - t0)
        if log:
            log('menu %s N_f = %d: dim = %d ; trace of Pi over the odd elementary basis = %.10f ; tr P_B = %.10f ; '
                'P_B symmetric %.1e, idempotent %.1e ; max|lambda(1-lambda)| %.1e ; Q orthonormal %.1e ; max dropped '
                '%.1e ; %d components (largest %d) [%.1f s]'
                % (self.name, self.nf, nrow, tr_lit, trPB, sym_err, idem_err, lam_err, orth, maxdrop, ncomp, maxcomp,
                   self._menu['seconds']))
        return self._menu

    @property
    def Q(self):
        return self.build_menu()['Q']

    @property
    def dim(self):
        return self.build_menu()['dim']

    def coords(self, X):
        """Menu coordinates of the orthogonal projection of X onto the menu ((dim,) or (m, dim))."""
        b = self.beta(X)
        return (self.Q @ b.T).T

    def from_coords(self, z):
        """Menu element(s) with coordinates z ((dim,) -> (n, n); (m, dim) -> (m, n, n))."""
        z = np.asarray(z, float)
        return self.from_beta((self.Q.T @ z.T).T)

    def menu_residual(self, X):
        """Relative projection residual ||X - Proj_menu(X)|| / ||X|| (S1(c), K11(c)); stacks give an array."""
        X = np.asarray(X)
        single = (X.ndim == 2)
        X3 = X[None] if single else X
        b = self.beta(X3)
        HO = self.from_beta(b)
        rest2 = np.sum(np.abs(X3 - HO) ** 2, axis=(1, 2))
        bp = (self.Q.T @ (self.Q @ b.T)).T
        diff2 = np.sum((b - bp) ** 2, axis=1)
        nrm2 = np.sum(np.abs(X3) ** 2, axis=(1, 2))
        r = np.sqrt((rest2 + diff2) / np.where(nrm2 > 0, nrm2, 1.0))
        return float(r[0]) if single else r

    def random_menu_element(self, rng):
        """Gaussian N(0,1) coordinates in the orthonormal menu basis."""
        return self.from_coords(rng.standard_normal(self.dim))

    # ---- Lorentzian menu of the repaired datum (J_-, gamma_F): gamma_F x (Euclidean menu) ----
    def lorentzian_basis(self):
        return self.gamma @ self.from_coords(np.eye(self.dim))

    def lorentzian_residual(self, Y):
        """Residual of Y outside gamma_F x (menu) = menu residual of gamma_F Y (gamma_F unitary)."""
        return self.menu_residual(self.gamma @ Y)

    def lorentzian_checks(self):
        """S1(c): each basis element of gamma_F x (menu) is odd, J_- -real, gamma_F-Krein-self-adjoint; real dim."""
        L = self.lorentzian_basis()
        g = self.gamma
        nrm = np.sqrt(np.sum(np.abs(L) ** 2, axis=(1, 2)))
        odd = np.max(np.sqrt(np.sum(np.abs(g @ L + L @ g) ** 2, axis=(1, 2))) / nrm)
        jre = np.max(np.sqrt(np.sum(np.abs(self.Jminus(L) - L) ** 2, axis=(1, 2))) / nrm)
        kre = np.max(np.sqrt(np.sum(np.abs(g @ np.conj(np.swapaxes(L, -1, -2)) @ g - L) ** 2, axis=(1, 2))) / nrm)
        A = np.concatenate([L.real.reshape(len(L), -1), L.imag.reshape(len(L), -1)], axis=1)
        s = np.linalg.svd(A, compute_uv=False)
        rank = int(np.sum(s > 1e-10 * s[0]))
        return dict(odd=float(odd), J_minus_real=float(jre), krein_self_adjoint=float(kre), real_dim=rank,
                    n_elements=len(L))

    # ---- S1(i): inner-fluctuation spans in menu coordinates ----
    def S_map(self, X):
        """S(X) = X_sa + J X_sa J^-1, X_sa = (X + X^dag)/2."""
        Xsa = self.herm(X)
        return Xsa + self.J(Xsa)

    def v1_coords(self, D, log=None):
        """V1 generators: S(a [D, b]) for a, b over the real basis of pi(A_F) (a outer, b inner; 1600 for 40
        elements), in menu coordinates; also the largest projection residual of a generator (<= 1e-10 required)."""
        A = self.basis_AF
        Db = D @ A - A @ D                           # stack over b of [D, b] = D b - b D
        rows, res = [], 0.0
        for i in range(len(A)):
            S = self.S_map(A[i] @ Db)
            rows.append(self.coords(S))
            res = max(res, float(np.max(self.menu_residual(S))))
        return np.vstack(rows), res

    def v2_coords(self, D, V1Q, nsamp, rng, batch=200):
        """Second-order generators S((J a J^-1)[A, J b J^-1]) for `nsamp` random A in V1 (N(0,1) coefficients in the
        orthonormal V1 basis V1Q, dim x r1) and random a, b in the basis of pi(A_F) (uniform indices).
        IMPLEMENTATION CHOICE: draws in blocks of 200 samples: the coefficient block (m x r1), then the a indices,
        then the b indices."""
        JA = self.J(self.basis_AF)
        rows, res = [], 0.0
        r1 = V1Q.shape[1]
        for k0 in range(0, nsamp, batch):
            m = min(batch, nsamp - k0)
            z = rng.standard_normal((m, r1))
            ia = rng.integers(0, len(JA), m)
            ib = rng.integers(0, len(JA), m)
            A = self.from_coords(z @ V1Q.T)
            Jb = JA[ib]
            S = self.S_map(JA[ia] @ (A @ Jb - Jb @ A))
            rows.append(self.coords(S))
            res = max(res, float(np.max(self.menu_residual(S))))
        return np.vstack(rows), res

    def conj_basis(self, U, Qc, batch=128):
        """U V U^dag for the span V with orthonormal menu-coordinate basis Qc (dim x r), represented by U applied to
        the basis (sec. 12: no new SVD).  Returns (Qc' (dim x r), largest out-of-menu residual of U q U^dag)."""
        Qb = self.Q.T @ Qc                           # (Dn x r) beta coordinates
        if np.max(np.abs(U - np.diag(np.diag(U)))) == 0:
            u = np.diag(U)
            ph = (u[self.Pp][:, None] * np.conj(u[self.Pm])[None, :]).ravel()
            B = (Qb[:self.nb] + 1j * Qb[self.nb:]) * ph[:, None]
            bp = np.concatenate([B.real, B.imag], axis=0)
            Qp = self.Q @ bp
            back = self.Q.T @ Qp
            res = float(np.max(np.linalg.norm(bp - back, axis=0))) if Qc.shape[1] else 0.0
            return Qp, res
        out, res = [], 0.0
        Ud = U.conj().T
        for k0 in range(0, Qc.shape[1], batch):
            X = self.from_beta(Qb[:, k0:k0 + batch].T)
            Y = U @ X @ Ud
            out.append(self.coords(Y).T)
            res = max(res, float(np.max(self.menu_residual(Y))))
        return (np.hstack(out) if out else np.zeros((self.dim, 0))), res

    def casimir_compression(self, gens, Qc, batch=64):
        """Compression Qc^T C Qc of the Casimir super-operator C(X) = sum_a [G_a, [G_a, X]] onto the span of Qc
        (orthonormal menu coordinates, dim x r); symmetrised.  Exact Casimir values only on G_PS-invariant spans."""
        cols = []
        for k0 in range(0, Qc.shape[1], batch):
            X = self.from_coords(Qc[:, k0:k0 + batch].T)
            acc = np.zeros_like(X)
            for G in gens:
                C1 = G @ X - X @ G
                acc += G @ C1 - C1 @ G
            cols.append(self.coords(acc).T)
        M = Qc.T @ np.hstack(cols)
        return 0.5 * (M + M.T)

    def menu_isotypic(self, log=None, tol=1e-6):
        """Isotypic decomposition of the whole menu under G_PS: joint eigenspaces of the three Casimir super-operators
        (su4, su2_L, su2_R), found from the generic combination C4 + sqrt2 CL + sqrt3 CR.  Returns a dict
        (C4, CL, CR) -> orthonormal coordinate basis (dim x d); e.g. (0, 3/4, 3/4) = (1,2,2), (4, 3/4, 3/4) = (15,2,2),
        (5/2, 0, 0) = (6,1,1), (9/2, 0, 2) = (10,1,3), (9/2, 2, 0) = (10,3,1).  Cached."""
        if getattr(self, '_iso', None) is not None:
            return self._iso
        t0 = time.time()
        I = np.eye(self.dim)
        Ms = [self.casimir_compression(self.gens[k], I) for k in ('su4', 'suL', 'suR')]
        lam, V = np.linalg.eigh(Ms[0] + SQ2 * Ms[1] + math.sqrt(3.0) * Ms[2])
        groups = collections.OrderedDict()
        start = 0
        for i in range(1, len(lam) + 1):
            if i == len(lam) or lam[i] - lam[i - 1] > tol:
                Vg = V[:, start:i]
                key = tuple(float(np.round(np.mean(np.diag(Vg.T @ M @ Vg)), 6)) for M in Ms)
                spread = max(float(np.max(np.abs(Vg.T @ M @ Vg - np.mean(np.diag(Vg.T @ M @ Vg)) * np.eye(i - start))))
                             for M in Ms)
                if key in groups:
                    groups[key] = np.hstack([groups[key], Vg])
                else:
                    groups[key] = Vg
                if spread > 1e-8:
                    raise RuntimeError('menu_isotypic: Casimirs not simultaneously diagonal (spread %.1e)' % spread)
                start = i
        self._iso = dict(groups)
        if log:
            log('menu %s N_f = %d isotypic components (C2_su4, C2_L, C2_R): dims %s [%.1f s]'
                % (self.name, self.nf, {k: v.shape[1] for k, v in self._iso.items()}, time.time() - t0))
        return self._iso

    def irrep_components(self, X):
        """Norms of the projections of X onto the isotypic components of the menu (menu_isotypic)."""
        z = self.coords(X)
        return {k: float(np.linalg.norm(V.T @ z)) for k, V in self.menu_isotypic().items()}

    @staticmethod
    def span_residual(X, mats):
        """Relative residual of X outside the real span of the matrices `mats` (least squares), e.g. to show that
        charges['BL'] lies in the su4 generators (S1(g): B-L from the su(4) generator diag(1,1,1,-3)/3)."""
        A = np.array([np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats]).T
        v = np.concatenate([X.real.ravel(), X.imag.ravel()])
        c, *_ = np.linalg.lstsq(A, v, rcond=None)
        return float(np.linalg.norm(A @ c - v) / max(np.linalg.norm(v), 1e-300))

    def fam_block(self, X, a, b):
        """Family block (a, b) of X (index s*nf + f; inv_family_menu_check.fam_block)."""
        return X[a::self.nf, b::self.nf]

    def family_parts(self, X):
        """Family-symmetric and family-antisymmetric parts of X (inv_family_menu_check K3 convention)."""
        nf = self.nf
        E1 = lambda a, b: np.eye(nf)[:, [a]] @ np.eye(nf)[[b], :]
        S = sum(np.kron((self.fam_block(X, a, b) + self.fam_block(X, b, a)) / 2, E1(a, b))
                for a in range(nf) for b in range(nf))
        A = sum(np.kron((self.fam_block(X, a, b) - self.fam_block(X, b, a)) / 2, E1(a, b))
                for a in range(nf) for b in range(nf))
        return S, A


_GEOM = {}


def make_geometry(name, nf, log=None, build_menu=True):
    """Cached FiniteGeometry(name, nf) with its orthonormal menu basis (built once per basis and N_f)."""
    key = (name, nf)
    if key not in _GEOM:
        _GEOM[key] = FiniteGeometry(name, nf)
    g = _GEOM[key]
    if build_menu:
        g.build_menu(log=log)
    return g


def operator_charge(Q, X):
    """Charge q of X under the diagonal charge operator Q acting by commutator ([Q, X] = q X): least-squares q and the
    relative residual ||[Q, X] - q X|| / ||X||."""
    Cm = Q @ X - X @ Q
    nx = float(np.real(np.vdot(X, X)))
    q = float(np.real(np.vdot(X, Cm))) / nx
    return q, float(np.linalg.norm(Cm - q * X) / math.sqrt(nx))


def rel_res(A, B):
    """||A - B|| / max(||B||, 1e-300) (Frobenius)."""
    return float(np.linalg.norm(A - B) / max(np.linalg.norm(B), 1e-300))


# ---- spans, ranks, principal angles (S1(i), K13) ----
RANK_CUT = 1e-10          # singular values above 1e-10 x the largest
RANK_GAP = 1e4            # required gap at the cut


def span_info(rows):
    """Numerical rank of the real span of the generator rows (m x dim): singular values above 1e-10 x the largest;
    gap = s_r / s_{r+1} (infinite if no singular value lies below the cut); orthonormal basis Q (dim x r)."""
    rows = np.asarray(rows, float)
    U, s, Vt = scipy.linalg.svd(rows, full_matrices=False, lapack_driver='gesdd')
    if len(s) == 0 or s[0] == 0:
        return dict(rank=0, gap=float('inf'), sv=s, Q=np.zeros((rows.shape[1], 0)), s_last=None, s_next=None)
    r = int(np.sum(s > RANK_CUT * s[0]))
    gap = float(s[r - 1] / s[r]) if r < len(s) and s[r] > 0 else float('inf')
    return dict(rank=r, gap=gap, sv=s, Q=Vt[:r].T.copy(), s_last=float(s[r - 1]),
                s_next=(float(s[r]) if r < len(s) else None), s_max=float(s[0]), n_rows=rows.shape[0])


def principal_angle_residual(Q, Qp):
    """Sine of the largest principal angle: largest singular value of (1 - Q Q^T) Q' (Q, Q' orthonormal columns)."""
    if Qp.shape[1] == 0:
        return 0.0
    R = Qp - Q @ (Q.T @ Qp)
    return float(np.linalg.svd(R, compute_uv=False)[0])


def vector_outside(Q, v):
    """Norm of the component of v outside span(Q) divided by the norm of v."""
    nv = np.linalg.norm(v)
    if nv == 0:
        return 0.0
    return float(np.linalg.norm(v - Q @ (Q.T @ v)) / nv)


def covariance_residual(geom, D, V2Q, U):
    """S1(i) U-covariance: (U D U^dag - D) in V2 (vector residual) and U V2 U^dag = V2 (principal-angle residual).
    IMPLEMENTATION CHOICE: the residual compared with the tolerances is the larger of the two."""
    dD = U @ D @ U.conj().T - D
    nd = float(np.linalg.norm(dD))
    vres = vector_outside(V2Q, geom.coords(dD)) if nd > 0 else 0.0
    dD_out = geom.menu_residual(dD) if nd > 0 else 0.0
    Qp, qres = geom.conj_basis(U, V2Q)
    ang = principal_angle_residual(V2Q, Qp)
    return dict(residual=max(vres, ang), vector=vres, subspace=ang, dD_norm=nd, dD_out_of_menu=dD_out,
                basis_out_of_menu=qres)


def pq_label(res):
    """S1(i): PQ-CLOSED iff residual <= 1e-9, PQ-OPEN iff > 1e-3, UNDECIDED otherwise."""
    return 'PQ-CLOSED' if res <= 1e-9 else ('PQ-OPEN' if res > 1e-3 else 'UNDECIDED')


def rank_rule(*infos, r_base=None, r_ext=None):
    """S1(i) rank rule: decided iff every span's gap at the cut is >= 1e4 and rank(V2) is unchanged by the +500
    samples (r_base, r_ext).  Returns (decided, reasons)."""
    reasons = []
    for inf in infos:
        if inf['gap'] < RANK_GAP:
            reasons.append('gap %.3g < 1e4 at rank %d' % (inf['gap'], inf['rank']))
    if r_base is not None and r_ext is not None and r_base != r_ext:
        reasons.append('rank changed %d -> %d with +500 samples' % (r_base, r_ext))
    return (len(reasons) == 0), reasons


# ---- CC-ansatz D_F in the abstract basis ----
T15_COLOUR = np.diag([1.0, 1.0, 1.0, -3.0]) / (2 * math.sqrt(6.0))
E_UP, E_DN = np.diag([1.0, 0.0]), np.diag([0.0, 1.0])


def cc_dirac_block(Yu, Yd, Y15u=None, Y15d=None, colour15=T15_COLOUR):
    """Dirac block K (pR <- pL, 8 nf x 8 nf, index (2c + al) nf + f) of the CC ansatz: (1,2,2) part 1_colour (x)
    [E_up (x) Y_u + E_dn (x) Y_d] plus (15,2,2) parts colour15 (x) [E_up (x) Y15u + E_dn (x) Y15d].
    IMPLEMENTATION CHOICE: the (15,2,2) family matrices sit on the colour direction T15 = diag(1,1,1,-3)/(2 sqrt6)
    (the colour singlet of the 15, the B-L generator; sec. 2 D3), the only SU(3)_c-invariant (15,2,2) vacuum direction."""
    I4 = np.eye(4)
    K = np.kron(np.kron(I4, E_UP), Yu) + np.kron(np.kron(I4, E_DN), Yd)
    if Y15u is not None:
        K = K + np.kron(np.kron(colour15, E_UP), Y15u)
    if Y15d is not None:
        K = K + np.kron(np.kron(colour15, E_DN), Y15d)
    return K


def cc_majorana_block(F, c=None, r=None):
    """Majorana block T H T^T (x) F with H = (c x r)(c x r)^T on C^4 (x) C^2_R: kron(outer(z, z), F), z = c (x) r;
    default the nu_R line (c = lepton colour e_3, r = T3R = +1/2 e_0)."""
    c = np.eye(4)[3] if c is None else np.asarray(c)
    r = np.eye(2)[0] if r is None else np.asarray(r)
    z = np.kron(c, r)
    return np.kron(np.outer(z, z), F)


def cc_dirac_operator(geom, K=None, MR=None, ML=None):
    """Abstract basis only: D_F with Dirac block K (pR <- pL), Majorana-R block MR (aR <- pR, symmetric) and
    Majorana-L block ML (aL <- pL, symmetric), their Hermitian conjugates and the J-images (aR <- aL: conj K).
    Odd, Hermitian, J-real by construction."""
    if geom.name != 'abstract':
        raise ValueError('cc_dirac_operator is defined in the abstract basis')
    n8 = 8 * geom.nf
    sl = {nm: slice(k * n8, (k + 1) * n8) for k, nm in enumerate(SECT_NAMES)}
    D = np.zeros((geom.n, geom.n), complex)
    if K is not None:
        D[sl['pR'], sl['pL']] = K
        D[sl['pL'], sl['pR']] = K.conj().T
        D[sl['aR'], sl['aL']] = K.conj()
        D[sl['aL'], sl['aR']] = K.T
    if MR is not None:
        D[sl['aR'], sl['pR']] = MR
        D[sl['pR'], sl['aR']] = MR.conj().T
    if ML is not None:
        D[sl['aL'], sl['pL']] = ML
        D[sl['pL'], sl['aL']] = ML.conj().T
    return D


def arena_operator(geom, phi, w=1.0):
    """K10: the one-family arena of RS prop:doublet in the abstract basis: colour-universal Dirac block 1_4 (x) phi
    (phi in M_2(C), pR <- pL) and the Majorana block H = w e_nu e_nu^T (aR <- pR)."""
    if geom.nf != 1:
        raise ValueError('arena_operator is one-family')
    return cc_dirac_operator(geom, K=np.kron(np.eye(4), phi), MR=w * cc_majorana_block(np.eye(1)))


def spectral_invariants(D, kmax=4):
    """Tr D^{2k} (k = 1..kmax) and Tr exp(-D^2) (from the eigenvalues of the Hermitian D)."""
    ev = np.linalg.eigvalsh(0.5 * (D + D.conj().T))
    return dict(**{'TrD%d' % (2 * k): float(np.sum(ev ** (2 * k))) for k in range(1, kmax + 1)},
                Tr_exp=float(np.sum(np.exp(-ev ** 2))))


def _rand_herm(rng, nf):
    A = rng.standard_normal((nf, nf)) + 1j * rng.standard_normal((nf, nf))
    return 0.5 * (A + A.conj().T)


def _rand_cplx(rng, nf):
    return rng.standard_normal((nf, nf)) + 1j * rng.standard_normal((nf, nf))


def _rand_csym(rng, nf):
    B = rng.standard_normal((nf, nf)) + 1j * rng.standard_normal((nf, nf))
    return 0.5 * (B + B.T)


def s1i_datum(geom, rng, kind):
    """S1(i) data in the CC ansatz (abstract basis): (P) random Hermitian Y_u, Y_d, Y15u, Y15d; (noP) random complex
    non-Hermitian ones; both with a random rank-3 complex symmetric F on the nu_R line only (one-sided vacuum).
    IMPLEMENTATION CHOICE: 'entries O(1)' = real and imaginary parts N(0,1), Hermitian = (A + A^dag)/2, symmetric
    F = (B + B^T)/2; draw order Y_u, Y_d, Y15u, Y15d, F."""
    nf = geom.nf
    mk = _rand_herm if kind == 'P' else _rand_cplx
    Yu, Yd, Y15u, Y15d = mk(rng, nf), mk(rng, nf), mk(rng, nf), mk(rng, nf)
    F = _rand_csym(rng, nf)
    K = cc_dirac_block(Yu, Yd, Y15u, Y15d)
    D = cc_dirac_operator(geom, K=K, MR=cc_majorana_block(F))
    vec = lambda M: np.concatenate([M.real.ravel(), M.imag.ravel()])
    indep = int(np.linalg.matrix_rank(np.array([vec(Yu), vec(Yd)]), tol=1e-10))
    sF = np.linalg.svd(F, compute_uv=False)
    return dict(kind=kind, Yu=Yu, Yd=Yd, Y15u=Y15u, Y15d=Y15d, F=F, D=D, rank_YuYd=indep,
                rank_F=int(np.sum(sF > 1e-10 * sF[0])), sv_F=sF)


def s1i_spaces(geom, D, rng, n2=2000, nextra=500, log=None, tag=''):
    """V1, V2 (V1 + n2 second-order samples) and the +nextra rank check, all in menu coordinates, with the projection
    residuals of the generators and the rank rule inputs."""
    t0 = time.time()
    v1, res1 = geom.v1_coords(D)
    i1 = span_info(v1)
    s2, res2 = geom.v2_coords(D, i1['Q'], n2, rng)
    i2 = span_info(np.vstack([v1, s2]))
    s3, res3 = geom.v2_coords(D, i1['Q'], nextra, rng)
    i3 = span_info(np.vstack([v1, s2, s3]))
    decided, why = rank_rule(i1, i2, i3, r_base=i2['rank'], r_ext=i3['rank'])
    out = dict(V1=i1, V2=i2, V2ext=i3, gen_residual=max(res1, res2, res3), decided=decided, undecided_reasons=why,
               seconds=time.time() - t0)
    if log:
        log('  S1(i) %s: rank V1 = %d (gap %.3g), rank V2 = %d (gap %.3g), rank V2 + %d = %d (gap %.3g); generator '
            'projection residual %.1e ; rank rule %s %s [%.0f s]'
            % (tag, i1['rank'], i1['gap'], i2['rank'], i2['gap'], nextra, i3['rank'], i3['gap'], out['gen_residual'],
               'DECIDED' if decided else 'UNDECIDED', why, out['seconds']))
    return out


def s1i_main(geom, seed=SEED_S1I, n2=2000, nextra=500, kinds=('P', 'noP'), log=print):
    """S1(i) main data in a fixed draw order so that K13(a) (dip_controls) and S1(i) (dip_structure) obtain the same
    (P) datum and V2: rng = default_rng(20260928); datum (P); datum (noP); V2 samples of (P) (n2, then nextra);
    V2 samples of (noP).  `kinds` must be ('P',) or ('P', 'noP')."""
    log('S1(i) main data: abstract basis N_f = %d' % geom.nf)
    rng = make_rng(seed=seed, log=log)
    dat = {'P': s1i_datum(geom, rng, 'P'), 'noP': s1i_datum(geom, rng, 'noP')}
    out = {}
    for kind in ('P', 'noP'):
        if kind not in kinds:
            break
        d = dat[kind]
        log('  datum (%s): rank(Y_u, Y_d) = %d ; rank F = %d ; sv F = %s' % (kind, d['rank_YuYd'], d['rank_F'],
                                                                         np.round(d['sv_F'], 4)))
        sp = s1i_spaces(geom, d['D'], rng, n2, nextra, log, tag='(%s)' % kind)
        out[kind] = dict(datum=d, **sp)
    return out


# ==================================================================================================================
# 9. commutant_dim (re-implemented from restatement_paper/checks/restatement_checks3.py l.13-55, nf parameterised)
# ==================================================================================================================
_COMM = {}


def _comm_objects(nf):
    if nf in _COMM:
        return _COMM[nf]
    T1 = np.zeros((16, 8))
    for I in range(4):
        for a in range(2):
            T1[4 * I + 2 + a, 2 * I + a] = 1.0
    T = np.kron(T1, np.eye(nf))                       # (colour x slot) x family  <-  (colour x right) x family

    def quat_(a, b):
        return np.array([[a, -np.conj(b)], [b, np.conj(a)]])

    def pi(m, qL, qR):
        slots = np.zeros((4, 4), complex)
        slots[0:2, 0:2] = qL
        slots[2:4, 2:4] = qR
        top = np.kron(np.kron(np.eye(4), slots), np.eye(nf))
        bot = np.kron(np.kron(m, np.eye(4)), np.eye(nf))
        Z = np.zeros_like(top)
        return np.block([[top, Z], [Z, bot]])
    basis = []
    for r_ in range(4):
        for c_ in range(4):
            for z in (1.0, 1j):
                m = np.zeros((4, 4), complex); m[r_, c_] = z
                basis.append((m, np.zeros((2, 2)), np.zeros((2, 2))))
    qs = [quat_(1, 0), quat_(1j, 0), quat_(0, 1), quat_(0, 1j)]
    basis += [(np.zeros((4, 4)), q, np.zeros((2, 2))) for q in qs]
    basis += [(np.zeros((4, 4)), np.zeros((2, 2)), q) for q in qs]
    Ps = [pi(m, qL, qR) for (m, qL, qR) in basis]
    _COMM[nf] = (T, Ps)
    return _COMM[nf]


def commutant_dim(H, nf):
    """restatement_checks3.commutant_dim with nf parameterised: H in Sym^2(C^8 (x) C^nf) (index (2I+a) nf + f),
    D_E0(H) = [[0, M], [M^dag, 0]], M = T H T^T; real dimension of {a in A_F : [D_E0, pi(a)] = 0} as the number of
    singular values below 1e-9 max(1, s0) of the matrix of vec([D, pi(b)]) over the 40 basis elements."""
    T, Ps = _comm_objects(nf)
    M = T @ H @ T.T
    Z = np.zeros_like(M)
    D = np.block([[Z, M], [M.conj().T, Z]])
    cols = []
    for P in Ps:
        C = D @ P - P @ D
        cols.append(np.concatenate([C.real.ravel(), C.imag.ravel()]))
    s = np.linalg.svd(np.array(cols).T, compute_uv=False)
    return int((s < 1e-9 * max(1.0, s[0])).sum())


# ==================================================================================================================
# 10. S3(d): tree-level theta-bar in the light-doublet reduction (units w = 1)
# ==================================================================================================================
S3D_SHIFT = np.diag([1.0, 1.0, 0.0, 0.0])       # the Tr(Phi^dag Phi) mass: common shift of the (1,1), (2,2) entries


def s3d_struct(e12='real', e13='complex', e24='complex', alpha2=False, yukawa='hermitian', label=''):
    """Entry structure of the 4 x 4 doublet mass matrix (doublets H1, H2 of Phi, H3, H4 of Sigma): each of the (1,2),
    (1,3), (2,4) entries 'real' (uniform [-0.3, 0.3]), 'complex' (real and imaginary parts uniform [-0.3, 0.3]) or
    'zero'; alpha2 adds a complex alpha_2-type term (re, im uniform [-0.3, 0.3]) to (1,2) (K11(d)); all other
    off-diagonal entries zero (PQ); Yukawas 'hermitian' (P) or 'general' (K11(a))."""
    return dict(e12=e12, e13=e13, e24=e24, alpha2=bool(alpha2), yukawa=yukawa, label=label)


def s3d_struct_from_s3c(real12, fill13, fill24, real13, real24, label='from S3(c)'):
    """Parametrisation of S3(d) from S3(c): an entry is real iff every operator that fills it is mapped by P to its
    own conjugate (or is Hermitian), complex otherwise; an entry filled by no certified operator is zero."""
    kind = lambda fill, real: 'zero' if not fill else ('real' if real else 'complex')
    return s3d_struct(e12=('real' if real12 else 'complex'), e13=kind(fill13, real13), e24=kind(fill24, real24),
                      label=label)


# the expected S3(c) outcome (STRUCTURE-CERTIFIED: soft (1,2) real, O_1/O_2 (1,3), (2,4) complex); the scripts must
# build the actual struct from their S3(c) record with s3d_struct_from_s3c
S3D_EXPECTED_PQ = s3d_struct('real', 'complex', 'complex', label='PQ-CLOSED / V-PQ (expected S3(c))')
S3D_REAL_BY_HAND = s3d_struct('real', 'real', 'real', label='(1,3), (2,4) real by hand (recorded)')
S3D_SIGMA_DECOUPLED = s3d_struct('real', 'zero', 'zero', label='Sigma decoupled (recorded)')
S3D_K11A = s3d_struct('real', 'real', 'real', yukawa='general', label='K11(a) non-Hermitian Yukawas, M^2 real')
S3D_K11D = s3d_struct('real', 'real', 'real', alpha2=True, label='K11(d) real Phi-Sigma + complex alpha_2 (1,2)')
S3D_K11E = s3d_struct('real', 'real', 'real', label='K11(e) every off-diagonal entry real')


def _entry(rng, kind):
    if kind == 'zero':
        return 0.0
    re = rng.uniform(-0.3, 0.3)
    if kind == 'real':
        return re
    return re + 1j * rng.uniform(-0.3, 0.3)


def s3d_matrix(rng, struct):
    """One draw of M^2 (before tuning): diagonal uniform [0.2, 1.2]; then (1,2), [alpha_2], (1,3), (2,4) as `struct`.
    Draw order: 4 diagonal values, (1,2) re [im], alpha_2 re im, (1,3) re [im], (2,4) re [im]."""
    M = np.zeros((4, 4), complex)
    M[np.arange(4), np.arange(4)] = rng.uniform(0.2, 1.2, 4)

    def put(i, j, v):
        M[i, j] += v
        M[j, i] += np.conj(v)
    put(0, 1, _entry(rng, struct['e12']))
    if struct['alpha2']:
        put(0, 1, rng.uniform(-0.3, 0.3) + 1j * rng.uniform(-0.3, 0.3))
    put(0, 2, _entry(rng, struct['e13']))
    put(1, 3, _entry(rng, struct['e24']))
    return M


def s3d_tune(M, steps=200):
    """Declared input (ii): the Tr(Phi^dag Phi) mass (common shift s of the (1,1), (2,2) entries) by 200 bisection
    steps on [-5, 5] so that the smallest eigenvalue of M^2 - s diag(1,1,0,0) is zero.  Returns (result, reason):
    reason (redraw) if there is no root in [-5, 5], the second eigenvalue is below 0.01, or |M^2 c| > 1e-12.
    The light doublet c is the normalised null vector; overall phase fixed so that its largest component is real and
    positive (IMPLEMENTATION CHOICE; an overall hypercharge phase drops out of theta-bar)."""
    f = lambda s: np.linalg.eigvalsh(M - s * S3D_SHIFT)[0]
    lo, hi = -5.0, 5.0
    if f(lo) < 0 or f(hi) > 0:
        return None, 'no root in [-5, 5]'
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    Mt = M - lo * S3D_SHIFT
    ev, V = np.linalg.eigh(Mt)
    if ev[1] < 0.01:
        return None, 'second eigenvalue below 0.01'
    c = V[:, 0]
    res = float(np.linalg.norm(Mt @ c))
    if res > 1e-12:
        return None, 'null-vector residual > 1e-12'
    c = c * np.exp(-1j * np.angle(c[np.argmax(np.abs(c))]))
    return dict(c=c, shift=lo, ev=ev, null_residual=res), None


def _rand_herm_uniform(rng):
    """3x3 Hermitian with diagonal real parts and off-diagonal real and imaginary parts uniform in [-1, 1]
    (IMPLEMENTATION CHOICE: 'entries uniform in [-1, 1] in real and imaginary parts (antisymmetric imaginary parts
    included)' read literally for the independent entries)."""
    A = rng.uniform(-1, 1, (3, 3))
    B = rng.uniform(-1, 1, (3, 3))
    Au, Bu = np.triu(A, 1), np.triu(B, 1)
    return Au + Au.T + np.diag(np.diag(A)) + 1j * (Bu - Bu.T)


def _rand_general_uniform(rng):
    return rng.uniform(-1, 1, (3, 3)) + 1j * rng.uniform(-1, 1, (3, 3))


def s3d_theta(c, Ys):
    """theta-bar = arg det(M_u M_d), M_u = (Y_u c1* + Y_d c2* + Y15u c3* + Y15d c4*)/2,
    M_d = (Y_u c2 + Y_d c1 + Y15u c4 + Y15d c3)/2; d = min(|theta|, |pi - |theta||)."""
    Yu, Yd, Y15u, Y15d = Ys
    h1, h2, h3, h4 = c
    Mu = (Yu * np.conj(h1) + Yd * np.conj(h2) + Y15u * np.conj(h3) + Y15d * np.conj(h4)) / 2
    Md = (Yu * h2 + Yd * h1 + Y15u * h4 + Y15d * h3) / 2
    th = float(np.angle(np.linalg.det(Mu) * np.linalg.det(Md)))
    return th, min(abs(th), abs(PI - abs(th)))


def s3d_label(d):
    """S3(d): HOLDS iff d <= 1e-10 in every sample; FAILS iff d > 1e-6 in at least one sample; UNDECIDED otherwise."""
    d = np.asarray(d)
    if np.all(d <= 1e-10):
        return 'HOLDS'
    if np.any(d > 1e-6):
        return 'FAILS'
    return 'UNDECIDED'


def s3d_run(struct, rng, nsamp=2000, max_redraws=10 ** 6, log=None):
    """S3(d) (and K11 variants): nsamp samples of (tuned M^2, Yukawas); Yukawas drawn after an accepted M^2 in the
    order Y_u, Y_d, Y15u, Y15d.  Returns the d distribution, the redraw counts, the label and the recorded
    fractions (above 1e-6, above 1e-3, at pi: |theta| > pi/2 (IMPLEMENTATION CHOICE))."""
    t0 = time.time()
    mk = _rand_herm_uniform if struct['yukawa'] == 'hermitian' else _rand_general_uniform
    ds, ths, nres = [], [], []
    redraws = collections.Counter()
    for _ in range(nsamp):
        while True:
            t, why = s3d_tune(s3d_matrix(rng, struct))
            if t is not None:
                break
            redraws[why] += 1
            if sum(redraws.values()) > max_redraws:
                raise RuntimeError('S3(d): too many redraws')
        Ys = [mk(rng) for _ in range(4)]
        th, d = s3d_theta(t['c'], Ys)
        ths.append(th); ds.append(d); nres.append(t['null_residual'])
    d = np.array(ds)
    th = np.array(ths)
    out = dict(struct=struct, n=nsamp, label=s3d_label(d), d=d, d_max=float(d.max()), d_median=float(np.median(d)),
               d_quantiles={q: float(np.quantile(d, q)) for q in (0.01, 0.1, 0.5, 0.9, 0.99)},
               frac_gt_1e6=float(np.mean(d > 1e-6)), frac_gt_1e3=float(np.mean(d > 1e-3)),
               frac_gt_1e10=float(np.mean(d > 1e-10)), frac_at_pi=float(np.mean(np.abs(th) > PI / 2)),
               max_null_residual=float(max(nres)), redraws=dict(redraws), redraw_total=int(sum(redraws.values())),
               seconds=time.time() - t0)
    if log:
        log('  S3(d) %-52s n = %d: max d = %.2e, median %.2e, frac d > 1e-6 = %.4f, frac > 1e-3 = %.4f, at pi %.3f, '
            'max |M^2 c| = %.1e, redraws %d %s -> %s' % (struct['label'], nsamp, out['d_max'], out['d_median'],
                                                        out['frac_gt_1e6'], out['frac_gt_1e3'], out['frac_at_pi'],
                                                        out['max_null_residual'], out['redraw_total'], dict(redraws),
                                                        out['label']))
    return out
