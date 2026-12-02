"""tss_common.py -- Test S: superselected D5 in the spectral cone reading (W_B holonomy sector on L(3,1)).

Protocol: SR/RESULTS_2026-09-30_testS_superselected_D5.md (created by the author from the draft
SR/notes/test_s_2026-09-30/protocol_draft_v1.txt).  Every script computes the sha256 of the protocol prefix (raw bytes up
to and including the marker line) and aborts unless it equals EXPECTED_SHA.  EXPECTED_SHA = 'TO_BE_FROZEN' refuses every
real run; development runs are guarded by environment switches:
  TSS_DRY=1   dry run: the protocol hash is reported, not enforced; outputs go to SR/notes/test_s_2026-09-30/dry/ and
              never into SR/results.  A real run writes into SR/results only.
  TSS_SYNTH=1 (tss_run.py only, and only together with TSS_DRY=1; tss_run.py refuses TSS_DRY without TSS_SYNTH):
              synthetic heavy spectra, synthetic SM couplings, synthetic pins and a synthetic holonomy for S-lin and the
              P_U card, so that no physical sigma, mu_*, S-lin or P_U quantity is produced before the freeze.

Nothing runs at import time except the sys.path set-up (vendored numpy/scipy/mpmath first) and the environment pins.

Declared setting (protocol sec. 0.3, round-1 F4): V, the kinetic metric and the internal gradient come from one bulk density
c4 [Tr (D_M D_F)^2 + Tr D_F^4] - c2 Tr D_F^2 on M^4 x K (a bulk finite triple carrying the family matrix G_fam); no
brane-localised X terms; the brane families' Majorana masses are the values at the brane.  Round-1 fixes (referee_r1.txt
F1-F16): comparison sets by reading (F1, F2), labels A and B and the generation W_R mass (F3), loaders with count and
record checks (F5), controls LA and S2A (F5, F6), flag exclusions (F7), R8 with g_R at m_WR (F9), card rows == [3] (F12).
Test BAU-L v3 (its referee round 1: the sign of the doublet type II depends on the X-parity, which the construction does
not fix): set (a) = the strict passes of the cone cards L-II, L-II-U, L-II-Y (X-parity P, vt < 0) and L-II+ (X-parity
P o Z2^L, vt > 0) plus card F-L's strict_L rows, each entry tagged with its X-parity; labels on the parity subsets are
recorded.  TSS_SYNTH_EMPTY_A=1 (with TSS_DRY=1 TSS_SYNTH=1, tss_run.py only) reads the synthetic record with no strict
pass (set (b) decides), to exercise that branch before the freeze.  Test BAU-L v4 (its referee round 2): L-II's union is
L-II + L-II-U + L-II-Y; set (a) is read from verdict['L-II union']['strict_records'] and verdict['L-II+']['strict_records']
(tagged by card), checked against the jobs' strict passes, plus card F-L's strict_L rows.  Referee round 2: the Test
BAU-L prefix is pinned (BAUL_PREFIX_SHA, recomputed by C0 from Test BAU-L's protocol file); control LA also runs the loader
on a pinned record written by the frozen Test BAU-L code; TSS_SYNTH_R8_FAIL=1 (synthetic tss_run.py runs only) forces the
R8 table check, whose failure writes the record and gives "Test S: INCOMPLETE (R8 table)".

COPIED CODE (not imported; provenance and sha256 of the source are pinned in INPUT_PINS and checked by control C0):
  - the one-family Hessian model (V = c4 Tr D^4 - c2 Tr D^2, G = Tr (dD)^2, 40 real coordinates): scripts/phh_run.py
    (functions tilde .. gauge_vectors, unchanged logic; phh_run.py runs and writes at import, so it is not imported);
  - the three-family cone model (H = composite(X) (x) G_fam): notes/outside_dynamics_2026-09-30/S2_scratch/s2_explore.py
    part C;
  - the two-loop gauge running (general Machacek-Vaughn coefficients, SM inputs of Buttazzo et al. at M_t as re-typed
    there, the G_3221 contents, the SM -> G_3221 matching): notes/kk_repair_2026-09-27/working/quotient_running.py;
  - the Test BAU pass predicate (strict = passes and HIERARCHICAL and not TUNED): scripts/bau_common.py passes();
  - the Wilson-line weight scan: notes/topology_2026-09-25/working/topo_projection_scan.py (fields, weight,
    analyse_holonomy, scan_holonomies);
  - the SO(4) Gelfand-Tsetlin branching and Hodge recursion: notes/kk_repair_2026-09-27/working/quotient_spectrum.py
    (branch_so4, P3, coexact), restricted to S^3;
  - the Cl(10) Jordan-Wigner block: scripts/qs_U_purity.py (qs_U_purity.py rewrites its record at import) and
    notes/outside_dynamics_2026-09-30/S5_scratch/s5_checks.py block B (invariant forms, purity).
"""
import sys
import os
import pathlib

_SCRIPTS = pathlib.Path(__file__).resolve().parent
_DEPS = _SCRIPTS / '_deps'
if str(_DEPS) not in sys.path:
    sys.path.insert(0, str(_DEPS))
if 'numpy' in sys.modules:
    _npf = os.path.normcase(os.path.abspath(str(getattr(sys.modules['numpy'], '__file__', ''))))
    if not _npf.startswith(os.path.normcase(str(_DEPS))):
        raise ImportError('tss_common: numpy imported before the _deps path was set (%s)' % _npf)
ENV_PINS = dict(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
for _k, _v in ENV_PINS.items():
    os.environ[_k] = _v
sys.dont_write_bytecode = True


def _no_power_throttling():
    """Opt this process out of Windows execution-speed power throttling (copied from scripts/bau_common.py)."""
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
import argparse  # noqa: E402
import platform  # noqa: E402
import traceback  # noqa: E402
from fractions import Fraction as Fr  # noqa: E402
from functools import reduce  # noqa: E402
import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.optimize import brentq, minimize  # noqa: E402
from scipy.linalg import null_space  # noqa: E402
import mpmath as mp  # noqa: E402

PI = math.pi

# ======================================================================================================================
# 1. constants, pins, switches
# ======================================================================================================================
SR = _SCRIPTS.parent
PROTOCOL = SR / 'RESULTS_2026-09-30_testS_superselected_D5.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'dcc2a728550243b07841246c53ef789eca727adfbaea9d8612c15aad2f766d71'
RESULTS = SR / 'results'
NOTES = SR / "studies/test_s_2026-09-30"
DRY_DIR = NOTES / 'dry'
DRY = os.environ.get('TSS_DRY') == '1'
SYNTH = os.environ.get('TSS_SYNTH') == '1'
SYNTH_EMPTY_A = os.environ.get('TSS_SYNTH_EMPTY_A') == '1'   # tss_run.py synthetic runs only: the empty-set-(a) record
SYNTH_R8_FAIL = os.environ.get('TSS_SYNTH_R8_FAIL') == '1'   # tss_run.py synthetic runs only: force the R8 table check
OUT = DRY_DIR if DRY else RESULTS
RUNTIME = dict(python='3.12.14', numpy='2.5.3', scipy='1.18.1', mpmath='1.3.0')

# ---- frozen numbers (protocol sec. 1; derivations in SR/notes/test_s_2026-09-30/pins_S0.txt) -------------------------
CHAT4 = 0.5                                  # S0.1: c4 in the physical normalisation of G (K = 1/2 G): exactly 1/2
K_A7 = 8.0                                   # S0.2: spectral equality sum_i (M_Ni/M_WR)^2 = 1/(2 c4 g^2) = 8 (g = g_spec)
K_A7_BRIEF = 16.0                            # the design brief's value (mixed carrier conventions; recorded variant)
Y_CEIL = math.sqrt(4.0 * PI)                 # L2: Majorana ceiling y_M,3 <= sqrt(4 pi)
MARGIN = 0.3                                 # S0.4
SIGMA_HI = 1.0 / (1.0 - MARGIN) ** 2         # 2.0408...
SIGMA_LO = 1.0 / (1.0 + MARGIN) ** 2         # 0.5917...
LAMBDA1 = dict(L31=3.0, S1=1.0 / 9.0, S5Z3=5.0)
T_K = 0.632944031532                         # S0.3: declared bulk content on L(3,1), zeta (DR-like) scheme
T_K_SCALAR = 0.631760542951                  # scalar towers only (scoping value; recorded variant)
T_K_S1 = 0.826993343133                      # S^1, scalar towers, 3 sqrt3/(2 pi) (recorded variant)
T_K_S5 = 0.566280050503                      # S^5/Z3, scalar towers (recorded variant)
DB0 = -11.5                                  # zero-mode (b3 - b~) of the declared EFT above m_WR (G_3221 + Phi + chi_L,R)
CAP = 1.876547346944294e14                   # Test BAU physical cap f_max w (DIP B3; BAU-L brief)
M_R_GEN = 4.5179895474961920e13              # the W_R mass at which every comparison set was generated (Test BAU m_R)
DELTA_MS = 3.0 / (12.0 * PI)                 # 1/(4 pi): C(SU3)/(12 pi) = (3/2) C(SU2_R)/(12 pi), sec. 1.3 of the protocol
MATCHINGS = ('MSbar', 'tree')                # primary first
PRIMARY_MATCHING = 'MSbar'
R_THR = 6.00e-10 / 6.12e-10                  # Test BAU (copied from bau_common: ETA_FLOOR / ETA_OBS)
TUNE = 10.0                                  # Test BAU TUNED threshold (copied from bau_common)

# ---- synthetic development values (TSS_SYNTH only; never used in a real run) -----------------------------------------
SYNTH_SM_SCALE = (1.035, 0.972, 1.046)      # multiplies (g1, g2, g3) at M_t
SYNTH_PINS = dict(CHAT4=0.61, T_K=0.71, K_A7=11.0)
SYNTH_CAP = 6.0e12
SYNTH_SEED = 20260930777
SYNTH_M_R_GEN = 8.0e11                       # synthetic generation W_R mass (label B development and control S2A (f))
SYNTH_BAUL_PREFIX = '5' * 64                 # prefix field of the synthetic Test BAU-L-format records (control LA)
SYNTH_BAUL_PATTERN = 'SYNTHETIC_tss_baul_format_run%d.json'   # their file name (distinct from Test BAU-L's records)

# ---- input pins (sha256; control C0) -----------------------------------------------------------------------------
INPUT_PINS = {
    'results/bau_run_run1.json': 'bac736816bc79ae52d68735c11b1d58250c82f95a0a2cf911837d21cd82df886',
    'results/bau_sign_run_run1.json': 'f7aa7064ab284dde56ff42a79890525230159e7379b0c320c1bd22d57f4a3636',
    'results/dt1_run.json': 'eb3f5dc81b6de71b8f394f8c880cf4e86ecfe0e2d9de85518a86c7a89d231df0',
    'results/phh_run.json': 'a04ddbee1c6f11beacc3ff5d74603bef319d6f8fba5831c74308ec3fd031f928',
    'RESULTS_2026-09-27_physical_hierarchy_hessian.md': '0f01eeaa16d15c3489af5c0a4d05fd8f8f9d4050f5418e4df2ede2d4c13fe249',
    'studies/kk_repair_2026-09-27/working/quotient_running_output.txt':
        '35439d848878328af46234588151b417491a1c0d2ce6234bd60f465e935a4138',
    'studies/outside_dynamics_2026-09-30/S2_scratch/s2_explore_output.txt':
        '184b531b7907f1d17b22b197d7a504cc05109b3b5e6679dc77ec77fb33760ca3',
    'studies/topology_2026-09-25/working/topo_projection_scan_run1_output.txt':
        'c3b625b49bfca123c93f6938028c8932bd63a23901398e5d8b06e783cc81d034',
    # sources of the copied code (provenance)
    'scripts/phh_run.py': '34deaea3322983bb3adcaa3bc6c7323eb5b2b2635a626c222a7923228537564a',
    'studies/kk_repair_2026-09-27/working/quotient_running.py':
        'e3b42a917988928a06a8ad22e09eaaade4b831ed88d1fe8d767fa8d2a173cd30',
    'studies/outside_dynamics_2026-09-30/S2_scratch/s2_explore.py':
        '799c2b3957a2220f980907e1b42ac43488ec2a0171577abafb4d867efab8cdf1',
    'scripts/qs_U_purity.py': '8e343dbbab67ba47d7eff3cf6c998723b2d8b3042ea58953ad50908f5cce0fa0',
    'studies/outside_dynamics_2026-09-30/S5_scratch/s5_checks.py':
        '4b110b22a1faf16a470b98ccbba2ac4cfafefd759953ef7396a37428fcdd570f',
    'studies/topology_2026-09-25/working/topo_projection_scan.py':
        'dca621544a00291583e923426b91b046c69d00c1f34ee9149a60b530100d76a1',
    'studies/kk_repair_2026-09-27/working/quotient_spectrum.py':
        '5e9561d4f5098757454f773ebfb5460a37339046b63749733bbc47e28b50b12b',
    'scripts/bau_common.py': '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da',
    # a synthetic record written by the frozen Test BAU-L code in its dry mode (control LA; not physics)
    'studies/test_bau_l_2026-09-30/dry/baul_run_run5.json': '30122b6d4028b49cb0bfcf715c3f0c02192ecc4c8f0e8e1479625b64f96ca919',
}
BAU_PREFIX_SHA = '2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63'
BAUS_PREFIX_SHA = '9fc88b12ac6b9d6c140edfc8e97d7fcb758fc0b6dd6b52351ea39a71229d55e9'
BAUL_PREFIX_SHA = '1ac71075bad30068f79052ccf57fb20816e229fb743f3dc32881ce1a071df50f'   # Test BAU-L's frozen prefix
PROTOCOL_L = SR / 'RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md'    # C0 recomputes its prefix (one marker)
BAUL_PATTERN = 'baul_run_run%d.json'
BAUL_DRY_RECORD = 'studies/test_bau_l_2026-09-30/dry/baul_run_run5.json'      # written by the frozen baul_run.py (LA)
BAUL_RUN_PY_FROZEN = '506ed950ab17985bfbb6df55888493cb8c97bd2cc1803d9657cf9e94a9142e46'
# set (a) is read from SR/results/baul_run_run<N>.json, N = the first complete Test BAU-L run under its frozen prefix
# (tss_run.py --baul-run N, default 1; N is recorded)
BAUL_CONE_CARDS = (('L-II', 'P'), ('L-II-U', 'P'), ('L-II-Y', 'P'), ('L-II+', 'PZ'))   # Test BAU-L v3: (card, X-parity)
BAUL_EXCLUDED_CARDS = ('V3-L', 'V4-L', 'V-capG', 'V6-L')    # variants, and option 1's content (V6-L): never read
BAUL_HISTORIES = ('H1', 'H2')
BAUL_CARD_KEYS = tuple('%s|%s' % (c, h) for c, _ in BAUL_CONE_CARDS for h in BAUL_HISTORIES)
BAUL_VERDICT_KEYS = ('L-II union', 'L-II+', 'doublet content')
BAUL_UNION_CARDS = ('L-II', 'L-II-U', 'L-II-Y')             # Test BAU-L v4: L-II's label is over this union
BAUL_RECORD_SOURCES = (('L-II union', BAUL_UNION_CARDS, 'P'), ('L-II+', ('L-II+',), 'PZ'))   # verdict item, cards, parity
PARITY_NAMES = {'P': 'X-parity P', 'PZ': 'X-parity P o Z2^L'}
PARITY_SIGN = {'P': -1, 'PZ': +1}                # the sign of vt under each X-parity declaration (Test BAU-L sec. 1.2)
BAU_CARD_KEYS = ('T0-P(real)|H1', 'T0-P(real)|H2')
BAUS_JOB_PREFIXES = ('S|', 'S-profile bin ')

_PIN_LOG = {}


# ======================================================================================================================
# 2. logging, hashing, records, start-up, gates
# ======================================================================================================================
def ascii_safe(s):
    return str(s).encode('ascii', 'replace').decode('ascii')


def say(*a):
    print(ascii_safe(' '.join(str(x) for x in a)), flush=True)


def hdr(title):
    say('\n' + '=' * 118)
    say(title)
    say('=' * 118)


class _Tee:
    def __init__(self, *streams):
        self.streams = streams

    def write(self, s):
        s = ascii_safe(s)
        for st in self.streams:
            st.write(s)
        return len(s)

    def flush(self):
        for st in self.streams:
            st.flush()


def sha256_file(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def prefix_hash():
    """(sha256 of the raw bytes up to and including the marker line, marker count); (None, 0) if the file is absent."""
    if not PROTOCOL.exists():
        return None, 0
    data = PROTOCOL.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    i = data.index(MARKER) + len(MARKER)
    return hashlib.sha256(data[:i]).hexdigest(), n


def baul_prefix_hash():
    """(sha256 of Test BAU-L's protocol prefix, marker count), the same rule as prefix_hash() (C0 compares it with
    BAUL_PREFIX_SHA)."""
    if not PROTOCOL_L.exists():
        return None, 0
    data = PROTOCOL_L.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    return hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest(), n


def pin_file(rel, expected=None):
    """sha256 of an input file (relative to SR); records it; returns (sha, ok)."""
    p = SR / rel
    sha = sha256_file(p) if p.exists() else None
    ok = (sha is not None) and (expected is None or sha == expected)
    _PIN_LOG[rel] = dict(sha256=sha, expected=expected, ok=bool(ok))
    return sha, ok


def pin_log():
    return dict(_PIN_LOG)


def runtime_versions():
    v = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__, mpmath=mp.__version__)
    ok = all(v[k] == RUNTIME[k] for k in RUNTIME)
    return dict(versions=v, expected=RUNTIME, ok=bool(ok), executable=sys.executable,
                numpy_file=np.__file__, env=dict((k, os.environ.get(k)) for k in ENV_PINS))


def abort(msg, code=2):
    say('ABORT: ' + msg)
    sys.exit(code)


def guard_switches(script):
    if SYNTH and not DRY:
        abort('TSS_SYNTH=1 needs TSS_DRY=1', 5)
    if script == 'run' and DRY and not SYNTH:
        abort('tss_run.py: TSS_DRY=1 needs TSS_SYNTH=1 (a dry run of the decisive stage must be synthetic)', 5)
    if script != 'run' and SYNTH:
        abort('TSS_SYNTH=1 is used by tss_run.py only', 5)
    if SYNTH_EMPTY_A and not (SYNTH and script == 'run'):
        abort('TSS_SYNTH_EMPTY_A=1 needs tss_run.py with TSS_DRY=1 TSS_SYNTH=1', 5)
    if SYNTH_R8_FAIL and not (SYNTH and script == 'run'):
        abort('TSS_SYNTH_R8_FAIL=1 needs tss_run.py with TSS_DRY=1 TSS_SYNTH=1', 5)


def _guard_out_path(p):
    p = pathlib.Path(p).resolve()
    if DRY and str(p).startswith(str(RESULTS.resolve())):
        abort('dry run refuses to write into SR/results: %s' % p, 5)
    if not DRY and not str(p).startswith(str(RESULTS.resolve())):
        abort('a real run writes into SR/results only: %s' % p, 5)
    return p


class RunContext:
    def __init__(self, name, run, log_path):
        self.name, self.run, self.log_path = name, run, log_path
        self.t0 = time.time()
        self.record = dict(name=name, run=run, dry=DRY, synthetic=SYNTH)

    def elapsed(self):
        return time.time() - self.t0


def startup(name, script_file, argv=None):
    """Parse --run N; guard switches; open the log (never overwritten); check the prefix hash (enforced in a real run)."""
    guard_switches(name)
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:] if argv is None else argv)
    run = args.run
    if not DRY:                                    # refuse before any file is created in SR/results
        h0, n0 = prefix_hash()
        if EXPECTED_SHA == 'TO_BE_FROZEN':
            print('ABORT: EXPECTED_SHA is TO_BE_FROZEN: a real run is refused before the freeze (no file written)', flush=True)
            sys.exit(2)
        if n0 != 1 or h0 != EXPECTED_SHA:
            print('ABORT: frozen prefix hash %s (markers %d) differs from %s (no file written)' % (h0, n0, EXPECTED_SHA),
                  flush=True)
            sys.exit(2)
    OUT.mkdir(parents=True, exist_ok=True)
    log_path = _guard_out_path(OUT / ('tss_%s_run%d_output.txt' % (name, run)))
    if log_path.exists():
        print('ABORT: %s exists; failed runs are kept: rerun with a new --run N' % log_path, flush=True)
        sys.exit(3)
    fh = open(log_path, 'w', encoding='ascii', errors='replace', newline='\n', buffering=1)
    sys.stdout = _Tee(sys.__stdout__, fh)
    sys.stderr = _Tee(sys.__stderr__, fh)
    hdr('Test S -- tss_%s.py -- run %d -- started %s -- %s' % (
        name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
        'DRY RUN (TSS_DRY=1%s)' % (', TSS_SYNTH=1: SYNTHETIC, NOT PHYSICS' if SYNTH else '') if DRY else 'REAL RUN'))
    say('log: %s' % log_path)
    say('python %s (%s) ; power throttling of this process off: %s' % (platform.python_version(), sys.executable,
                                                                        POWER_THROTTLING_OFF))
    h, n = prefix_hash()
    say('protocol: %s' % PROTOCOL.name)
    say('frozen_prefix_sha256 = %s (marker occurrences %d) ; EXPECTED_SHA = %s' % (h, n, EXPECTED_SHA))
    if not DRY:
        if EXPECTED_SHA == 'TO_BE_FROZEN':
            abort('EXPECTED_SHA is TO_BE_FROZEN: a real run is refused before the freeze')
        if n != 1 or h != EXPECTED_SHA:
            abort('frozen prefix hash mismatch or marker not unique')
        say('frozen_prefix_check = PASS')
    else:
        say('frozen_prefix_check = NOT ENFORCED (dry run)')
    shas = {}
    for f in (pathlib.Path(script_file).resolve(), pathlib.Path(__file__).resolve()):
        shas[f.name] = sha256_file(f)
        say('source_sha256 %s = %s' % (f.name, shas[f.name]))
    rv = runtime_versions()
    say('runtime %s (expected %s) -> %s' % (rv['versions'], RUNTIME, 'MATCH' if rv['ok'] else 'MISMATCH'))
    ctx = RunContext(name, run, log_path)
    ctx.record.update(frozen_prefix_sha256=h, expected_sha=EXPECTED_SHA, source_sha256=shas, runtime=rv)
    return ctx


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (complex, np.complexfloating)):
        return {'re': _jsonable(float(o.real)), 'im': _jsonable(float(o.imag))}
    if isinstance(o, np.floating):
        return _jsonable(float(o))
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, mp.mpf):
        return _jsonable(float(o))
    if isinstance(o, Fr):
        return str(o)
    if isinstance(o, float) and not math.isfinite(o):
        return str(o)
    if isinstance(o, (bool, int, float, str)) or o is None:
        return o
    return str(o)


def write_json(ctx, obj):
    rec = dict(ctx.record)
    rec.update(obj)
    rec['elapsed_s'] = ctx.elapsed()
    rec['written'] = time.strftime('%Y-%m-%d %H:%M:%S')
    rec['input_pins'] = pin_log()
    txt = json.dumps(_jsonable(rec), indent=1)
    paths = [_guard_out_path(OUT / ('tss_%s.json' % ctx.name)), _guard_out_path(OUT / ('tss_%s_run%d.json' % (ctx.name, ctx.run)))]
    for p in paths:
        p.write_text(txt, encoding='ascii', errors='replace')
    say('JSON written: %s' % ', '.join(str(p) for p in paths))
    return paths


CONTROL_NAMES = ('C0', 'P1', 'P2', 'P3', 'K1', 'K2', 'K3', 'K4', 'T2', 'T5', 'T6', 'R1', 'R2', 'R3', 'R4', 'LA', 'S2A')
STRUCTURAL_NAMES = ('T1', 'T3', 'T4')


def require_controls(run):
    p = OUT / 'tss_controls.json'
    if not p.exists():
        abort('%s not found: run tss_controls.py --run %d first' % (p, run))
    rec = json.loads(p.read_text(encoding='ascii'))
    if rec.get('run') != run:
        abort('tss_controls.json records run %s, not %d' % (rec.get('run'), run))
    h, n = prefix_hash()
    if not DRY and rec.get('frozen_prefix_sha256') != EXPECTED_SHA:
        abort('tss_controls.json was written under another frozen prefix (%s)' % rec.get('frozen_prefix_sha256'))
    if DRY and rec.get('dry') is not True:
        abort('a dry run needs a dry controls record')
    ctrl = rec.get('controls', {})
    failed = [k for k in CONTROL_NAMES if ctrl.get(k, {}).get('pass') is not True]
    say('control gate (run %d): all_pass = %s ; failed/missing = %s' % (run, rec.get('all_pass'), failed))
    if rec.get('all_pass') is not True or failed:
        abort('a control failed or is missing: Test S: INCONCLUSIVE (controls)')
    return rec


def guarded(name, store):
    """Run fn in a crash-protected block; store[name] = dict(pass=..., ...)."""
    def deco(fn):
        def run(*a, **k):
            hdr(name)
            t0 = time.time()
            try:
                res = fn(*a, **k)
                if not isinstance(res, dict):
                    res = dict(pass_=bool(res))
            except Exception:
                traceback.print_exc(file=sys.stdout)
                res = dict(pass_=False, crashed=True)
            res['seconds'] = time.time() - t0
            ok = bool(res.get('pass_'))
            res['pass'] = ok
            store[name.split()[0]] = res
            say('-> %s: %s (%.1f s)' % (name.split()[0], 'PASS' if ok else ('CRASH' if res.get('crashed') else 'FAIL'),
                                         res['seconds']))
            return res
        return run
    return deco


def check(tag, cond, detail=''):
    say(('  [PASS] ' if cond else '  [FAIL] ') + tag + (('   ' + detail) if detail else ''))
    return bool(cond)


# ======================================================================================================================
# 3. the one-family Hessian model (COPIED from scripts/phh_run.py, unchanged logic) and the three-family model
#    (COPIED from notes/outside_dynamics_2026-09-30/S2_scratch/s2_explore.py part C)
# ======================================================================================================================
QB = [np.eye(2, dtype=complex), np.diag([1j, -1j]), np.array([[0, 1], [-1, 0]], complex),
      np.array([[0, 1j], [1j, 0]], complex)]
QB2 = QB[2]
Pu = np.array([[1, 0], [0, 0]], complex)
Pd = np.array([[0, 0], [0, 1]], complex)


def tilde(F):
    return -QB2 @ F.conj() @ QB2


def Bof(F, S, Y):
    Yu, Yd, Yn, Ye = Y
    return (np.kron(np.eye(4), np.kron(F, Yu) + np.kron(tilde(F), Yd))
            + np.kron(S, np.kron(F, Yn - Yu) + np.kron(tilde(F), Ye - Yd)))


def composite(X):
    H = np.empty((8, 8), complex)
    for i in range(8):
        for j in range(8):
            H[i, j] = X[j // 2, i % 2] * X[i // 2, j % 2]
    return H


def traces(B, H):
    K = B.conj().T @ B
    HH = H @ H.conj().T
    tr2 = 4 * np.trace(K).real + 2 * np.sum(np.abs(H) ** 2)
    tr4 = 4 * np.trace(K @ K).real + 8 * np.trace(K @ HH).real + 2 * np.trace(HH @ HH).real
    return tr2, tr4, np.trace(K).real


IF, IS, IX = slice(0, 8), slice(8, 24), slice(24, 40)
SPAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def unpack(q):
    f = q[IF]
    F = np.array([[f[0] + 1j * f[1], f[2] + 1j * f[3]], [f[4] + 1j * f[5], f[6] + 1j * f[7]]])
    s = q[IS]
    S = np.diag(s[:4]).astype(complex)
    for k, (i, j) in enumerate(SPAIRS):
        S[i, j] = s[4 + 2 * k] + 1j * s[5 + 2 * k]
        S[j, i] = s[4 + 2 * k] - 1j * s[5 + 2 * k]
    x = q[IX]
    X = np.array([[x[2 * (2 * I + a)] + 1j * x[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])
    return F, S, X


def pack(F, S, X):
    q = np.zeros(40)
    q[IF] = [F[0, 0].real, F[0, 0].imag, F[0, 1].real, F[0, 1].imag, F[1, 0].real, F[1, 0].imag,
             F[1, 1].real, F[1, 1].imag]
    s = np.zeros(16)
    s[:4] = np.real(np.diag(S))
    for k, (i, j) in enumerate(SPAIRS):
        s[4 + 2 * k] = S[i, j].real
        s[5 + 2 * k] = S[i, j].imag
    q[IS] = s
    x = np.zeros(16)
    for I in range(4):
        for a in range(2):
            x[2 * (2 * I + a)] = X[I, a].real
            x[2 * (2 * I + a) + 1] = X[I, a].imag
    q[IX] = x
    return q


class Model:
    def __init__(self, y, c2, c4, delta=0.0):
        yu, yd, yn, ye = y
        self.Y = [np.array([[yu]], complex), np.array([[yd]], complex), np.array([[yn]], complex),
                  np.array([[ye]], complex)]
        self.c2, self.c4, self.delta = c2, c4, delta

    def V(self, q):
        F, S, X = unpack(q)
        tr2, tr4, trK = traces(Bof(F, S, self.Y), composite(X))
        return self.c4 * tr4 - self.c2 * tr2 + self.delta * 4 * trK

    def dBdH(self, q, e):
        F, S, X = unpack(q)
        dF, dS, dX = unpack(e)
        dB = Bof(dF, S, self.Y) + (Bof(F, S + dS, self.Y) - Bof(F, S, self.Y))
        dH = composite(X + dX) - composite(X) - composite(dX)
        return dB, dH

    def metric(self, q, dirs):
        L = [self.dBdH(q, d) for d in dirs]
        n = len(dirs)
        G = np.zeros((n, n))
        for i in range(n):
            for j in range(i, n):
                g = 4 * np.real(np.vdot(L[i][0], L[j][0])) + 2 * np.real(np.vdot(L[i][1], L[j][1]))
                G[i, j] = G[j, i] = g
        return G


NODES = np.cos(np.pi * (np.arange(11) + 0.5) / 11)        # Chebyshev points on [-1, 1]


def line_poly(f, q, d, tau=0.5):
    vals = np.array([f(q + tau * t * d) for t in NODES])
    c = np.polynomial.polynomial.polyfit(NODES, vals, 8)
    return c[1] / tau, 2 * c[2] / tau ** 2


def grad_hess(f, q, dirs, tau=0.5):
    n = len(dirs)
    g = np.zeros(n)
    Q = np.zeros(n)
    for i, d in enumerate(dirs):
        g[i], Q[i] = line_poly(f, q, d, tau)
    Hm = np.diag(Q.copy())
    for i in range(n):
        for j in range(i + 1, n):
            _, Qij = line_poly(f, q, dirs[i] + dirs[j], tau)
            Hm[i, j] = Hm[j, i] = 0.5 * (Qij - Q[i] - Q[j])
    return g, Hm


def gen_eig(Hm, G, tol=1e-10):
    """Generalized eigenvalues of (Hm, G) on the range of G; also returns the null-space residual of Hm."""
    w, U = np.linalg.eigh(G)
    keep = w > tol * max(w.max(), 1e-300)
    P = U[:, keep] / np.sqrt(w[keep])
    lam = np.linalg.eigvalsh(P.T @ Hm @ P)
    N = U[:, ~keep]
    null_res = float(np.max(np.abs(N.T @ Hm @ N))) if N.shape[1] else 0.0
    return np.sort(lam), int((~keep).sum()), null_res


def eye40(idx):
    E = np.eye(40)
    return [E[i] for i in idx]


XIDX = list(range(24, 40))
ALL40 = list(range(40))


def xcoord(I, a, part):
    return 24 + 2 * (2 * I + a) + part


SHAPE_IDX = [xcoord(j, 1, p) for j in range(3) for p in (0, 1)]
CCVS_Y = (2.0, 2.0, 1.0, 1.0)          # (y_u, y_d, y_nu, y_e): k_u = k_d = 2, k_nu = k_e = 1


def su_basis(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = 1; m[j, i] = -1; out.append(m)
            m = np.zeros((n, n), complex); m[i, j] = 1j; m[j, i] = 1j; out.append(m)
    for k in range(n - 1):
        d = np.zeros(n, complex); d[:k + 1] = 1j; d[k + 1] = -1j * (k + 1)
        out.append(np.diag(d))
    return out


def gauge_vectors(q):
    F, S, X = unpack(q)
    vecs = []
    Z2, Z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)
    for A4 in su_basis(4):
        vecs.append(pack(Z2, A4 @ S - S @ A4, A4 @ X))
    for AL in su_basis(2):
        vecs.append(pack(AL @ F, Z4, np.zeros((4, 2), complex)))
    for AR in su_basis(2):
        vecs.append(pack(-F @ AR, Z4, X @ AR.T))
    return np.array(vecs)


def random_unitary(n, rng):
    M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Qm, R = np.linalg.qr(M)
    Qm = Qm @ np.diag(np.diag(R) / np.abs(np.diag(R)))
    return Qm / np.linalg.det(Qm) ** (1.0 / n)


def aligned_point(v, s, r):
    F = v * Pu
    S = np.zeros((4, 4), complex); S[3, 3] = s
    X = np.zeros((4, 2), complex); X[3, 0] = r
    return pack(F, S, X)


# ---- W_B = diag(w, w, w, 1) on the colour-lepton index (lepton = index 3): twist bookkeeping of the 40 coordinates
W3 = np.exp(2j * PI / 3)
WB_DIAG = np.array([W3, W3, W3, 1.0])


def twist_split(hol=WB_DIAG):
    """(twisted, untwisted) coordinate indices of the 40 real coordinates under the holonomy hol (on the 4 index):
    F untwisted; S_ij phase hol_i conj(hol_j); X_Ia phase hol_I."""
    tw, un = [], []
    un.extend(range(8))
    un.extend(range(8, 12))
    for kk, (i, j) in enumerate(SPAIRS):
        ph = hol[i] * np.conj(hol[j])
        for p in (0, 1):
            (un if abs(ph - 1) < 1e-12 else tw).append(12 + 2 * kk + p)
    for I in range(4):
        for a in range(2):
            for p in (0, 1):
                (un if abs(hol[I] - 1) < 1e-12 else tw).append(24 + 2 * (2 * I + a) + p)
    return sorted(tw), sorted(un)


# ---- three-family cone model (s2_explore part C): H = composite(X) (x) G_fam, V = c4 Tr D^4 - c2 Tr D^2, G = 2|dH|^2
def xvec_to_X(x):
    return np.array([[x[2 * (2 * I + a)] + 1j * x[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])


def V3(x, Gf, c2, c4):
    H = np.kron(composite(xvec_to_X(x)), Gf)
    HH = H @ H.conj().T
    return c4 * 2 * np.trace(HH @ HH).real - c2 * 2 * np.sum(np.abs(H) ** 2)


def metric3(x, Gf):
    X = xvec_to_X(x)
    L = []
    for k in range(16):
        e = np.zeros(16); e[k] = 1
        dX = xvec_to_X(e)
        L.append(np.kron(composite(X + dX) - composite(X) - composite(dX), Gf))
    return np.array([[2 * np.real(np.vdot(L[i], L[j])) for j in range(16)] for i in range(16)])


X_TWISTED_16 = [2 * (2 * I + a) + p for I in range(3) for a in range(2) for p in range(2)]   # colour rows, in X coords
X_UNTW_16 = [k for k in range(16) if k not in X_TWISTED_16]
X_SHAPE_16 = [2 * (2 * j + 1) + p for j in range(3) for p in range(2)]
X_GOLD_16 = [2 * (2 * j + 0) + p for j in range(3) for p in range(2)]


# ======================================================================================================================
# 4. S1 pieces: the level-1 twisted gauge sector (T3) and the in-sector Galerkin check (T4)
# ======================================================================================================================
def lq_generators():
    """The six Hermitian leptoquark generators of su(4) (Tr T^a T^b = 1/2 delta on the 4): (E_j3 + E_3j)/2 and
    (-i E_j3 + i E_3j)/2, j = 0, 1, 2; they carry the W_B characters w^(+-1)."""
    out = []
    for j in range(3):
        T = np.zeros((4, 4), complex); T[j, 3] = T[3, j] = 0.5; out.append(T)
        T = np.zeros((4, 4), complex); T[j, 3] = -0.5j; T[3, j] = 0.5j; out.append(T)
    return out


def xblock_model(c2=1.0, c4=0.5):
    """One family, pure Majorana (F = 0): the X block (16 real coordinates) at X0 = r e3 (x) e0 in the Hessian model."""
    m = Model(CCVS_Y, c2, c4)
    r = (c2 / (2 * c4)) ** 0.25
    q = aligned_point(0.0, 0.0, r)
    g, Hm = grad_hess(m.V, q, eye40(XIDX))
    Gx = m.metric(q, eye40(XIDX))
    return m, q, g, Hm, Gx, r


def level1_forms(Ht, Gt, T, lam, g, xi, mu_co_ratio=4.0 / 3.0):
    """KK level-1 twisted sector (one harmonic): scalars s = (u (12 twisted X), w (6 exact A_y), c (6 co-exact A_y)).
    Euclidean quadratic Lagrangian (K = 1/2 convention), derived in the protocol sec. 1.5:
      1/2 u^T Ht u + 1/2 (m u + g T w)^T Gt (m u + g T w)            [potential + internal gradient, gauge invariant]
      + 1/2 c^T (mu_co + g^2 T^T Gt T) c                              [co-exact A_y]
      + xi/2 F^T F,  F = g T^T Gt u - m w                             [R_xi gauge fixing; F = the would-be Goldstone]
    vectors: m^2 + g^2 T^T Gt T (transverse); ghosts xi (m^2 + g^2 T^T Gt T).  m^2 = lam, mu_co = (4/3) lam."""
    m = math.sqrt(lam)
    n_u, n_g = Ht.shape[0], T.shape[1]
    N = n_u + 2 * n_g
    K = np.zeros((N, N)); M = np.zeros((N, N))
    iu, iw, ic = slice(0, n_u), slice(n_u, n_u + n_g), slice(n_u + n_g, N)
    K[iu, iu] = Gt; K[iw, iw] = np.eye(n_g); K[ic, ic] = np.eye(n_g)
    MV2 = g * g * (T.T @ Gt @ T)
    M[iu, iu] = Ht + lam * Gt
    M[iu, iw] = m * g * (Gt @ T); M[iw, iu] = M[iu, iw].T
    M[iw, iw] = MV2
    M[ic, ic] = mu_co_ratio * lam * np.eye(n_g) + MV2
    Fm = np.zeros((n_g, N))
    Fm[:, iu] = g * (T.T @ Gt); Fm[:, iw] = -m * np.eye(n_g)
    M += xi * Fm.T @ Fm
    Mvec = lam * np.eye(n_g) + MV2
    return M, K, Mvec, xi * Mvec


# ---- Galerkin (T4): exact quadrature on S^3 (Hopf coordinates), analytic gradient -------------------------------------
_IDX8 = np.arange(8)
_AI = (_IDX8 // 2)[:, None] * np.ones(8, int)[None, :]
_ai = (_IDX8 % 2)[:, None] * np.ones(8, int)[None, :]
_BJ = np.ones(8, int)[:, None] * (_IDX8 // 2)[None, :]
_bj = np.ones(8, int)[:, None] * (_IDX8 % 2)[None, :]


def gk_comp(X):
    """batched composite: X (P,4,2) -> H (P,8,8), H[p,i,j] = X[p, j//2, i%2] X[p, i//2, j%2] (as composite())."""
    return X[:, _BJ, _ai] * X[:, _AI, _bj]


def gk_bil(X, Y):
    return X[:, _BJ, _ai] * Y[:, _AI, _bj] + Y[:, _BJ, _ai] * X[:, _AI, _bj]


def gk_phi(Gm, Yb):
    Pn = Gm.shape[0]
    G4 = Gm.reshape(Pn, 4, 2, 4, 2)
    return np.einsum('picKb,pib->pKc', G4, Yb) + np.einsum('pKaJc,pJa->pKc', G4, Yb)


def gk_quadrature(nu=6, na=12):
    """Exact for trigonometric degree < na in each Hopf angle and polynomial degree < 2 nu in u = |z1|^2."""
    xg, wg = np.polynomial.legendre.leggauss(nu)
    u = (xg + 1) / 2; wu = wg / 2
    al = 2 * PI * np.arange(na) / na
    U, A, Bb = np.meshgrid(u, al, al, indexing='ij')
    W = np.meshgrid(wu, np.ones(na) / na, np.ones(na) / na, indexing='ij')
    return ((np.sqrt(U) * np.exp(1j * A)).ravel(), (np.sqrt(1 - U) * np.exp(1j * Bb)).ravel(),
            (W[0] * W[1] * W[2]).ravel())


class Galerkin:
    """E[x] = <V(H(y))> + (lam/3) <|grad_S H(y)|^2> on the unit S^3 (average over L(3,1) = average over S^3), X lepton
    row = zero mode (x0, 2 complex), colour rows X_ja(z) = x_ja1 z1 + x_ja2 z2 (lowest twisted multiplet, character w).
    28 real parameters; V = 2 c4 tr(HH^+)^2 - 2 c2 |H|^2 (one family; three families reduce to it, sec. 1.5)."""

    def __init__(self, c2=1.0, c4=0.5, nu=6, na=12):
        self.c2, self.c4 = c2, c4
        self.z1, self.z2, self.w = gk_quadrature(nu, na)
        self.P = len(self.w)

    def fields(self, p):
        c = p[0::2] + 1j * p[1::2]
        x0 = c[:2]
        xc = c[2:].reshape(3, 2, 2)
        X = np.zeros((self.P, 4, 2), complex)
        X[:, 3, :] = x0[None, :]
        X[:, :3, :] = xc[None, :, :, 0] * self.z1[:, None, None] + xc[None, :, :, 1] * self.z2[:, None, None]
        X1 = np.zeros((self.P, 4, 2), complex); X2 = np.zeros((self.P, 4, 2), complex)
        X1[:, :3, :] = xc[None, :, :, 0]
        X2[:, :3, :] = xc[None, :, :, 1]
        return X, X1, X2, x0, xc

    def energy(self, p, lam, grad=True):
        X, X1, X2, x0, xc = self.fields(p)
        H = gk_comp(X)
        HH = H @ np.conj(np.transpose(H, (0, 2, 1)))
        v = 2 * self.c4 * np.einsum('pij,pji->p', HH, HH).real - 2 * self.c2 * np.einsum('pij,pij->p', H, np.conj(H)).real
        H1 = gk_bil(X, X1); H2 = gk_bil(X, X2)
        R = self.z1[:, None, None] * H1 + self.z2[:, None, None] * H2
        e = 2 * (np.sum(np.abs(H1) ** 2, axis=(1, 2)) + np.sum(np.abs(H2) ** 2, axis=(1, 2))) - np.sum(np.abs(R) ** 2, axis=(1, 2))
        E = float(np.sum(self.w * (v + lam / 3.0 * e)))
        if not grad:
            return E
        GV = 4 * self.c4 * HH @ H - 2 * self.c2 * H
        G1 = 2 * H1 - np.conj(self.z1)[:, None, None] * R
        G2 = 2 * H2 - np.conj(self.z2)[:, None, None] * R
        Xb, X1b, X2b = np.conj(X), np.conj(X1), np.conj(X2)
        dX = gk_phi(GV, Xb) + lam / 3.0 * (gk_phi(G1, X1b) + gk_phi(G2, X2b))
        dX1 = lam / 3.0 * gk_phi(G1, Xb)
        dX2 = lam / 3.0 * gk_phi(G2, Xb)
        g0 = np.einsum('p,pc->c', self.w, dX[:, 3, :])
        gc = np.zeros((3, 2, 2), complex)
        gc[:, :, 0] = np.einsum('p,pjc->jc', self.w * np.conj(self.z1), dX[:, :3, :]) + np.einsum('p,pjc->jc', self.w, dX1[:, :3, :])
        gc[:, :, 1] = np.einsum('p,pjc->jc', self.w * np.conj(self.z2), dX[:, :3, :]) + np.einsum('p,pjc->jc', self.w, dX2[:, :3, :])
        gcx = np.concatenate([g0, gc.ravel()])
        gr = np.zeros(28)
        gr[0::2] = 2 * gcx.real
        gr[1::2] = 2 * gcx.imag
        return E, gr

    def e_sm(self):
        return -self.c2 ** 2 / (2 * self.c4)

    def p_sm(self):
        p = np.zeros(28)
        p[0] = (self.c2 / (2 * self.c4)) ** 0.25
        return p

    def search(self, sigma, nstart, seed):
        lam = sigma * 2 * self.c2
        rng = np.random.default_rng(seed)
        best = (np.inf, None)
        rows = []
        for s in range(nstart):
            if s == 0:
                p0 = self.p_sm() + 1e-3 * rng.normal(size=28)
            elif s < 10:
                p0 = self.p_sm() + 0.3 * rng.normal(size=28)
            else:
                p0 = rng.normal(size=28) * rng.uniform(0.3, 1.5)
            res = minimize(self.energy, p0, args=(lam,), jac=True, method='L-BFGS-B',
                           options=dict(maxiter=5000, ftol=1e-15, gtol=1e-11))
            rows.append(float(res.fun))
            if res.fun < best[0]:
                best = (float(res.fun), res.x)
        _, _, _, x0, xc = self.fields(best[1])
        return dict(sigma=sigma, lam=lam, E_min=best[0], E_SM=self.e_sm(), twisted_norm=float(np.linalg.norm(xc)),
                    zero_mode_norm=float(np.linalg.norm(x0)), n_start=nstart, seed=seed,
                    n_below=int(sum(1 for v in rows if v < self.e_sm() - 1e-9 * abs(self.e_sm()))))


# ======================================================================================================================
# 5. spectra of L(3,1), S^1, S^5/Z3 and zeta data by two paths
# ======================================================================================================================
def s3_scalar_mult(l, c):
    """L(3,1) = S^3/Z3 (Hopf Z3 in SU(2)_R): scalar harmonic (l/2, l/2), eigenvalue l(l+2), SU(2)_R weight 2m_R, character
    w^(2 m_R); multiplicity of character c = (l + 1) #{2 m_R = c mod 3} (s2_explore part A)."""
    return (l + 1) * sum(1 for twom in range(-l, l + 1, 2) if twom % 3 == c)


def s3_coexact_mult(k, c):
    """co-exact 1-forms on S^3, eigenvalue (k+1)^2, k >= 1, reps ((k+1)/2,(k-1)/2) + ((k-1)/2,(k+1)/2) (s2_explore)."""
    tot = 0
    for jL2, jR2 in ((k + 1, k - 1), (k - 1, k + 1)):
        tot += (jL2 + 1) * sum(1 for twom in range(-jR2, jR2 + 1, 2) if twom % 3 == c)
    return tot


def s5_mult(l, c):
    """S^5/Z3 (Hopf Z3 on C^3): harmonics H_{p,q}, p + q = l, character w^(p - q), eigenvalue l(l+4) (s2_explore)."""
    return sum((p + 1) * (l - p + 1) * (l + 2) // 2 for p in range(l + 1) if (p - (l - p)) % 3 == c)


# ---- Gelfand-Tsetlin + Hodge on S^3 (COPIED logic from quotient_spectrum.py / hyb_run.py, restricted to S^3)
P3 = {0: 0, 1: 1, 2: 1, 3: 0}


def branch_so4(lam):
    l1, l2 = lam
    return list(range(abs(l2), l1 + 1))


def coexact_s3(lam, k):
    m3 = [sum(1 for m in branch_so4(lam) if m == P3[q]) for q in range(4)]
    triv = tuple(lam) == (0, 0)
    H = [1 if triv and q in (0, 3) else 0 for q in range(4)]
    co = []
    for q in range(4):
        co.append(m3[q] - (co[q - 1] if q else 0) - H[q])
    return co[k]


def cas_so4(lam):
    l1, l2 = lam
    return l1 * (l1 + 2) + l2 * l2


def gt_s3_table(k, lmax):
    """{eigenvalue: [mult_c for c in 0,1,2]} for co-exact k-forms (k = 0: functions, zero mode excluded) on L(3,1)."""
    tab = {}
    for l1 in range(lmax + 1):
        for l2 in range(-l1, l1 + 1):
            c = coexact_s3((l1, l2), k)
            if c <= 0 or (k == 0 and l1 == 0):
                continue
            jl2, jr2 = l1 + l2, l1 - l2                 # twice the SU(2)_L, SU(2)_R spins
            ev = cas_so4((l1, l2))
            row = tab.setdefault(ev, [0, 0, 0])
            for cc in range(3):
                row[cc] += c * (jl2 + 1) * sum(1 for twom in range(-jr2, jr2 + 1, 2) if twom % 3 == cc)
    return tab


def fit_quasipoly(dfun, nu0, deg, period=3):
    """Exact rational a_k(rho) with d(nu) = sum_k a_k(nu mod period) nu^k for nu >= nu0 (verified on 400 values)."""
    coef = {}
    for rho in range(period):
        nus = [nu for nu in range(nu0, nu0 + period * (deg + 1) * 4) if nu % period == rho][:deg + 1]
        n = deg + 1
        M = [[Fr(nu) ** kk for kk in range(n)] + [Fr(dfun(nu))] for nu in nus]
        for i in range(n):
            piv = next(r for r in range(i, n) if M[r][i] != 0)
            M[i], M[piv] = M[piv], M[i]
            for r in range(n):
                if r != i and M[r][i] != 0:
                    f = M[r][i] / M[i][i]
                    M[r] = [x - f * y for x, y in zip(M[r], M[i])]
        coef[rho] = [M[i][n] / M[i][i] for i in range(n)]
    for nu in range(nu0, nu0 + 400):
        v = sum(coef[nu % period][kk] * nu ** kk for kk in range(deg + 1))
        if v != dfun(nu):
            raise AssertionError('quasi-polynomial fit fails at nu = %d' % nu)
    return coef


def _mpf(fr):
    return mp.mpf(fr.numerator) / fr.denominator


def _hz(z, rho):
    b = rho if rho else 3
    return mp.power(3, -z) * mp.zeta(z, mp.mpf(b) / 3)


def S_of(coef, nu0, w, deriv=0):
    """S(w) = sum_{nu >= nu0} d(nu) nu^(-w), analytically continued (Hurwitz); deriv = 1 gives dS/dw."""
    deg = len(coef[0]) - 1

    def f(ww):
        t = mp.mpf(0)
        for rho, ak in coef.items():
            for kk, a in enumerate(ak):
                if a != 0:
                    t += _mpf(a) * _hz(ww - kk, rho)
        for nu in range(1, nu0):
            d = sum(coef[nu % 3][kk] * nu ** kk for kk in range(deg + 1))
            t -= _mpf(d) * mp.power(nu, -ww)
        return t
    return f(w) if deriv == 0 else mp.diff(f, w)


def zeta_closed(coef, nu0, c0):
    """PATH A (closed form): zeta(0), zeta'(0) of lambda = nu^2 - c0, nu >= nu0, by the binomial series in c0/nu^2 and
    Hurwitz zeta functions (s2_explore part B generalised; finite parts at the poles of S at w = 2j)."""
    deg = len(coef[0]) - 1
    poles = set(kk + 1 for kk in range(deg + 1))
    eps = mp.mpf('1e-15')
    c0 = mp.mpf(c0)
    z0 = S_of(coef, nu0, 0)
    zp = 2 * S_of(coef, nu0, 0, deriv=1)
    for j in range(1, 400):
        w = 2 * j
        Hj = sum(mp.mpf(1) / i for i in range(1, j))
        if w in poles:
            A = (S_of(coef, nu0, w + eps) - S_of(coef, nu0, w - eps)) * eps / 2
            FP = (S_of(coef, nu0, w + eps) + S_of(coef, nu0, w - eps)) / 2
            z0 += c0 ** j * A / (2 * j)
            zp += c0 ** j * (FP / j + A * Hj / (2 * j))
        else:
            term = c0 ** j * S_of(coef, nu0, w) / j
            zp += term
            if w > max(poles) and abs(term) < mp.mpf('1e-32'):
                break
    return z0, zp


def zeta_mellin(coef, nu0, c0, tc='0.01', P=12, MMAX=18, NU=600):
    """PATH B (Mellin / heat trace, as scripts/kkt_run.py): small-t expansion of K(t) = sum d(nu) e^{-t(nu^2 - c0)} from
    Hurwitz values at negative integers; zeta'(0) = sum_{p != 0} c_p tc^p/p + c_0 (gamma_E + ln tc) + int_tc^inf K dt/t."""
    tc = mp.mpf(tc)
    deg = len(coef[0]) - 1
    Q = {}
    for rho, ak in coef.items():
        b = rho if rho else 3
        for kk, a in enumerate(ak):
            if a == 0:
                continue
            af = _mpf(a)
            p = -mp.mpf(kk + 1) / 2
            Q[p] = Q.get(p, 0) + af * mp.gamma(mp.mpf(kk + 1) / 2) / 6
            for m in range(MMAX):
                Q[mp.mpf(m)] = Q.get(mp.mpf(m), 0) + af * (-1) ** m / mp.factorial(m) * mp.power(3, kk + 2 * m) * \
                    mp.zeta(-kk - 2 * m, mp.mpf(b) / 3)
    for nu in range(1, nu0):
        df = _mpf(sum(coef[nu % 3][kk] * nu ** kk for kk in range(deg + 1)))
        for m in range(MMAX):
            Q[mp.mpf(m)] = Q.get(mp.mpf(m), 0) - df * (-nu * nu) ** m / mp.factorial(m)
    Kc = {}
    for p, c in Q.items():
        for m in range(MMAX):
            Kc[p + m] = Kc.get(p + m, 0) + c * mp.power(c0, m) / mp.factorial(m)
    keep = {p: c for p, c in Kc.items() if p <= P}
    z0 = keep.get(mp.mpf(0), mp.mpf(0))
    zp = z0 * (mp.euler + mp.log(tc))
    for p, c in keep.items():
        if p != 0:
            zp += c * mp.power(tc, p) / p
    nus = np.arange(nu0, NU)
    dd = np.array([float(sum(coef[nu % 3][kk] * nu ** kk for kk in range(deg + 1))) for nu in nus])
    lam = nus.astype(float) ** 2 - float(c0)
    zp += mp.quad(lambda t: mp.mpf(float(np.sum(dd * np.exp(-float(t) * lam)))) / t, [tc, 0.05, 0.2, 1, 5, 40])
    return z0, zp


def zeta_direct(coef, nu0, c0, s, NU=200000):
    nus = np.arange(nu0, NU, dtype=float)
    dd = np.zeros_like(nus)
    for rho in range(3):
        m = (nus.astype(int) % 3) == rho
        for kk, a in enumerate(coef[rho]):
            dd[m] += float(a) * nus[m] ** kk
    return float(np.sum(dd * (nus ** 2 - c0) ** (-s)))


def zeta_closed_s(coef, nu0, c0, s):
    t = mp.mpf(0)
    for j in range(0, 200):
        t += mp.rf(s, j) / mp.factorial(j) * mp.power(c0, j) * S_of(coef, nu0, 2 * s + 2 * j)
    return t


def tower_coefs():
    """quasi-polynomial multiplicities in nu of the towers: ('s', c) scalars on L(3,1) (lambda = nu^2 - 1, nu >= 2),
    ('co', c) co-exact 1-forms on L(3,1) (lambda = nu^2, nu >= 2), ('s5', c) scalars on S^5/Z3 (nu^2 - 4, nu >= 3)."""
    out = {}
    for c in range(3):
        out[('s', c)] = (fit_quasipoly(lambda nu, c=c: s3_scalar_mult(nu - 1, c), 2, 2), 2, 1)
        out[('co', c)] = (fit_quasipoly(lambda nu, c=c: s3_coexact_mult(nu - 1, c), 2, 2), 2, 0)
        out[('s5', c)] = (fit_quasipoly(lambda nu, c=c: s5_mult(nu - 2, c), 3, 4), 3, 4)
    return out


# ---- declared bulk content (protocol sec. 1.4): weights in real-scalar units, (T3 - T~) per W_B character ---------
def su4_character_dT():
    """(T3 - T~) summed over the components of each W_B character, from explicit generators: the adjoint 15 and the
    fundamental 4 (T~ = SU(4)-normalised B-L, T15 = diag(1,1,1,-3)/(2 sqrt6) = sqrt(3/8) (B-L))."""
    T15 = np.diag([1, 1, 1, -3]) / (2 * math.sqrt(6))
    BL = np.diag([1 / 3, 1 / 3, 1 / 3, -1.0])
    lam = []                                           # SU(3) generators (Gell-Mann/2) embedded in the 4
    for i in range(3):
        for j in range(i + 1, 3):
            m = np.zeros((4, 4), complex); m[i, j] = m[j, i] = 0.5; lam.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; lam.append(m)
    lam.append(np.diag([0.5, -0.5, 0, 0]).astype(complex))
    lam.append(np.diag([1, 1, -2, 0]).astype(complex) / (2 * math.sqrt(3)))
    # Dynkin indices per W_B character: T3(sector) = sum_a Tr_sector(ad(T^a)^2) / dim SU(3) (= 8), T~(sector) = sum q^2,
    # over an orthonormal basis of states (Frobenius product on su(4); unit vectors on the 4)
    n = [1, 1, 1, 0]                                   # W_B = w^(n_i) on the 4
    states = []
    for i in range(4):
        for j in range(4):
            if i != j:
                E = np.zeros((4, 4), complex); E[i, j] = 1
                states.append((E, (n[i] - n[j]) % 3, T15[i, i] - T15[j, j]))
    for d in (np.diag([1, -1, 0, 0]) / math.sqrt(2), np.diag([1, 1, -2, 0]) / math.sqrt(6),
              np.diag([1, 1, 1, -3]) / math.sqrt(12)):
        states.append((d.astype(complex), 0, 0.0))    # Cartan states: character 0, B-L charge 0
    dT_adj = [0.0, 0.0, 0.0]
    for E, c, q in states:
        t3 = sum(np.sum(np.abs(L @ E - E @ L) ** 2) for L in lam) / 8.0
        dT_adj[c] += t3 - q * q
    dT_4 = [0.0, 0.0, 0.0]
    for i in range(4):
        c = n[i] % 3
        t3 = sum(np.sum(np.abs(L[:, i]) ** 2) for L in lam) / 8.0
        q = T15[i, i]
        dT_4[c] += t3 - q * q
    check_bl = np.allclose(T15, math.sqrt(3 / 8) * BL)
    return dict(adj=dT_adj, fund=dT_4, T15_is_sqrt38_BL=bool(check_bl), trT15sq=float(np.trace(T15 @ T15).real))


def content_table(dT_adj, dT_4):
    """Weights (real-scalar units) and (T3 - T~) per character for each tower type of the declared content.
    V: massive vector towers (A_mu + exact A_y + ghosts, Feynman gauge) on the scalar spectrum: weight -21;
    Z: gauge zero modes (character 0 only): -22; A: co-exact A_y: +1; X: the precursors X_R (4bar,1,2) and X_L (4,2,1)
    (P image), complex scalars (+2 per complex component), two SU(2) components each; 4bar has characters conj."""
    # X_L = (4,2,1): characters 0 (lepton) and 1 (colour), two SU(2)_L components; X_R = (4bar,1,2): characters 0 and 2
    # (the conjugate of the 4's character-1 sector), two SU(2)_R components
    dX = [2 * dT_4[0] + 2 * dT_4[0], 2 * dT_4[1], 2 * dT_4[1]]
    return {'V': (-21.0, list(dT_adj)), 'A': (1.0, list(dT_adj)), 'X': (2.0, dX), 'Z': (-22.0, [dT_adj[0], 0.0, 0.0])}


def t_k_from(zeta, table, db0, include=('V', 'A', 'X')):
    """ln(mu_* R) = sum_{t,c} db_{t,c} zeta'_{t,c}(0) / (2 db0), db_{t,c} = w_t dT_{t,c}/6 (protocol sec. 1.4)."""
    tot = mp.mpf(0)
    tower = {'V': 's', 'A': 'co', 'X': 's'}
    for t in include:
        w, dts = table[t]
        for c in range(3):
            tot += mp.mpf(w) * mp.mpf(dts[c]) / 6 * zeta[(tower[t], c)][1]
    lnmuR = tot / (2 * db0)
    return mp.e ** lnmuR / mp.sqrt(3), lnmuR, tot


def t_k_vev(zeta_base, coefs, table, db0, x, path='B'):
    """RECORDED VARIANT (not in the brief): t_K with the TWISTED vector towers (V, weight -21) and twisted co-exact A_y towers
    shifted by the vev mass of the leptoquarks, lambda_n -> lambda_n + 3 x (units 1/R^2), x = M_LQ,vev^2/gap^2; gluon towers,
    the B-L boson (no charge) and the precursor towers unshifted.  Omitted (round-1 F9, each about 3 % of the vector
    effect): the X Goldstone towers, which pair with the shifted vectors at lambda + M_V^2 (T3's spectrum), and the
    shape-tower shift -2 M_eff^2.  Zeta scheme: the power-law (UV-sensitive) part of the shift is dropped by construction
    (protocol sec. 6)."""
    fn = zeta_mellin if path == 'B' else zeta_closed
    d = 3.0 * x
    tot = mp.mpf(0)
    wV, dV = table['V']
    wA, dA = table['A']
    wX, dX = table['X']
    for c in range(3):
        if c == 0:
            zV, zA = zeta_base[('s', 0)][1], zeta_base[('co', 0)][1]
        else:
            co, nu0, c0 = coefs[('s', c)]
            zV = fn(co, nu0, c0 - d)[1]
            co2, nu02, c02 = coefs[('co', c)]
            zA = fn(co2, nu02, c02 - d)[1]
        tot += mp.mpf(wV) * mp.mpf(dV[c]) / 6 * zV + mp.mpf(wA) * mp.mpf(dA[c]) / 6 * zA + \
            mp.mpf(wX) * mp.mpf(dX[c]) / 6 * zeta_base[('s', c)][1]
    return float(mp.e ** (tot / (2 * db0)) / mp.sqrt(3))


# ======================================================================================================================
# 6. S0.1 numerical checks: gamma-trace identity, Bloch momentum-space coefficients, canonical and physical units
# ======================================================================================================================
def gammas_euclid():
    s0 = np.eye(2, dtype=complex); s1 = np.array([[0, 1], [1, 0]], complex)
    s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0, -1.0]).astype(complex)
    g = [np.kron(s1, s0), np.kron(s2, s1), np.kron(s2, s2), np.kron(s2, s3)]
    g5 = g[0] @ g[1] @ g[2] @ g[3]
    return g, g5


def gamma_trace_identity(rng, n=5):
    """tr_{S (x) H_F}(E^2) = 4 Tr D^4 + 4 sum_mu Tr (d_mu D)^2 for E = -1 (x) D^2 - i g^mu g5 (x) d_mu D (flat, no gauge)."""
    g, g5 = gammas_euclid()
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); D = (A + A.conj().T) / 2
    dD = []
    for _ in range(4):
        A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); dD.append((A + A.conj().T) / 2)
    E = -np.kron(np.eye(4), D @ D) - 1j * sum(np.kron(g[m] @ g5, dD[m]) for m in range(4))
    lhs = np.trace(E @ E).real
    rhs = 4 * np.trace(D @ D @ D @ D).real + 4 * sum(np.trace(x @ x).real for x in dD)
    cliff = max(np.max(np.abs(g[a] @ g[b] + g[b] @ g[a] - 2 * (a == b) * np.eye(4))) for a in range(4) for b in range(4))
    return lhs, rhs, cliff


C43 = (4 * PI) ** -1.5


def bloch_g_exp(lam):          # f(v) = e^{-v}: int d^3p/(2 pi)^3 f(p^2 + lam); f0 = f2 = 1
    return C43 * np.exp(-lam)


def bloch_g_lin(lam):          # f(v) = (1 + v) e^{-v}; f0 = 1, f2 = 2
    return C43 * np.exp(-lam) * (lam + 2.5)


def bloch_trace_1d(eps, k, g, sign, nq=40, pmax=7.5):
    N = int(math.ceil(pmax / k)) + 6
    n = np.arange(-N, N + 1)
    qs = (np.arange(nq) + 0.5) / nq * k - k / 2
    off1 = sign * 1j * eps * k / 2
    tot = 0.0
    idx = np.arange(len(n) - 1)
    idx2 = np.arange(len(n) - 2)
    for q in qs:
        H = np.diag((q + n * k) ** 2 + eps * eps / 2).astype(complex)
        H[idx + 1, idx] += off1
        H[idx, idx + 1] += np.conj(off1)
        H[idx2 + 2, idx2] += eps * eps / 4
        H[idx2, idx2 + 2] += eps * eps / 4
        tot += np.sum(g(np.linalg.eigvalsh(H)))
    return tot * (k / nq) / (2 * PI)


def bloch_dT(eps, k, g):
    """Tr f(D^2) per unit 4-volume minus its eps = 0 value, D = -i gamma.d + gamma5 eps cos(k x1) (Lambda = 1)."""
    t = 0.0
    for s in (+1, -1):
        t += 2 * (bloch_trace_1d(eps, k, g, s) - bloch_trace_1d(0.0, k, g, s))
    return t


def bloch_coefficients(g, ks=(0.05, 0.1, 0.15, 0.2), epss=(0.01, 0.02, 0.03)):
    """dT = eps^2 (A + B k^2 + ...) + eps^4 (D + ...) + eps^6 (...): fit in eps^2 at each k (three eps), then in k^2."""
    rows = []
    E2 = np.array(epss) ** 2
    for k in ks:
        y = np.array([bloch_dT(e, k, g) / e ** 2 for e in epss])
        c = np.polyfit(E2, y, 2)                       # y = c0 e^4 + c1 e^2 + c2 : c2 = eps^2 coefficient, c1 = eps^4
        rows.append((k, c[2], c[1]))
    K2 = np.array([r[0] for r in rows]) ** 2
    cA = np.polynomial.polynomial.polyfit(K2, np.array([r[1] for r in rows]), 3)
    cD = np.polynomial.polynomial.polyfit(K2, np.array([r[2] for r in rows]), 2)
    return dict(A=float(cA[0]), B=float(cA[1]), D=float(cD[0]), rows=rows)


def canonical_route(rng):
    """S0.1 derivation 2 numerically: canonical H_c (kappa_c^2 = 4 pi^2/(f0 a)), lambda = 8 g^2 rho, y = kappa_c sigma(G),
    g^2 = pi^2/(2 f0) (audit C4); shape m^2 = -mu^2 = -2 lambda h^2 against -2 M_eff^2, and the physical-units Hessian."""
    out = []
    for trial in range(3):
        f0 = rng.uniform(0.5, 3.0)
        f2L2 = rng.uniform(0.5, 3.0)
        c4 = f0 / (8 * PI ** 2)
        c2 = f2L2 / (4 * PI ** 2)
        A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        Gf = (A + A.T) / 2 * np.array([1.0, 0.2, 0.03])[:, None] * np.array([1.0, 0.2, 0.03])[None, :]
        a = float(np.sum(np.abs(Gf) ** 2))
        GG = Gf @ Gf.conj().T
        b = float(np.trace(GG @ GG).real)
        r = (c2 * a / (2 * c4 * b)) ** 0.25
        Mi = r ** 2 * np.linalg.svd(Gf, compute_uv=False)
        Meff2 = float(np.sum(Mi ** 4) / np.sum(Mi ** 2))
        x0 = np.zeros(16); x0[2 * (2 * 3 + 0)] = r
        g, Hm = grad_hess(lambda x: V3(x, Gf, c2, c4), x0, [np.eye(16)[k] for k in range(16)], tau=0.05 * r)
        G = metric3(x0, Gf)
        lam, _, _ = gen_eig(Hm, 2 * c4 * G)            # physical units: kinetic term c4 G = 1/2 (2 c4 G)
        neg = lam[lam < -1e-9 * np.max(np.abs(lam))]
        g2s = PI ** 2 / (2 * f0)
        kc2 = 4 * PI ** 2 / (f0 * a)
        rho = b / a ** 2
        lam_c = 8 * g2s * rho
        y = math.sqrt(kc2) * np.linalg.svd(Gf, compute_uv=False)
        h = r ** 2 / math.sqrt(kc2)
        out.append(dict(f0=f0, grad=float(np.max(np.abs(g))), shape_over_Meff2=(neg / Meff2).tolist(),
                        n_shape=int(len(neg)), radial_over_Meff2=float(lam[-1] / Meff2),
                        sum_y2_minus_8g2=float(np.sum(y ** 2) - 8 * g2s), lambda_minus_rho_y2=float(lam_c - rho * np.sum(y ** 2)),
                        Mi_eq_yh=bool(np.allclose(np.sort(y * h), np.sort(Mi), rtol=1e-12)),
                        Meff2_over_lambda_h2=float(Meff2 / (lam_c * h * h)),
                        shape_canonical_over_Meff2=float(-2 * lam_c * h * h / Meff2)))
    return out


# ======================================================================================================================
# 7. S0.2: carrier (W_R mass in the spectral cone), alpha~ normalisation, matching constants
# ======================================================================================================================
def carrier_check(rng, gR2_list=(None, 0.29)):
    """M^2_ab = 2 c4 g^2 G(delta_a q, delta_b q), G = Tr (dD)^2 = 2 |d(H (x) G_fam)|^2, SU(2)_R generators sigma^a/2 on the
    isospin index of H (H -> U H U^T, U = 1_4 (x) u); M_i = singular values of H (x) G_fam at X = r e3 (x) e0."""
    out = []
    sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0, -1.0]).astype(complex)]
    for trial in range(3):
        f0 = rng.uniform(0.5, 3.0)
        c4 = f0 / (8 * PI ** 2)
        A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        Gf = (A + A.T) / 2 * np.array([1.0, 0.2, 0.03])[:, None] * np.array([1.0, 0.2, 0.03])[None, :]
        r = rng.uniform(0.5, 2.0)
        X0 = np.zeros((4, 2), complex); X0[3, 0] = r
        H0 = composite(X0)
        Mi = r ** 2 * np.linalg.svd(Gf, compute_uv=False)
        dH = []
        for s_ in sig:
            Tt = np.kron(np.eye(4), s_ / 2)
            dH.append(np.kron(1j * (Tt @ H0 + H0 @ Tt.T), Gf))
        Gab = np.array([[2 * np.real(np.vdot(dH[i], dH[j])) for j in range(3)] for i in range(3)])
        T4 = np.zeros((4, 4), complex); T4[0, 3] = T4[3, 0] = 0.5
        TT = np.kron(T4, np.eye(2))
        dHq = np.kron(1j * (TT @ H0 + H0 @ TT.T), Gf)
        row = dict(f0=f0, lq_over_wr=float(np.sum(np.abs(dHq) ** 2) / np.sum(np.abs(dH[0]) ** 2)))
        g2s = PI ** 2 / (2 * f0)
        for gR2 in gR2_list:
            gg = g2s if gR2 is None else gR2
            M2 = 2 * c4 * gg * Gab
            ev = np.linalg.eigvalsh(M2[:2, :2])
            ratio = float(np.sum(Mi ** 2) / ev[0])
            row['g2=%s' % ('g_spec' if gR2 is None else gR2)] = dict(
                Wpm_degenerate=float(abs(ev[1] / ev[0] - 1)), ratio=ratio, ratio_times_2c4g2=ratio * 2 * c4 * gg,
                ratio_over_8gspec2_g2=ratio / (8 * g2s / gg))
        out.append(row)
    return out


def alpha_tilde_check():
    """T15 = sqrt(3/8)(B-L) with Tr_4 T15^2 = 1/2; Y = T3R + (B-L)/2 on the 16 reproduces the SM hypercharges; the
    matching 1/alpha1 = (3/5)/alphaR + (2/5)/alpha~ (GUT-normalised alpha1), i.e. 1/alpha~ = (5/2)/alpha1 - (3/2)/alphaR."""
    T15 = np.diag([1, 1, 1, -3]) / (2 * math.sqrt(6))
    BL = np.array([1 / 3, 1 / 3, 1 / 3, -1.0])
    ok1 = abs(np.trace(T15 @ T15).real - 0.5) < 1e-14 and np.allclose(np.diag(T15), math.sqrt(3 / 8) * BL)
    # the 16: (4,2,1) L and (4bar... use conjugates): list (B-L, T3L, T3R) of left-handed Weyl states
    states = []
    for bl in BL:
        for t3 in (0.5, -0.5):
            states.append((bl, t3, 0.0))                 # (4,2,1)
    for bl in BL:
        for t3 in (0.5, -0.5):
            states.append((-bl, 0.0, t3))                # (4bar,1,2) conjugates of the right-handed fields
    Ys = sorted(round(t3r + bl / 2, 10) for bl, t3l, t3r in states)
    Ysm = sorted([1 / 6] * 6 + [-1 / 2] * 2 + [-2 / 3] * 3 + [1 / 3] * 3 + [1.0] + [0.0])
    ok2 = np.allclose(Ys, sorted(round(x, 10) for x in Ysm))
    # g_Y Y = g_R T3R + g_BL' (B-L)/2 with (B-L)/2 = sqrt(2/3) T15 -> 1/alphaY = 1/alphaR + (2/3)/alpha~
    cR, ct = 1.0, (math.sqrt(2 / 3)) ** 2
    ok3 = abs(ct - 2 / 3) < 1e-14
    # GUT-normalised: 1/alpha1 = (3/5)/alphaY = (3/5)/alphaR + (2/5)/alpha~
    ok4 = abs(3 / 5 * cR - 0.6) < 1e-14 and abs(3 / 5 * ct - 0.4) < 1e-14
    return dict(T15=bool(ok1), hypercharges=bool(ok2), embedding=bool(ok3), gut_matching=bool(ok4),
                pass_=bool(ok1 and ok2 and ok3 and ok4))


def casimir_adjoint(n):
    """C_A of SU(n) from structure constants: f^{abc} = -2 i Tr([T^a, T^b] T^c), sum f^{acd} f^{bcd} = C_A delta^{ab}."""
    T = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; T.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; T.append(m)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        T.append(np.diag(d / math.sqrt(2 * k * (k + 1))).astype(complex))
    N = len(T)
    f = np.zeros((N, N, N))
    for a in range(N):
        for b in range(N):
            Cm = T[a] @ T[b] - T[b] @ T[a]
            for c in range(N):
                f[a, b, c] = np.real(-2j * np.trace(Cm @ T[c]))
    CA = np.einsum('acd,bcd->ab', f, f)
    return float(np.mean(np.diag(CA))), float(np.max(np.abs(CA - np.mean(np.diag(CA)) * np.eye(N))))


# ======================================================================================================================
# 8. the scale chain (COPIED from notes/kk_repair_2026-09-27/working/quotient_running.py; offsets added, sec. 1.3)
# ======================================================================================================================
K1L = 1.0 / (16 * PI ** 2)
MBAR_PL = 2.435e18
MT_IN, MH_IN, ALS_IN, MW_IN = 172.57, 125.20, 0.1180, 80.3692


def sm_inputs(scale=(1.0, 1.0, 1.0)):
    Mt, als, MW = MT_IN, ALS_IN, MW_IN
    yt0 = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2_0 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY0 = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3_0 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    g1_0 = math.sqrt(5 / 3) * gY0
    return [g1_0 * scale[0], g2_0 * scale[1], g3_0 * scale[2], yt0]


REP = {'SU3': {'1': (1, 0, 0), '3': (3, .5, 4 / 3), '3b': (3, .5, 4 / 3), '6': (6, 2.5, 10 / 3), '8': (8, 3, 3)},
       'SU2': {'1': (1, 0, 0), '2': (2, .5, .75), '3': (3, 2, 2)}}
CG = {'SU3': 3.0, 'SU2': 2.0, 'U1': 0.0}


def coeffs(factors, fermions, scalars):
    """factors: list of types ('SU3','SU2','U1'); fermions/scalars: list of (reps tuple, mult) with U1 entries = charge.
    fermions = left-handed Weyl; scalars = complex (use mult 0.5 for a real multiplet)."""
    n = len(factors)
    b = np.array([-11 / 3 * CG[f] for f in factors])
    B = np.diag([-34 / 3 * CG[f] ** 2 for f in factors])
    for kind, lst in (('F', fermions), ('S', scalars)):
        for reps, mult in lst:
            data = []
            for f, r in zip(factors, reps):
                data.append((1, r * r, r * r) if f == 'U1' else REP[f][r])
            dims = [d[0] for d in data]
            S2 = [data[a][1] * np.prod([dims[c] for c in range(n) if c != a]) for a in range(n)]
            C2 = [d[2] for d in data]
            for a in range(n):
                if kind == 'F':
                    b[a] += mult * 2 / 3 * S2[a]
                    B[a, a] += mult * (2 * C2[a] + 10 / 3 * CG[factors[a]]) * S2[a]
                else:
                    b[a] += mult * 1 / 3 * S2[a]
                    B[a, a] += mult * (4 * C2[a] + 2 / 3 * CG[factors[a]]) * S2[a]
                for c in range(n):
                    if c != a:
                        B[a, c] += mult * (2.0 if kind == 'F' else 4.0) * C2[c] * S2[a]
    return b, B


S35 = math.sqrt(3 / 5)
SMF = ['U1', 'SU2', 'SU3']
SM_FERM = [((S35 / 6, '2', '3'), 3), ((-S35 * 2 / 3, '1', '3b'), 3), ((S35 / 3, '1', '3b'), 3),
           ((-S35 / 2, '2', '1'), 3), ((S35, '1', '1'), 3)]
SM_SCAL = [((S35 / 2, '2', '1'), 1)]
BSM_REF = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
LRF = ['SU3', 'SU2', 'SU2', 'U1']


def qt(bl):
    return math.sqrt(3 / 8) * bl      # SU(4)-normalised B-L charge


LR_FERM = [(('3', '2', '1', qt(1 / 3)), 3), (('3b', '1', '2', qt(-1 / 3)), 3),
           (('1', '2', '1', qt(-1)), 3), (('1', '1', '2', qt(1)), 3)]
PHI = (('1', '2', '2', 0.0), 1)
CONTENTS = {
    'LR-chi': [PHI, (('1', '1', '2', qt(-1)), 1), (('1', '2', '1', qt(-1)), 1)],             # declared content
    'LR-Delta': [PHI, (('1', '1', '3', qt(2)), 1), (('1', '3', '1', qt(2)), 1)],             # control only
}
YUK2_SM = np.array([17 / 10, 3 / 2, 2.0])
YUK2_LR = np.array([2.0, 1.5, 1.5, 0.5])
OPT = dict(rtol=1e-10, atol=1e-12, method='DOP853')


class Chain:
    """SM two-loop running from M_t to m_WR; tree or MS-bar one-loop matching to G_3221 at m_WR (g_L = g_R there, hence
    everywhere for the parity-symmetric content); two-loop G_3221 running; mu_* = root of D = 1/alpha3 - 1/alpha~ =
    target.  MSbar: 1/alpha~(m_WR+) gets + DELTA_MS (heavy W_R, Z'), target = + DELTA_MS (D_MS - D_DR at the KK end).
    tree: no offset, target 0 (the design brief's literal convention)."""

    def __init__(self, matching='MSbar', loops=2, content='LR-chi', sm_scale=(1.0, 1.0, 1.0)):
        self.matching, self.loops, self.content = matching, loops, content
        self.y0 = sm_inputs(sm_scale)
        self.bSM, self.BSM = coeffs(SMF, SM_FERM, SM_SCAL)
        self.b, self.B = coeffs(LRF, LR_FERM, CONTENTS[content])
        self.off = DELTA_MS if matching == 'MSbar' else 0.0
        self.target = DELTA_MS if matching == 'MSbar' else 0.0
        self._sm_cache = {}

    def sm_rhs(self, t, y):
        g = y[:3]; yt = y[3]; G2 = g * g
        dg = g * G2 * (K1L * self.bSM + (K1L * K1L * (self.BSM @ G2 - YUK2_SM * yt * yt) if self.loops == 2 else 0))
        dyt = K1L * yt * (4.5 * yt * yt - 17 / 20 * G2[0] - 9 / 4 * G2[1] - 8 * G2[2])
        return list(dg) + [dyt]

    def lr_rhs(self, t, y):
        g = y[:4]; yt = y[4]; G2 = g * g
        dg = g * G2 * (K1L * self.b + (K1L * K1L * (self.B @ G2 - YUK2_LR * yt * yt) if self.loops == 2 else 0))
        dyt = K1L * yt * (4.5 * yt * yt - 8 * G2[0] - 9 / 4 * G2[1] - 9 / 4 * G2[2] - 1 / 4 * G2[3])
        return list(dg) + [dyt]

    def run_sm(self, mu1):
        key = round(math.log(mu1), 12)
        if key not in self._sm_cache:
            s = solve_ivp(self.sm_rhs, (math.log(MT_IN), math.log(mu1)), self.y0, **OPT)
            self._sm_cache[key] = s.y[:, -1]
        return self._sm_cache[key]

    def D_sm_tree(self, mu):
        g1, g2, g3, yt = self.run_sm(mu)
        return 4 * PI / g3 ** 2 - (2.5 * 4 * PI / g1 ** 2 - 1.5 * 4 * PI / g2 ** 2)

    def to_lr(self, ysm):
        g1, g2, g3, yt = ysm
        a1i, a2i = 4 * PI / g1 ** 2, 4 * PI / g2 ** 2
        ati = 2.5 * a1i - 1.5 * a2i + self.off
        return [g3, g2, g2, math.sqrt(4 * PI / ati), yt]

    def corner(self):
        """the single-scale corner: the m_WR at which the G_3221 window closes, D_tree_SM(m) = offset + target."""
        f = lambda L: self.D_sm_tree(math.exp(L)) - (self.off + self.target)
        return math.exp(brentq(f, math.log(1e3), math.log(1e19), xtol=1e-12))

    def crossing(self, mWR, mu_max=1e24):
        y0 = self.to_lr(self.run_sm(mWR))
        s = solve_ivp(self.lr_rhs, (math.log(mWR), math.log(mu_max)), y0, dense_output=True, **OPT)
        f = lambda L: 4 * PI / s.sol(L)[0] ** 2 - 4 * PI / s.sol(L)[3] ** 2 - self.target
        Ls = np.linspace(math.log(mWR), math.log(mu_max), 400)
        v = [f(L) for L in Ls]
        for i in range(len(Ls) - 1):
            if v[i] * v[i + 1] <= 0:
                L = brentq(f, Ls[i], Ls[i + 1], xtol=1e-12)
                return math.exp(L), [float(x) for x in s.sol(L)]
        return None, None

    def mu_star(self, mWR, corner=None):
        """(mu_*, flag, couplings at mu_*): flag 'CAPPED' (SINGLE-SCALE-CAPPED) if mWR >= the corner."""
        c = self.corner() if corner is None else corner
        if mWR >= c:
            return c, 'SINGLE-SCALE-CAPPED', None
        mu, y = self.crossing(mWR)
        if mu is None:
            return None, 'NO-CROSSING', None
        return mu, ('OK' if mu <= MBAR_PL else 'ABOVE-PLANCK'), y

    def g2_at(self, mu):
        return float(self.run_sm(mu)[1])


# ======================================================================================================================
# 9. links, sigma, labels
# ======================================================================================================================
def spec_stats(M):
    M = np.sort(np.abs(np.asarray(M, float)))
    s2 = float(np.sum(M ** 2))
    meff = math.sqrt(float(np.sum(M ** 4)) / s2)
    return M, s2, meff


def mwr_L1(M, K=K_A7):
    _, s2, _ = spec_stats(M)
    return math.sqrt(s2 / K)


def mwr_L2(M, chain, conv='cone'):
    """m_WR at the Majorana ceiling: cone M_WR = g_R(m) M_3/y_ceil; brief M_WR = g_R(m) M_3/(sqrt2 y_ceil)."""
    M3 = float(np.max(np.abs(M)))
    div = Y_CEIL if conv == 'cone' else math.sqrt(2.0) * Y_CEIL
    m = 0.54 * M3 / div
    for _ in range(8):
        m = chain.g2_at(m) * M3 / div
    return m


def sigma_of(mu, meff, tk=T_K, chat4=CHAT4):
    if mu is None:
        return float('inf')                    # no crossing below 1e24 GeV (never for the comparison sets; flagged)
    return (mu / tk) ** 2 / (4.0 * chat4 * meff ** 2)


def meff_star(mu, tk=T_K, chat4=CHAT4):
    if mu is None:
        return float('inf')
    return mu / (tk * math.sqrt(4.0 * chat4))


def decisive_label(sigmas, sigma_cap, s1_pass):
    """protocol sec. 3: FULL / OVERLAP / FAIL / MARGINAL (FULL and OVERLAP also need the S1 structural conditions)."""
    if not sigmas:
        return 'EMPTY'
    full = all(s >= SIGMA_HI for s in sigmas) and sigma_cap >= SIGMA_HI
    over = any(s >= SIGMA_HI for s in sigmas)
    fail = all(s <= SIGMA_LO for s in sigmas)
    if (full or over) and not s1_pass:
        return 'MARGINAL (S1 STRUCTURAL FAIL)'
    if full:
        return 'FULL'
    if over:
        return 'OVERLAP'
    if fail:
        return 'FAIL'
    return 'MARGINAL'


LABEL_FLAGS = ('OK', 'SINGLE-SCALE-CAPPED')      # rows with ABOVE-PLANCK or NO-CROSSING are excluded from labels (counted)


def label_of_rows(rows, cap_row, s1_pass, key='sigma', flag_key='flag'):
    """The label of evaluated rows (protocol sec. 3.1, round-1 F7): rows flagged ABOVE-PLANCK or NO-CROSSING are excluded
    and counted; the cap-level row enters only the FULL condition.  Returns (label, n_excluded, n_capped)."""
    use = [r for r in rows if r[flag_key] in LABEL_FLAGS]
    n_excl = len(rows) - len(use)
    n_cap = sum(1 for r in rows if r[flag_key] == 'SINGLE-SCALE-CAPPED')
    sc = cap_row[key] if (cap_row is not None and cap_row[flag_key] in LABEL_FLAGS) else -float('inf')
    return decisive_label([r[key] for r in use], sc, s1_pass), n_excl, n_cap


def pu_label(decisive, label_A, label_B, card_holds):
    """protocol sec. 3.3 (round-1 F3): SUPERSELECTED iff set (a) decides, label B is FULL or OVERLAP and the card holds;
    REFORMULATION iff set (a) decides, label A is FAIL and not SUPERSELECTED (both conditions can hold, since sigma^B >=
    sigma^A on the r >= 1 subset; SUPERSELECTED is tested first); INCONCLUSIVE otherwise (always when set (b) decides)."""
    if decisive == 'a' and label_B in ('FULL', 'OVERLAP') and card_holds:
        return 'P_U SUPERSELECTED'
    if decisive == 'a' and label_A == 'FAIL':
        return 'P_U REFORMULATION'
    return 'P_U INCONCLUSIVE'


def evaluate_entry(entry, chain, corner, link='L1', K=K_A7, tk=T_K, chat4=CHAT4, m_fixed=None, m_gen=M_R_GEN):
    """One heavy spectrum (protocol secs. 1.1, 2.2): m_WR from the link (L1, L2 cone, L2 brief) or fixed (m_fixed: label B),
    mu_* from the chain (capped at the corner), sigma, M_eff*, r = m_WR(L1)/m_gen, and the couplings used by R8
    (g4 = g3 at mu_*, g_R at m_WR = the SM g2 there)."""
    M, s2, meff = spec_stats(entry['M'])
    if m_fixed is not None:
        m = float(m_fixed)
    elif link == 'L1':
        m = math.sqrt(s2 / K)
    elif link == 'L2':
        m = mwr_L2(M, chain, 'cone')
    elif link == 'L2brief':
        m = mwr_L2(M, chain, 'brief')
    else:
        raise ValueError(link)
    mu, flag, y = chain.mu_star(m, corner)
    m_eff_wr = min(m, corner)
    if y is not None:
        g4 = float(y[0])
    else:
        g4 = float(chain.run_sm(corner)[2])
    return dict(M=[float(x) for x in M], meff=meff, s2=s2, mWR=m, mWR_eff=m_eff_wr, mu=mu, flag=flag,
                sigma=sigma_of(mu, meff, tk, chat4), Meff_star=meff_star(mu, tk, chat4), g4=g4,
                gR_mWR=float(chain.g2_at(m_eff_wr)), r=math.sqrt(s2 / K) / m_gen,
                source=entry.get('source'), card=entry.get('card'), vt=entry.get('vt'), cls=entry.get('cls'))


def select_B(entries, m_gen=M_R_GEN, K=K_A7):
    """Label B's subset (round-1 F3): the entries with r = m_WR(L1)/m_gen >= 1, i.e. sqrt(sum M^2) >= sqrt(K) m_gen, for which
    the generation W_R mass m_gen is admissible on the elementary-gauge branch (m_gen <= m_WR(L1))."""
    return [e for e in entries if mwr_L1(e['M'], K) >= m_gen]


# ======================================================================================================================
# 10. comparison sets (round-1 F1, F2, F5; set (a) from Test BAU-L v3's cone cards, both X-parities)
# ======================================================================================================================
def _f(x):
    """A record number: the JSON writes non-finite values as the strings 'inf', '-inf', 'nan' (bau_common._jsonable);
    float() reads both forms."""
    return float(x)


def strict_pass(e):
    """COPIED from scripts/bau_common.py passes(): a point PASSES iff accepted, R_lo >= R_thr, R_core_lo >= R_thr/2 and not
    DL2; it is strict iff it also is HIERARCHICAL and Delta <= TUNE (record numbers read through float())."""
    p = bool(e.get('accepted')) and _f(e['R_lo']) >= R_THR and _f(e['R_core_lo']) >= R_THR / 2 and not e['DL2']
    return bool(p and e.get('hierarchical') and _f(e['Delta']) <= TUNE)


def passes_non_strict(e):
    """passes (bau_common.passes()[0]) but not strict: set (a') (round-1 F2)."""
    p = bool(e.get('accepted')) and _f(e['R_lo']) >= R_THR and _f(e['R_core_lo']) >= R_THR / 2 and not e['DL2']
    return bool(p and not (e.get('hierarchical') and _f(e['Delta']) <= TUNE))


def vt_of(e):
    """the real type-II coefficient of an exact point: sgn * avt (Test BAU record fields)."""
    return float(e['sgn']) * float(e['avt'])


def spec_key(M):
    return tuple('%.9e' % float(x) for x in sorted(np.abs(np.asarray(M, float))))


def _check_count(tag, st, summary):
    n = (summary or {}).get('n_passing_strict')
    if n is None or len(st) != int(n):
        raise RuntimeError("INCOMPLETE: %s: %d strict passes found, the record's n_passing_strict is %s" % (tag, len(st), n))


def _entry(e, source, card, parity=None):
    d = dict(source=source, card=card, M=[float(x) for x in e['M']], vt=vt_of(e), cls=int(e['cls']))
    if parity is not None:
        d['parities'] = [parity]
    return d


def dedup_by_spectrum(entries):
    """Deduplicate by spectrum (spec_key: sorted |M| to 10 significant digits), keeping the first occurrence; the X-parity
    tags of a duplicate are merged into it (a spectrum found under both declarations belongs to both parity subsets).
    Returns (unique entries, number of duplicates)."""
    out, idx = [], {}
    for e in entries:
        k = spec_key(e['M'])
        if k in idx:
            u = out[idx[k]]
            for p in e.get('parities', []):
                if p not in u['parities']:
                    u['parities'].append(p)
            u['duplicates'].append('%s %s' % (e['source'], e['card']))
        else:
            idx[k] = len(out)
            out.append(dict(e, parities=list(e.get('parities', [])), duplicates=[]))
    return out, len(entries) - len(out)


def parity_subset(entries, par):
    """The entries of set (a) (or (a')) found under the X-parity declaration par ('P' or 'PZ')."""
    return [e for e in entries if par in e.get('parities', [])]


def load_set_b(log=say):
    """Set (b) and its variants (round-1 F1): the strict passes of T0-P(real) in Test BAU run 1 and of cards S + S-profile
    (P_F) in Test BAU-S run 1, both histories.  Returns dict(b = the vt > 0 entries (the triplet reading with P_F),
    full = all, neg = the vt < 0 (class-2) entries, counts).  Every card's strict count must equal its n_passing_strict;
    the records must carry their frozen prefixes and not be dry or synthetic runs (Test BAU run 1 has no such fields)."""
    full, counts = [], {}
    sha, ok = pin_file('results/bau_run_run1.json', INPUT_PINS['results/bau_run_run1.json'])
    if not ok:
        raise RuntimeError('INCOMPLETE: bau_run_run1.json sha256 mismatch: %s' % sha)
    d = json.loads((SR / 'results/bau_run_run1.json').read_text(encoding='utf-8'))
    if d.get('frozen_prefix_sha256') != BAU_PREFIX_SHA:
        raise RuntimeError('INCOMPLETE: bau_run_run1.json was not written under the Test BAU prefix')
    if d.get('dry_run') not in (None, False) or d.get('synthetic') not in (None, False):
        raise RuntimeError('INCOMPLETE: bau_run_run1.json is a dry or synthetic record')
    for key in BAU_CARD_KEYS:
        card = d['cards'][key]
        st = [e for e in card['exact'] if strict_pass(e)]
        _check_count('BAU run1 ' + key, st, card['summary'])
        counts['BAU run1 ' + key] = dict(strict=len(st), frozen=card['summary']['n_passing_strict'],
                                         vt_neg=sum(1 for e in st if vt_of(e) < 0))
        full += [_entry(e, 'BAU run1', key) for e in st]
    sha, ok = pin_file('results/bau_sign_run_run1.json', INPUT_PINS['results/bau_sign_run_run1.json'])
    if not ok:
        raise RuntimeError('INCOMPLETE: bau_sign_run_run1.json sha256 mismatch: %s' % sha)
    d = json.loads((SR / 'results/bau_sign_run_run1.json').read_text(encoding='utf-8'))
    if d.get('frozen_prefix_sha256') != BAUS_PREFIX_SHA:
        raise RuntimeError('INCOMPLETE: bau_sign_run_run1.json was not written under the Test BAU-S prefix')
    if d.get('dry_run') is not False or d.get('synthetic') is not False:
        raise RuntimeError('INCOMPLETE: bau_sign_run_run1.json is a dry or synthetic record')
    for key in sorted(d['jobs']):
        if not key.startswith(BAUS_JOB_PREFIXES):
            continue
        j = d['jobs'][key]
        st = [e for e in j.get('exact', []) if strict_pass(e)]
        _check_count('BAU-S run1 ' + key, st, j['summary'])
        counts['BAU-S run1 ' + key] = dict(strict=len(st), frozen=j['summary'].get('n_passing_strict'),
                                           vt_neg=sum(1 for e in st if vt_of(e) < 0))
        full += [_entry(e, 'BAU-S run1', key) for e in st]
    b = [e for e in full if e['vt'] > 0]
    neg = [e for e in full if e['vt'] < 0]
    for k, v in counts.items():
        log('  set (b) source %-32s strict %3d (= n_passing_strict %s) ; vt < 0: %d' % (k, v['strict'], v['frozen'], v['vt_neg']))
    log('  set (b) = vt > 0 (triplet reading with P_F): %d ; (b-full): %d ; (b-neg) vt < 0 (class 2): %d ; vt = 0: %d'
        % (len(b), len(full), len(neg), len(full) - len(b) - len(neg)))
    return dict(b=b, full=full, neg=neg, counts=counts, n_distinct=len(set(spec_key(e['M']) for e in full)))


def baul_complete(d, expected_prefix, run_n):
    """(ok, reasons): a complete Test BAU-L run under the prefix (round-1 F5; the job and verdict keys of Test BAU-L v3)."""
    reasons = []
    if d.get('run') != run_n:
        reasons.append('run field %r differs from %d' % (d.get('run'), run_n))
    if d.get('frozen_prefix_sha256') != expected_prefix:
        reasons.append('prefix %r differs from the pinned one' % d.get('frozen_prefix_sha256'))
    if d.get('dry_run') is not False:
        reasons.append('dry_run is %r' % d.get('dry_run'))
    if d.get('synthetic') is not False:
        reasons.append('synthetic is %r' % d.get('synthetic'))
    if d.get('failed'):
        reasons.append('failed jobs %r' % d.get('failed'))
    jobs = d.get('jobs') if isinstance(d.get('jobs'), dict) else {}
    miss = [k for k in BAUL_CARD_KEYS if k not in jobs]
    if miss:
        reasons.append('jobs %s missing' % ', '.join(miss))
    V = d.get('verdict') if isinstance(d.get('verdict'), dict) else {}
    missv = [k for k in BAUL_VERDICT_KEYS if k not in V]
    if missv:
        reasons.append('verdict items %s missing' % ', '.join(missv))
    fl = d.get('card_FL')
    if d.get('card_FL_status') != 'ok' or not isinstance(fl, dict) or fl.get('synthetic') is not False:
        reasons.append('card F-L missing, failed or synthetic (status %r)' % d.get('card_FL_status'))
    return (not reasons), reasons


BAUL_FLAGS = (('marginal', ' (MARGINAL)'), ('ew_dominated', ' EW-DOMINATED'), ('ceiling', ' CEILING'),
              ('tune_edge', ' TUNE-EDGE'))


def _baul_label(v):
    L = v.get('label') or {}
    out = dict(primary=L.get('primary'), H1=L.get('H1'), H2=L.get('H2'))
    out.update({k: bool(v.get(k)) for k, _ in BAUL_FLAGS})
    return out


def baul_flags_str(l):
    return ''.join(s for k, s in BAUL_FLAGS if l.get(k))


def baul_label_str(l):
    """A Test BAU-L card label with its histories and flags, as Test BAU-L prints it."""
    return '%s%s [H1 %s, H2 %s]' % (l['primary'], baul_flags_str(l), l['H1'], l['H2'])


def load_set_a(run_n=1, root=None, expected_prefix=None, log=say, pattern=None):
    """Set (a) (round-1 F1, F2, F5; Test BAU-L v4): Test BAU-L's records of the strict passes of its cone cards, both
    histories: verdict['L-II union']['strict_records'] (L-II's union: L-II, L-II-U and L-II-Y; X-parity P, vt < 0; each
    record tagged with its card) and verdict['L-II+']['strict_records'] (X-parity P o Z2^L, vt > 0), PLUS the card F-L rows
    with strict_L = True (evaluated and reproduced, as card F-L's own 'strict' count; recorded class-2 points, X-parity P),
    deduplicated by spectrum, each entry tagged with its X-parity.  Never read: V3-L, V4-L, V-capG (variants), V6-L
    (option 1's content, not the cone's) and the pooled labels.  Also set (a') = the cone jobs' non-strict passes, and Test
    BAU-L's labels (doublet content with the parity that gives it and its flags; L-II over the union; L-II+).  Reads
    <root>/baul_run_run<N>.json (root = SR/results in a run; the synthetic records of control LA and of the dry runs use
    the file name SYNTH_BAUL_PATTERN); N must be the first complete Test BAU-L run under the prefix.
    Raises RuntimeError('INCOMPLETE: ...') on any failed check: per cone job, the strict count of its exact records
    different from its n_passing_strict; per history, the union's records not numbering L-II + L-II-U + L-II-Y (L-II+'s
    records not numbering L-II+'s), a record of another card, or, per card and history, records that are not the job's
    strict passes (the same spectra); a record whose vt sign contradicts its card's X-parity; a card F-L strict_L count
    different from the card's count, or a strict_L row with vt >= 0."""
    root = pathlib.Path(root) if root is not None else RESULTS
    pattern = pattern or BAUL_PATTERN
    expected_prefix = expected_prefix if expected_prefix is not None else BAUL_PREFIX_SHA
    if expected_prefix == 'TO_BE_PINNED':
        raise RuntimeError('INCOMPLETE: BAUL_PREFIX_SHA is not pinned')
    path = root / (pattern % run_n)
    if not path.exists():
        raise RuntimeError('INCOMPLETE: %s not found (Test S runs after Test BAU-L)' % path)
    for k in range(1, run_n):
        pk = root / (pattern % k)
        if pk.exists():
            okk, _ = baul_complete(json.loads(pk.read_text(encoding='utf-8')), expected_prefix, k)
            if okk:
                raise RuntimeError('INCOMPLETE: baul_run_run%d.json is an earlier complete Test BAU-L run under the prefix' % k)
    sha = sha256_file(path)
    try:
        rel = str(path.resolve().relative_to(SR.resolve())).replace('\\', '/')
    except ValueError:
        rel = str(path)
    _PIN_LOG[rel] = dict(sha256=sha, expected=None, ok=True)
    d = json.loads(path.read_text(encoding='utf-8'))
    res = set_a_from_record(d, expected_prefix, run_n, log=log, name=path.name)
    res.update(sha256=sha, path=str(path))
    return res


def set_a_from_record(d, expected_prefix, run_n, log=say, name='record'):
    """The checks and the reading of load_set_a() on a Test BAU-L record in memory (control LA also runs it on the pinned
    record written by the frozen Test BAU-L code, with its top-level flags patched in memory)."""
    ok, reasons = baul_complete(d, expected_prefix, run_n)
    if not ok:
        raise RuntimeError('INCOMPLETE: %s: %s' % (name, '; '.join(reasons)))
    a_prime_raw, counts, job_keys = [], {}, {}
    for card, par in BAUL_CONE_CARDS:                    # per job: the exact records' strict count = n_passing_strict
        for h in BAUL_HISTORIES:
            key = '%s|%s' % (card, h)
            job = d['jobs'][key]
            ex = job.get('exact', [])
            st = [e for e in ex if strict_pass(e)]
            _check_count('BAU-L ' + key, st, job.get('summary'))
            pa = [e for e in ex if passes_non_strict(e)]
            counts['BAU-L ' + key] = dict(strict=len(st), frozen=job['summary']['n_passing_strict'],
                                          non_strict_passes=len(pa), parity=par)
            job_keys[key] = sorted(spec_key(e['M']) for e in st)
            a_prime_raw += [_entry(e, 'BAU-L %s (non-strict)' % card, key, par) for e in pa]
    V = d['verdict']
    raw, n_records = [], {}
    for vkey, cards, par in BAUL_RECORD_SOURCES:         # the strict records (the spectra of set (a))
        by_h = V[vkey].get('strict_records') or {}
        for h in BAUL_HISTORIES:
            recs = by_h.get(h) or []
            other = sorted(set(str(r.get('card')) for r in recs if r.get('card') not in cards))
            if other:
                raise RuntimeError("INCOMPLETE: verdict['%s'] %s: records of cards %s" % (vkey, h, other))
            n_j = sum(counts['BAU-L %s|%s' % (c, h)]['strict'] for c in cards)
            if len(recs) != n_j:
                raise RuntimeError("INCOMPLETE: verdict['%s'] lists %d strict records in %s, the jobs %s have %d"
                                   % (vkey, len(recs), h, ' + '.join(cards), n_j))
            for c in cards:
                if sorted(spec_key(r['M']) for r in recs if r.get('card') == c) != job_keys['%s|%s' % (c, h)]:
                    raise RuntimeError("INCOMPLETE: verdict['%s'] %s: the records of %s are not the strict passes of job %s|%s"
                                       % (vkey, h, c, c, h))
            wrong = sum(1 for r in recs if vt_of(r) * PARITY_SIGN[par] <= 0)
            if wrong:
                raise RuntimeError("INCOMPLETE: verdict['%s'] %s: %d strict records with a vt sign contradicting %s"
                                   % (vkey, h, wrong, PARITY_NAMES[par]))
            n_records['%s|%s' % (vkey, h)] = len(recs)
            raw += [_entry(r, 'BAU-L ' + r['card'], '%s|%s' % (r['card'], h), par) for r in recs]
    FL = d['card_FL']
    fl_rows = [x for x in FL.get('rows', []) if x.get('evaluated') and x.get('reproduced') and x.get('strict_L')]
    n_fl = (FL.get('counts') or {}).get('strict')
    if n_fl is None or len(fl_rows) != int(n_fl):
        raise RuntimeError("INCOMPLETE: card F-L: %d rows with strict_L, the record's count is %s" % (len(fl_rows), n_fl))
    if any(float(x['vt']) >= 0 for x in fl_rows):
        raise RuntimeError('INCOMPLETE: card F-L: a strict_L row with vt >= 0 (card F-L holds recorded class-2 points)')
    fl = [dict(source='BAU-L F-L', card='F-L %s cls %s' % (x.get('history'), x.get('cls')),
               M=[float(v) for v in x['M']], vt=float(x['vt']), cls=int(x['cls']), parities=['P']) for x in fl_rows]
    a, n_dup = dedup_by_spectrum(raw + fl)
    a_prime, n_dup_prime = dedup_by_spectrum(a_prime_raw)
    dc = V['doublet content']
    dcl = dict(label=dc.get('label'), parity=dc.get('parity'), L_II=dc.get('L_II'), L_II_plus=dc.get('L_II_plus'))
    dcl.update({k: bool(dc.get(k)) for k, _ in BAUL_FLAGS})
    labels = dict(doublet_content=dcl, L_II=_baul_label(V['L-II union']), L_II_plus=_baul_label(V['L-II+']))
    by_card = {card: sum(counts['BAU-L %s|%s' % (card, h)]['strict'] for h in BAUL_HISTORIES) for card, _ in BAUL_CONE_CARDS}
    n_par = {p: len(parity_subset(a, p)) for p in PARITY_NAMES}
    n_both = sum(1 for e in a if len(e['parities']) > 1)
    for k, c in counts.items():
        log('  set (a) source %-18s %-18s strict %3d (= n_passing_strict %s) ; non-strict passes %d'
            % (k, PARITY_NAMES[c['parity']], c['strict'], c['frozen'], c['non_strict_passes']))
    log('  set (a) strict records read: %s (each = the jobs\' strict passes)' % n_records)
    log("  set (a): cone cards %s + F-L strict_L %d - duplicates %d = %d ; X-parity P %d, X-parity P o Z2^L %d (both %d) ;"
        " set (a'): %d" % (by_card, len(fl), n_dup, len(a), n_par['P'], n_par['PZ'], n_both, len(a_prime)))
    log('  Test BAU-L: doublet content %s%s under %s ; L-II (with L-II-U and L-II-Y) %s ; L-II+ %s'
        % (dcl['label'], baul_flags_str(dcl), dcl['parity'], baul_label_str(labels['L_II']),
           baul_label_str(labels['L_II_plus'])))
    return dict(a=a, raw=raw, fl=fl, a_prime=a_prime, counts=counts, n_records=n_records, by_card=by_card, n_fl=len(fl),
                n_dup=n_dup, n_dup_prime=n_dup_prime, n_parity=n_par, n_both=n_both, labels=labels, run=run_n)


def _synth_point(rng, cap, passes=True, hier=True, delta=1.0, sgn=-1, M=None):
    M3 = cap * 10 ** (-rng.uniform(0.0, 2.5))
    M2 = M3 * 10 ** (-rng.uniform(0.3, 1.5))
    M1 = M2 * 10 ** (-rng.uniform(0.5, 5.0))
    cls = int(rng.integers(8, 16)) if sgn > 0 else int(rng.integers(0, 8))
    return dict(accepted=True, R_lo=(2.0 if passes else 0.5), R_core_lo=2.0, DL2=False, hierarchical=bool(hier),
                Delta=float(delta), M=(list(M) if M is not None else [M1, M2, M3]), sgn=int(sgn), avt=1.5e-10, cls=cls)


SYNTH_BAUL_CASES = ('ok', 'empty', 'count', 'count_plus', 'sign', 'union', 'records', 'card', 'dry', 'synthetic', 'prefix',
                    'run_field', 'missing_job', 'missing_verdict', 'fl_count', 'fl_failed', 'fl_synthetic', 'fl_vt',
                    'incomplete')


def write_synthetic_baul(dirpath, run_n, prefix, cap, seed, case='ok', pattern=None):
    """A SYNTHETIC Test BAU-L-format record (Test BAU-L v4 layout; control LA and the synthetic dry runs).  Cone jobs:
    'L-II|H1' (zero strict passes, one non-strict), 'L-II|H2' (three strict, one with R_lo written 'inf'; two non-strict,
    one with Delta 'inf'; two failures), 'L-II-U|H1' (one strict), 'L-II-U|H2' and 'L-II-Y|H1' (none), 'L-II-Y|H2' (one
    strict with an L-II spectrum), 'L-II+|H1' (two strict, vt > 0), 'L-II+|H2' (one strict with an L-II spectrum: both
    parities; one non-strict); the excluded jobs V3-L, V4-L, V-capG, V6-L with strict passes that must be ignored; the
    verdict items 'L-II union' (the strict records of L-II, L-II-U and L-II-Y, tagged by card, in Test BAU-L's field set),
    'L-II+' (its strict records), 'doublet content' (with flags) and the pooled items; card F-L with two strict_L rows (one
    with an L-II spectrum), one without strict_L and one not reproduced.  Sub-flags are set on PASS labels only, as Test
    BAU-L sets them.  The file is <dirpath>/SYNTH_BAUL_PATTERN % run_n (a name distinct from Test BAU-L's records).  case
    (SYNTH_BAUL_CASES): 'ok'; 'empty' (no strict pass in any cone card or F-L row: accepted, set (a) empty); the others
    break one property and must be refused."""
    rng = np.random.default_rng(seed)

    def P(**kw):
        return _synth_point(rng, cap, **kw)
    l2_h1 = [P(passes=False) for _ in range(3)] + [P(hier=False)]
    l2_h2 = [P(), P(), P(), P(hier=False), P(delta=12.0)] + [P(passes=False) for _ in range(2)]
    l2_h2[2]['R_lo'] = 'inf'                                      # the JSON form of a non-finite number
    l2_h2[4]['Delta'] = 'inf'
    exact = {'L-II|H1': l2_h1, 'L-II|H2': l2_h2,
             'L-II-U|H1': [P(), P(passes=False)], 'L-II-U|H2': [P(passes=False)],
             'L-II-Y|H1': [P(passes=False)], 'L-II-Y|H2': [P(M=l2_h2[1]['M'])],
             'L-II+|H1': [P(sgn=+1), P(sgn=+1)], 'L-II+|H2': [P(sgn=+1, M=l2_h2[2]['M']), P(sgn=+1, hier=False)],
             'V3-L|H1': [P()], 'V3-L|H2': [], 'V4-L|H1': [P()], 'V4-L|H2': [], 'V-capG|H1': [P()], 'V-capG|H2': [],
             'V6-L|H1': [P(sgn=+1)], 'V6-L|H2': []}
    if case == 'empty':
        for k in BAUL_CARD_KEYS:
            exact[k] = [e for e in exact[k] if not strict_pass(e)]
    jobs = {k: dict(summary=dict(n_passing_strict=sum(1 for e in ex if strict_pass(e)),
                                 label=('PASS' if any(strict_pass(e) for e in ex) else
                                        'FINE-TUNED-ONLY' if any(passes_non_strict(e) for e in ex) else 'THEORY-LIMITED')),
                    exact=ex) for k, ex in exact.items()}

    def srec(card, e):                                            # Test BAU-L's strict_records field set
        return dict(card=card, cls=e['cls'], u=[0.5], seed_key=None, R_lo=e['R_lo'], R_hi=3.0, R_core_lo=e['R_core_lo'],
                    avt=e['avt'], sgn=e['sgn'], thvt=None, Delta=e['Delta'], ml=1e-3, Sigma=0.06, mbb=0.01, M=list(e['M']),
                    doublet={})

    def recs(cards, h):
        return [srec(c, e) for c in cards for e in exact['%s|%s' % (c, h)] if strict_pass(e)]

    def lab(p, h1, h2, **fl):                                     # sub-flags only on PASS labels (as Test BAU-L)
        return dict(label=dict(primary=p, H1=h1, H2=h2), marginal=False, ew_dominated=bool(fl.get('ew')) and p == 'PASS',
                    ceiling=False, tune_edge=bool(fl.get('te')) and p == 'PASS')
    top = 'FINE-TUNED-ONLY' if case == 'empty' else 'PASS'
    verdict = {c: lab(jobs[c + '|H1']['summary']['label'], jobs[c + '|H1']['summary']['label'],
                      jobs[c + '|H2']['summary']['label']) for c in ('L-II', 'L-II-U', 'L-II-Y', 'V3-L', 'V4-L', 'V-capG',
                                                                        'V6-L')}
    verdict['L-II union'] = dict(lab(top, top, top, ew=True, te=True),
                                 strict_records={h: recs(BAUL_UNION_CARDS, h) for h in BAUL_HISTORIES})
    verdict['L-II+'] = dict(lab(top, top, top), strict_records={h: recs(('L-II+',), h) for h in BAUL_HISTORIES})
    for k in ('V3-L pooled', 'V-capG pooled', 'V6-L pooled'):
        verdict[k] = lab('PASS', 'PASS', 'PASS')
    verdict['doublet content'] = dict(label=top, parity='both', L_II=top, L_II_plus=top, marginal=False, ew_dominated=False,
                                      ceiling=False, tune_edge=False)
    dup = dict(history='H2', cls=2, evaluated=True, reproduced=True, strict_L=True, M=list(l2_h2[0]['M']), vt=-2.0e-10)
    rows = [dup, dict(history='H2', cls=2, evaluated=True, reproduced=True, strict_L=True, M=P()['M'], vt=-2.2e-10),
            dict(history='H2', cls=2, evaluated=True, reproduced=True, strict_L=False, M=P()['M'], vt=-4.0e-10),
            dict(history='H2', cls=2, evaluated=True, reproduced=False, strict_L=True, M=P()['M'], vt=-2.4e-10)]
    if case == 'empty':
        for x in rows:
            x['strict_L'] = False
    rec = dict(run=run_n, frozen_prefix_sha256=prefix, dry_run=False, synthetic=False, jobs=jobs, verdict=verdict,
               job_keys=sorted(jobs), card_FL=dict(rows=rows, counts=dict(strict=sum(1 for x in rows if x['strict_L'] and
                                                                                     x['reproduced'])), synthetic=False),
               card_FL_status='ok',
               note='SYNTHETIC Test BAU-L-format record written by tss_controls.py control LA (development; not physics)')
    if case == 'empty':
        expected = dict(by_card={'L-II': 0, 'L-II-U': 0, 'L-II-Y': 0, 'L-II+': 0}, fl=0, dup=0, a=0, P=0, PZ=0, both=0,
                        a_prime=4, dc='FINE-TUNED-ONLY', dc_parity='both', L_II='FINE-TUNED-ONLY',
                        L_II_plus='FINE-TUNED-ONLY')
    else:
        expected = dict(by_card={'L-II': 3, 'L-II-U': 1, 'L-II-Y': 1, 'L-II+': 3}, fl=2, dup=3, a=7, P=5, PZ=3, both=1,
                        a_prime=4, dc='PASS', dc_parity='both', L_II='PASS', L_II_plus='PASS')
    if case == 'count':
        jobs['L-II|H2']['summary']['n_passing_strict'] = 4
    elif case == 'count_plus':
        jobs['L-II+|H1']['summary']['n_passing_strict'] = 3
    elif case == 'sign':
        verdict['L-II+']['strict_records']['H1'][0]['sgn'] = -1
    elif case == 'union':
        verdict['L-II union']['strict_records']['H2'] = [r for r in verdict['L-II union']['strict_records']['H2']
                                                         if r['card'] != 'L-II-Y']
    elif case == 'records':
        verdict['L-II union']['strict_records']['H2'][0]['M'] = [1.01 * x for x in l2_h2[0]['M']]
    elif case == 'card':
        verdict['L-II union']['strict_records']['H1'][0]['card'] = 'V3-L'
    elif case == 'dry':
        rec['dry_run'] = True
    elif case == 'synthetic':
        rec['synthetic'] = True
    elif case == 'prefix':
        rec['frozen_prefix_sha256'] = '0' * 64
    elif case == 'run_field':
        rec['run'] = run_n + 1
    elif case == 'missing_job':
        del jobs['L-II+|H2']
    elif case == 'missing_verdict':
        del verdict['doublet content']
    elif case == 'fl_count':
        rec['card_FL']['counts']['strict'] = 3
    elif case == 'fl_failed':
        rec['card_FL_status'] = 'FAILED: synthetic failure'
    elif case == 'fl_synthetic':
        rec['card_FL']['synthetic'] = True
    elif case == 'fl_vt':
        rows[1]['vt'] = 2.2e-10
    elif case == 'incomplete':
        rec = dict(run=run_n, frozen_prefix_sha256=prefix, dry_run=False, synthetic=False, failed=[3],
                   verdict_line='Test BAU-L: INCOMPLETE (1 job(s) failed)')
    elif case not in ('ok', 'empty'):
        raise ValueError(case)
    dirpath = _guard_out_path(pathlib.Path(dirpath))
    dirpath.mkdir(parents=True, exist_ok=True)
    p = _guard_out_path(dirpath / ((pattern or SYNTH_BAUL_PATTERN) % run_n))
    p.write_text(json.dumps(_jsonable(rec), indent=1), encoding='ascii')
    return p, expected


def synthetic_set(n, seed, cap, neg_frac=0.0):
    """SYNTHETIC development spectra (tss_run.py with TSS_SYNTH=1 only), with a synthetic vt sign."""
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        M3 = cap * 10 ** (-rng.uniform(0.0, 2.5))
        M2 = M3 * 10 ** (-rng.uniform(0.3, 1.5))
        M1 = M2 * 10 ** (-rng.uniform(0.5, 5.0))
        vt = (-1.0 if rng.uniform() < neg_frac else 1.0) * 1e-10
        out.append(dict(source='SYNTHETIC', card='synth', M=[M1, M2, M3], vt=vt, cls=2 if vt < 0 else 10))
    return out


# ======================================================================================================================
# 11. W_B bookkeeping: Wilson-line weight scan (COPIED from notes/topology_2026-09-25/working/topo_projection_scan.py)
# ======================================================================================================================
COL = (0, 1, 2)
LEP = 3


def _name4(i):
    return 'l' if i == LEP else 'q%d' % (i + 1)


def topo_fields():
    F = {}
    F['X(4,1,2)'] = [((_name4(i), 'up' if s > 0 else 'dn'), (tuple(1 if k == i else 0 for k in range(4)), 0, s))
                     for i in range(4) for s in (1, -1)]
    rh = [(i, s) for i in range(4) for s in (1, -1)]
    S = []
    for x in range(8):
        for y in range(x, 8):
            (i, s), (j, t) = rh[x], rh[y]
            A = [0, 0, 0, 0]
            A[i] += 1
            A[j] += 1
            S.append((((_name4(i), s), (_name4(j), t)), (tuple(A), 0, s + t)))
    F['S=Sym2(C8)'] = S
    F['H(1,2,2)'] = [(('L' + ('+' if sl > 0 else '-'), 'R' + ('+' if sr > 0 else '-')), ((0, 0, 0, 0), sl, sr))
                     for sl in (1, -1) for sr in (1, -1)]
    T = []
    for i in range(4):
        for j in range(4):
            A = [0, 0, 0, 0]
            A[i] += 1
            A[j] -= 1
            kind = 'LQ' if (i == LEP) != (j == LEP) else ('diag' if i == j else 'oct')
            for sl in (1, -1):
                for sr in (1, -1):
                    T.append(((kind, _name4(i), _name4(j), sl, sr), (tuple(A), sl, sr)))
    F['(15,2,2)'] = T
    F['(6,1,1)'] = [((_name4(i), _name4(j)), (tuple(1 if k in (i, j) else 0 for k in range(4)), 0, 0))
                    for i in range(4) for j in range(i + 1, 4)]
    G = []
    for i in range(4):
        for j in range(4):
            if i != j:
                A = [0, 0, 0, 0]
                A[i] += 1
                A[j] -= 1
                G.append((('su4', _name4(i), _name4(j)), (tuple(A), 0, 0)))
    for s in (2, 0, -2):
        G.append((('su2L', s), ((0, 0, 0, 0), s, 0)))
        G.append((('su2R', s), ((0, 0, 0, 0), 0, s)))
    F['gauge'] = G
    F['psi_L(4,2,1)'] = [((_name4(i), sl), (tuple(1 if k == i else 0 for k in range(4)), sl, 0))
                         for i in range(4) for sl in (1, -1)]
    F['psi_R(4,1,2)'] = [((_name4(i), sr), (tuple(1 if k == i else 0 for k in range(4)), 0, sr))
                         for i in range(4) for sr in (1, -1)]
    return F


TOPO_FIELDS = topo_fields()


def topo_weight(w, H):
    A, sl, sr = w
    a, b, c = H
    return sum(Ai * ai for Ai, ai in zip(A, a)) + sl * b + sr * c


def _is_int(x):
    return Fr(x).denominator == 1


def analyse_holonomy(H):
    a, b, c = H
    su3 = all(_is_int(a[i] - a[j]) for i in COL for j in COL)
    su4 = su3 and all(_is_int(a[i] - a[LEP]) for i in COL)
    su2L = _is_int(2 * b)
    su2R = _is_int(2 * c)
    r = {f: [lab for lab, w in comps if _is_int(topo_weight(w, H))] for f, comps in TOPO_FIELDS.items()}
    Xz = r['X(4,1,2)']
    Sz = r['S=Sym2(C8)']
    Hz = r['H(1,2,2)']
    lepS = [x for x in Sz if x[0][0] == 'l' and x[1][0] == 'l']
    return dict(su3=su3, su4=su4, su2L=su2L, su2R=su2R, X=Xz, X_all_leptonic=bool(Xz) and all(x[0] == 'l' for x in Xz),
                higgs=Hz, LQ=len([x for x in r['(15,2,2)'] if x[0] == 'LQ']), sextet=len(r['(6,1,1)']),
                fermion_zero_modes=len(r['psi_L(4,2,1)']) + len(r['psi_R(4,1,2)']), S_leptonic=lepS,
                nuRnuR_isolated=(len(Sz) == 1 and Sz[0] in ((('l', 1), ('l', 1)), (('l', -1), ('l', -1)))),
                majorana_split=(0 < len(lepS) < 3))


def scan_holonomies(Nmax=12):
    seen = {}
    for N in range(1, Nmax + 1):
        for k in range(N):
            alpha = Fr(k, N)
            a = (alpha, alpha, alpha, -3 * alpha)
            for b in (Fr(0), Fr(1, 2)):
                for m in range(N):
                    c = Fr(m, N)
                    key = (alpha % 1, b, min(c % 1, (-c) % 1))
                    if key in seen:
                        continue
                    H = (a, b, c)
                    info = analyse_holonomy(H)
                    if not info['su3'] or not info['su2L'] or info['su4']:
                        continue
                    info['H'] = H
                    seen[key] = info
    return seen


def fermion_phases(H):
    return [complex(np.exp(2j * PI * float(topo_weight(w, H)))) for f in ('psi_L(4,2,1)', 'psi_R(4,1,2)')
            for lab, w in TOPO_FIELDS[f]]


# ======================================================================================================================
# 12. S-lin: the linear (10,1,3) arena in a holonomy sector (spectral potential, flat metric 2|dH|^2)
# ======================================================================================================================
LIN_PAIRS = [(i, j) for i in range(8) for j in range(i, 8)]          # upper triangle, index i = 2 I + a


def lin_H(x):
    H = np.zeros((8, 8), complex)
    for k, (i, j) in enumerate(LIN_PAIRS):
        z = x[2 * k] + 1j * x[2 * k + 1]
        H[i, j] = z
        H[j, i] = z
    return H


def lin_proj_1013(H):
    """projector onto (10,1,3) = Sym^2(C^4) (x) Sym^2(C^2) in the index order (I, a)."""
    H4 = H.reshape(4, 2, 4, 2)
    S = (H4 + H4.transpose(2, 1, 0, 3) + H4.transpose(0, 3, 2, 1) + H4.transpose(2, 3, 0, 1)) / 4
    return S.reshape(8, 8)


def slin_count(hol, c2=1.0, c4=0.5, restrict_1013=True):
    """Untwisted spectrum of the pure-Majorana linear arena at D5 (H = h E_{(3,0),(3,0)}, h^2 = c2/(2 c4)),
    V = 2 c4 tr(HH^+)^2 - 2 c2 |H|^2, G = 2 |dH|^2; coordinates restricted to (10,1,3) if asked."""
    h = math.sqrt(c2 / (2 * c4))
    n = 2 * len(LIN_PAIRS)
    x0 = np.zeros(n)
    x0[2 * LIN_PAIRS.index((6, 6))] = h
    un, tw = [], []
    for k, (i, j) in enumerate(LIN_PAIRS):
        ph = hol[i // 2] * hol[j // 2]
        for p in (0, 1):
            (un if abs(ph - 1) < 1e-12 else tw).append(2 * k + p)
    E = np.eye(n)
    dirs = [E[k] for k in un]
    if restrict_1013:
        vecs = []
        for d in dirs:
            Hd = lin_proj_1013(lin_H(d))
            v = np.zeros(n)
            for k, (i, j) in enumerate(LIN_PAIRS):
                v[2 * k] = Hd[i, j].real
                v[2 * k + 1] = Hd[i, j].imag
            vecs.append(v)
        Mv = np.array(vecs)
        U, s, Vt = np.linalg.svd(Mv)
        dirs = [Vt[i] for i in range(int(np.sum(s > 1e-10)))]

    def V(x):
        H = lin_H(x)
        HH = H @ H.conj().T
        return 2 * c4 * np.trace(HH @ HH).real - 2 * c2 * np.sum(np.abs(H) ** 2)
    g, Hm = grad_hess(V, x0, dirs, tau=0.1)
    Gm = np.array([[2 * np.real(np.vdot(lin_H(a), lin_H(b))) for b in dirs] for a in dirs])
    lam, nnull, _ = gen_eig(Hm, Gm)
    return dict(n_untwisted=len(dirs), n_twisted_coords=len(tw), grad=float(np.max(np.abs(g))), spectrum=lam.tolist(),
                n_negative=int(np.sum(lam < -1e-6 * c2)))


def cone_untwisted_count(hol, c2=1.0, c4=0.5):
    m, q, g, Hm, Gx, r = xblock_model(c2, c4)
    un = [k for k in range(16) if abs(hol[(k // 2) // 2] - 1) < 1e-12]
    lam, _, _ = gen_eig(Hm[np.ix_(un, un)], Gx[np.ix_(un, un)])
    return dict(n_untwisted=len(un), spectrum=lam.tolist(), n_negative=int(np.sum(lam < -1e-6 * c2)))


# ======================================================================================================================
# 13. the P_U card: Cl(10) block (COPIED from scripts/qs_U_purity.py) and s5_checks.py block B
# ======================================================================================================================
_s0 = np.eye(2, dtype=complex)
_s1 = np.array([[0, 1], [1, 0]], complex)
_s2 = np.array([[0, -1j], [1j, 0]])
_s3 = np.diag([1.0, -1.0]).astype(complex)


def _kr(*a):
    return reduce(np.kron, a)


def cl10():
    GE = []
    for k in range(5):
        pre = [_s3] * k
        post = [_s0] * (4 - k)
        GE.append(_kr(*(pre + [_s1] + post)))
        GE.append(_kr(*(pre + [_s2] + post)))
    g7 = _kr(_s3, _s3, _s3, _s0, _s0)
    r5 = _kr(_s0, _s0, _s0, _s3, _s3)
    d7, d5 = np.diag(g7).real, np.diag(r5).real
    idx16 = np.where(d7 * d5 > 0)[0]
    idxC = np.where((d7 < 0) & (d5 < 0))[0]
    idxLp = np.where((d7 > 0) & (d5 > 0))[0]
    return GE, idx16, idxC, idxLp


def std_J(flipP=False, flipM=False):
    J = np.zeros((10, 10))
    for k in range(5):
        sgn = -1.0 if ((k == 2 and flipP) or (k == 4 and flipM)) else 1.0
        J[2 * k + 1, 2 * k] = sgn
        J[2 * k, 2 * k + 1] = -sgn
    return J


def moment(psi, GE):
    M = np.zeros((10, 10))
    for a in range(10):
        for b in range(a + 1, 10):
            v = float(np.real(psi.conj() @ (1j * GE[a] @ GE[b]) @ psi))
            M[a, b] = v
            M[b, a] = -v
    return M


def polar(M, tol=1e-9):
    U, s, Vt = np.linalg.svd(M)
    return (U @ Vt if s.min() > tol else None), s


def annihilator_dim(psi, GE):
    A = np.column_stack([g @ psi for g in GE])
    return null_space(A, rcond=1e-9).shape[1]


def pu_card(hol_phase_BL=True, seed=20260930444):
    """The P_U card (protocol sec. 2.4).  hol_phase_BL=True: the holonomy is W_B = exp(2 pi i (B-L)) on the spinor, with
    B-L = (2/3)(1/2) sum_{k<3} s3^(k) (the charge of i rho(J_+), J_+ = the V_+ block of std_J); False: a SYNTHETIC holonomy
    exp(i pi (s3^(0) + s3^(1))/2 ...) used only by the synthetic dry run."""
    rng = np.random.default_rng(seed)
    GE, idx16, idxC, idxLp = cl10()
    s3k = [np.diag(_kr(*([_s0] * k + [_s3] + [_s0] * (4 - k)))).real for k in range(5)]
    BL = (2.0 / 3.0) * 0.5 * (s3k[0] + s3k[1] + s3k[2])
    if hol_phase_BL:
        phase = np.exp(2j * PI * BL)
    else:
        phase = np.exp(1j * PI * 0.5 * (s3k[0] + s3k[1]))          # synthetic: not W_B
    W = np.diag(phase)
    res = {}
    # (i) zero-mode carrier: the W-invariant part of the carrier (4,1,2) (rows = colour/lepton, columns = SU(2)_R)
    inv = [i for i in idxC if abs(phase[i] - 1) < 1e-12]
    Xrows = sorted(set(list(idxC).index(i) // 2 for i in inv))
    res['carrier_invariant_dim'] = len(inv)
    res['carrier_invariant_rows'] = Xrows
    ranks, pures = [], []
    for t in range(20):
        z = np.zeros(32, complex)
        v = rng.normal(size=len(inv)) + 1j * rng.normal(size=len(inv))
        z[inv] = v / np.linalg.norm(v)
        X = z[idxC].reshape(4, 2)
        ranks.append(int(np.sum(np.linalg.svd(X, compute_uv=False) > 1e-10)))
        pures.append(annihilator_dim(z, GE))
    res['zero_mode_ranks'] = sorted(set(ranks))
    res['zero_mode_annihilator_dims'] = sorted(set(pures))
    ok_i = (len(inv) == 2 and Xrows == [3] and res['zero_mode_ranks'] == [1] and res['zero_mode_annihilator_dims'] == [5])
    # (ii) families: one precursor -> H = (line)(line)^T (x) G, every heavy state on the common line with purity 1
    nf = 3
    z = np.zeros(32, complex)
    v = rng.normal(size=len(inv)) + 1j * rng.normal(size=len(inv))
    z[inv] = v / np.linalg.norm(v)
    ell = z[idxC]
    A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    Gf = (A + A.T) / 2
    Hfam = np.kron(np.outer(ell.conj(), ell.conj()), Gf)
    U, sv, Vh = np.linalg.svd(Hfam)
    pur, wline = [], []
    for k in range(3):
        Am = U[:, k].reshape(8, nf)
        r = Am @ Am.conj().T
        r /= np.trace(r).real
        pur.append(float(np.trace(r @ r).real))
        wline.append(float(np.real(ell.conj().conj() @ r @ ell.conj()) / np.linalg.norm(ell) ** 2))
    res['family_purities'] = pur
    res['family_line_weights'] = wline
    ok_ii = all(abs(p - 1) < 1e-10 for p in pur) and all(abs(wv - 1) < 1e-10 for wv in wline)
    # (iii) J_+ = the generator of the centraliser of the holonomy's SO(6) image (centre of the centraliser)
    Rw = np.zeros((10, 10))
    Wd = W.conj().T
    for a in range(10):
        Ga = W @ GE[a] @ Wd
        for b in range(10):
            Rw[b, a] = np.real(np.trace(GE[b] @ Ga)) / 32
    R6 = Rw[:6, :6]
    so6 = []
    for a in range(6):
        for b in range(a + 1, 6):
            Xm = np.zeros((6, 6)); Xm[a, b] = 1; Xm[b, a] = -1; so6.append(Xm)
    rows = np.array([(R6 @ Xm - Xm @ R6).ravel() for Xm in so6]).T
    ns = null_space(rows, rcond=1e-9)
    cent = [sum(ns[i, k] * so6[i] for i in range(15)) for k in range(ns.shape[1])]
    res['centraliser_dim'] = len(cent)
    rows2 = []
    for Y in cent:
        rows2.append(np.concatenate([(Y @ Z - Z @ Y).ravel() for Z in cent]))
    if cent:
        nc = null_space(np.array(rows2).T, rcond=1e-9) if len(cent) > 1 else np.ones((1, 1))
        centre = [sum(nc[i, k] * cent[i] for i in range(len(cent))) for k in range(nc.shape[1])]
    else:
        centre = []
    res['centre_dim'] = len(centre)
    Jp = std_J()[:6, :6]
    dev = None
    if len(centre) == 1:
        Cm = centre[0]
        Cm = Cm / (np.linalg.norm(Cm) / np.linalg.norm(Jp))
        dev = float(min(np.max(np.abs(Cm - Jp)), np.max(np.abs(Cm + Jp))))
    res['centre_vs_Jplus'] = dev
    res['R6_is_rotation'] = float(np.max(np.abs(R6.T @ R6 - np.eye(6))))
    ok_iii = (len(cent) == 9 and len(centre) == 1 and dev is not None and dev < 1e-9)
    # (iv) J_- is SU(2)_R gauge: for random r the zero-mode state is pure; the polar part of its moment map has V_+ block
    #      +-J_+ and a V_- block on one SU(2)_R orbit (one anti/self-dual family, fixed type)
    types, vplus, jms = [], [], []
    for t in range(12):
        z = np.zeros(32, complex)
        v = rng.normal(size=len(inv)) + 1j * rng.normal(size=len(inv))
        z[inv] = v / np.linalg.norm(v)
        Jz, s = polar(-moment(z, GE))
        if Jz is None:
            types.append(None)
            continue
        vplus.append(float(min(np.max(np.abs(Jz[:6, :6] - Jp)), np.max(np.abs(Jz[:6, :6] + Jp)))))
        Jm = Jz[6:, 6:]
        jms.append(Jm)
        sd = np.array([Jm[0, 1] + Jm[2, 3], Jm[0, 2] - Jm[1, 3], Jm[0, 3] + Jm[1, 2]])
        asd = np.array([Jm[0, 1] - Jm[2, 3], Jm[0, 2] + Jm[1, 3], Jm[0, 3] - Jm[1, 2]])
        types.append('SD' if np.linalg.norm(asd) < 1e-9 else ('ASD' if np.linalg.norm(sd) < 1e-9 else 'MIXED'))
    spread = max((float(np.max(np.abs(a - b))) for a in jms for b in jms), default=0.0)
    res['Jminus_types'] = sorted(set(str(t) for t in types))
    res['Jminus_spread'] = spread
    res['Jplus_block_dev'] = max(vplus) if vplus else None
    ok_iv = (len(set(types)) == 1 and types[0] in ('SD', 'ASD') and bool(vplus) and max(vplus) < 1e-9 and spread > 0.1)
    # (v) the mirror half (+,+) (X_L, the P image): the same invariant structure (lepton row x C^2), 4 of 16 invariant
    invL = [i for i in idxLp if abs(phase[i] - 1) < 1e-12]
    inv16 = [i for i in idx16 if abs(phase[i] - 1) < 1e-12]
    res['mirror_invariant_dim'] = len(invL)
    res['mirror_invariant_rows'] = sorted(set(list(idxLp).index(i) // 2 for i in invL))
    res['family16_invariant_dim'] = len(inv16)
    ok_v = (len(invL) == 2 and len(inv16) == 4)
    res['checks'] = dict(i_zero_mode_rank_one=bool(ok_i), ii_common_line=bool(ok_ii), iii_Jplus_centraliser=bool(ok_iii),
                         iv_Jminus_gauge=bool(ok_iv), v_LR_residue=bool(ok_v))
    res['holds'] = bool(ok_i and ok_ii and ok_iii and ok_iv and ok_v)
    return res
