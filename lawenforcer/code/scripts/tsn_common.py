"""tsn_common.py -- Test S-nu: Test S's W_B superselection criterion on doublet-content heavy spectra whose leptogenesis is
computed at their own spectral-link W_R mass (protocol SR/RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md, built from
the draft SR/notes/test_s_nu_2026-10-13/protocol_draft_v2.txt).

Status: see EXPECTED_SHA below ('TO_BE_FROZEN' makes every script refuse a real run before any file is written).
Development switches (protocol rule 6):
  TSN_DRY=1          dry run: the protocol prefix is reported, not enforced; outputs only in
                     SR/notes/test_s_nu_2026-10-13/dry/ (a real run writes only into SR/results).
  TSN_SYNTH=1        tsn_run.py only, and only with TSN_DRY=1 (tsn_run.py refuses TSN_DRY without TSN_SYNTH): every cone
                     card runs on Test BAU-L's synthetic texture (Haar V_L of seed 20260930960 + 50, D = (2e-3, 1, 60) GeV,
                     D scaled by the grid point's Dirac-mass ratios) at Test BAU-L's tiny sizes; R0 compares grid point 0
                     with Test BAU-L's own synthetic dry record (notes/test_bau_l_2026-09-30/dry/baul_run_run5.json, written
                     by the frozen code); the decisive stage uses Test S's synthetic pins (chat4 0.61, t_K 0.71,
                     K_A7 11) with Test S's chain (its mu_*(M_k) is fact (v) of the protocol).  No T0 leptogenesis at a
                     new W_R mass and no physical sigma exist before the freeze.
  TSN_SYNTH_EMPTY=1  synthetic runs only: the decisive stage sees no strict pass (exercises the EMPTY branch).
  TSN_SYNTH_GRID=k,..  synthetic runs only: a subset of the grid (grid point 0, the R0 stage, always runs).
  TSN_SYNTH_CAP_MODE=fmax_w|fixed|cell  synthetic runs only: exercise an alternative cap of decision D3.
  TSN_SYNTH_R0_FAIL=1  synthetic runs only: the R0 reference is perturbed in memory (the R0-failure branch).
  TSN_SYNTH_JOB_FAIL=j  synthetic runs only: job j raises inside its worker (the INCOMPLETE branch).
  TSN_SYNTH_FP_ERROR=1  synthetic runs only: every evaluation of the first searched chart point raises (the search-error
                     branch of rule 4).

Imported unchanged (sha256 pinned, control C0): bau_common.py and bau_run.py (Test BAU), baul_common.py (Test BAU-L), and
tss_common.py (Test S); lazily, dip_common.py with pt_engine.py (DIP's SM running: control R3 and the fixed-point
search).  Nothing runs at import time except the imports themselves (bau_common sets the _deps path, the environment pins
and the power-throttling opt-out).

The M_WR rebinding (protocol sec. 1.3): inside each worker process, for the duration of one job, the module names of
bau_common (IN['mR'], IN['w'], IN['MD'], IN['eta'], IN['cap'], M_WR, G_R, T_G, HISTORIES, TAIL_M) and of baul_common
(W_BAU, W_D, VT_EW, MT_MR, SIN2_PERT, VT_CEIL, VT_HI_L, SIN2_YT1, VT_YT1, VT_HI_Y, CAP, CAP_G, CHART_CEIL) are set to the
grid point's values; Test BAU-L's own job runner (baul_common.run_l_job) then installs and restores its overrides (VT_HI,
vt_chart, _vt_mp, M_DELTA = (IN['mR'],), eps_total, S_SCAN, IN['cap']) inside that; afterwards every name is restored to its
import-time object.  At grid point 0 (M_WR = m_R) every rebound value equals the import-time value bit for bit, so the
rebinding is a no-op there (control R1; stage R0 of the run proves it on the real cone cards)."""
import os
import sys
import json
import math
import time
import argparse
import platform
import pathlib
import traceback
import hashlib

import bau_common as B          # first: the _deps path, the environment pins and the power-throttling opt-out
import bau_run as R
import baul_common as L
import tss_common as T

np = B.np

# ======================================================================================================================
# 0. paths, switches, pins
# ======================================================================================================================
SR = pathlib.Path(__file__).resolve().parent.parent
NOTES = SR / "studies/test_s_nu_2026-10-13"
PROTOCOL = SR / 'RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md'
DRAFT = NOTES / 'protocol_draft_v2.txt'           # prefix source of a dry run while the protocol file does not exist
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'f62556eb38337cd220961196f4e5cb43f360b2a00202ada664928866a74666c1'
RESULTS = SR / 'results'
DRY_DIR = NOTES / 'dry'
DRY = os.environ.get('TSN_DRY') == '1'
SYNTH = os.environ.get('TSN_SYNTH') == '1'
SYNTH_EMPTY = os.environ.get('TSN_SYNTH_EMPTY') == '1'
SYNTH_GRID = os.environ.get('TSN_SYNTH_GRID')
SYNTH_CAP_MODE = os.environ.get('TSN_SYNTH_CAP_MODE')         # synthetic runs only: exercise an alternative cap (D3)
SYNTH_R0_FAIL = os.environ.get('TSN_SYNTH_R0_FAIL') == '1'    # synthetic runs only: force the R0 failure branch
SYNTH_JOB_FAIL = os.environ.get('TSN_SYNTH_JOB_FAIL')         # synthetic runs only: this job id raises (INCOMPLETE)
SYNTH_FP_ERROR = os.environ.get('TSN_SYNTH_FP_ERROR') == '1'  # synthetic runs only: search point 0 raises (search errors)
OUT = DRY_DIR if DRY else RESULTS
RUNTIME = dict(python='3.12.14', numpy='2.5.3', scipy='1.18.1', mpmath='1.3.0')
NPROC = 8

FROZEN_IMPORTED = {                      # imported unchanged
    'scripts/bau_common.py': '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da',
    'scripts/bau_run.py': 'ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621',
    'scripts/baul_common.py': '80d0ef4b8d426307029fb7673db501b7bf598e93229855f8bc9d6cdfd7984515',
    'scripts/tss_common.py': '5d07f39107b063e9c6045d82a87764d05fe60f13e03016061c80d537580a1164',
    'scripts/dip_common.py': 'b14b37baaaad80f80e40e84634212b9e0b5f73d5b236625d4d46ba33240cdc43',
    'scripts/pt_engine.py': '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777',
}
FROZEN_RECORDED = {                      # not imported; pinned so that the frozen tests they belong to are identified
    'scripts/bau_controls.py': 'ea33a0eaf0dc0d581376a7ebaabbbec90e0251c08901f1418124d5e28e93b66d',
    'scripts/baul_run.py': '506ed950ab17985bfbb6df55888493cb8c97bd2cc1803d9657cf9e94a9142e46',
    'scripts/baul_controls.py': 'ed9615441548b610cf60a7e095c6f8ad30ebd73d41d1b52ccccbad0c171f2748',
    'scripts/tss_run.py': '5a11450e320421d0e6c9d0e80a8faf829dc8d27aa8d6772ad5c29ba6dbd154fd',
    'scripts/tss_controls.py': '042e092fae5f365c815276be232a4bc6169f3e13c53cb3651a24ace2a2b4267b',
}
RECORDS = {                              # read
    'results/baul_run_run1.json': 'eff19d797afe2f31aa589b1386aff42931c832a7a070ccf1f13b97af9088e467',      # R0 (real)
    'results/tss_run_run1.json': '099abaa3d12617c619dc624371d63eaf2770c0bcac2491294e943219f6135376',       # R2, P_U card
    'results/tss_controls_run1.json': 'e6d0ad565a14ced8d183490b47396f375b100c000e2ae7f383876fc03229ae9b',  # S1
    'results/dip_run.json': '78a64d1a6f8032e622e37e7a761008012063d4d6755d7c74e74a76639d9c1da4',            # Test BAU K0
    'studies/test_bau_l_2026-09-30/dry/baul_run_run5.json':
        '30122b6d4028b49cb0bfcf715c3f0c02192ecc4c8f0e8e1479625b64f96ca919',                               # R0 (synthetic)
}
PREFIXES = {'Test BAU': (B.PROTO, '2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63'),
            'Test BAU-L': (L.PROTO_L, '1ac71075bad30068f79052ccf57fb20816e229fb743f3dc32881ce1a071df50f'),
            'Test S': (T.PROTOCOL, 'dcc2a728550243b07841246c53ef789eca727adfbaea9d8612c15aad2f766d71')}
BAUL_RUN1 = 'results/baul_run_run1.json'
BAUL_DRY5 = 'studies/test_bau_l_2026-09-30/dry/baul_run_run5.json'
BAUL_DRY5_SOURCE = '2f23336930af20f467723f89c56a9949952b368e63617843019d86211bef4c38'   # the frozen baul_common.py with
#   its EXPECTED_L_SHA line reset to 'TO_BE_FROZEN' (builder check, build report sec. 3): the dry record's writer
TSS_RUN1 = 'results/tss_run_run1.json'
TSS_CTRL1 = 'results/tss_controls_run1.json'

# ======================================================================================================================
# 1. the grid and its inputs (protocol secs. 1.2-1.3)
# ======================================================================================================================
M_R = 45179895474961.92                   # Test BAU's m_R = M_WR (bau_common IN['mR']): grid point 0, the R0 point
Q = 1.25                                  # grid ratio; cells are [M_k/sqrt(Q), M_k sqrt(Q)) (geometric midpoints)
T_RH_H2 = 1e12                            # Test BAU's H2 reheating temperature at m_R (scaled with M_WR, decision D2)
T_RH_FIXED = 1e12                         # the recorded variant H2-FIXED (referee S1): Test BAU's literal H2 T_RH ...
H2F_KS = (1, 2, 3, 4)                     # ... at the grid points where it stays below the H1 band (1e12 <= T_g/1.4)
CAP_MODE = 'fmax_w'                       # cap_k = f_max w_k (Test BAU's definition re-derived; decision D3)
if SYNTH and DRY and SYNTH_CAP_MODE:      # development only (guard_switches refuses it outside a synthetic run)
    CAP_MODE = SYNTH_CAP_MODE
# (k, M_k, w_k, m_D1, m_D2, m_D3 = m_t(M_k), eta(M_k)): DIP's running at M_k (dip_common: SM two-loop trajectory,
# y_t(M_k), s(M_k), eta_factor to M_Z, t0_dirac, carrier_w M2), builder_scratch/grid_inputs.py; row 0 = bau_common.IN
# bit for bit (control R3 recomputes every row with dip_common and checks the typed values to 1e-12)
TYPED_GRID = (
    (0, 45179895474961.92, 118155675007304.02, 0.000534035622776648, 0.26028980354231895, 79.82319316226037,
     0.7674424660487358),
    (1, 36143916379969.54, 94402146844874.67, 0.0005362450689831631, 0.2613666911028173, 80.11760662584486,
     0.7678260001511069),
    (2, 28915133103975.63, 75423681061375.27, 0.0005384740051025918, 0.2624530780775624, 80.41438512220013,
     0.7682181189655303),
    (3, 23132106483180.504, 60260417881013.664, 0.0005407227462070157, 0.2635491180331832, 80.7135658401771,
     0.7686189667639568),
    (4, 18505685186544.402, 48145434197908.055, 0.0005429916145482944, 0.2646549680357434, 81.01518680208339,
     0.7690286909645276),
    (5, 14804548149235.523, 38465964235484.48, 0.0005452809397754878, 0.2657707887567141, 81.31928688879306,
     0.769447442219833),
    (6, 11843638519388.418, 30732414290555.47, 0.0005475910591603977, 0.26689674458290247, 81.62590586578904,
     0.7698753745082365),
    (7, 9474910815510.734, 24553605138292.055, 0.0005499223178316294, 0.2680330037305343, 81.93508441018471,
     0.7703126452284587),
)
GRID_K = tuple(r[0] for r in TYPED_GRID)
GRID_M = tuple(r[1] for r in TYPED_GRID)
# fact (v) of the protocol: x_k = mu_*(M_k)/M_k on Test S's primary chain (builder_scratch/grid_band.py); R3 recomputes
TYPED_X = (1.090178665470682, 1.667654169403033, 2.551052769868376, 3.902454937829317, 5.969819962219592,
           9.13249270555726, 13.970825940790224, 21.372698821781967)
# the fixed-point form of fact (v) (protocol sec. 1.6; referee S2, recomputed in builder_scratch/fp_thresholds.py): the
# W_R masses where x^2/(c t_K^2) (c = 16: the lower edge, c = 7.2: the strict upper edge of a converged strict fixed
# point's sigma band) equals sigma_hi or sigma_lo on Test S's primary chain; (name, c, threshold, M, x); R3 recomputes x
FP_THRESHOLDS = (('M_A', 16.0, 'hi', 24073706031494.336, 3.616823037326736),
                 ('M_B', 16.0, 'lo', 33317079176785.25, 1.947520097020474),
                 ('M_C', 7.2, 'hi', 29686653726978.887, 2.4262386522167487),
                 ('M_D', 7.2, 'lo', 41085525220266.664, 1.3064361973454874))
CONE = (('L-II', 'P'), ('L-II-U', 'P'), ('L-II-Y', 'P'), ('L-II+', 'PZ'))   # Test BAU-L's cone cards and X-parities
HISTS = ('H1', 'H2')
PARITY_NAMES = T.PARITY_NAMES
CONTROL_NAMES = ('C0', 'R1', 'R2', 'R3', 'S2N')
R0_TOL = 1e-12                            # R0: relative deviation allowed on every recorded number (expected 0)
GRID_SHORT_LABELS = ('FAIL', 'EMPTY', 'MARGINAL', 'MARGINAL (S1 STRUCTURAL FAIL)')
FP_SYNTH_MAX = 16                         # synthetic runs: at most this many fixed-point re-evaluations per entry set

IMPLEMENTATION_CHOICES = [
    'the Test BAU, Test BAU-L and Test S scripts are imported unchanged; the M_WR-dependent module names of bau_common '
    'and baul_common are rebound inside the worker process for the duration of one job (install_mwr) around Test '
    'BAU-L\'s own job runner run_l_job, which installs and restores its own overrides inside that, and are restored '
    'afterwards (restore_mwr); every job returns whether both restorations hold',
    'IN is replaced by a copy (not mutated) during a job; HISTORIES and CHART_CEIL likewise; the import-time objects are '
    'restored by identity',
    'the grid inputs are the typed values of TYPED_GRID (DIP\'s running at M_k; control R3 recomputes them); the derived '
    'quantities (cap, T_g, H1 band, H2 T_RH, TAIL_M, g_R, the doublet ceilings) use the frozen modules\' own expressions, '
    'so that grid point 0 reproduces the import-time values bit for bit',
    'the kappa tables are built once (they do not depend on M_WR: control R1 (f))',
    'jobs run in one pool of worker processes, longest first within a stage; stage R0 (grid point 0) runs first and alone',
    'the per-job checkpoint file holds every exact point; the run record holds the job summaries, extras, statistics, '
    'the entries and the decisive rows, and the checkpoint\'s sha256',
    'the fixed-point search for M = m_L1(p(M)) (decisive with the cells, decision D12) evaluates the same chart point (u, '
    'class, card, history) with the frozen exact evaluator in a worker, with the inputs at each M derived there by '
    'dip_common (DIP\'s running); the first evaluation is at the map point m_L1, or at the mirror point M_k^2/m_L1 when '
    'the map point is outside [1e10 GeV, the grid\'s top edge) (the mirror point is also tried once if the chart point '
    'does not exist at the map point); then the secant through the last two known points (the pass at its grid point is '
    'the first; at most a factor 4 per step; a factor-4 step towards the link mass when |d log r/d log M| < 1e-3), '
    'Illinois false position once a sign change of log r is bracketed; a point above the cap steers the search (its '
    'heavy masses are computed) but is never a fixed point; a point that does not exist is followed by at most 3 '
    'halvings back towards the newest known point; an unbracketed step that would leave the range is preceded once by '
    'the map point of the newest evaluation, and an unbracketed exit at the top by a downward sweep (a factor 4 per '
    'evaluation) from the lowest known point; an evaluation that raises or gives non-finite masses ends the search as '
    '\'error\'; all active entries advance one evaluation per round, at most 32 rounds',
    'grid short (decision D11 as refined at the freeze, referee M3): a strict pass is unresolved if it lies below the '
    'grid and its search was not started, lost or not converged, or if its search left the range at the bottom with the '
    'zero of the line through its two lowest known points between 1e8 GeV and its lowest evaluated W_R mass; search '
    'errors are counted apart (rule 4)',
    'the recorded variant H2-FIXED (referee S1): the four cone cards in H2 with T_RH = 1e12 GeV at grid points 1-4, '
    'queued with the grid stage (a failed variant job is recorded, not INCOMPLETE), classified by the cells only',
]

_PIN_LOG = {}


# ======================================================================================================================
# 2. logging, hashing, guards, start-up, records
# ======================================================================================================================
def ascii_safe(s):
    return str(s).encode('ascii', 'replace').decode('ascii')


def say(*a):
    print(ascii_safe(' '.join(str(x) for x in a)), flush=True)


def hdr(title):
    say('\n' + '=' * 118)
    say(title)
    say('=' * 118)


def abort(msg, code=2):
    say('ABORT: ' + msg)
    sys.stdout.flush()
    sys.exit(code)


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

    def isatty(self):
        return False


def sha256_file(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def prefix_hash(path):
    """(sha256 of the raw bytes up to and including the marker, marker count); (None, 0) if the file is absent."""
    p = pathlib.Path(path)
    if not p.exists():
        return None, 0
    data = p.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    return hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest(), n


def prefix_source():
    """The file whose prefix is this test's: the protocol; in a dry run the draft while the protocol does not exist."""
    if DRY and not PROTOCOL.exists():
        return DRAFT
    return PROTOCOL


def pin_file(rel, expected=None):
    p = SR / rel
    sha = sha256_file(p) if p.exists() else None
    ok = (sha is not None) and (expected is None or sha == expected)
    _PIN_LOG[rel] = dict(sha256=sha, expected=expected, ok=bool(ok))
    return sha, ok


def pin_log():
    return dict(_PIN_LOG)


def runtime_versions():
    v = dict(python=platform.python_version(), numpy=np.__version__, scipy=B.scipy.__version__,
             mpmath=B.mp.__version__)
    ok = all(v[k] == RUNTIME[k] for k in RUNTIME)
    return dict(versions=v, expected=RUNTIME, ok=bool(ok), executable=sys.executable, numpy_file=np.__file__,
                env={k: os.environ.get(k) for k in B.ENV_PINS})


def guard_switches(script):
    if SYNTH and not DRY:
        abort('TSN_SYNTH=1 needs TSN_DRY=1', 5)
    if script == 'run' and DRY and not SYNTH:
        abort('tsn_run.py: TSN_DRY=1 needs TSN_SYNTH=1 (a dry run of the grid must be synthetic)', 5)
    if script != 'run' and SYNTH:
        abort('TSN_SYNTH=1 is used by tsn_run.py only', 5)
    if ((SYNTH_EMPTY or SYNTH_GRID or SYNTH_CAP_MODE or SYNTH_R0_FAIL or SYNTH_JOB_FAIL or SYNTH_FP_ERROR)
            and not (SYNTH and script == 'run')):
        abort('TSN_SYNTH_EMPTY, TSN_SYNTH_GRID, TSN_SYNTH_CAP_MODE, TSN_SYNTH_R0_FAIL, TSN_SYNTH_JOB_FAIL and TSN_SYNTH_FP_ERROR need tsn_run.py '
              'with TSN_DRY=1 TSN_SYNTH=1', 5)
    if SYNTH_CAP_MODE and SYNTH_CAP_MODE not in ('fmax_w', 'fixed', 'link', 'cell'):
        abort('TSN_SYNTH_CAP_MODE must be fmax_w, fixed, link or cell', 5)


def guard_out_path(p):
    p = pathlib.Path(p).resolve()
    if DRY and str(p).startswith(str(RESULTS.resolve())):
        abort('a dry run refuses to write into SR/results: %s' % p, 5)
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


def startup(name, script_file):
    """Guards; --run N; a real run is refused before any file is written unless the prefix equals EXPECTED_SHA; the log
    (never overwritten); prefix, sources, runtime and implementation choices printed."""
    guard_switches(name)
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    run = args.run
    if not DRY:
        if EXPECTED_SHA == 'TO_BE_FROZEN':
            print('ABORT: EXPECTED_SHA is TO_BE_FROZEN: a real run is refused before the freeze (no file written)',
                  flush=True)
            sys.exit(2)
        h0, n0 = prefix_hash(PROTOCOL)
        if n0 != 1 or h0 != EXPECTED_SHA:
            print('ABORT: frozen prefix hash %s (markers %d) differs from %s (no file written)' % (h0, n0, EXPECTED_SHA),
                  flush=True)
            sys.exit(2)
    OUT.mkdir(parents=True, exist_ok=True)
    log_path = guard_out_path(OUT / ('tsn_%s_run%d_output.txt' % (name, run)))
    if log_path.exists():
        print('ABORT: %s exists; failed runs are kept: rerun with a new --run N' % log_path, flush=True)
        sys.exit(3)
    fh = open(log_path, 'w', encoding='ascii', errors='replace', newline='\n', buffering=1)
    sys.stdout = _Tee(sys.__stdout__, fh)
    sys.stderr = _Tee(sys.__stderr__, fh)
    hdr('Test S-nu -- tsn_%s.py -- run %d -- started %s -- %s' % (
        name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
        ('DRY RUN (TSN_DRY=1%s)' % (', TSN_SYNTH=1: SYNTHETIC TEXTURE AND PINS, NOT PHYSICS' if SYNTH else ''))
        if DRY else 'REAL RUN'))
    say('log: %s' % log_path)
    say('python %s (%s) ; power throttling of this process off: %s' % (platform.python_version(), sys.executable,
                                                                        B.POWER_THROTTLING_OFF))
    src = prefix_source()
    h, n = prefix_hash(src)
    say('protocol prefix source: %s ; frozen_prefix_sha256 = %s (marker occurrences %d) ; EXPECTED_SHA = %s'
        % (src.name, h, n, EXPECTED_SHA))
    if not DRY:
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
    say('IMPLEMENTATION CHOICES: ' + ' | '.join(IMPLEMENTATION_CHOICES))
    ctx = RunContext(name, run, log_path)
    ctx.record.update(frozen_prefix_sha256=h, prefix_source=src.name, marker_count=n, expected_sha=EXPECTED_SHA,
                      source_sha256=shas, runtime=rv)
    return ctx


def _jsonable(o):
    """bau_common._jsonable (numpy, complex, non-finite floats as strings) extended by mpmath numbers."""
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set, frozenset)):
        return [_jsonable(v) for v in o]
    if isinstance(o, B.mp.mpf):
        return _jsonable(float(o))
    return B._jsonable(o)


def write_json(ctx, obj, name=None):
    rec = dict(ctx.record)
    rec.update(obj)
    rec['elapsed_s'] = ctx.elapsed()
    rec['written'] = time.strftime('%Y-%m-%d %H:%M:%S')
    rec['input_pins'] = pin_log()
    txt = json.dumps(_jsonable(rec), indent=1)
    nm = ctx.name if name is None else name
    paths = [guard_out_path(OUT / ('tsn_%s.json' % nm)), guard_out_path(OUT / ('tsn_%s_run%d.json' % (nm, ctx.run)))]
    for p in paths:
        p.write_text(txt, encoding='ascii', errors='replace')
    say('JSON written: %s' % ', '.join(str(p) for p in paths))
    return paths


def require_controls(run):
    """tsn_run.py aborts unless tsn_controls.json of the same run, prefix and mode records every control passing."""
    p = OUT / 'tsn_controls.json'
    if not p.exists():
        abort('%s not found: run tsn_controls.py --run %d first' % (p, run))
    rec = json.loads(p.read_text(encoding='ascii'))
    ok = (rec.get('run') == run and rec.get('dry') is DRY and rec.get('all_pass') is True
          and all(rec.get('controls', {}).get(k, {}).get('pass') is True for k in CONTROL_NAMES))
    if not DRY:
        ok = ok and rec.get('frozen_prefix_sha256') == EXPECTED_SHA
    say('control gate (run %d): all_pass = %s ; %s' % (run, rec.get('all_pass'), 'ok' if ok else 'NOT SATISFIED'))
    if not ok:
        abort('a control failed or is missing, or another run, prefix or mode: Test S-nu: INCONCLUSIVE (controls)')
    return rec


def check_pins(log=say):
    """Pins of C0 (also re-run at the start of tsn_run.py): imported and recorded scripts, read records, prefixes."""
    ok = True
    for group in (FROZEN_IMPORTED, FROZEN_RECORDED, RECORDS):
        for rel, sha in group.items():
            got, good = pin_file(rel, sha)
            ok &= good
            log('  pin %-58s %s' % (rel, 'MATCH' if good else 'MISMATCH (%s)' % got))
    for name, (path, sha) in PREFIXES.items():
        h, n = prefix_hash(path)
        good = (n == 1 and h == sha)
        ok &= good
        log('  prefix %-10s %s: markers %d, sha256 %s -> %s' % (name, pathlib.Path(path).name, n, h,
                                                                  'MATCH' if good else 'MISMATCH'))
    return bool(ok)


# ======================================================================================================================
# 3. the grid inputs and the M_WR rebinding (protocol sec. 1.3)
# ======================================================================================================================
def _orig_snapshot():
    return dict(IN=B.IN, M_WR=B.M_WR, G_R=B.G_R, T_G=B.T_G, HISTORIES=B.HISTORIES, TAIL_M=B.TAIL_M,
                W_BAU=L.W_BAU, W_D=L.W_D, VT_EW=L.VT_EW, MT_MR=L.MT_MR, SIN2_PERT=L.SIN2_PERT, VT_CEIL=L.VT_CEIL,
                VT_HI_L=L.VT_HI_L, SIN2_YT1=L.SIN2_YT1, VT_YT1=L.VT_YT1, VT_HI_Y=L.VT_HI_Y, CAP=L.CAP, CAP_G=L.CAP_G,
                CHART_CEIL=L.CHART_CEIL)


ORIG = _orig_snapshot()                  # the import-time objects of this process
ORIG_IN = dict(ORIG['IN'])               # their values (IN itself is never mutated by this module)
B_NAMES = ('M_WR', 'G_R', 'T_G', 'HISTORIES', 'TAIL_M')
L_NAMES = ('W_BAU', 'W_D', 'VT_EW', 'MT_MR', 'SIN2_PERT', 'VT_CEIL', 'VT_HI_L', 'SIN2_YT1', 'VT_YT1', 'VT_HI_Y', 'CAP',
           'CAP_G', 'CHART_CEIL')
IN_KEYS = ('mR', 'w', 'MD', 'eta', 'cap')


def cap_of(M, w):
    """Decision D3: 'fmax_w' (Test BAU's cap f_max w re-derived), 'fixed' (Test BAU-L's number), 'link' (sqrt(K_A7) M, the
    largest M_3 of a spectrum exactly on the link at M) or 'cell' (the cell's top sqrt(K_A7 Q) M); the last two keep Test
    BAU-L's cap at m_R (R0)."""
    fw = ORIG_IN['fmax'] * w
    if CAP_MODE == 'fmax_w':
        return fw
    if CAP_MODE == 'fixed':
        return float(ORIG_IN['cap'])
    if CAP_MODE == 'link':
        return float(ORIG_IN['cap']) if M == M_R else min(fw, math.sqrt(T.K_A7) * M)
    if CAP_MODE == 'cell':
        return float(ORIG_IN['cap']) if M == M_R else min(fw, math.sqrt(T.K_A7 * Q) * M)
    raise ValueError(CAP_MODE)


def inputs_from(M, w, MD, eta, k=None):
    """Every M_WR-dependent input at W_R mass M from (M, w, m_D, eta), with the frozen modules' own expressions."""
    M, w, eta = float(M), float(w), float(eta)
    MD = [float(x) for x in MD]
    cap = cap_of(M, w)
    T_G = M / 13.0
    vt_ew = L.V246 ** 2 / (2 * w)
    mt = float(MD[2])
    sin2p = 1.0 - (mt / (L.V174 * L.YT_PERT)) ** 2
    vt_ceil = min(vt_ew * (1.0 - B.U_EPS), sin2p * vt_ew)
    sin2y = 1.0 - (mt / L.V174) ** 2
    vt_yt1 = min(vt_ew * (1.0 - B.U_EPS), sin2y * vt_ew)
    return dict(k=k, M=M, w=w, MD=MD, eta=eta, cap=cap, cap_G=2.0 * cap, g_R=math.sqrt(2.0) * M / w, T_G=T_G,
                H1_T_starts=(T_G / B.T_G_BAND, T_G, T_G * B.T_G_BAND), T_RH=T_RH_H2 * (M / M_R), TAIL_M=M / 3.0,
                vt_EW=vt_ew, m_t=mt, sin2_pert=sin2p, vt_ceil=vt_ceil, VT_HI_L=math.log10(vt_ceil), sin2_yt1=sin2y,
                vt_yt1=vt_yt1, VT_HI_Y=math.log10(vt_yt1), w_d=math.sqrt(2.0) * w)


def grid_inputs(k):
    kk, M, w, d1, d2, d3, eta = TYPED_GRID[k]
    assert kk == k
    return inputs_from(M, w, (d1, d2, d3), eta, k=k)


_DIP = {}


def derive_inputs(M):
    """DIP's running at W_R mass M (dip_common imported unchanged, lazily): g_R = g_2^SM(M), y_t(M), s(M), eta(M) to M_Z,
    m_D = t0_dirac, w = carrier_w (M2).  Returns (inputs, extras)."""
    if 'traj' not in _DIP:
        import dip_common as D
        _DIP['D'] = D
        _DIP['traj'] = D.SMTraj(loops=2)
    D, traj = _DIP['D'], _DIP['traj']
    t = math.log(M)
    g1, g2, g3, yt, lam = [float(v) for v in traj(t)]
    s = D.yt_suppression(traj, t)
    eta = D.eta_factor(traj, t, 'MZ')
    _, mD = D.t0_dirac(dict(yt=yt, s=s), np.eye(3))
    w = D.carrier_w(M, g2, 'M2')
    return inputs_from(M, w, mD, eta), dict(g2=g2, yt=yt, s=s, lam=lam)


def install_mwr(g):
    """Rebind the M_WR-dependent names of bau_common and baul_common to the inputs g (one job, inside a worker)."""
    newIN = dict(ORIG['IN'])
    newIN.update(mR=g['M'], w=g['w'], MD=np.array(g['MD'], float), eta=g['eta'], cap=g['cap'])
    B.IN = newIN
    B.M_WR = g['M']
    B.G_R = math.sqrt(2.0) * g['M'] / g['w']
    B.T_G = g['T_G']
    B.HISTORIES = dict(H1=dict(T_starts=tuple(g['H1_T_starts']), T_c=g['T_G'], init='thermal'),
                       H2=dict(T_starts=(g['T_RH'],), T_c=g['T_RH'], init='zero'),
                       CTRL_ZERO=ORIG['HISTORIES']['CTRL_ZERO'])
    B.TAIL_M = g['TAIL_M']
    L.W_BAU = g['w']
    L.W_D = g['w_d']
    L.VT_EW = g['vt_EW']
    L.MT_MR = g['m_t']
    L.SIN2_PERT = g['sin2_pert']
    L.VT_CEIL = g['vt_ceil']
    L.VT_HI_L = g['VT_HI_L']
    L.SIN2_YT1 = g['sin2_yt1']
    L.VT_YT1 = g['vt_yt1']
    L.VT_HI_Y = g['VT_HI_Y']
    L.CAP = g['cap']
    L.CAP_G = g['cap_G']
    L.CHART_CEIL = {'L': g['vt_ceil'], 'U': g['vt_ceil'], 'Y': g['vt_yt1']}


def restore_mwr():
    B.IN = ORIG['IN']
    for n in B_NAMES:
        setattr(B, n, ORIG[n])
    for n in L_NAMES:
        setattr(L, n, ORIG[n])


def is_restored_mwr():
    ok = B.IN is ORIG['IN'] and B.HISTORIES is ORIG['HISTORIES'] and L.CHART_CEIL is ORIG['CHART_CEIL']
    ok = ok and all(getattr(B, n) == ORIG[n] for n in B_NAMES) and all(getattr(L, n) == ORIG[n] for n in L_NAMES)
    ok = ok and all(_eq(B.IN[k], ORIG_IN[k]) for k in IN_KEYS)
    return bool(ok)


def _eq(a, b):
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return bool(np.array_equal(np.asarray(a), np.asarray(b)))
    return a == b


def state_mwr():
    """The current values of every rebound name (recorded per job)."""
    return dict(IN={k: (list(map(float, B.IN[k])) if k == 'MD' else float(B.IN[k])) for k in IN_KEYS},
                M_WR=B.M_WR, G_R=B.G_R, T_G=B.T_G,
                HISTORIES={h: dict(T_starts=list(v['T_starts']), T_c=v['T_c'], init=v['init'])
                           for h, v in B.HISTORIES.items()},
                TAIL_M=B.TAIL_M, **{('L.' + n): (dict(getattr(L, n)) if n == 'CHART_CEIL' else getattr(L, n))
                                    for n in L_NAMES})


def expected_state(g):
    """What state_mwr() must show during a job at the inputs g (control R1)."""
    return dict(IN=dict(mR=g['M'], w=g['w'], MD=list(g['MD']), eta=g['eta'], cap=g['cap']), M_WR=g['M'],
                G_R=math.sqrt(2.0) * g['M'] / g['w'], T_G=g['T_G'],
                HISTORIES=dict(H1=dict(T_starts=list(g['H1_T_starts']), T_c=g['T_G'], init='thermal'),
                               H2=dict(T_starts=[g['T_RH']], T_c=g['T_RH'], init='zero'),
                               CTRL_ZERO=dict(T_starts=list(ORIG['HISTORIES']['CTRL_ZERO']['T_starts']),
                                              T_c=ORIG['HISTORIES']['CTRL_ZERO']['T_c'],
                                              init=ORIG['HISTORIES']['CTRL_ZERO']['init'])),
                TAIL_M=g['TAIL_M'], **{'L.W_BAU': g['w'], 'L.W_D': g['w_d'], 'L.VT_EW': g['vt_EW'], 'L.MT_MR': g['m_t'],
                                       'L.SIN2_PERT': g['sin2_pert'], 'L.VT_CEIL': g['vt_ceil'],
                                       'L.VT_HI_L': g['VT_HI_L'], 'L.SIN2_YT1': g['sin2_yt1'],
                                       'L.VT_YT1': g['vt_yt1'], 'L.VT_HI_Y': g['VT_HI_Y'], 'L.CAP': g['cap'],
                                       'L.CAP_G': g['cap_G'],
                                       'L.CHART_CEIL': {'L': g['vt_ceil'], 'U': g['vt_ceil'], 'Y': g['vt_yt1']}})


def import_time_state():
    """state_mwr() of the import-time objects (for the bit-for-bit comparison at grid point 0)."""
    return dict(IN={k: (list(map(float, ORIG_IN[k])) if k == 'MD' else float(ORIG_IN[k])) for k in IN_KEYS},
                M_WR=ORIG['M_WR'], G_R=ORIG['G_R'], T_G=ORIG['T_G'],
                HISTORIES={h: dict(T_starts=list(v['T_starts']), T_c=v['T_c'], init=v['init'])
                           for h, v in ORIG['HISTORIES'].items()},
                TAIL_M=ORIG['TAIL_M'], **{('L.' + n): (dict(ORIG[n]) if n == 'CHART_CEIL' else ORIG[n]) for n in L_NAMES})


# The static audit (control R1 (e)): every line of the pinned files that mentions a rebound name (or a name derived from
# one at import), as the builder found them (build report sec. 4).  Import-time definitions and readers at call time are
# both listed; the control fails if the pinned files show any other line.
AUDIT_PATTERNS = {
    'bau_common.py': {"IN['mR']": r"IN\['mR'\]", "IN['w']": r"IN\['w'\]", "IN['MD']": r"IN\['MD'\]",
                      "IN['eta']": r"IN\['eta'\]", "IN['cap']": r"IN\['cap'\]", "IN['fmax']": r"IN\['fmax'\]",
                      'M_WR': r'\bM_WR\b', 'G_R': r'\bG_R\b', 'T_G': r'\bT_G\b', 'HISTORIES': r'\bHISTORIES\b',
                      'TAIL_M': r'\bTAIL_M\b', 'M_DELTA': r'\bM_DELTA\b', 'VT_HI': r'\bVT_HI\b'},
    'baul_common.py': {'W_BAU': r'\bW_BAU\b', 'W_D': r'\bW_D\b', 'VT_EW': r'\bVT_EW\b', 'MT_MR': r'\bMT_MR\b',
                       'SIN2_PERT': r'\bSIN2_PERT\b', 'VT_CEIL': r'\bVT_CEIL\b', 'VT_HI_L': r'\bVT_HI_L\b',
                       'SIN2_YT1': r'\bSIN2_YT1\b', 'VT_YT1': r'\bVT_YT1\b', 'VT_HI_Y': r'\bVT_HI_Y\b',
                       'CAP': r'\bCAP\b', 'CAP_G': r'\bCAP_G\b', 'CHART_CEIL': r'\bCHART_CEIL\b', 'B.IN[': r'B\.IN\[',
                       'B.M_WR': r'B\.M_WR\b', 'B.G_R': r'B\.G_R\b', 'B.HISTORIES': r'B\.HISTORIES\b',
                       'B.T_G': r'B\.T_G\b', 'B.TAIL_M': r'B\.TAIL_M\b'},
    'bau_run.py': {'any rebound name': r"IN\[|\bM_WR\b|\bG_R\b|\bT_G\b|\bHISTORIES\b|\bTAIL_M\b|\bM_DELTA\b|\bVT_HI\b"},
}
AUDIT_EXPECTED = {
    'bau_common.py': {"IN['mR']": [221, 377, 380, 386, 1561, 1618],
                      "IN['w']": [222, 378, 1525, 1543, 1551, 1600, 1605, 1607, 1719],
                      "IN['MD']": [224, 225, 226, 1487], "IN['eta']": [221, 1522], "IN['cap']": [223, 1552, 1606],
                      "IN['fmax']": [222], 'M_WR': [377, 378, 379, 770, 773, 775], 'G_R': [378, 777], 'T_G': [379, 382],
                      'HISTORIES': [382, 1485, 1599], 'TAIL_M': [386, 1564, 1623], 'M_DELTA': [380, 1616],
                      'VT_HI': [375, 607, 615, 619, 631, 638]},
    'baul_common.py': {'W_BAU': [46, 47, 50, 395], 'W_D': [47], 'VT_EW': [50, 54, 57, 191, 201, 211, 391, 396],
                       'MT_MR': [51, 53, 56, 194, 200, 392], 'SIN2_PERT': [53, 54, 195, 211],
                       'VT_CEIL': [54, 55, 196, 201, 202, 211, 343, 394, 397], 'VT_HI_L': [55, 71, 197, 350],
                       'SIN2_YT1': [56, 57, 192, 212, 397, 399, 424], 'VT_YT1': [57, 58, 198, 211, 343],
                       'VT_HI_Y': [58, 350], 'CAP': [65, 66, 86, 359, 462, 463, 464, 465, 467, 468, 469, 920],
                       'CAP_G': [66, 466], 'CHART_CEIL': [343, 408, 594],
                       'B.IN[': [46, 51, 65, 193, 355, 359, 369, 376, 382], 'B.M_WR': [190], 'B.G_R': [190],
                       'B.HISTORIES': [798], 'B.T_G': [], 'B.TAIL_M': []},
    'bau_run.py': {'any rebound name': []},
}


def static_audit():
    """Control R1 (e): the lines of the pinned files that mention a rebound name equal AUDIT_EXPECTED."""
    import re
    out, ok = {}, True
    for fn, pats in AUDIT_PATTERNS.items():
        lines = (SR / 'scripts' / fn).read_text(encoding='utf-8').split('\n')
        for name, p in pats.items():
            hits = [i + 1 for i, ln in enumerate(lines) if re.search(p, ln)]
            good = hits == AUDIT_EXPECTED[fn][name]
            ok &= good
            out['%s %s' % (fn, name)] = dict(lines=hits, ok=good)
    return ok, out


def r1_rebinding_check(ks=(0, 3, 7)):
    """Control R1 (a)-(d), run in the main process and inside spawned workers: the rebinding installs every name with the
    grid point's value (bit for bit the import-time value at grid point 0), composes with Test BAU-L's install/restore,
    reaches the frozen code paths (Card, charts, gauge dilution), and is restored to the import-time objects."""
    rep, ok = {}, True
    for k in ks:
        g = grid_inputs(k)
        r = {}
        install_mwr(g)
        try:
            st = state_mwr()
            r['state'] = (st == expected_state(g))
            if k == 0:
                r['noop_at_mR'] = (st == import_time_state())
            sub = True
            for chart in ('L', 'U', 'Y'):
                L.install(chart, 'f1', g['cap'])
                try:
                    want = g['VT_HI_Y'] if chart == 'Y' else g['VT_HI_L']
                    sub &= (B.VT_HI == want and tuple(B.M_DELTA) == (g['M'],) and B.IN['cap'] == g['cap']
                            and B.eps_total is L.eps_total_f1 and L.CHART_CEIL[chart] == (g['vt_yt1'] if chart == 'Y'
                                                                                            else g['vt_ceil']))
                    sub &= abs(L.doublet_of(g['vt_ceil'])['y_t_PS'] / L.YT_PERT - 1.0) < 1e-12
                    sub &= abs(L.doublet_of(g['vt_yt1'])['y_t_PS'] - 1.0) < 1e-12
                    sub &= (B.vt_chart is (L.vt_chart_U if chart == 'U' else L._ORIG['vt_chart']))
                finally:
                    L.restore()
            r['compose_with_baul_install'] = bool(sub)
            # (c) a card built under the rebinding sees the grid point's histories, Dirac masses, eta, w and ceiling
            L.install('L', 'f1', g['cap'])
            try:
                c1 = B.Card('T0-P(real)', 'R', history='H1')
                c2 = B.Card('T0-P(real)', 'R', history='H2')
                cls = [c for c in c1.classes if c[1] == -1][0]
                u = np.full((1, c1.dim), 0.37)
                p = c1.point(u, cls)
                mh, _, _ = B.mhat_batch('NO', p['ml'], p['rho'], p['sigma'], p['s23'], p['delta'], c1.P, g['eta'])
                r['card'] = bool(c1.T_c == g['T_G'] and tuple(c1.T_starts) == tuple(g['H1_T_starts'])
                                 and c2.T_c == g['T_RH'] and c2.init == 'zero'
                                 and np.array_equal(c1.D, np.array(g['MD'])) and np.array_equal(p['mh'], mh)
                                 and abs(float(p['vtmax'][0]) / g['vt_ceil'] - 1.0) < 1e-14)
            finally:
                L.restore()
            # (d) the gauge dilution uses M_WR and g_R of the grid point
            h = np.array([[[0.01 + 0.002j, 0.003, 0.0], [0.002, 0.02, 0.001j], [0.0, 0.004, 0.03]]])
            M = np.array([[0.5 * g['M'], 1.5 * g['M'], 3.0 * g['M']]])
            dil = B.gauge_dilution(h, M)
            hii = np.real(np.einsum('...ai,...ai->...i', h.conj(), h))
            rr = (g['M'] / M) ** 2
            gy = hii * M / (8 * math.pi)
            gg = g['g_R'] ** 2 * M * (1 - rr) ** 2 * (1 + 2 * rr) / (32 * math.pi * rr)
            want = np.where(M > g['M'], gy / (gy + gg), 1.0)
            r['gauge_dilution'] = bool(np.max(np.abs(dil - want)) <= 1e-15 and dil[0, 0] == 1.0 and dil[0, 1] < 1.0)
        finally:
            restore_mwr()
        r['restored'] = bool(is_restored_mwr() and L.is_restored())
        rep[k] = r
        ok &= all(r.values())
    return bool(ok), rep


# ======================================================================================================================
# 4. jobs (protocol sec. 2.2): Test BAU-L's cone cards at a grid point
# ======================================================================================================================
def cone_specs():
    """Test BAU-L's job specs of the cone cards: (name, variant index, kind, keywords, sizes, sign, cap, chart)."""
    sp = {s[0]: s for s in L.job_specs()}
    return [sp[c] for c, _ in CONE]


def synth_kw_at(g):
    """Test BAU-L's synthetic texture with D scaled by the grid point's Dirac-mass ratios (exactly 1 at grid point 0)."""
    kw = L.synth_kw()
    ratio = np.array(g['MD'], float) / np.array(ORIG_IN['MD'], float)
    kw['D'] = np.asarray(kw['D'], float) * ratio
    return kw


def tasks_for(k, g, synth, start_id=0):
    """The eight jobs (four cone cards x two histories) at grid point k.  A task: (job id, k, inputs, Test BAU-L task)."""
    out = []
    jid = start_id
    for name, vi, kind, kw, sizes, sgn, cap, chart in cone_specs():
        kw2 = dict(kw)
        if synth:
            kw2.update(synth_kw_at(g))
        for hist in HISTS:
            ltask = (jid, name, vi, kind, kw2, L.SIZES_TINY if synth else sizes, sgn, g['cap'], chart, hist)
            out.append((jid, k, g, ltask))
            jid += 1
    return out


def h2fixed_inputs(k):
    """The recorded variant H2-FIXED (protocol sec. 2.7; referee S1): grid point k's inputs with H2's reheating
    temperature at Test BAU's literal 1e12 GeV."""
    return dict(grid_inputs(k), T_RH=T_RH_FIXED, variant='H2F')


def tasks_h2fixed(k, g, synth, start_id=0):
    """The four H2 jobs of the variant H2-FIXED at grid point k (g = h2fixed_inputs(k)); same sizes and seeds."""
    out = []
    jid = start_id
    for name, vi, kind, kw, sizes, sgn, cap, chart in cone_specs():
        kw2 = dict(kw)
        if synth:
            kw2.update(synth_kw_at(g))
        ltask = (jid, name, vi, kind, kw2, L.SIZES_TINY if synth else sizes, sgn, g['cap'], chart, 'H2')
        out.append((jid, k, g, ltask))
        jid += 1
    return out


def result_key(task):
    """The key of a job's result: (k, card, history), the history 'H2F' for a job of the variant H2-FIXED."""
    jid, k, g, ltask = task
    return k, ltask[1], ('H2F' if g.get('variant') == 'H2F' else ltask[9])


def job_cost(task):
    return L.job_cost(task[3])


def tsn_job(task):
    """One cone-card job at one grid point, inside a worker: the M_WR rebinding around Test BAU-L's job runner."""
    jid, k, g, ltask = task
    t0 = time.time()
    during, res, summary, extra, lines = None, None, None, None, []
    try:
        install_mwr(g)
        during = state_mwr()
        if SYNTH and DRY and SYNTH_JOB_FAIL is not None and SYNTH_JOB_FAIL == str(jid):
            raise RuntimeError('forced job failure (TSN_SYNTH_JOB_FAIL=%s, development only)' % SYNTH_JOB_FAIL)
        _, res, summary, extra, lines, _ = L.run_l_job(ltask)
    except Exception:
        lines = lines + ['JOB FAILED (tsn wrapper): ' + ' | '.join(traceback.format_exc().strip().splitlines())]
        res = None
    finally:
        restore_mwr()
    restored = dict(mwr=is_restored_mwr(), baul=bool(L.is_restored()))
    if extra is not None:
        extra['state_mwr'] = during
        extra['restored'] = restored
    return jid, k, res, summary, extra, lines, time.time() - t0, restored


CHART_OF = {'L-II': 'L', 'L-II-U': 'U', 'L-II-Y': 'Y', 'L-II+': 'L'}
FP_ITERS = 32                             # the fixed-point search (protocol sec. 2.6): at most 32 evaluations per entry
FP_TOL = 2e-3                             # converged when |m_L1(p(M))/M - 1| <= FP_TOL
FP_RANGE = (1e10, GRID_M[0] * Q)          # an iterate outside this range of W_R masses stops ('left the range')
FP_SLOPE_MIN = 1e-3                       # |d log r/d log M| below this: the map step instead of the secant (referee M2(b))
FP_STEP_MAX = math.log(4.0)               # an unbracketed secant step moves M by at most a factor 4
FP_LINE_FLOOR = 1e8                       # grid short: a bottom exit whose line root lies above this W_R mass is unresolved
FP_BACKTRACK = 3                          # a point that does not exist: at most 3 halvings back towards the last known point


def fp_task(fid, M, entry, synth):
    """A fixed-point evaluation: the entry's chart point (u, class, card, history) at W_R mass M."""
    return (fid, float(M), entry['card'], CHART_OF[entry['card']], int(entry['sgn']), entry['history'],
            [float(x) for x in entry['u']], int(entry['cls']), bool(synth))


def tsn_fp_job(task):
    """The same chart point evaluated exactly (Test BAU's mpmath evaluator, full bracket) with every input derived at the
    W_R mass M by DIP's running (in the worker), through the rebinding and Test BAU-L's install of the entry's chart."""
    fid, M, card_name, chart, sgn, hist, u, cls_id, synth = task
    t0 = time.time()
    out = dict(ok=False)
    try:
        if synth and SYNTH and DRY and SYNTH_FP_ERROR and fid == 0:
            raise RuntimeError('forced search error (TSN_SYNTH_FP_ERROR=1, development only)')
        g, _ = derive_inputs(M)
        kw = synth_kw_at(g) if synth else {}
        install_mwr(g)
        L.install(chart, 'f1', g['cap'])
        try:
            card = B.Card('T0-P(real)', 'R', history=hist, **kw)
            card.classes = [c for c in card.classes if c[1] == sgn]
            cls = [c for c in card.classes if c[0] == cls_id][0]
            e = B.exact_eval(card, u, cls)
            p, gg = (L._ORIG['passes'](e) if e.get('accepted') else (False, False))
            d = L.doublet_of(e['avt'])
            out = dict(ok=True, exists=bool(e.get('exists')), accepted=bool(e.get('accepted')),
                       M=[float(x) for x in e['M']] if e.get('M') is not None else None,
                       R_lo=e.get('R_lo'), R_core_lo=e.get('R_core_lo'), Delta=e.get('Delta'), avt=e.get('avt'),
                       hierarchical=e.get('hierarchical'), DL2=e.get('DL2'), passes=bool(p), strict=bool(p and gg),
                       y_t_PS=d['y_t_PS'], inside_L=d['inside_L'],
                       inputs={kk: g[kk] for kk in ('M', 'w', 'cap', 'T_G', 'T_RH', 'm_t', 'eta', 'vt_ceil')})
        finally:
            L.restore()
    except Exception:
        out = dict(ok=False, error=' | '.join(traceback.format_exc().strip().splitlines()[-3:]))
    finally:
        restore_mwr()
    out['restored'] = bool(is_restored_mwr() and L.is_restored())
    return fid, out, time.time() - t0


def chart_key(entry):
    """The identity of a chart point (card, history, class, u to 12 decimals): the same point found at several grid
    points (the grid shares Test BAU-L's Sobol designs) is iterated once."""
    return (entry['card'], entry['history'], int(entry['cls']), tuple(round(float(x), 12) for x in entry['u']))


def fp_start(m_L1, M_grid, lo=FP_RANGE[0], top=None):
    """The first evaluation point of a pass's search (protocol sec. 2.6).  The map point m_L1 (the fixed point of a
    spectrum whose heavy masses do not move with M) when it lies in [lo, the grid's top edge), with the mirror point
    M_grid^2/m_L1 = M_grid/r (the fixed point of a spectrum whose heavy masses grow as M^2) as the alternative tried once if
    the chart point is lost at the map point; else the mirror point when it lies there; else not searched.  Returns
    (start, alternative, kind)."""
    top = cell_edges()[0] if top is None else top
    mirror = float(M_grid) * float(M_grid) / float(m_L1)
    if lo <= m_L1 < top:
        return float(m_L1), (mirror if lo <= mirror < top else None), 'map'
    if lo <= mirror < top:
        return mirror, None, 'mirror'
    return None, None, 'not searched'


def fp_new_state(M0, M_grid=None, r_grid=None, alt=None, kind='map'):
    """The search state of one chart point, started at M0 (fp_start).  (M_grid, r_grid): the grid point where the pass was
    found and its r = m_L1/M_grid there (the exact point of the scan), the search's first known value of g = log(m_L1/M);
    None in hand-built cases.  alt: the mirror point, tried once if the chart point is lost at the first evaluation."""
    pts = [] if M_grid is None else [(math.log(float(M_grid)), math.log(float(r_grid)))]
    return dict(M=float(M0), it=0, status='active', steps=[], pts=pts, br=None, mode=kind, alt=alt)


def fp_next(st, x, g, slope_min=FP_SLOPE_MIN, step_max=FP_STEP_MAX):
    """The next x = log M of the search, given the newly evaluated point (x, g = log(m_L1/M)) (protocol sec. 2.6):
    Illinois false position once two evaluated points of opposite sign bracket a root; else the secant through the last
    two points (an unbracketed step of at most step_max in x); when the secant slope is below slope_min in size, a step of
    step_max towards the link mass (sign of g) if |g| < step_max, else the map step x + g (M <- m_L1), which is also the
    step from a single known point.  Returns (x_next, mode)."""
    pts = st['pts']
    if st['br'] is not None:                            # Illinois update of the bracket (a, b), the new point c
        a, ga, b, gb = st['br']
        if g * gb < 0:
            a, ga = b, gb
        else:
            ga = ga / 2.0
        b, gb = x, g
        st['br'] = (a, ga, b, gb)
        return (a * gb - b * ga) / (gb - ga), 'bracket'
    opp = [p for p in pts if p[1] * g < 0]
    if opp:                                             # a first sign change: the most recent opposite point brackets
        a, ga = opp[-1]
        st['br'] = (a, ga, x, g)
        return (a * g - x * ga) / (g - ga), 'bracket'
    if pts:
        xp, gp = pts[-1]
        if x != xp:
            s = (g - gp) / (x - xp)
            if abs(s) >= slope_min:
                dx = -g / s
                return x + max(-step_max, min(step_max, dx)), 'secant'
            if abs(g) < step_max:                       # r flat in M: a factor-4 step towards the link mass, not a crawl
                return x + math.copysign(step_max, g), 'flat'
    return x + g, 'map'


def line_root(pts):
    """The zero (in x = log M) of the straight line through the last two known points (x, g) of a search; None if there
    are fewer than two or the line is flat."""
    if len(pts) < 2:
        return None
    (x1, g1), (x2, g2) = pts[-2], pts[-1]
    if g2 == g1 or x2 == x1:
        return None
    return x2 - g2 * (x2 - x1) / (g2 - g1)


def fp_update(st, r, K, lo=FP_RANGE[0], hi=FP_RANGE[1], tol=FP_TOL, iters=FP_ITERS):
    """One evaluation of an entry's fixed-point search for M = m_L1(p(M)), given the worker result r at st['M'].  Statuses:
    'converged' (|m_L1/M - 1| <= tol at an evaluated M where the point is accepted: L1-consistent at M* = M to tol),
    'lost' (the point does not exist at M, after the mirror retry of the start), 'error' (the evaluation raised, or its
    heavy masses are not finite), 'left the range' (the next M lies outside [lo, hi]; the exit side and the line root are
    recorded), 'not converged' (iters evaluations used).  A point that exists but lies above the cap is a known point
    (its heavy masses are computed before the cap test): it steers the search but is never a fixed point (referee M2(a)).
    The next M is chosen by fp_next; an unbracketed step that would leave the range is preceded once by the map point of
    the newest evaluation (referee M2(c))."""
    st['it'] += 1
    step = dict(M=st['M'], ok=bool(r.get('ok')), exists=r.get('exists'), accepted=r.get('accepted'),
                strict=bool(r.get('strict')), error=r.get('error'), mode=st['mode'])
    Mr = r.get('M')
    if not r.get('ok') or (r.get('exists') and Mr and not all(math.isfinite(float(v)) for v in Mr)):
        st['steps'].append(step)
        st['status'] = 'error'
        return st
    if not (r.get('exists') and Mr):
        st['steps'].append(step)
        if st['it'] == 1 and st.get('alt') is not None and st['it'] < iters:
            st['M'], st['alt'], st['mode'] = st['alt'], None, 'mirror'      # the map point lost the chart point
            return st
        if st['pts'] and st.get('n_back', 0) < FP_BACKTRACK and st['it'] < iters:
            # the chart point does not exist here: halve the step back towards the newest known point (at most
            # FP_BACKTRACK times in a row), since its existence window may hold the root
            st['n_back'] = st.get('n_back', 0) + 1
            st['M'], st['mode'] = math.exp(0.5 * (math.log(st['M']) + st['pts'][-1][0])), 'backtrack'
            return st
        st['status'] = 'lost'
        return st
    st['n_back'] = 0
    Ms = sorted(abs(float(x)) for x in Mr)
    m2 = math.sqrt(sum(x * x for x in Ms) / K)
    step.update(M_p=Ms, m_L1=m2, r=m2 / st['M'], R_lo=r.get('R_lo'), R_core_lo=r.get('R_core_lo'), Delta=r.get('Delta'),
                y_t_PS=r.get('y_t_PS'))
    st['steps'].append(step)
    if r.get('accepted') and abs(m2 / st['M'] - 1.0) <= tol:
        st['status'] = 'converged'
        st['M_star'] = st['M']
        st['final'] = step
        return st
    x, g = math.log(st['M']), math.log(m2 / st['M'])
    x_next, mode = fp_next(st, x, g)
    if st.get('phase2') and mode != 'bracket':        # the downward sweep: a factor 4 down per evaluation
        x_next, mode = x - FP_STEP_MAX, 'descent'
    st['pts'].append((x, g))
    M_next = math.exp(x_next)
    if not (lo <= M_next <= hi):
        xm = x + g
        if (st['br'] is None and not st.get('fallback_done') and not st.get('phase2') and lo <= math.exp(xm) <= hi
                and st['it'] < iters and all(abs(xm - p[0]) > 1e-9 for p in st['pts'])):
            st['fallback_done'] = True
            st['M'], st['mode'] = math.exp(xm), 'map fallback'
            return st
        if M_next > hi and st['br'] is None and not st.get('phase2') and st['it'] < iters:
            # an unbracketed exit at the top: a lower root (the type-I branch of a U-shaped g) may lie below every
            # evaluated point; sweep down from the lowest known point (protocol sec. 2.6)
            x_low, g_low = min(st['pts'], key=lambda p: p[0])
            xn = x_low - FP_STEP_MAX
            st['phase2'] = True
            st['exit1'] = dict(exit='top', M_next=M_next, x_line=line_root(st['pts']))
            if math.exp(xn) >= lo:
                st['M'], st['mode'] = math.exp(xn), 'descent'
                return st
            M_next = math.exp(xn)
        st['status'] = 'left the range'
        st['M_next'] = M_next
        st['exit'] = 'bottom' if M_next < lo else 'top'
        st['x_line'] = line_root(sorted(st['pts'])[:2]) if st['exit'] == 'bottom' else line_root(st['pts'])
        st['M_low'] = math.exp(min(p[0] for p in st['pts']))
    elif st['it'] >= iters:
        st['status'] = 'not converged'
    else:
        st['M'] = M_next
        st['mode'] = mode
    return st


def unresolved_passes(entries_by_k, state_of_key, x_floor=math.log(FP_LINE_FLOOR)):
    """Grid short (protocol sec. 3.2; referee M3): a strict pass is unresolved if (i) its link mass lies below the grid's
    bottom edge and its chart point's search was not started, was lost or did not converge, or (ii) its search left the
    range at the bottom with the zero of the line through its two lowest known points between FP_LINE_FLOOR and its
    lowest evaluated W_R mass (a fixed point below everything the search saw, within two decades of the range).
    state_of_key maps chart_key -> search state (a missing key: not started; a synthetic truncation counts as not
    started).  'error' is counted separately (rule 4).  Returns (n_below, unresolved list)."""
    n_below, bad = 0, []
    for k in sorted(entries_by_k):
        for e in entries_by_k[k]:
            st = state_of_key.get(chart_key(e))
            status = st['status'] if st else 'not searched'
            below = bool(e['link']['below_grid'])
            n_below += below
            xl = st.get('x_line') if st else None
            bottom = (status == 'left the range' and st.get('exit') == 'bottom' and xl is not None
                      and x_floor < xl <= math.log(st['M_low']))
            if bottom or (below and status in ('not searched', 'lost', 'not converged')):
                bad.append(dict(k=k, m_L1=e['link']['m_L1'], status=status, below_grid=below,
                                M_line=(math.exp(xl) if xl is not None and xl < 700 else None)))
    return n_below, bad


def decide_head(label, n_unresolved, n_errors):
    """The head (protocol secs. 3.2 and rule 4): a decisive label FAIL, EMPTY or MARGINAL becomes INCONCLUSIVE when some
    strict pass is unresolved (grid short) or some search evaluation failed (search errors); OVERLAP and FULL stand."""
    if label in GRID_SHORT_LABELS and (n_unresolved or n_errors):
        why = [w for w, n in (('grid short', n_unresolved), ('search errors', n_errors)) if n]
        return 'INCONCLUSIVE (%s)' % '; '.join(why)
    return label


# ======================================================================================================================
# 5. stage R0: the reproduction of Test BAU-L run 1's cone jobs at m_R (protocol sec. 4)
# ======================================================================================================================
R0_NUM = ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_core_seq_lo', 'R_core_seq_hi', 'R_c',
          'R_c_ph', 'Delta', 'avt', 'ml', 'Sigma', 'mbb', 'thvt', 'window', 'DL2_max', 'J_fast', 'J_fast_pass',
          'R_fast_central', 'J_start', 'f_top', 'dominant_M_over_w', 'dominant_K')
R0_VEC = ('M', 'u', 'c_k')
R0_EXACT = ('cls', 'sgn', 'accepted', 'exists', 'hierarchical', 'hierarchical_alt', 'DL2', 'tag', 'seed_key',
            'n_configs', 'dominant', 'staged', 'tail', 'relevant', 'bits')
R0_DOUBLET = ('sin2', 'y_t_PS', 'w_L', 'tan_theta', 'mu_over_kLwd')
R0_STATS_NUM = ('n', 'n_exist', 'n_accepted', 'n_out_domain', 'n_penalised', 'Jfail_max_half', 'Jfail_max_all',
                'Jpass_max_all', 'frac_Jfail_ge_1', 'window_median', 'seed', 'cls', 'sgn')


def _num(x):
    if isinstance(x, str):
        return float(x)
    return float(x)


def _dev(a, b):
    """Relative deviation of two recorded numbers (non-finite values compare by identity: inf == inf, nan == nan)."""
    a, b = _num(a), _num(b)
    if math.isnan(a) and math.isnan(b):
        return 0.0
    if a == b:
        return 0.0
    if not (math.isfinite(a) and math.isfinite(b)):
        return math.inf
    return abs(a - b) / max(abs(b), 1e-300)


def _norm(v):
    """A JSON-comparable form of a recomputed value (the reference was written through bau_common._jsonable and json)."""
    return json.loads(json.dumps(B._jsonable(v)))


def r0_compare(results0, ref, keys=None):
    """Compare the recomputed cone jobs at m_R with a reference Test BAU-L record: per job the exact points in order
    (numbers to R0_TOL relative, flags and lists exactly, the doublet records), the scan statistics and the strict
    counts.  results0: {job key 'card|history': dict(res, summary, extra)}.  Returns a report dict."""
    keys = keys or ['%s|%s' % (c, h) for c, _ in CONE for h in HISTS]
    rep = dict(jobs={}, max_dev=0.0, mismatches=[], n_points=0)
    for key in keys:
        r = results0.get(key)
        f = ref['jobs'].get(key)
        if r is None or f is None:
            rep['mismatches'].append('%s: job missing (%s)' % (key, 'recomputed' if r is None else 'reference'))
            continue
        ex, fx = r['res']['exact'], f['exact']
        jd = dict(n=len(ex), n_ref=len(fx), max_dev=0.0, n_strict=None, n_strict_ref=None)
        if len(ex) != len(fx):
            rep['mismatches'].append('%s: %d exact points, reference %d' % (key, len(ex), len(fx)))
        for i, (a, b) in enumerate(zip(ex, fx)):
            a = _norm(a)
            for fld in R0_NUM:
                if (fld in a) != (fld in b):
                    rep['mismatches'].append('%s #%d: field %s present in one record only' % (key, i, fld))
                elif fld in a and a[fld] is not None and b[fld] is not None:
                    d = _dev(a[fld], b[fld])
                    jd['max_dev'] = max(jd['max_dev'], d)
                    if d > R0_TOL:
                        rep['mismatches'].append('%s #%d: %s deviates (%.3e)' % (key, i, fld, d))
                elif fld in a and (a[fld] is None) != (b[fld] is None):
                    rep['mismatches'].append('%s #%d: %s None in one record only' % (key, i, fld))
            for fld in R0_VEC:
                if (fld in a) != (fld in b):
                    rep['mismatches'].append('%s #%d: field %s present in one record only' % (key, i, fld))
                elif fld in a:
                    if len(a[fld]) != len(b[fld]):
                        rep['mismatches'].append('%s #%d: %s length differs' % (key, i, fld))
                        continue
                    for x, y in zip(a[fld], b[fld]):
                        d = _dev(x, y)
                        jd['max_dev'] = max(jd['max_dev'], d)
                        if d > R0_TOL:
                            rep['mismatches'].append('%s #%d: %s deviates (%.3e)' % (key, i, fld, d))
            for fld in R0_EXACT:
                if a.get(fld) != b.get(fld):
                    rep['mismatches'].append('%s #%d: %s differs' % (key, i, fld))
            if ('doublet' in a) != ('doublet' in b):
                rep['mismatches'].append('%s #%d: doublet record present in one record only' % (key, i))
            elif 'doublet' in a:
                for fld in R0_DOUBLET:
                    d = _dev(a['doublet'][fld], b['doublet'][fld])
                    jd['max_dev'] = max(jd['max_dev'], d)
                    if d > R0_TOL:
                        rep['mismatches'].append('%s #%d: doublet %s deviates (%.3e)' % (key, i, fld, d))
            rep['n_points'] += 1
        st, fst = r['res']['stats'], f['stats']
        if len(st) != len(fst):
            rep['mismatches'].append('%s: %d scan blocks, reference %d' % (key, len(st), len(fst)))
        for i, (a, b) in enumerate(zip(st, fst)):
            a = _norm(a)
            for fld in R0_STATS_NUM:
                d = _dev(a[fld], b[fld])
                jd['max_dev'] = max(jd['max_dev'], d)
                if d > R0_TOL:
                    rep['mismatches'].append('%s block %d: %s deviates (%.3e)' % (key, i, fld, d))
        jd['n_strict'] = int(r['summary']['n_passing_strict'])
        jd['n_strict_ref'] = int(f['summary']['n_passing_strict'])
        if jd['n_strict'] != jd['n_strict_ref']:
            rep['mismatches'].append('%s: %d strict passes, reference %d' % (key, jd['n_strict'], jd['n_strict_ref']))
        for fld in ('label', 'label_RV_HIER10', 'label_RV_TUNE100', 'label_RV_SEQ', 'n_passing', 'n_accepted'):
            if r['summary'].get(fld) != f['summary'].get(fld):
                rep['mismatches'].append('%s: summary %s differs' % (key, fld))
        rep['jobs'][key] = jd
        rep['max_dev'] = max(rep['max_dev'], jd['max_dev'])
    rep['pass'] = (not rep['mismatches']) and len(rep['jobs']) == len(keys)
    rep['mismatches'] = rep['mismatches'][:50]
    return rep


def r0_reference(synth):
    """The R0 reference record: Test BAU-L run 1 (real) or Test BAU-L's synthetic dry run 5 (synthetic runs), with its
    pin and provenance checks.  Returns (record, info) or raises RuntimeError."""
    rel = BAUL_DRY5 if synth else BAUL_RUN1
    sha, ok = pin_file(rel, RECORDS[rel])
    if not ok:
        raise RuntimeError('R0 reference %s: sha256 %s differs from its pin' % (rel, sha))
    d = json.loads((SR / rel).read_text(encoding='utf-8'))
    if synth:
        good = (d.get('dry_run') is True and d.get('synthetic') is True
                and d.get('source_sha256', {}).get('baul_common.py') == BAUL_DRY5_SOURCE
                and d.get('source_sha256', {}).get('baul_run.py') == FROZEN_RECORDED['scripts/baul_run.py'])
    else:
        good = (d.get('dry_run') is False and d.get('synthetic') is False and d.get('run') == 1
                and d.get('frozen_prefix_sha256') == PREFIXES['Test BAU-L'][1]
                and d.get('source_sha256', {}).get('baul_common.py') == FROZEN_IMPORTED['scripts/baul_common.py'])
    if not good:
        raise RuntimeError('R0 reference %s: provenance fields differ from the expected writer' % rel)
    return d, dict(path=rel, sha256=sha)


# ======================================================================================================================
# 6. the decisive stage (protocol secs. 2.3-3): entries, the link classification, sigma, labels, verdict
# ======================================================================================================================
def cell_edges(grid_M=GRID_M, q=Q):
    """E[0] = M_0 sqrt(q) (top), E[k] = sqrt(M_(k-1) M_k) (k = 1..n-1), E[n] = M_(n-1)/sqrt(q) (bottom); cell k is
    [E[k+1], E[k]) (lower edge inclusive)."""
    n = len(grid_M)
    return [grid_M[0] * math.sqrt(q)] + [math.sqrt(grid_M[k - 1] * grid_M[k]) for k in range(1, n)] + \
        [grid_M[-1] / math.sqrt(q)]


def cell_of(m, E):
    if m >= E[0]:
        return 'ABOVE'
    if m < E[-1]:
        return 'BELOW'
    for k in range(len(E) - 1):
        if E[k + 1] <= m < E[k]:
            return k
    raise ValueError(m)


def strict_pred(e):
    """Test BAU's strict pass (bau_common.passes, the frozen object): accepted, passes, HIERARCHICAL, Delta <= TUNE."""
    if not e.get('accepted'):
        return False
    p, g = L._ORIG['passes'](e)
    return bool(p and g)


def coverage_pred(e):
    """Synthetic runs only (code coverage of the decisive stage): accepted with R_hi > 0."""
    return bool(e.get('accepted')) and _num(e.get('R_hi', -1.0)) > 0


def entries_at(k, g, jobres, predicate, hists=HISTS):
    """The entries of grid point k: the points of the cone jobs that satisfy predicate, each tagged with its card,
    history and X-parity, deduplicated by spectrum (parities and sources merged).  Returns (entries, n_duplicates,
    counts per job).  hists=('H2F',) with g = h2fixed_inputs(k): the variant H2-FIXED."""
    raw, counts = [], {}
    for card, par in CONE:
        for h in hists:
            jr = jobres[(k, card, h)]
            pts = [e for e in jr['res']['exact'] if predicate(e)]
            counts['%s|%s' % (card, h)] = len(pts)
            for e in pts:
                M = sorted(abs(float(x)) for x in e['M'])
                dom = e.get('dominant')
                raw.append(dict(k=k, M_WR=g['M'], card=card, history=h, parities=[par], sources=['%s|%s' % (card, h)],
                                cls=int(e['cls']), u=[float(x) for x in e['u']], sgn=int(e['sgn']),
                                avt=float(e['avt']), vt=float(e['sgn']) * float(e['avt']), M=M,
                                R_lo=_num(e['R_lo']), R_core_lo=_num(e['R_core_lo']), Delta=_num(e['Delta']),
                                y_t_PS=float(e['doublet']['y_t_PS']), sin2=float(e['doublet']['sin2']),
                                M_dom=(float(e['M'][dom]) if dom is not None else None),
                                z_dom=(float(e['M'][dom]) / (g['T_G'] if h == 'H1' else g['T_RH'])
                                       if dom is not None else None)))
    ents, ndup = dedup(raw)
    return ents, ndup, counts


def dedup(entries):
    out, idx = [], {}
    for e in entries:
        key = T.spec_key(e['M'])
        if key in idx:
            u = out[idx[key]]
            for p in e['parities']:
                if p not in u['parities']:
                    u['parities'].append(p)
            u['sources'].extend(e['sources'])
        else:
            idx[key] = len(out)
            out.append(dict(e, parities=list(e['parities']), sources=list(e['sources'])))
    return out, len(entries) - len(out)


def classify(entry, k, E, K):
    """The link classification of an entry found at grid point k (protocol sec. 2.4)."""
    s2 = float(sum(x * x for x in entry['M']))
    m = math.sqrt(s2 / K)
    c = cell_of(m, E)
    Mk = GRID_M[k]
    return dict(m_L1=m, r=m / Mk, cell=c, consistent=(c == k), branch=(m >= Mk), lighter=(m < E[k + 1]),
                above_grid=(c == 'ABOVE'), below_grid=(c == 'BELOW'))


def decisive_pins(synth):
    """The decisive-stage pins.  Synthetic runs: Test S's synthetic pins (chat4 0.61, t_K 0.71, K_A7 11) with Test S's own
    chain, whose mu_*(M_k) is fact (v) of the protocol (already computed before the freeze): with Test S's synthetic SM
    couplings the corner falls to 1.7e12 GeV and every grid point would be single-scale capped, leaving the uncapped
    path unexercised (dry run 2)."""
    if synth:
        return dict(K=T.SYNTH_PINS['K_A7'], tk=T.SYNTH_PINS['T_K'], chat4=T.SYNTH_PINS['CHAT4'], sm_scale=(1.0, 1.0, 1.0),
                    tk_scalar=T.SYNTH_PINS['T_K'] * 0.998)
    return dict(K=T.K_A7, tk=T.T_K, chat4=T.CHAT4, sm_scale=(1.0, 1.0, 1.0), tk_scalar=T.T_K_SCALAR)


def make_chains(pins):
    """The decisive chain (Test S's primary: MS-bar matching, two loops) and the recorded variants' chains."""
    ch = {}
    for key, matching, loops in (('primary', T.PRIMARY_MATCHING, 2), ('tree', 'tree', 2),
                                 ('oneloop', T.PRIMARY_MATCHING, 1)):
        c = T.Chain(matching, loops=loops, sm_scale=pins['sm_scale'])
        ch[key] = (c, c.corner())
    return ch


def sigma_row(M, m_fixed, chain, corner, pins, tk=None):
    """Test S's evaluate_entry at the fixed W_R mass m_fixed (= the leptogenesis W_R mass M_k), m_gen = m_fixed."""
    return T.evaluate_entry(dict(M=list(M)), chain, corner, K=pins['K'], tk=pins['tk'] if tk is None else tk,
                            chat4=pins['chat4'], m_fixed=m_fixed, m_gen=m_fixed)


def sigma_row_L1(M, chain, corner, pins):
    """Test S's label-A convention (recorded): at the entry's own m_WR(L1)."""
    return T.evaluate_entry(dict(M=list(M)), chain, corner, K=pins['K'], tk=pins['tk'], chat4=pins['chat4'])


def linkcap_row(k, chain, corner, pins):
    """The heaviest spectrum the link admits in cell k, (0, 0, sqrt(K Q) M_k), at m_fixed = M_k (the FULL condition)."""
    Mk = GRID_M[k]
    return sigma_row([0.0, 0.0, math.sqrt(pins['K'] * Q) * Mk], Mk, chain, corner, pins)


def label_over(rows_by_k, caprow_by_k, s1_pass):
    """Test S's label rule (sec. 3.1 there) on the union of the rows of every grid point; the FULL condition uses the
    cap-level row with the smallest sigma among the grid points that carry rows (none: FULL impossible)."""
    rows = [r for k in sorted(rows_by_k, key=str) for r in rows_by_k[k]]
    ks = [k for k in sorted(rows_by_k, key=str) if rows_by_k[k]]
    caps = [caprow_by_k[k] for k in ks if caprow_by_k.get(k) is not None]
    cap = min(caps, key=lambda r: r['sigma']) if caps else None
    lab, n_excl, n_cap = T.label_of_rows(rows, cap, s1_pass)
    return dict(label=lab, n=len(rows), n_excluded=n_excl, n_capped=n_cap, cap_sigma=(cap['sigma'] if cap else None),
                **sigma_stats(rows))


def sigma_stats(rows):
    sig = [r['sigma'] for r in rows if r['flag'] in T.LABEL_FLAGS]
    return dict(sigma_min=min(sig) if sig else None, sigma_median=float(np.median(sig)) if sig else None,
                sigma_max=max(sig) if sig else None, n_ge_hi=sum(1 for s in sig if s >= T.SIGMA_HI),
                n_le_lo=sum(1 for s in sig if s <= T.SIGMA_LO))


def verdict_head(label, grid_short):
    if grid_short and label in GRID_SHORT_LABELS:
        return 'INCONCLUSIVE (grid short)'
    return label


def pu_of(head, card_holds):
    """Test S sec. 3.3 with the L1-consistent set in the role of label B (leptogenesis and sigma at one W_R mass)."""
    if head in ('FULL', 'OVERLAP') and card_holds:
        return 'P_U SUPERSELECTED'
    if head in ('FAIL', 'EMPTY'):
        return 'P_U REFORMULATION'
    return 'P_U INCONCLUSIVE'


READINGS = {
    'FAIL': 'no L1-consistent strict pass reaches sigma_lo: under the spectral link the W_B mechanism is closed for the '
            'spectra BAU-L\'s search finds on the grid (Test S -> FAIL under the link; D5 stays a declared hard '
            'constraint; P_U REFORMULATION)',
    'EMPTY': 'no L1-consistent strict pass in the cells or among the converged fixed points (search-limited: the scans '
             'never landed in a cell and no search converged to a strict pass): under the spectral link the W_B '
             'mechanism has no candidate among the spectra BAU-L\'s search finds (Test S -> FAIL under the link; D5 '
             'stays a declared hard constraint; P_U REFORMULATION)',
    'OVERLAP': 'consistent candidate spectra: some L1-consistent strict pass has sigma >= sigma_hi, so D5 is '
               'kinematically stabilisable in the W_B sector for them (kinematics, not dynamics; the input count does '
               'not fall; Test S sec. 6 caveats)',
    'FULL': 'every L1-consistent strict pass, and the heaviest link-admitted spectrum at every grid point and fixed point '
            'that carries one, have sigma >= sigma_hi (kinematics, not dynamics; the input count does not fall; Test S '
            'sec. 6 caveats)',
    'MARGINAL': 'MARGINAL on L1-consistent entries: the margin decides nothing',
    'MARGINAL (S1 STRUCTURAL FAIL)': 'an S1 structural condition failed (not expected: Test S run 1 certified them)',
    'INCONCLUSIVE (grid short)': 'some strict pass may be L1-consistent at a W_R mass the test does not cover (below the '
                                 'grid and not resolved by its search, or below 1e10 GeV by its search\'s own '
                                 'extrapolation), so a FAIL, EMPTY or MARGINAL label does not cover it',
    'INCONCLUSIVE (search errors)': 'some evaluation of the fixed-point search raised or gave non-finite heavy masses, '
                                    'so a FAIL, EMPTY or MARGINAL label may miss a fixed point',
    'INCONCLUSIVE (grid short; search errors)': 'both: some strict pass may be L1-consistent at a W_R mass the test does '
                                                'not cover, and some evaluation of the fixed-point search failed',
}


def d2_flag(label, h2f_label):
    """D2-SENSITIVE (protocol sec. 2.7; referee S1): the variant H2-FIXED (cells, grid points 1-4) reaches OVERLAP or FULL
    while the decisive label does not, or MARGINAL while the decisive label is FAIL or EMPTY."""
    good = ('OVERLAP', 'FULL')
    return bool((h2f_label in good and label not in good) or (h2f_label == 'MARGINAL' and label in ('FAIL', 'EMPTY')))


def grid_line(gs):
    """Per grid point text for the verdict line."""
    out = []
    for s in gs:
        out.append('k%d M_WR %.4e: strict %d [%s] unique %d, consistent %d, branch %d, lighter %d%s%s, best sigma %s'
                   % (s['k'], s['M'], s['n_strict'], ', '.join('%s %d' % (c, s['by_card'][c]) for c, _ in CONE),
                      s['n_unique'], s['n_consistent'], s['n_branch'], s['n_lighter'],
                      (' (below grid %d)' % s['n_below']) if s['n_below'] else '',
                      (' (above grid %d)' % s['n_above']) if s['n_above'] else '',
                      ('%.4g' % s['best_sigma']) if s['best_sigma'] is not None else '-'))
    return ' ; '.join(out)


def fmt(x, f='%.4g'):
    return (f % x) if isinstance(x, (int, float)) and x is not None and not isinstance(x, bool) else '-'


def verdict_line(V):
    """The verdict line (protocol sec. 3.5) from the assembled dict V."""
    if V.get('r0_failed'):
        return 'Test S-nu%s: INCONCLUSIVE (controls: R0 %s)' % (V.get('tag', ''), V['r0_failed'])
    if V.get('incomplete'):
        return 'Test S-nu%s: INCOMPLETE (%s)' % (V.get('tag', ''), V['incomplete'])
    D = V['decisive']
    head = V['head']
    par = V['parity']
    cells = V.get('cells')
    h2f = V.get('h2f')
    gs = ('%s (%d strict passes below %.4e GeV ; unresolved: %d below the grid, %d bottom exits with the line root above '
          '%.0e GeV)' % ('yes' if V['grid_short'] else 'no', V['n_below'], V['E_bottom'], V.get('n_unres_below', 0),
                         V.get('n_unres_bottom', 0), FP_LINE_FLOOR))
    line = ('Test S-nu%s: %s (L1-consistent set: cells and fixed points) [%d entries at %s, sigma min %s median %s max %s, '
            'link-cap sigma %s, capped %d, excluded %d] ; cells alone (recorded): %s ; X-parity P: %s (n %d) ; '
            'X-parity P o Z2^L: %s (n %d) ; grid: %s ; R0 PASS (%d exact points, max deviation %s) ; grid short: '
            '%s ; search errors: %d ; fixed points: %s ; recorded: H2-FIXED (cells, k1-4) %s ; branch-admissible %s '
            '(n %d) ; sigma at own L1 %s ; tree matching %s ; one-loop %s ; t_K scalar towers %s ; %s ; reading: %s'
            % (V.get('tag', ''), head, D['n'], V['consistent_ks'], fmt(D['sigma_min']), fmt(D['sigma_median']),
               fmt(D['sigma_max']), fmt(D['cap_sigma']), D['n_capped'], D['n_excluded'],
               ('%s (n %d)' % (cells['label'], cells['n'])) if cells else '-', par['P']['label'],
               par['P']['n'], par['PZ']['label'], par['PZ']['n'], grid_line(V['grid']), V['r0_points'],
               fmt(V['r0_max_dev'], '%.1e'), gs, V.get('n_errors', 0), V['fp_text'],
               ('%s (n %d)' % (h2f['label'], h2f['n'])) if h2f else 'NOT COMPUTED', V['branch']['label'],
               V['branch']['n'], V['variants']['sigma at own L1'], V['variants']['tree matching'],
               V['variants']['one-loop running'], V['variants']['t_K scalar towers'], V['pu'], READINGS.get(head, head)))
    if head != D['label']:
        line += ' ; labels computed (not a verdict): L1-consistent %s' % D['label']
    if V.get('fp_fragile'):
        line += ' ; FIXED-POINT-FRAGILE'
    if V.get('fp_candidates'):
        line += ' ; FIXED-POINT-CANDIDATES'
    if V.get('d2_sensitive'):
        line += ' ; D2-SENSITIVE'
    return line


def fp_flags(head, fp_label):
    """FIXED-POINT-FRAGILE: the cell-consistent label is OVERLAP or FULL but the converged strict fixed points' is not;
    FIXED-POINT-CANDIDATES: the converged strict fixed points' label is OVERLAP or FULL but the cell-consistent label is
    not (protocol sec. 2.6; recorded flags)."""
    good = ('OVERLAP', 'FULL')
    return bool(head in good and fp_label not in good), bool(head not in good and fp_label in good)
