"""tst_common.py -- Test S-nu-T: does Test S-nu's OVERLAP survive a stricter tail rule?  (protocol: draft v3,
SR/notes/test_s_nu_tail_2026-10-14/protocol_draft_v3.txt, refereed (NOTES/referee_report.txt), NOT FROZEN; at the
freeze it becomes SR/RESULTS_2026-10-14_testS-nu-T_tail_rule.md).

Status: EXPECTED_SHA = 'TO_BE_FROZEN' makes every script refuse a real run before any file is written.
Development switches (protocol rule 6):
  TST_DRY=1          dry run: the protocol prefix is reported, not enforced; outputs only in
                     SR/notes/test_s_nu_tail_2026-10-14/dry/ (a real run writes only into SR/results).
  TST_SYNTH=1        tst_run.py only, and only with TST_DRY=1 (tst_run.py refuses TST_DRY without TST_SYNTH): every cone
                     card runs on Test BAU-L's synthetic texture at tiny sizes (Test S-nu's synthetic path); R0 compares
                     grid point 3 with Test S-nu's synthetic dry record (dry run 14, written by the frozen code paths);
                     the carriers of design A are that record's L1-consistent strict entries (synthetic, any sigma);
                     sigma uses Test S's synthetic pins.  No T0 leptogenesis under a varied tail rule exists before the
                     freeze.
  TST_SYNTH_GRID=k,..  synthetic runs only: a subset of the re-search grid points (2..7).
  TST_SYNTH_Z=z,..   synthetic runs only: the tail thresholds of the re-search (default: the decisive and recorded ones).
  TST_SYNTH_EMPTY=1  synthetic runs only: the decisive stage sees no strict pass and no carrier (the EMPTY branch);
  TST_SYNTH_EMPTY=B  ... no strict pass of stage B, the carriers kept.
  TST_SYNTH_R0_FAIL=1     synthetic runs only: the R0 reference is perturbed in memory (the R0-failure branch).
  TST_SYNTH_REPRO_FAIL=1  synthetic runs only: one carrier's recorded spectrum is perturbed in memory (reproduction fail).
  TST_SYNTH_JOB_FAIL=j    synthetic runs only: job j raises inside its worker (the INCOMPLETE branch).
  TST_SYNTH_FP_ERROR=1    synthetic runs only: every evaluation of the first searched chart point raises (search errors).
  TST_SYNTH_A_ERROR=1     synthetic runs only: every stage-A evaluation at the decisive threshold raises (stage-A errors,
                          referee S1).

Imported unchanged (sha256 pinned, control C0): bau_common.py and bau_run.py (Test BAU), baul_common.py (Test BAU-L),
tss_common.py (Test S), tsn_common.py and tsn_run.py (Test S-nu); lazily, dip_common.py with pt_engine.py (through
tsn_common.derive_inputs).  Nothing runs at import time except the imports themselves.

The tail rebinding (protocol sec. 1.3): inside a worker process, for the duration of one job or one evaluation,
bau_common.TAIL_Z (Test BAU's tail threshold, frozen 3.0, read at call time on bau_common lines 1564 and 1623 only) is set
to the job's value z (install_tail) around Test S-nu's own M_WR rebinding (tsn_common.install_mwr, inside which Test
BAU-L's run_l_job installs and restores its own overrides), and restored to its import-time object afterwards
(restore_tail).  With z = 3 every evaluation is the frozen one (control T3, stage R0)."""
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
import tsn_common as N
import tsn_run as NR            # imported unchanged: decisive_stage (entries, the link classification, sigma, labels)

np = B.np

# ======================================================================================================================
# 0. paths, switches, pins
# ======================================================================================================================
SR = pathlib.Path(__file__).resolve().parent.parent
NOTES = SR / "studies/test_s_nu_tail_2026-10-14"
PROTOCOL = SR / 'RESULTS_2026-10-14_testS-nu-T_tail_rule.md'     # written at the freeze (not by the builder)
DRAFT = NOTES / 'protocol_draft_v3.txt'                           # prefix source of a dry run while PROTOCOL is absent
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '8a554651056bce5c91e42fbf37f0c98e9a658726eb3c6d0268dd9370f4c1c023'
RESULTS = SR / 'results'
DRY_DIR = NOTES / 'dry'
DRY = os.environ.get('TST_DRY') == '1'
SYNTH = os.environ.get('TST_SYNTH') == '1'
SYNTH_GRID = os.environ.get('TST_SYNTH_GRID')
SYNTH_Z = os.environ.get('TST_SYNTH_Z')
SYNTH_EMPTY_MODE = os.environ.get('TST_SYNTH_EMPTY')               # '1': strict passes and carriers; 'B': strict passes
SYNTH_EMPTY = SYNTH_EMPTY_MODE in ('1', 'B')                      # stage B's strict passes removed from the decisive stage
SYNTH_EMPTY_CAR = SYNTH_EMPTY_MODE == '1'                         # the carriers removed as well
SYNTH_R0_FAIL = os.environ.get('TST_SYNTH_R0_FAIL') == '1'
SYNTH_REPRO_FAIL = os.environ.get('TST_SYNTH_REPRO_FAIL') == '1'
SYNTH_JOB_FAIL = os.environ.get('TST_SYNTH_JOB_FAIL')
SYNTH_FP_ERROR = os.environ.get('TST_SYNTH_FP_ERROR') == '1'
SYNTH_A_ERROR = os.environ.get('TST_SYNTH_A_ERROR') == '1'
OUT = DRY_DIR if DRY else RESULTS
RUNTIME = dict(N.RUNTIME)
NPROC = 8
FOREIGN_ENV = ('TSN_', 'BAUL_', 'TSS_', 'BAU_E_')    # switches of the imported tests' own scripts: refused here

FROZEN_IMPORTED = dict(N.FROZEN_IMPORTED)            # bau_common, bau_run, baul_common, tss_common, dip_common, pt_engine
FROZEN_IMPORTED.update({
    'scripts/tsn_common.py': 'ad653c4c5f652cdcb7bd54227aeee1ea24634c6352d6d5a6a58d665c128c49de',
    'scripts/tsn_run.py': '5777977dfba8edc49ff5954ba5096ea5d130b08a52bf20bf2fbc291b8bb233fc',
})
FROZEN_RECORDED = dict(N.FROZEN_RECORDED)            # not imported; pinned to identify the frozen tests
FROZEN_RECORDED.update({
    'scripts/tsn_controls.py': 'c32c4ba9854dc2b4c11865819cbfc693d225bb9c88b68321332138250b9bdade',
})
TSN_RUN1 = 'results/tsn_run_run1.json'
TSN_CKPT1 = 'results/tsn_run_run1_checkpoint.jsonl'
TSN_CTRL1 = 'results/tsn_controls_run1.json'
TSN_DRY14 = 'studies/test_s_nu_2026-10-13/dry/tsn_run_run14.json'
TSN_DRY14_CKPT = 'notes/test_s_nu_2026-10-13/dry/tsn_run_run14_checkpoint.jsonl'
TSN_DRY14_SOURCE = 'a7e92ee1e49395eb717fe93c21eb6eb26f9aeeb30bd31ef7031ffbe7b52e3856'   # tsn_common.py with its
#   EXPECTED_SHA line reset to 'TO_BE_FROZEN' (Test S-nu freeze record): the writer of the synthetic dry run 14
RECORDS = {
    TSN_RUN1: 'e02faf09e677add8045eca8cd39393026e3bd5522f503c1ce522a0bffc10932d',       # the carriers (real)
    TSN_CKPT1: 'cc16fe687eb779ed653d991953359838c24f78b34a81325f1a484ee9404f54d9',      # R0 and the cell carriers
    TSN_CTRL1: 'fb519dd35287e6f621073acb3d8e4d303422bcc8d8ef4ad122b8793f62cb1648',      # Test S-nu's controls (C0)
    N.TSS_RUN1: N.RECORDS[N.TSS_RUN1],                                                 # P_U card (Test S run 1)
    N.TSS_CTRL1: N.RECORDS[N.TSS_CTRL1],                                               # S1 (Test S controls run 1)
    'results/dip_run.json': N.RECORDS['results/dip_run.json'],                          # Test BAU's K0
    TSN_DRY14: 'aca1fd694db18242b867f5e1f8d5be8d4047cfbcdc05e413f7b05d54b6c6fbfa',      # synthetic carriers
    TSN_DRY14_CKPT: 'c0018934d4e33a1d7b541449efeb45065711ae1a3ebeea0f3a66014a01d936a6', # synthetic R0
}
PREFIXES = dict(N.PREFIXES)                          # Test BAU, Test BAU-L, Test S
PREFIXES['Test S-nu'] = (N.PROTOCOL, 'f62556eb38337cd220961196f4e5cb43f360b2a00202ada664928866a74666c1')

# ======================================================================================================================
# 1. the test's constants (protocol secs. 1-2; decisions in brackets)
# ======================================================================================================================
Z_FROZEN = 3.0                            # Test BAU's TAIL_Z (bau_common l.386)
Z_DECISIVE = 2.0                          # [D1] the decisive tail threshold (Test BAU-E's E1-2)
Z_B_RECORDED = (1.0,)                     # [D2] the recorded threshold of the re-search (Test BAU-E's E1-1)
Z_A = (3.0, 2.9, 3.0 / B.T_G_BAND, 2.0, 1.0)   # [D7] design A: the reproduction column and four variations
X_A2 = (0.5, 1.0 / 1.4, 1.4, 2.0)         # [D8] design A2: starting temperatures x/2 .. x2, the classification held
X_PRIMARY = (1.0 / 1.4, 1.0, 1.4)         # Test BAU-E's TEMPERATURE-ROBUST window
KS_B = (2, 3, 4, 5, 6, 7)                 # [D4] the grid points of the re-search (grid point 2 added: referee M2)
K_R0 = 3                                  # [D6] stage R0: the eight cone jobs of this grid point at z = 3
INTERIOR_DZ = 0.1                         # interior pass: producer z_start < z_tail - 0.1 (Test BAU-E sec. 1.1)
EDGE_DZ = 0.02                            # the edge count of a threshold: producer z_start in [z_tail - 0.02, z_tail]
REPRO_TOL = 1e-12                         # reproduction, R0 and the carriers' sigma: relative deviation allowed (0)
SYNTH_CARRIER_SIGMA = 0.0                 # synthetic runs: every L1-consistent strict entry of the synthetic record
CONTROL_NAMES = ('C0', 'T1', 'T2', 'T3', 'T4', 'T5', 'S2T')
HEAD_GOOD = ('OVERLAP', 'FULL')
HEAD_BAD = ('MARGINAL', 'FAIL', 'EMPTY')

IMPLEMENTATION_CHOICES = [
    'the Test BAU, Test BAU-L, Test S and Test S-nu scripts are imported unchanged; bau_common.TAIL_Z is set inside the '
    'worker process for the duration of one job or one evaluation (install_tail) around Test S-nu\'s own job and '
    'evaluation functions (tsn_common.tsn_job, tsn_common.tsn_fp_job), which install and restore Test S-nu\'s M_WR '
    'rebinding and Test BAU-L\'s overrides inside that; TAIL_Z is restored to its import-time object afterwards '
    '(restore_tail) and every job reports whether all three restorations hold',
    'design A evaluates each carrier\'s chart point (u, class, card, history) with the frozen exact evaluator '
    '(bau_common.exact_eval) at the W_R mass where Test S-nu counted it: a cell entry at its grid point with the typed '
    'grid inputs (tsn_common.grid_inputs), a fixed point at M* with the inputs derived there (tsn_common.derive_inputs); '
    'the z = 3 column must reproduce Test S-nu run 1\'s record exactly',
    'design A2 scales the starting temperatures of the history by x (H1: T_g band and T_c; H2: T_RH) through the inputs '
    'given to tsn_common.install_mwr, with TAIL_Z = 3/x so that the tail classification is held (Test BAU-E E2)',
    'the re-search is Test S-nu\'s grid stage (tsn_common.tasks_for: Test BAU-L\'s four cone cards, both histories, '
    'Test BAU-L\'s sizes and seeds, the cap f_max w_k) at grid points 2-7 with TAIL_Z = z; stage R0 runs grid point 3 at '
    'z = 3 first and alone and compares it with Test S-nu run 1\'s checkpoint',
    'the decisive stage uses tsn_run.decisive_stage unchanged; the fixed-point search is tsn_run.fixed_point_iteration '
    'with its worker function wrapped by install_tail (copied here; control T5 shows it equal to the frozen loop at '
    'z = 3); every converged strict fixed point is evaluated once more (tst_eval) for its dominant state',
    'a label that meets Test S\'s FULL condition is reported as OVERLAP with full_condition recorded (FULL is not tested '
    'here: the carriers are selected by sigma and grid points 0-1 are not re-searched; referee S2)',
    'a stage-A evaluation that fails at a tail-threshold column counts as a search error at that threshold; one that fails '
    'at a temperature column, or whose tail classification moved there, counts as not strict at that factor (referee S1, '
    'N5); the carriers\' sigma is recomputed after stage A and must equal the recorded one (referee N6)',
    'jobs run in one pool of worker processes, longest first within a stage; the kappa tables are built once',
]

_PIN_LOG = {}


# ======================================================================================================================
# 2. logging, hashing, guards, start-up, records
# ======================================================================================================================
say, hdr, abort = N.say, N.hdr, N.abort
sha256_file = N.sha256_file


def prefix_hash(path):
    """(sha256 of the raw bytes up to and including the marker, marker count); (None, n) unless exactly one marker."""
    p = pathlib.Path(path)
    if not p.exists():
        return None, 0
    data = p.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    return hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest(), n


def prefix_source():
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


def foreign_env():
    return sorted(k for k in os.environ if k.startswith(FOREIGN_ENV))


def guard_switches(script):
    fe = foreign_env()
    if fe:
        abort('switches of other tests are set in the environment (%s): refused (the imported scripts read them)' % fe,
              5)
    if SYNTH and not DRY:
        abort('TST_SYNTH=1 needs TST_DRY=1', 5)
    if script == 'run' and DRY and not SYNTH:
        abort('tst_run.py: TST_DRY=1 needs TST_SYNTH=1 (a dry run of the test must be synthetic)', 5)
    if script != 'run' and SYNTH:
        abort('TST_SYNTH=1 is used by tst_run.py only', 5)
    subs = (SYNTH_GRID, SYNTH_Z, SYNTH_EMPTY_MODE, SYNTH_R0_FAIL, SYNTH_REPRO_FAIL, SYNTH_JOB_FAIL, SYNTH_FP_ERROR,
            SYNTH_A_ERROR)
    if any(subs) and not (SYNTH and script == 'run'):
        abort('the TST_SYNTH_* switches need tst_run.py with TST_DRY=1 TST_SYNTH=1', 5)
    if SYNTH_EMPTY_MODE is not None and SYNTH_EMPTY_MODE not in ('1', 'B'):
        abort('TST_SYNTH_EMPTY must be 1 or B', 5)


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
    log_path = guard_out_path(OUT / ('tst_%s_run%d_output.txt' % (name, run)))
    if log_path.exists():
        print('ABORT: %s exists; failed runs are kept: rerun with a new --run N' % log_path, flush=True)
        sys.exit(3)
    fh = open(log_path, 'w', encoding='ascii', errors='replace', newline='\n', buffering=1)
    sys.stdout = N._Tee(sys.__stdout__, fh)
    sys.stderr = N._Tee(sys.__stderr__, fh)
    hdr('Test S-nu-T -- tst_%s.py -- run %d -- started %s -- %s' % (
        name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
        ('DRY RUN (TST_DRY=1%s)' % (', TST_SYNTH=1: SYNTHETIC TEXTURE AND PINS, NOT PHYSICS' if SYNTH else ''))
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
    rv = N.runtime_versions()
    say('runtime %s (expected %s) -> %s' % (rv['versions'], RUNTIME, 'MATCH' if rv['ok'] else 'MISMATCH'))
    say('IMPLEMENTATION CHOICES: ' + ' | '.join(IMPLEMENTATION_CHOICES))
    ctx = RunContext(name, run, log_path)
    ctx.record.update(frozen_prefix_sha256=h, prefix_source=src.name, marker_count=n, expected_sha=EXPECTED_SHA,
                      source_sha256=shas, runtime=rv)
    return ctx


def write_json(ctx, obj, name=None):
    rec = dict(ctx.record)
    rec.update(obj)
    rec['elapsed_s'] = ctx.elapsed()
    rec['written'] = time.strftime('%Y-%m-%d %H:%M:%S')
    rec['input_pins'] = pin_log()
    txt = json.dumps(N._jsonable(rec), indent=1)
    nm = ctx.name if name is None else name
    paths = [guard_out_path(OUT / ('tst_%s.json' % nm)), guard_out_path(OUT / ('tst_%s_run%d.json' % (nm, ctx.run)))]
    for p in paths:
        p.write_text(txt, encoding='ascii', errors='replace')
    say('JSON written: %s' % ', '.join(str(p) for p in paths))
    return paths


def require_controls(run):
    """tst_run.py aborts unless tst_controls.json of the same run, prefix and mode records every control passing."""
    p = OUT / 'tst_controls.json'
    if not p.exists():
        abort('%s not found: run tst_controls.py --run %d first' % (p, run))
    rec = json.loads(p.read_text(encoding='ascii'))
    ok = (rec.get('run') == run and rec.get('dry') is DRY and rec.get('all_pass') is True
          and all(rec.get('controls', {}).get(k, {}).get('pass') is True for k in CONTROL_NAMES))
    if not DRY:
        ok = ok and rec.get('frozen_prefix_sha256') == EXPECTED_SHA
    say('control gate (run %d): all_pass = %s ; %s' % (run, rec.get('all_pass'), 'ok' if ok else 'NOT SATISFIED'))
    if not ok:
        abort('a control failed or is missing, or another run, prefix or mode: Test S-nu-T: INCONCLUSIVE (controls) ; '
              'qualifier: %s ; no record is written (protocol rule 4)' % qualifier('INCONCLUSIVE'))
    return rec


def check_pins(log=say):
    """C0 (also re-run at the start of tst_run.py): imported and recorded scripts, read records, prefixes."""
    ok = True
    for group in (FROZEN_IMPORTED, FROZEN_RECORDED, RECORDS):
        for rel, sha in group.items():
            got, good = pin_file(rel, sha)
            ok &= good
            log('  pin %-62s %s' % (rel, 'MATCH' if good else 'MISMATCH (%s)' % got))
    for name, (path, sha) in PREFIXES.items():
        h, n = prefix_hash(path)
        good = (n == 1 and h == sha)
        ok &= good
        log('  prefix %-10s %s: markers %d, sha256 %s -> %s' % (name, pathlib.Path(path).name, n, h,
                                                                  'MATCH' if good else 'MISMATCH'))
    return bool(ok)


def load_json(rel):
    return json.loads((SR / rel).read_text(encoding='utf-8'))


def norm(v):
    """A JSON-comparable form written exactly as Test S-nu wrote its records (tsn_common._jsonable: mpmath numbers as
    floats, non-finite floats as strings, tuples as lists)."""
    return json.loads(json.dumps(N._jsonable(v)))


# ======================================================================================================================
# 3. the tail rebinding (protocol sec. 1.3) and the scaled histories of design A2
# ======================================================================================================================
ORIG_TAIL_Z = B.TAIL_Z                    # the import-time object of this process (Test BAU's frozen 3.0)


def install_tail(z):
    """Set Test BAU's tail threshold to z (inside a worker, for one job or one evaluation)."""
    B.TAIL_Z = float(z)


def restore_tail():
    B.TAIL_Z = ORIG_TAIL_Z


def is_restored_tail():
    return bool(B.TAIL_Z is ORIG_TAIL_Z and ORIG_TAIL_Z == Z_FROZEN)


def scaled_inputs(g, x):
    """Design A2 (Test BAU-E E2 at the W_R mass of the inputs g): the starting temperatures of both histories times x
    (H1: the T_g band and T_c = x T_g; H2: T_RH -> x T_RH); everything else unchanged.  x = 1 returns g itself."""
    if x == 1.0:
        return g
    g2 = dict(g)
    g2['H1_T_starts'] = tuple(x * t for t in g['H1_T_starts'])
    g2['T_G'] = x * g['T_G']
    g2['T_RH'] = x * g['T_RH']
    g2['x_temp'] = x
    return g2


def tail_set(M, T_c, M_WR, z):
    """Test BAU's tail set {i : M_i/T_c > z or M_i > M_WR/3} (bau_common l.1623 with TAIL_M = M_WR/3)."""
    return sorted(i for i in range(3) if M[i] / T_c > z or M[i] > M_WR / 3.0)


# The static audit (control T2): every line of the pinned files that mentions TAIL_Z, and every by-value import of a
# name of the imported test modules (a 'from <module> import' would bind a value at import that no rebinding reaches).
AUDIT_FILES = ('bau_common.py', 'bau_run.py', 'baul_common.py', 'tss_common.py', 'tsn_common.py', 'tsn_run.py',
               'dip_common.py', 'pt_engine.py')
AUDIT_TAIL_EXPECTED = {'bau_common.py': [386, 1564, 1623], 'bau_run.py': [], 'baul_common.py': [], 'tss_common.py': [],
                       'tsn_common.py': [], 'tsn_run.py': [], 'dip_common.py': [], 'pt_engine.py': []}
AUDIT_FROM_EXPECTED = {'bau_common.py': [], 'bau_run.py': [13], 'baul_common.py': [], 'tss_common.py': [],
                       'tsn_common.py': [], 'tsn_run.py': [], 'dip_common.py': [], 'pt_engine.py': []}
AUDIT_FROM_RE = r'^\s*from\s+(bau_common|bau_run|baul_common|tss_common|tsn_common|tsn_run)\s+import'


def static_audit_tail():
    """Control T2 (a)-(b): the TAIL_Z lines and the by-value imports of the pinned files equal the lists above."""
    import re
    out, ok = {}, True
    for fn in AUDIT_FILES:
        lines = (SR / 'scripts' / fn).read_text(encoding='utf-8').split('\n')
        hits = [i + 1 for i, ln in enumerate(lines) if re.search(r'\bTAIL_Z\b', ln)]
        good = hits == AUDIT_TAIL_EXPECTED[fn]
        ok &= good
        out['%s TAIL_Z' % fn] = dict(lines=hits, ok=good)
        hits2 = [i + 1 for i, ln in enumerate(lines) if re.search(AUDIT_FROM_RE, ln)]
        good2 = hits2 == AUDIT_FROM_EXPECTED[fn]
        ok &= good2
        out['%s from-import' % fn] = dict(lines=hits2, ok=good2)
    return ok, out


# ======================================================================================================================
# 4. worker functions: one cone job, one exact evaluation, one fixed-point evaluation (all with the tail installed)
# ======================================================================================================================
def tst_job(task):
    """One cone-card job of Test S-nu's grid stage (tsn_common.tsn_job: the M_WR rebinding around Test BAU-L's job
    runner) with Test BAU's tail threshold set to z for its duration.  task = (jid, k, g, ltask, z, force_fail)."""
    jid, k, g, ltask, z, force_fail = task
    t0 = time.time()
    seen = None
    try:
        install_tail(z)
        seen = B.TAIL_Z
        if force_fail:
            raise RuntimeError('forced job failure (TST_SYNTH_JOB_FAIL=%s, development only)' % jid)
        _, _, res, summary, extra, lines, _, restored = N.tsn_job((jid, k, g, ltask))
    except Exception:
        res, summary, extra = None, None, None
        lines = ['JOB FAILED (tst wrapper): ' + ' | '.join(traceback.format_exc().strip().splitlines())]
        restored = dict(mwr=N.is_restored_mwr(), baul=bool(L.is_restored()))
    finally:
        restore_tail()
    restored = dict(restored, tail=is_restored_tail())
    if extra is not None:
        extra['state_tail'] = dict(TAIL_Z=seen, z=z)
        extra['restored'] = restored
    return jid, k, res, summary, extra, lines, time.time() - t0, restored, z


EVAL_NUM = ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_core_seq_lo', 'R_core_seq_hi', 'R_c',
            'R_c_ph', 'Delta', 'avt', 'ml', 'Sigma', 'mbb', 'thvt', 'window', 'DL2_max', 'f_top', 'dominant_M_over_w',
            'dominant_K')
EVAL_VEC = ('M', 'u', 'c_k')
EVAL_EXACT = ('cls', 'sgn', 'accepted', 'exists', 'hierarchical', 'hierarchical_alt', 'DL2', 'n_configs', 'dominant',
              'staged', 'tail', 'relevant', 'bits')


def tst_eval(task):
    """One exact evaluation (Test BAU's mpmath evaluator, full bracket) of a chart point, with the tail threshold z and the
    starting temperatures scaled by x.  task: dict(eid, inputs=('grid', k) | ('derive', M), card, chart, sgn, hist, u,
    cls, synth, z, x, full, force_error (TST_SYNTH_A_ERROR only)).  The inputs at the W_R mass are Test S-nu's typed
    grid inputs or DIP's running at M."""
    eid = task['eid']
    t0 = time.time()
    out = dict(ok=False)
    try:
        if task.get('force_error'):
            raise RuntimeError('forced stage-A evaluation error (TST_SYNTH_A_ERROR=1, development only)')
        kind, val = task['inputs']
        g0 = N.grid_inputs(int(val)) if kind == 'grid' else N.derive_inputs(float(val))[0]
        g = scaled_inputs(g0, float(task['x']))
        kw = N.synth_kw_at(g0) if task['synth'] else {}
        install_tail(task['z'])
        N.install_mwr(g)
        L.install(task['chart'], 'f1', g['cap'])
        try:
            hist = task['hist']
            seen = dict(TAIL_Z=B.TAIL_Z, T_c=B.HISTORIES[hist]['T_c'], T_starts=list(B.HISTORIES[hist]['T_starts']),
                        M_WR=B.M_WR, TAIL_M=B.TAIL_M, cap=B.IN['cap'])
            card = B.Card('T0-P(real)', 'R', history=hist, **kw)
            card.classes = [c for c in card.classes if c[1] == int(task['sgn'])]
            cls = [c for c in card.classes if c[0] == int(task['cls'])][0]
            e = B.exact_eval(card, task['u'], cls)
            p, gg = (L._ORIG['passes'](e) if e.get('accepted') else (False, False))
            d = L.doublet_of(e['avt'])
            e['doublet'] = d
            Ml = [float(x) for x in e['M']] if e.get('M') is not None else None
            dom = e.get('dominant')
            T_c0 = g0['T_G'] if hist == 'H1' else g0['T_RH']
            out = dict(ok=True, exists=bool(e.get('exists')), accepted=bool(e.get('accepted')), M=Ml,
                       M_sorted=(sorted(abs(x) for x in Ml) if Ml else None),
                       R_lo=e.get('R_lo'), R_hi=e.get('R_hi'), R_core_lo=e.get('R_core_lo'), R_core_hi=e.get('R_core_hi'),
                       R_seq_lo=e.get('R_seq_lo'), R_c=e.get('R_c'), Delta=e.get('Delta'), avt=e.get('avt'),
                       hierarchical=e.get('hierarchical'), DL2=e.get('DL2'), DL2_max=e.get('DL2_max'),
                       passes=bool(p), strict=bool(p and gg), dominant=dom, tail=e.get('tail'), staged=e.get('staged'),
                       relevant=e.get('relevant'), y_t_PS=d['y_t_PS'], sin2=d['sin2'], inside_L=d['inside_L'],
                       z_dom=(float(e['M'][dom]) / T_c0 if (dom is not None and Ml) else None),
                       z_all=([float(m) / T_c0 for m in Ml] if Ml else None), seen=seen, z=float(task['z']),
                       x=float(task['x']), inputs={kk: g[kk] for kk in ('M', 'w', 'cap', 'T_G', 'T_RH', 'm_t', 'eta')})
            if task.get('full'):
                out['exact'] = norm(e)
        finally:
            L.restore()
    except Exception:
        out = dict(ok=False, error=' | '.join(traceback.format_exc().strip().splitlines()[-3:]))
    finally:
        N.restore_mwr()
        restore_tail()
    out['restored'] = bool(N.is_restored_mwr() and L.is_restored() and is_restored_tail())
    return eid, out, time.time() - t0


def tst_fp_job(task):
    """Test S-nu's fixed-point evaluation (tsn_common.tsn_fp_job, frozen) with the tail threshold z installed.
    task = (fid, M, card, chart, sgn, history, u, cls, synth, z, force_error)."""
    fid, M, card_name, chart, sgn, hist, u, cls_id, synth, z, force_error = task
    t0 = time.time()
    seen = None
    try:
        install_tail(z)
        seen = B.TAIL_Z
        if force_error and fid == 0:
            out = dict(ok=False, error='forced search error (TST_SYNTH_FP_ERROR=1, development only)')
            out['restored'] = bool(N.is_restored_mwr() and L.is_restored())
        else:
            _, out, _ = N.tsn_fp_job((fid, M, card_name, chart, sgn, hist, u, cls_id, synth))
    finally:
        restore_tail()
    out['z_tail'] = seen
    out['restored'] = bool(out.get('restored')) and is_restored_tail()
    return fid, out, time.time() - t0


# ======================================================================================================================
# 5. the carriers (design A) and their reproduction
# ======================================================================================================================
def _provenance_ok(d, synth):
    src = d.get('source_sha256', {})
    if synth:
        return (d.get('dry') is True and d.get('synthetic') is True and src.get('tsn_common.py') == TSN_DRY14_SOURCE
                and src.get('tsn_run.py') == FROZEN_IMPORTED['scripts/tsn_run.py'])
    return (d.get('dry') is False and d.get('synthetic') is False and d.get('run') == 1
            and d.get('frozen_prefix_sha256') == PREFIXES['Test S-nu'][1]
            and src.get('tsn_common.py') == FROZEN_IMPORTED['scripts/tsn_common.py']
            and src.get('tsn_run.py') == FROZEN_IMPORTED['scripts/tsn_run.py'])


def load_carriers(synth, perturb=False):
    """The carriers: Test S-nu run 1's cell-consistent entries and converged strict fixed points with sigma >= sigma_hi
    (17 + 25), or, in synthetic runs, every L1-consistent strict entry of Test S-nu's synthetic dry run 14.  Each carrier
    carries its chart point (card, history, class, u, sign), the W_R mass of its leptogenesis (M_k or M*), its recorded
    sigma and the recorded values its re-evaluation at z = 3 must reproduce.  Returns (carriers, info)."""
    rel = TSN_DRY14 if synth else TSN_RUN1
    sha, ok = pin_file(rel, RECORDS[rel])
    if not ok:
        raise RuntimeError('carrier record %s: sha256 %s differs from its pin' % (rel, sha))
    d = load_json(rel)
    if not _provenance_ok(d, synth):
        raise RuntimeError('carrier record %s: provenance fields differ from the expected writer' % rel)
    thr = SYNTH_CARRIER_SIGMA if synth else T.SIGMA_HI
    pk = d['decisive']['decisive']['per_k']
    out, by_spec = [], {}
    for ks in sorted(pk, key=int):
        for e in pk[ks]['entries']:
            by_spec[(int(ks), T.spec_key(e['M']))] = e
    for ks in sorted(pk, key=int):
        for e in pk[ks]['entries']:
            if e['link']['consistent'] and 'row' in e and e['row']['sigma'] >= thr:
                k = int(ks)
                out.append(dict(kind='cell', k=k, M_eval=float(N.GRID_M[k]), inputs=('grid', k), card=e['card'],
                                chart=N.CHART_OF[e['card']], sgn=int(e['sgn']), hist=e['history'],
                                u=[float(x) for x in e['u']], cls=int(e['cls']), parities=list(e['parities']),
                                sources=list(e['sources']), sigma=float(e['row']['sigma']), flag=e['row']['flag'],
                                M=[float(x) for x in e['M']], z_rec=e.get('z_dom'),
                                expected=dict(M_sorted=[float(x) for x in e['M']], R_lo=e['R_lo'],
                                              R_core_lo=e['R_core_lo'], Delta=e['Delta'], y_t_PS=e['y_t_PS'],
                                              sin2=e['sin2'], avt=e['avt'], strict=True, accepted=True, exists=True)))
    for r in d['fixed_point']['decisive']['rows']:
        if r.get('status') == 'converged' and r.get('strict_star') and r['sigma_star'] >= thr:
            e = by_spec[(int(r['k']), T.spec_key(r['M']))]
            fin = r['steps'][-1]
            if fin.get('M') != r['M_star']:
                raise RuntimeError('fixed-point record: the last step is not the converged evaluation')
            out.append(dict(kind='fp', k=int(r['k']), M_eval=float(r['M_star']), inputs=('derive', float(r['M_star'])),
                            card=e['card'], chart=N.CHART_OF[e['card']], sgn=int(e['sgn']), hist=e['history'],
                            u=[float(x) for x in e['u']], cls=int(e['cls']), parities=list(r['parities']),
                            sources=list(r['sources']), sigma=float(r['sigma_star']), flag=r['flag_star'],
                            M=[float(x) for x in r['M_p']], z_rec=None,
                            expected=dict(M_sorted=[float(x) for x in fin['M_p']], R_lo=fin['R_lo'],
                                          R_core_lo=fin['R_core_lo'], Delta=fin['Delta'], y_t_PS=fin['y_t_PS'],
                                          strict=bool(fin['strict']), accepted=bool(fin['accepted']),
                                          exists=bool(fin['exists']))))
    for i, c in enumerate(out):
        c['i'] = i
        c['key'] = N.chart_key(dict(card=c['card'], history=c['hist'], cls=c['cls'], u=c['u']))
    if perturb and out:                       # development only: the reproduction-failure branch
        out[0]['expected']['M_sorted'] = [x * (1 + 1e-9) for x in out[0]['expected']['M_sorted']]
    info = dict(path=rel, sha256=sha, threshold=thr, n=len(out), n_cell=sum(1 for c in out if c['kind'] == 'cell'),
                n_fp=sum(1 for c in out if c['kind'] == 'fp'), n_chart_points=len({c['key'] for c in out}))
    return out, info


def checkpoint_jobs(synth, ks):
    """The recorded jobs of Test S-nu's checkpoint (run 1, or synthetic dry run 14) at the grid points ks, histories H1
    and H2 (the variant H2-FIXED excluded): {(k, 'card|history'): job line}."""
    rel = TSN_DRY14_CKPT if synth else TSN_CKPT1
    sha, ok = pin_file(rel, RECORDS[rel])
    if not ok:
        raise RuntimeError('checkpoint %s: sha256 %s differs from its pin' % (rel, sha))
    jobs = {}
    with open(SR / rel, encoding='utf-8') as fh:
        for ln in fh:
            d = json.loads(ln)
            if d['k'] in ks and d['history'] in N.HISTS:
                if d.get('failed'):
                    raise RuntimeError('checkpoint %s: job %s failed in the record' % (rel, d['jid']))
                jobs[(d['k'], '%s|%s' % (d['card'], d['history']))] = d
    return jobs, dict(path=rel, sha256=sha)


def attach_checkpoint_points(carriers, synth):
    """Each cell carrier gets the full recorded exact point of its grid job (matched by class and u)."""
    ks = sorted({c['k'] for c in carriers if c['kind'] == 'cell'})
    jobs, info = checkpoint_jobs(synth, ks)
    n = 0
    for c in carriers:
        if c['kind'] != 'cell':
            continue
        job = jobs.get((c['k'], '%s|%s' % (c['card'], c['hist'])))
        hits = [e for e in (job['res']['exact'] if job else []) if int(e['cls']) == c['cls']
                and [float(x) for x in e['u']] == c['u']]
        if len(hits) != 1:
            raise RuntimeError('cell carrier %d: %d matching exact points in the checkpoint' % (c['i'], len(hits)))
        c['expected_exact'] = hits[0]
        n += 1
    return dict(info, n_matched=n)


def compare_fields(a, b, num=(), vec=(), exact=(), tol=REPRO_TOL):
    """Relative deviations of recomputed values a (normalised) against recorded values b; (max deviation, mismatches)."""
    dev, bad = 0.0, []
    for f in num:
        x, y = a.get(f), b.get(f)
        if (x is None) != (y is None):
            bad.append('%s None in one record only' % f)
            continue
        if x is None:
            continue
        dd = N._dev(x, y)
        dev = max(dev, dd)
        if dd > tol:
            bad.append('%s deviates (%.3e)' % (f, dd))
    for f in vec:
        x, y = a.get(f), b.get(f)
        if (x is None) != (y is None) or (x is not None and len(x) != len(y)):
            bad.append('%s differs in shape' % f)
            continue
        if x is None:
            continue
        for p, q in zip(x, y):
            dd = N._dev(p, q)
            dev = max(dev, dd)
            if dd > tol:
                bad.append('%s deviates (%.3e)' % (f, dd))
                break
    for f in exact:
        if a.get(f) != b.get(f):
            bad.append('%s differs' % f)
    return dev, bad


def repro_check(carrier, out):
    """The reproduction of one carrier at z = 3 (and x = 1): (ok, max deviation, mismatches).  A cell carrier is compared
    with its recorded entry and with the full exact point of the checkpoint; a fixed point with the converged step."""
    if not out.get('ok'):
        return False, math.inf, ['evaluation failed: %s' % out.get('error')]
    a = norm(out)
    dev, bad = compare_fields(a, carrier['expected'], num=('R_lo', 'R_core_lo', 'Delta', 'y_t_PS'),
                              vec=('M_sorted',), exact=('strict', 'accepted', 'exists'))
    if carrier['kind'] == 'cell':
        d2, b2 = compare_fields(a, carrier['expected'], num=('sin2', 'avt'))
        dev, bad = max(dev, d2), bad + b2
        if 'exact' not in out:
            bad.append('no full exact point returned')
        else:
            ref = carrier['expected_exact']
            d3, b3 = compare_fields(out['exact'], ref, num=EVAL_NUM, vec=EVAL_VEC, exact=EVAL_EXACT)
            d4, b4 = compare_fields(out['exact']['doublet'], ref['doublet'], num=N.R0_DOUBLET)
            dev, bad = max(dev, d3, d4), bad + b3 + ['doublet ' + x for x in b4]
    return (not bad), dev, bad


def eval_task(c, z, x, synth, full=False, force_error=False, eid=None):
    """The design-A evaluation task of carrier c at tail threshold z and temperature factor x."""
    return dict(eid=eid if eid is not None else (c['i'], z, x), inputs=c['inputs'], card=c['card'], chart=c['chart'],
                sgn=c['sgn'], hist=c['hist'], u=c['u'], cls=c['cls'], synth=bool(synth), z=float(z), x=float(x),
                full=bool(full), force_error=bool(force_error))


def design_a_tasks(carriers, synth, force_dec_error=False):
    """Design A: every carrier at each tail threshold of Z_A (x = 1; z = 3 is the reproduction column, full record) and at
    each temperature factor of X_A2 with TAIL_Z = 3/x (the classification held).  force_dec_error (synthetic runs only,
    TST_SYNTH_A_ERROR): every evaluation of the decisive threshold's column raises."""
    tasks = []
    for c in carriers:
        for z in Z_A:
            tasks.append(eval_task(c, z, 1.0, synth, full=(z == Z_FROZEN), eid=(c['i'], 'z', z),
                                   force_error=bool(force_dec_error and z == Z_DECISIVE)))
        for x in X_A2:
            tasks.append(eval_task(c, Z_FROZEN / x, x, synth, eid=(c['i'], 'x', x)))
    return tasks


def summarise_design_a(carriers, ares):
    """Design A's tables: the reproduction (z = 3), per tail threshold the carriers that stay strict and the deduction
    check (a carrier whose tail set is unchanged must give the z = 3 numbers exactly), per temperature factor the
    strict carriers and whether the classification held; the evaluation errors per column (referee S1: at a threshold
    column an error is a search error of that threshold; at a temperature column the carrier counts as not strict); the
    TEMPERATURE label (Test BAU-E's rule; per history primary, referee N5)."""
    rep = dict(repro=dict(ok=True, max_dev=0.0, bad=[]), z={}, x={}, errors=[])
    for c in carriers:
        r3 = ares.get((c['i'], 'z', Z_FROZEN))
        good, dev, bad = repro_check(c, r3 or dict(ok=False, error='missing'))
        rep['repro']['max_dev'] = max(rep['repro']['max_dev'], dev)
        if not good:
            rep['repro']['ok'] = False
            rep['repro']['bad'].append(dict(i=c['i'], kind=c['kind'], k=c['k'], why=bad[:6]))
    for z in Z_A:
        rows, n_unch, n_ded_bad, n_err = [], 0, 0, 0
        for c in carriers:
            r = ares.get((c['i'], 'z', z)) or dict(ok=False, error='missing')
            r3 = ares.get((c['i'], 'z', Z_FROZEN)) or dict(ok=False)
            if not r.get('ok'):
                n_err += 1
                rep['errors'].append(dict(i=c['i'], col='z %.6g' % z, error=r.get('error')))
                continue
            unchanged = bool(r3.get('ok') and r.get('tail') == r3.get('tail'))
            if unchanged:
                n_unch += 1
                same = all(norm(r.get(f)) == norm(r3.get(f)) for f in ('M', 'R_lo', 'R_hi', 'R_core_lo',
                                                                              'R_core_hi', 'strict', 'DL2'))
                n_ded_bad += int(not same)
            rows.append(dict(i=c['i'], kind=c['kind'], k=c['k'], M_eval=c['M_eval'], hist=c['hist'], card=c['card'],
                             sigma=c['sigma'], parities=c['parities'], strict=bool(r.get('strict')),
                             R_lo=r.get('R_lo'), R_core_lo=r.get('R_core_lo'), tail=r.get('tail'),
                             z_dom=r.get('z_dom'), unchanged=unchanged))
        st = [x for x in rows if x['strict']]
        rep['z']['%.6g' % z] = dict(z=z, n=len(rows), n_strict=len(st), n_unchanged=n_unch, deduction_bad=n_ded_bad,
                                    n_errors=n_err, sigma_max_strict=max((x['sigma'] for x in st), default=None),
                                    n_strict_ge_hi=sum(1 for x in st if x['sigma'] >= T.SIGMA_HI), rows=rows)
    for x in X_A2:
        rows, n_moved, n_err = [], 0, 0
        for c in carriers:
            r = ares.get((c['i'], 'x', x)) or dict(ok=False, error='missing')
            r3 = ares.get((c['i'], 'z', Z_FROZEN)) or dict(ok=False)
            if not r.get('ok'):
                n_err += 1
                rep['errors'].append(dict(i=c['i'], col='x %.6g' % x, error=r.get('error')))
                continue
            held = bool(r3.get('ok') and r.get('tail') == r3.get('tail'))
            n_moved += int(not held)
            rows.append(dict(i=c['i'], kind=c['kind'], k=c['k'], sigma=c['sigma'], strict_raw=bool(r.get('strict')),
                             strict=bool(r.get('strict') and held), R_lo=r.get('R_lo'), DL2=r.get('DL2'),
                             DL2_max=r.get('DL2_max'), held=held))
        rep['x']['%.6g' % x] = dict(x=x, n=len(rows), n_strict=sum(1 for q in rows if q['strict']),
                                    classification_moved=n_moved, n_errors=n_err, rows=rows)
    rep['n_errors_z'] = {k_: v['n_errors'] for k_, v in rep['z'].items()}
    rep['n_errors_x'] = sum(v['n_errors'] for v in rep['x'].values())
    rep['n_moved_x'] = sum(v['classification_moved'] for v in rep['x'].values())
    rep['temperature'] = temperature_label(carriers, ares)
    return rep


def strict_at(ares, i, col, val):
    r = ares.get((i, col, val))
    return bool(r and r.get('ok') and r.get('strict'))


def strict_held(ares, i, x):
    """A2: strict at temperature factor x (x = 1: the z = 3 column) with the tail classification held; an evaluation that
    failed, or whose classification moved, counts as not strict (referee N5)."""
    r3 = ares.get((i, 'z', Z_FROZEN))
    if x == 1.0:
        return strict_at(ares, i, 'z', Z_FROZEN)
    r = ares.get((i, 'x', x))
    return bool(r and r.get('ok') and r.get('strict') and r3 and r3.get('ok') and r.get('tail') == r3.get('tail'))


def temperature_label(carriers, ares):
    """Test BAU-E's E2 rule on the carriers with sigma >= sigma_hi (all carriers in a real run), per history (the primary
    labels, as Test BAU-E states them): TEMPERATURE-ROBUST iff some carrier of the history is a strict pass, with its
    classification held, at every factor in {1/1.4, 1, 1.4}; 'NO CARRIER' for a history without carriers; counts at
    those three factors and at all five.  'overall' = some carrier in either history (referee N5)."""
    def lab(cs):
        n3 = sum(1 for c in cs if all(strict_held(ares, c['i'], x) for x in X_PRIMARY))
        n5 = sum(1 for c in cs if all(strict_held(ares, c['i'], x) for x in (X_A2[0], X_A2[1], 1.0, X_A2[2], X_A2[3])))
        name = ('TEMPERATURE-ROBUST' if n3 else 'TEMPERATURE-FRAGILE') if cs else 'NO CARRIER'
        return dict(label=name, n=len(cs), n_primary=n3, n_all=n5)
    hi = [c for c in carriers if c['sigma'] >= T.SIGMA_HI]
    out = lab(hi)
    out['by_history'] = {h: lab([c for c in hi if c['hist'] == h]) for h in N.HISTS}
    return out


def check_carrier_sigma(carriers, pins, chain, corner):
    """Referee N6: every carrier's sigma, recomputed with Test S-nu's sigma_row at its recorded spectrum and W_R mass, equals
    the recorded sigma (1e-12 relative) and flag.  Returns (ok, max deviation, mismatches, rows by carrier index)."""
    dev, bad, rows = 0.0, [], {}
    for c in carriers:
        row = N.sigma_row(c['M'], c['M_eval'], chain, corner, pins)
        d = N._dev(row['sigma'], c['sigma'])
        dev = max(dev, d)
        if d > REPRO_TOL or row['flag'] != c['flag']:
            bad.append(dict(i=c['i'], kind=c['kind'], k=c['k'], sigma=row['sigma'], recorded=c['sigma'],
                            flag=row['flag'], recorded_flag=c['flag']))
        rows[c['i']] = row
    return (not bad), dev, bad, rows


def carrier_rows_at(carriers, ares, z, pins, chain, corner):
    """The carriers that stay strict at tail threshold z, as sigma rows at the W_R mass of their leptogenesis (their
    spectrum and W_R mass do not depend on the tail rule), with the link-cap row of their W_R mass (the FULL
    condition: (0, 0, sqrt(K Q) M_k) for a cell entry, (0, 0, sqrt(K) M*) for a fixed point)."""
    rows, caps, rows_par, caps_par = [], [], {'P': [], 'PZ': []}, {'P': [], 'PZ': []}
    for c in carriers:
        if not strict_at(ares, c['i'], 'z', z):
            continue
        row = N.sigma_row(c['M'], c['M_eval'], chain, corner, pins)
        if c['kind'] == 'cell':
            cap = N.linkcap_row(c['k'], chain, corner, pins)
        else:
            cap = N.sigma_row([0.0, 0.0, math.sqrt(pins['K']) * c['M_eval']], c['M_eval'], chain, corner, pins)
        rows.append(row)
        caps.append(cap)
        for p in c['parities']:
            rows_par[p].append(row)
            caps_par[p].append(cap)
    return rows, caps, rows_par, caps_par


# ======================================================================================================================
# 6. stage R0 (protocol sec. 2.1): grid point 3 at z = 3 against Test S-nu's checkpoint
# ======================================================================================================================
def r0_reference(synth, k=K_R0):
    """The R0 reference: the eight cone jobs of grid point k in Test S-nu run 1's checkpoint (synthetic runs: its
    synthetic dry run 14), in tsn_common.r0_compare's format."""
    jobs, info = checkpoint_jobs(synth, (k,))
    ref = dict(jobs={key: dict(exact=v['res']['exact'], stats=v['res']['stats'], summary=v['summary'])
                     for (kk, key), v in jobs.items()})
    info['n_jobs'] = len(ref['jobs'])
    return ref, info


# ======================================================================================================================
# 7. the decisive stage (protocol secs. 2.3-3)
# ======================================================================================================================
def fixed_point_iteration(pool, dec, pins, chains, synth, s1_pass, z, force_error=False):
    """tsn_run.fixed_point_iteration (Test S-nu sec. 2.6; frozen) with every evaluation under the tail threshold z
    (tst_fp_job wraps the frozen tsn_common.tsn_fp_job): the same start rule, steps, statuses, tolerance, range and
    iteration count; the same rows, labels, flags, unresolved passes and errors.  Added: the raw fixed-point rows and
    link-cap rows (for the union with the carriers) and, for every converged strict fixed point, one more evaluation at
    M* (tst_eval) that records its dominant state and must agree with the converged step."""
    chain, corner = chains['primary']
    E = N.cell_edges()
    cands, seen, n_same, n_unsearched = [], {}, 0, 0
    for k in sorted(dec['per_k']):
        for e in dec['per_k'][k]['entries']:
            start, alt, kind = N.fp_start(e['link']['m_L1'], N.GRID_M[e['k']], top=E[0])
            if start is None:
                n_unsearched += 1
                continue
            key = N.chart_key(e)
            if key in seen:
                seen[key]['also_at'].append(e['k'])
                n_same += 1
                continue
            e2 = dict(e, also_at=[], fp_start=dict(start=start, alt=alt, kind=kind))
            seen[key] = e2
            cands.append(e2)
    n_all = len(cands)
    if synth:
        cands = cands[:N.FP_SYNTH_MAX]
    states = {i: N.fp_new_state(e['fp_start']['start'], N.GRID_M[e['k']], e['link']['r'], alt=e['fp_start']['alt'],
                                kind=e['fp_start']['kind']) for i, e in enumerate(cands)}
    restored = True
    for rnd in range(N.FP_ITERS):
        act = [i for i, s in states.items() if s['status'] == 'active']
        if not act:
            break
        t0 = time.time()
        tasks = [N.fp_task(i, states[i]['M'], cands[i], synth) + (float(z), bool(force_error)) for i in act]
        for fid, r, secs in pool.imap_unordered(tst_fp_job, tasks):
            restored &= bool(r.get('restored')) and r.get('z_tail') == float(z)
            N.fp_update(states[fid], r, pins['K'])
        say('  fixed-point round %d (z_tail %g): %d evaluated (%.0f s) ; status %s' % (
            rnd + 1, z, len(act), time.time() - t0,
            {s: sum(1 for x in states.values() if x['status'] == s) for s in sorted({x['status'] for x in states.values()})}))
    rows, out, caps_fp = [], [], []
    rows_par = {p: [] for p in ('P', 'PZ')}
    caps_par = {p: [] for p in ('P', 'PZ')}
    for i, e in enumerate(cands):
        st = states[i]
        rec = dict(k=e['k'], also_at=e['also_at'], sources=e['sources'], parities=e['parities'], M=e['M'],
                   m_L1=e['link']['m_L1'], cell=e['link']['cell'], consistent=e['link']['consistent'],
                   sigma_grid=(e['row']['sigma'] if 'row' in e else None), status=st['status'], steps=st['steps'],
                   start=e['fp_start'], exit=st.get('exit'), M_next=st.get('M_next'),
                   M_line=(math.exp(st['x_line']) if st.get('x_line') is not None and st['x_line'] < 700 else None),
                   card=e['card'], history=e['history'], cls=e['cls'], u=e['u'], sgn=e['sgn'])
        if st['status'] == 'converged':
            fin = st['final']
            row = N.sigma_row(fin['M_p'], st['M_star'], chain, corner, pins)
            rec.update(M_star=st['M_star'], strict_star=fin['strict'], M_p=fin['M_p'], sigma_star=row['sigma'],
                       flag_star=row['flag'], r_star=fin['r'])
            if fin['strict']:
                cap = N.sigma_row([0.0, 0.0, math.sqrt(pins['K']) * st['M_star']], st['M_star'], chain, corner, pins)
                rec['linkcap_sigma_star'] = cap['sigma']
                rows.append(row)
                caps_fp.append(cap)
                for p in e['parities']:
                    rows_par[p].append(row)
                    caps_par[p].append(cap)
        out.append(rec)
        say('  fixed point of k%d %s (%s) m_L1 %.4e (start %s %.4e): %s after %d evaluation(s)%s' % (
            e['k'], ','.join(e['sources']), '/'.join(e['parities']), e['link']['m_L1'], e['fp_start']['kind'],
            e['fp_start']['start'], st['status'], st['it'],
            (' at M* %.4e GeV: strict %s, M (%.3e, %.3e, %.3e), sigma(M*) %.4g [%s]'
             % (rec['M_star'], rec['strict_star'], rec['M_p'][0], rec['M_p'][1], rec['M_p'][2], rec['sigma_star'],
                rec['flag_star'])) if st['status'] == 'converged' else
            (' at the %s (next M %.3e GeV, line root %s GeV)' % (rec['exit'], rec['M_next'], N.fmt(rec['M_line'], '%.3e'))
             if st['status'] == 'left the range' else
             (' (%s)' % st['steps'][-1].get('error')) if st['status'] == 'error' else '')))
    # the dominant state of every converged strict fixed point (one more evaluation at M*, the same tail threshold)
    det_tasks = []
    for j, rec in enumerate(out):
        if rec['status'] == 'converged' and rec['strict_star']:
            det_tasks.append(dict(eid=j, inputs=('derive', rec['M_star']), card=rec['card'],
                                  chart=N.CHART_OF[rec['card']], sgn=rec['sgn'], hist=rec['history'], u=rec['u'],
                                  cls=rec['cls'], synth=bool(synth), z=float(z), x=1.0, full=False, force_error=False))
    n_detail_bad = 0
    for j, r, secs in pool.imap_unordered(tst_eval, det_tasks):
        rec = out[j]
        restored &= bool(r.get('restored'))
        agree = bool(r.get('ok') and r.get('M_sorted') == sorted(abs(float(x)) for x in rec['M_p'])
                     and r.get('strict') == rec['strict_star'] and norm(r.get('R_lo')) == norm(rec['steps'][-1].get('R_lo')))
        n_detail_bad += int(not agree)
        rec.update(dominant_star=r.get('dominant'), z_dom_star=r.get('z_dom'), tail_star=r.get('tail'),
                   detail_agrees=agree)

    def with_fp(rows_by_k, caps_by_k, fp_rows, fp_caps):
        rb, cb = dict(rows_by_k), dict(caps_by_k)
        rb['fixed points'] = fp_rows
        if fp_caps:
            cb['fixed points'] = min(fp_caps, key=lambda c: c['sigma'])
        return rb, cb

    lab = N.label_over(*with_fp({}, {}, rows, caps_fp), s1_pass=s1_pass)
    lab_union = N.label_over(*with_fp(dec['rows_c'], dec['caps_c'], rows, caps_fp), s1_pass=s1_pass)
    par_union = {p: N.label_over(*with_fp(dec['rows_par'][p], dec['caps_c'], rows_par[p], caps_par[p]),
                                 s1_pass=s1_pass) for p in ('P', 'PZ')}
    n_conv = sum(1 for x in out if x['status'] == 'converged')
    errors = [dict(k=x['k'], sources=x['sources'], error=(x['steps'][-1].get('error') if x['steps'] else None))
              for x in out if x['status'] == 'error']
    fragile, cands_flag = N.fp_flags(dec['labels']['decisive']['label'], lab['label'])
    state_of_key = {N.chart_key(e): states[i] for i, e in enumerate(cands)}
    n_below, unres = N.unresolved_passes({k: dec['per_k'][k]['entries'] for k in dec['per_k']}, state_of_key)
    say('  grid short (sec. 3.2): %d strict passes below the grid ; unresolved %d (%d below the grid, %d bottom exits '
        'with the line root above %.0e GeV) %s ; search errors %d %s ; detail evaluations that disagree %d'
        % (n_below, len(unres), sum(1 for u in unres if u['below_grid']), sum(1 for u in unres if not u['below_grid']),
           N.FP_LINE_FLOOR, unres[:12], len(errors), errors[:6], n_detail_bad))
    text = ('%s (%d converged strict fixed points, sigma max %s ; %d converged of %d searched%s, %d repeated chart points '
            'merged, %d passes with no start in range ; statuses %s)'
            % (lab['label'], len(rows), N.fmt(lab['sigma_max']), n_conv, len(out),
               (' of %d in range' % n_all) if synth and n_all > len(out) else '', n_same, n_unsearched,
               {s: sum(1 for x in out if x['status'] == s) for s in sorted({x['status'] for x in out})}))
    return dict(rows=out, label=lab, label_union=lab_union, parity_union=par_union, n_converged=n_conv, n=len(out),
                n_in_range=n_all, n_unsearched=n_unsearched, n_same_chart_point=n_same, fragile=fragile,
                candidates=cands_flag, text=text, restored=restored, n_below=n_below, unresolved=unres, errors=errors,
                fp_rows=rows, fp_caps=caps_fp, fp_rows_par=rows_par, fp_caps_par=caps_par, n_detail_bad=n_detail_bad)


def union_labels(dec, fp, car, s1_pass):
    """Test S's rule (tsn_common.label_over) on the decisive set at one tail threshold [D9]: the cell-consistent entries
    of the re-search (sigma at M_k), its converged strict fixed points (sigma at M*) and the carriers that stay strict
    (sigma at their recorded W_R mass); the same per X-parity.  car = (rows, caps, rows_par, caps_par)."""
    def build(rows_c, caps_c, fprows, fpcaps, crows, ccaps):
        rb, cb = dict(rows_c), dict(caps_c)
        rb['fixed points'] = fprows
        if fpcaps:
            cb['fixed points'] = min(fpcaps, key=lambda c: c['sigma'])
        rb['carriers'] = crows
        if ccaps:
            cb['carriers'] = min(ccaps, key=lambda c: c['sigma'])
        return rb, cb
    crows, ccaps, crows_par, ccaps_par = car
    lab = N.label_over(*build(dec['rows_c'], dec['caps_c'], fp['fp_rows'], fp['fp_caps'], crows, ccaps),
                       s1_pass=s1_pass)
    par = {p: N.label_over(*build(dec['rows_par'][p], dec['caps_c'], fp['fp_rows_par'][p], fp['fp_caps_par'][p],
                                  crows_par[p], ccaps_par[p]), s1_pass=s1_pass) for p in ('P', 'PZ')}
    return demote_full(lab), {p: demote_full(v) for p, v in par.items()}


def demote_full(lab):
    """Referee S2: FULL is not tested here (the carriers were selected by sigma >= sigma_hi; grid points 0-1, whose cells
    are below sigma_hi, are not re-searched), so a label dict that meets Test S's FULL condition is reported as OVERLAP
    with full_condition = True recorded."""
    out = dict(lab)
    out['full_condition'] = (lab.get('label') == 'FULL')
    if out['full_condition']:
        out['label'] = 'OVERLAP'
    return out


def shown(lab):
    """The printed form of a (demoted) label dict."""
    return lab['label'] + (' (FULL condition met)' if lab.get('full_condition') else '')


def cell_only(label, fp_rows, car_rows):
    """Referee S4: CELL-ONLY iff the union is OVERLAP or FULL while no converged strict fixed point and no carrier reaches
    sigma_hi (rows flagged OK or SINGLE-SCALE-CAPPED): the head rests on the cells' tolerance (Test S-nu Observation 1)."""
    if label not in HEAD_GOOD:
        return False
    return not any(r['sigma'] >= T.SIGMA_HI and r['flag'] in T.LABEL_FLAGS for r in list(fp_rows) + list(car_rows))


def strict_z_profile(results, ks, G, z):
    """Referee S5 (b): the dominant state's z_start = M_dom/T_c at its grid point for every strict pass of stage B at tail
    threshold z (every exact point of the threshold's cone jobs that passes strictly, before deduplication): the number,
    min, median and max, the count within EDGE_DZ below z (z - 0.02 <= z_start <= z: the polish at the new edge, the
    evidence that the workers' fast objective follows the rebinding) and the count above z (a tail stage dominant)."""
    zs = []
    for k in ks:
        g = G[k]
        for card, _ in N.CONE:
            for h in N.HISTS:
                jr = results.get((k, card, h))
                if not jr:
                    continue
                for e in jr['res']['exact']:
                    if not N.strict_pred(e) or e.get('dominant') is None:
                        continue
                    T_c = g['T_G'] if h == 'H1' else g['T_RH']
                    zs.append(float(e['M'][e['dominant']]) / T_c)
    return dict(z=z, n=len(zs), min=(min(zs) if zs else None), median=(float(np.median(zs)) if zs else None),
                max=(max(zs) if zs else None), n_edge=sum(1 for v in zs if z - EDGE_DZ <= v <= z),
                n_above=sum(1 for v in zs if v > z))


def zprof_text(p):
    if not p or not p['n']:
        return 'no strict pass'
    return ('%d strict passes, max %.7f, %d within %.2f below z_tail, %d above z_tail'
            % (p['n'], p['max'], p['n_edge'], EDGE_DZ, p['n_above']))


def ks_text(ks):
    ks = sorted(set(ks))
    return ('grid points %d-%d' % (ks[0], ks[-1])) if len(ks) > 1 else ('grid point %d' % ks[0])


def qualifier(head, z1_label=None, ks=None):
    """The citation qualifier of protocol sec. 3.3 (referee M1, graded per N11), printed in the verdict line for every
    head.  z1_label: the recorded label at z_tail = 1 (None: not computed); ks: the re-searched grid points."""
    if head == 'EDGE-ROBUST':
        if z1_label in HEAD_GOOD:
            return 'edge-robust at z_tail = 2 and 1'
        return 'edge-robust at z_tail = 2 (z_tail = 1: %s)' % (z1_label or 'NOT COMPUTED')
    if head == 'EDGE-DEPENDENT':
        return ('robust down to z_tail = 3/1.4 (record, sec. 1.4); edge-dependent at z_tail = 2 within a re-search of %s'
                % ks_text(KS_B if ks is None else ks))
    return ('robust down to z_tail = 3/1.4 (record, sec. 1.4); z_tail = 2 undecided (Test S-nu-T %s)'
            % head.split(' (')[0])


def edge_head(label, n_unresolved, n_errors):
    """The head (protocol sec. 3.1, [D10]): EDGE-ROBUST iff Test S's rule on the decisive set gives OVERLAP or FULL;
    EDGE-DEPENDENT iff it gives MARGINAL, FAIL or EMPTY with every strict pass resolved and no search error; otherwise
    INCONCLUSIVE (grid short; search errors).  An S1 structural failure (not expected) is INCONCLUSIVE (S1)."""
    if label in HEAD_GOOD:
        return 'EDGE-ROBUST'
    if label in HEAD_BAD:
        if n_unresolved or n_errors:
            why = [w for w, n in (('grid short', n_unresolved), ('search errors', n_errors)) if n]
            return 'INCONCLUSIVE (%s)' % '; '.join(why)
        return 'EDGE-DEPENDENT'
    return 'INCONCLUSIVE (S1)'


def interior_counts(dec, fp, carriers, ares, z):
    """Interior strict passes at tail threshold z (producer z_start < z - 0.1 at the W_R mass of the leptogenesis,
    Test BAU-E's count): cell-consistent entries (z_dom at M_k), converged strict fixed points (dominant state of the
    detail evaluation at M*) and the carriers that stay strict; overall and among those with sigma >= sigma_hi."""
    lim = z - INTERIOR_DZ
    zs = []
    for k in dec['per_k']:
        for e in dec['per_k'][k]['entries']:
            if e['link']['consistent']:
                zs.append((e.get('z_dom'), e['row']['sigma']))
    for r in fp['rows']:
        if r.get('status') == 'converged' and r.get('strict_star'):
            zs.append((r.get('z_dom_star'), r['sigma_star']))
    for c in carriers:
        rr = ares.get((c['i'], 'z', z))
        if rr and rr.get('ok') and rr.get('strict'):
            zs.append((rr.get('z_dom'), c['sigma']))
    known = [(a, s) for a, s in zs if a is not None]
    return dict(n=len(zs), n_known=len(known), n_interior=sum(1 for a, s in known if a < lim),
                n_hi=sum(1 for a, s in known if s >= T.SIGMA_HI),
                n_interior_hi=sum(1 for a, s in known if a < lim and s >= T.SIGMA_HI),
                z_range=((min(a for a, s in known), max(a for a, s in known)) if known else None))


READINGS = {        # referee M1: the exact texts, with the grid points 2-7 of the re-search (referee M2)
    'EDGE-ROBUST': 'the OVERLAP survives the stricter tail rule: some L1-consistent strict pass has sigma >= sigma_hi '
                   'while its stages with z_start > z_tail at the W_R mass of its leptogenesis supply at most half of '
                   'R_thr (Test BAU-E\'s standard); Test S-nu\'s P_U SUPERSELECTED does not rest on stages between z_tail '
                   'and 3 carrying the pass (kinematics, not dynamics; Test S-nu sec. 6 caveats)',
    'EDGE-DEPENDENT': 'no L1-consistent strict pass that the re-search at grid points 2-7 finds (or that a carrier keeps) '
                      'reaches sigma_hi under the stricter tail rule; the record keeps the OVERLAP down to z_tail = 3/1.4 '
                      '(protocol sec. 1.4), so it rests on producers with z_tail < z_start <= 3/1.4 (its verdict stands '
                      'under its frozen rules; cite it with the qualifier of sec. 3.3; search-limited)',
    'INCONCLUSIVE (grid short)': 'some strict pass may be L1-consistent at a W_R mass the search does not cover',
    'INCONCLUSIVE (search errors)': 'some evaluation of the fixed-point search, or some stage-A evaluation of a carrier '
                                    'at the threshold, failed (or a detail evaluation disagreed)',
    'INCONCLUSIVE (grid short; search errors)': 'both: an unresolved pass and a failed search or stage-A evaluation',
    'INCONCLUSIVE (S1)': 'an S1 structural condition of Test S failed (not expected: Test S run 1 certified them)',
}


def fmt(x, f='%.4g'):
    return N.fmt(x, f)


EARLY_EXITS = (('r0_failed', 'INCONCLUSIVE (controls: R0 %s)'), ('stage_a_failed', 'INCONCLUSIVE (controls: stage A %s)'),
               ('repro_failed', 'INCONCLUSIVE (controls: reproduction %s)'),
               ('deduction_failed', 'INCONCLUSIVE (controls: deduction %s)'),
               ('sigma_failed', 'INCONCLUSIVE (controls: sigma %s)'), ('incomplete', 'INCOMPLETE (%s)'))


def flags_text(f):
    """The printed flags of one threshold (referee S4): CELL-ONLY and Test S-nu's two FIXED-POINT flags, when set."""
    return [n for n, on in (('CELL-ONLY', f.get('cell_only')), ('FIXED-POINT-FRAGILE', f.get('fp_fragile')),
                            ('FIXED-POINT-CANDIDATES', f.get('fp_candidates'))) if on]


def verdict_line(V):
    """The verdict line (protocol sec. 3.4) from the assembled dict V.  Every head carries the qualifier of sec. 3.3."""
    tag = V.get('tag', '')
    for key, form in EARLY_EXITS:
        if V.get(key):
            head = form % V[key]
            return 'Test S-nu-T%s: %s ; qualifier: %s' % (tag, head, qualifier(head))
    D = V['decisive']
    zt = V['z']
    A = V['A']
    zstr = ' / '.join('%s' % A['z'][k]['n_strict'] for k in A['z_order'])
    rec = []
    for r in V.get('recorded', []):
        if r.get('failed'):
            rec.append('z_tail %g (recorded): NOT COMPUTED (%s)' % (r['z'], r['failed']))
            continue
        fl = flags_text(r)
        rec.append('z_tail %g (recorded): %s (n %d, sigma max %s ; cells %s, fixed points %s, carriers %d ; producer '
                   'z_start: %s ; grid short: %s ; search errors %d (stage-A %d)%s)'
                   % (r['z'], shown(r), r['n'], fmt(r['sigma_max']), r['n_cells'], r['n_fp'], r['n_car'],
                      zprof_text(r.get('zprof')), 'yes' if r['grid_short'] else 'no', r['n_errors'], r.get('n_aerr', 0),
                      (' ; ' + ', '.join(fl)) if fl else ''))
    gs = ('%s (%d strict passes below %.4e GeV ; unresolved: %d below the grid, %d bottom exits with the line root above '
          '%.0e GeV)' % ('yes' if V['grid_short'] else 'no', V['n_below'], V['E_bottom'], V.get('n_unres_below', 0),
                         V.get('n_unres_bottom', 0), N.FP_LINE_FLOOR))
    inter = V['interior']
    tl = A['temperature']
    bh = tl.get('by_history') or {}
    th = ', '.join('%s %s (%d of %d)' % (h, bh[h]['label'], bh[h]['n_primary'], bh[h]['n']) for h in N.HISTS if h in bh)
    ez = A.get('n_errors_z') or {}
    kz = '%.6g' % zt
    n_aerr_other = sum(v for k_, v in ez.items() if k_ != kz)
    line = ('Test S-nu-T%s: %s (z_tail %g: Test S\'s rule on the L1-consistent strict passes of the re-search at %s and '
            'the carriers that stay strict: %s [%d entries at %s, sigma min %s median %s max %s, link-cap sigma %s, capped '
            '%d, excluded %d]) ; X-parity P: %s (n %d) ; X-parity P o Z2^L: %s (n %d) ; cells alone %s (n %d) ; fixed '
            'points: %s ; interior (producer z_start < %g at its W_R mass): %d of %d (sigma >= sigma_hi: %d of %d) ; '
            'producer z_start of the strict passes of stage B: %s ; grid: %s ; %s ; carriers (%s: %d, %d with sigma >= '
            'sigma_hi) strict at z_tail %s: %s (tail set unchanged: %s ; deduction check %s) ; stage-A errors at z_tail '
            '%g: %d ; at the other threshold columns: %d ; temperatures (classification held): %s ; overall (some '
            'carrier in either history) %s (strict at x/1.4..x1.4: %d of %d ; at x/2..x2: %d of %d ; classification '
            'moved %d ; evaluation errors %d) ; R0 PASS (%d exact points, max deviation %s) ; reproduction PASS (%d '
            'carriers, max deviation %s ; sigma recomputed, max deviation %s) ; grid short: %s ; search errors: %d '
            '(stage-A %d) ; reading: %s ; qualifier: %s'
            % (tag, V['head'], zt, V['ks_text'], shown(D), D['n'], V['consistent_ks'], fmt(D['sigma_min']),
               fmt(D['sigma_median']), fmt(D['sigma_max']), fmt(D['cap_sigma']), D['n_capped'], D['n_excluded'],
               shown(V['parity']['P']), V['parity']['P']['n'], shown(V['parity']['PZ']), V['parity']['PZ']['n'],
               shown(V['cells']), V['cells']['n'], V['fp_text'], zt - INTERIOR_DZ, inter['n_interior'], inter['n_known'],
               inter['n_interior_hi'], inter['n_hi'], zprof_text(V.get('zprof')), N.grid_line(V['grid']),
               ' ; '.join(rec) if rec else 'no recorded threshold', A.get('source', 'Test S-nu run 1'), A['n'], A['n_hi'],
               ' / '.join('%s' % k for k in A['z_order']), zstr,
               ' / '.join('%s' % A['z'][k]['n_unchanged'] for k in A['z_order']),
               'PASS' if all(A['z'][k]['deduction_bad'] == 0 for k in A['z_order']) else 'FAIL',
               zt, ez.get(kz, 0), n_aerr_other, th or '-', tl['label'], tl['n_primary'], tl['n'], tl['n_all'], tl['n'],
               A.get('n_moved_x', 0), A.get('n_errors_x', 0), V['r0_points'], fmt(V['r0_max_dev'], '%.1e'), A['n'],
               fmt(A['repro']['max_dev'], '%.1e'), fmt(V.get('sigma_dev'), '%.1e'), gs, V.get('n_errors', 0),
               V.get('n_aerr', 0), READINGS.get(V['head'], V['head']),
               qualifier(V['head'], V.get('z1_label'), V.get('ks'))))
    if V['head'] not in ('EDGE-ROBUST', 'EDGE-DEPENDENT'):
        line += ' ; labels computed (not a verdict): %s' % shown(D)
    for f in flags_text(V):
        line += ' ; %s' % f
    if V.get('detail_bad'):
        line += ' ; DETAIL-DISAGREES (%d)' % V['detail_bad']
    return line
