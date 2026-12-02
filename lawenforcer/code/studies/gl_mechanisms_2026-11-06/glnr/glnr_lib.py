"""glnr_lib.py -- Test GL-NR (N/gl_mechanisms_2026-11-06/working/GLNR_PROTOCOL.txt): the record's neutrino and
leptogenesis fits (Tests BAU, BAU-S, BAU-D) rerun at the gauge-loop window's M_WR = k m_R.

What this module does
- Loads the record's code under python 3.11 WITHOUT SR/scripts/_deps on sys.path:
  - bau_common is glnr/glnr_bau_common.py, an adapted copy (make_adapted_copy.py: only the _deps path set-up and the
    RESULTS path differ from SR/scripts/bau_common.py, sha256 pinned below);
  - bau_run, bau_sign_common and bau_delta_common are the record's files, loaded read-only from SR/scripts with
    importlib (sys.dont_write_bytecode = True), with 'bau_common' resolved to the adapted copy.
- The k-machinery (set_k / restore_k): run-time overrides of the record's module-level names, as the record's own
  follow-up tests did (BAU-E, BAU-S, BAU-D).  Nothing in the record's code is edited.
- Record readers, the window's M_3 range, and the evaluation helpers used by the controls and the decisive scripts.
Labels and rules are in the protocol; this module only computes.
"""
import sys
import os
import math
import json
import time
import pickle
import hashlib
import pathlib
import importlib.util

sys.dont_write_bytecode = True

GLNR = pathlib.Path(__file__).resolve().parent
NOTE_DIR = GLNR.parent                                  # N/gl_mechanisms_2026-11-06
SR = NOTE_DIR.parent.parent                             # spectral_route_2026-09
SCRIPTS = SR / 'scripts'
RESULTS_REC = SR / 'results'                            # the record's results (read only)
WORKING = NOTE_DIR / 'working'
PROTO = WORKING / 'GLNR_PROTOCOL.txt'
WITNESS = WORKING / 'GLNR_FREEZE_WITNESS.txt'
MARKER = b'----- marker: everything above this line is frozen -----'

PIN_SRC_BAU_COMMON = '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da'   # record pin (Test BAU-S)
PIN_RECORD = {'bau_run.py': 'ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621',
              'bau_sign_common.py': '988ab7575efd0fc81e24f9a4be4bdc47a52e1a045eca213372859d15d5ab2af6'}


def sha256_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


B = _load('bau_common', GLNR / 'glnr_bau_common.py')
R = _load('bau_run', SCRIPTS / 'bau_run.py')
S = _load('bau_sign_common', SCRIPTS / 'bau_sign_common.py')
D = _load('bau_delta_common', SCRIPTS / 'bau_delta_common.py')
np = B.np
mp = B.mp

# ---- environment checks (no _deps anywhere) -------------------------------------------------------------------------
DEPS_ON_PATH = [p for p in sys.path if '_deps' in p]
NUMPY_FILE = np.__file__
assert not DEPS_ON_PATH, 'SR/scripts/_deps is on sys.path'
assert '_deps' not in NUMPY_FILE and '_deps' not in B.scipy.__file__ and '_deps' not in mp.__file__


def environment():
    import platform
    return dict(python=platform.python_version(), executable=sys.executable, numpy=np.__version__,
                scipy=B.scipy.__version__, mpmath=mp.__version__, numpy_file=NUMPY_FILE,
                deps_on_path=DEPS_ON_PATH, dont_write_bytecode=sys.dont_write_bytecode,
                threads={k: os.environ.get(k) for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')},
                src_bau_common_sha=sha256_file(SCRIPTS / 'bau_common.py'),
                src_bau_common_pin_ok=(sha256_file(SCRIPTS / 'bau_common.py') == PIN_SRC_BAU_COMMON),
                adapted_bau_common_sha=sha256_file(GLNR / 'glnr_bau_common.py'),
                record_pins_ok={f: sha256_file(SCRIPTS / f) == h for f, h in PIN_RECORD.items()},
                bau_delta_common_sha=sha256_file(SCRIPTS / 'bau_delta_common.py'))


# ---- the record's k = 1 values (captured at import, before any override) ---------------------------------------------
MR0 = B.IN['mR']                    # m_R = M_WR in the record (4.5179895e13 GeV)
W0 = B.IN['w']                      # w at M_WR = m_R
CAP0 = B.IN['cap']                  # f_max w (record's acceptance cap; G <= 1.588)
FMAX_REC = B.IN['fmax']
_ORIG = dict(IN=dict(B.IN), M_WR=B.M_WR, G_R=B.G_R, T_G=B.T_G, H1=B.HISTORIES['H1'], M_DELTA=B.M_DELTA,
             TAIL_M=B.TAIL_M, VT_LO=B.VT_LO, VT_HI=B.VT_HI, MD_LO=S.MD_LO, MD_HI=S.MD_HI, S_SCAN=dict(B.S_SCAN))

# ---- the window (GL-W, glw/glw_windows.json; W1's constants) ---------------------------------------------------------
FCAP = 0.5681                       # W1's Majorana grid cap (max(g4, gR) at m_R)
GR_W1 = 0.540755                    # W1's g_R at m_R
MR_W1 = 4.518e13


def m3max(k):
    """The window's largest M_3 at M_WR = k m_R: f_max M_WR / g_R with f_max = 0.5681 (GL-N R2, tree level at m_R)."""
    return FCAP * k * MR0 / GR_W1


# ---- the k-machinery --------------------------------------------------------------------------------------------------
STATE = {'k': 1.0, 'band': 'abs', 'tail': 'mov', 'cap': 'record'}


def set_k(k, band, tail='mov', cap='window'):
    """M_WR = k m_R in the record's machinery (run-time overrides of module-level names).
    band: 'mov' (M_Delta in {k m_R/3, k m_R, 3 k m_R}, P_F window [k m_R/3, 3 k m_R]) or 'abs' (the record's values).
    tail: 'mov' (tail stage iff M_i > M_WR/3, besides z_start > 3) or 'abs' (M_i > m_R/3).
    cap: 'window' (accepted iff M_3 <= m3max(k)) or 'record' (M_3 <= f_max w = k cap_0).
    Unchanged: m_D, eta and the light masses at m_R (single scale), H2's T_RH = 1e12 GeV, Lambda_beta's band, the regime
    boundaries, every tolerance, grid and rule."""
    k = float(k)
    B.IN['w'] = k * W0
    B.IN['cap'] = m3max(k) if cap == 'window' else k * CAP0
    B.M_WR = k * MR0
    B.G_R = math.sqrt(2.0) * B.M_WR / B.IN['w']
    B.T_G = B.M_WR / 13.0
    B.HISTORIES['H1'] = dict(T_starts=(B.T_G / B.T_G_BAND, B.T_G, B.T_G * B.T_G_BAND), T_c=B.T_G, init='thermal')
    mdc = k * MR0 if band == 'mov' else MR0
    B.IN['mR'] = mdc                # read in the evaluation path only as the central M_Delta (and P_F's c_at_mR report)
    B.M_DELTA = (mdc / 3.0, mdc, 3.0 * mdc)
    S.MD_LO, S.MD_HI = mdc / 3.0, 3.0 * mdc
    B.TAIL_M = (B.M_WR if tail == 'mov' else MR0) / 3.0
    B.VT_LO = _ORIG['VT_LO'] + math.log10(k)
    B.VT_HI = _ORIG['VT_HI'] + math.log10(k)
    STATE.update(k=k, band=band, tail=tail, cap=cap)
    return dict(STATE)


def restore_k():
    B.IN.clear()
    B.IN.update(_ORIG['IN'])
    B.M_WR, B.G_R, B.T_G = _ORIG['M_WR'], _ORIG['G_R'], _ORIG['T_G']
    B.HISTORIES['H1'] = _ORIG['H1']
    B.M_DELTA, B.TAIL_M = _ORIG['M_DELTA'], _ORIG['TAIL_M']
    B.VT_LO, B.VT_HI = _ORIG['VT_LO'], _ORIG['VT_HI']
    S.MD_LO, S.MD_HI = _ORIG['MD_LO'], _ORIG['MD_HI']
    STATE.update(k=1.0, band='abs', tail='mov', cap='record')


def is_restored():
    return (B.IN == _ORIG['IN'] and B.M_WR == _ORIG['M_WR'] and B.G_R == _ORIG['G_R'] and B.T_G == _ORIG['T_G']
            and B.HISTORIES['H1'] is _ORIG['H1'] and B.M_DELTA == _ORIG['M_DELTA'] and B.TAIL_M == _ORIG['TAIL_M']
            and B.VT_LO == _ORIG['VT_LO'] and B.VT_HI == _ORIG['VT_HI'] and S.MD_LO == _ORIG['MD_LO']
            and S.MD_HI == _ORIG['MD_HI'])


def overrides_snapshot():
    return dict(k=STATE['k'], band=STATE['band'], tail=STATE['tail'], cap_kind=STATE['cap'], w=B.IN['w'],
                cap=B.IN['cap'], M_WR=B.M_WR, G_R=B.G_R, T_G=B.T_G, H1=dict(B.HISTORIES['H1']),
                H2=dict(B.HISTORIES['H2']), M_DELTA=list(B.M_DELTA), MD_band=(S.MD_LO, S.MD_HI), TAIL_M=B.TAIL_M,
                VT_LO=B.VT_LO, VT_HI=B.VT_HI, IN_mR=B.IN['mR'])


# ---- prefix hash ------------------------------------------------------------------------------------------------------
def prefix_hash(path=PROTO):
    data = pathlib.Path(path).read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest(), n


def assert_frozen():
    """Decisive scripts call this first: the protocol prefix hash must equal the witness's."""
    h, n = prefix_hash()
    wit = WITNESS.read_text(encoding='utf-8')
    if n != 1 or h is None or h not in wit:
        raise SystemExit('ABORT: protocol prefix hash %s (marker count %d) not in the witness' % (h, n))
    return h


# ---- the record's JSON ------------------------------------------------------------------------------------------------
def load_json(name):
    return json.loads((RESULTS_REC / name).read_text(encoding='utf-8'))


def bau_d_jobs():
    out = []
    with open(RESULTS_REC / 'bau_delta_run_run1_checkpoint.jsonl', encoding='utf-8') as f:
        for line in f:
            d = json.loads(line)
            if 'res' in d:
                out.append(d)
    return out


def numeric(e):
    e = dict(e)
    for k, v in list(e.items()):
        if isinstance(v, str) and v in ('inf', '-inf', 'nan'):
            e[k] = float(v)
    return e


def record_points():
    """Every recorded exact point of the record's T0-P(real) leptogenesis fits in normal ordering, with its source,
    history and angle setting: (source, history, best_fit, record, run_under_P_F).
    Sources: Test BAU run 1 (cards T0-P(real) and V3 delta,s23 free T0-P), Test BAU-E E1 (both tail rules), Test BAU-S
    (S, S-sign, V3-S, the profile; V4-S is inverted ordering and is left out), Test BAU-D (every job's search points and
    its evaluated seed, known, cross-history and boundary points).  best_fit: delta = 212 deg and s23^2 = 0.47."""
    run1 = load_json('bau_run_run1.json')
    for card in ('T0-P(real)|H1', 'T0-P(real)|H2', 'V3 delta,s23 free T0-P|H1', 'V3 delta,s23 free T0-P|H2'):
        name, hist = card.split('|')
        for e in run1['cards'][card]['exact']:
            yield 'BAU run1 ' + card, hist, not name.startswith('V3'), numeric(e), False
    edge = load_json('bau_edge_run_run1.json')
    for key, rec in edge['e1'].items():
        hist = key.split('|')[-1]
        for e in rec['exact']:
            yield 'BAU-E e1 ' + key, hist, True, numeric(e), False
    sign = load_json('bau_sign_run_run1.json')
    for job, rec in sign['jobs'].items():
        name, hist = job.split('|')
        if name.startswith('V4'):
            continue
        for e in rec['exact']:
            yield 'BAU-S ' + job, hist, not name.startswith('V3'), numeric(e), True
    for jb in bau_d_jobs():
        tag = 'BAU-D %d|D%d M%d|%s' % (jb['stage'], jb['j'], jb['k'], jb['history'])
        for e in jb['res']['exact']:
            yield tag, jb['history'], False, numeric(e), True
        for e in jb.get('evals') or []:
            if isinstance(e, dict) and 'R_lo' in e and 'ml' in e:
                yield tag + ' eval', jb['history'], False, numeric(e), True


def point_key(e):
    """Identity of a physical point (light data, vt and branch class), independent of the chart it was found in."""
    return (round(float(e['ml']), 18), round(float(vt_of(e)), 24), round(float(e['delta']), 12),
            round(float(e['s23']), 12), round(float(e['rho']), 12), round(float(e['sigma']), 12),
            round(float(e['rhoL']), 12), round(float(e['sigmaL']), 12), int(e['cls']))


def vt_of(e):
    return e['sgn'] * e['avt'] if ('sgn' in e and 'avt' in e) else float(np.real(complex(e['vt'])))


def is_strict(e):
    e = numeric(e)
    if not e.get('accepted'):
        return False
    p, g = B.passes(e)
    return bool(p and g)


# ---- evaluation from recorded physical parameters ('fixed' vt route) -------------------------------------------------
def bits_of(cls_id):
    c = int(cls_id) % 8
    return ((c >> 2) & 1, (c >> 1) & 1, c & 1)


def light_inputs(e, order='NO'):
    """mhat (GeV, at m_R) and V_L from a record's physical parameters (radians for delta; s23 = sin^2 theta_23)."""
    P = B.OSC[order]
    mh, U, m = B.mhat_batch(order, np.array([e['ml']]), np.array([e['rho']]), np.array([e['sigma']]),
                            np.array([e['s23']]), np.array([e['delta']]), P, B.IN['eta'])
    V = B.ckm() @ B.phase_diag(np.array([e['rhoL']]), np.array([e['sigmaL']]))
    return mh[0], V[0], U[0], m[0]


def eval_fixed(e, k, history, with_pf=True):
    """Exact evaluation (the record's exact_from_mhat, every configuration) of a recorded point at the CURRENT overrides,
    with vt = k x (recorded vt).  Returns the record dict with the P_F record and the inputs added."""
    mh, V, U, m = light_inputs(e)
    vt = k * vt_of(e)
    bits = tuple(e['bits']) if 'bits' in e else bits_of(e['cls'])
    spec = ('fixed', vt)
    out = B.exact_from_mhat(mh, V, B.IN['MD'], spec, bits, history, True)
    out.update(ml=float(e['ml']), Sigma=float(np.sum(m)), mbb=float(abs(np.sum(U[0, :] ** 2 * m))),
               delta=float(e['delta']), s23=float(e['s23']), rho=float(e['rho']), sigma=float(e['sigma']),
               rhoL=float(e['rhoL']), sigmaL=float(e['sigmaL']), cls=int(e['cls']), sgn=int(np.sign(vt)),
               avt=float(abs(vt)), vt_used=complex(out['vt']).real)
    if with_pf and out.get('exists') and out.get('accepted') is not None:
        G, ok, vtu, cm = B.reconstruct_mp(mh, V, B.IN['MD'], spec, B.IN['w'], bits)
        if ok:
            Gd = np.array([[complex(G[i, j]) for j in range(3)] for i in range(3)])
            out['pf'] = S.pf_record(vtu, Gd, V, B.IN['MD'])
        else:
            out['pf'] = None
    return out


def admitted(e):
    """The record's admission: strict pass (accepted, R_lo >= R_thr, R_core_lo >= R_thr/2, not DL2, HIERARCHICAL,
    Delta <= 10), vt > 0, and P_F-consistent (sign and size window)."""
    if not is_strict(e):
        return False
    if vt_of(e) <= 0:
        return False
    pf = e.get('pf') or {}
    return bool(pf.get('pf_consistent'))


# ---- kappa tables (built once; pickled; equality with a fresh build is a control) ------------------------------------
TABS_PKL = GLNR / 'kappa_tables.pkl'


def tables(build_if_missing=False):
    if TABS_PKL.exists():
        with open(TABS_PKL, 'rb') as f:
            return pickle.load(f)
    if not build_if_missing:
        raise SystemExit('ABORT: kappa_tables.pkl missing (run glnr_tables.py)')
    tabs = B.build_tables(pool=None, log=print)
    with open(TABS_PKL, 'wb') as f:
        pickle.dump(tabs, f)
    return tabs


def utc():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


class Tee:
    def __init__(self, path):
        self.fh = open(path, 'w', encoding='utf-8', newline='\n', buffering=1)
        self.out = sys.stdout

    def write(self, s):
        self.out.write(s)
        self.fh.write(s)

    def flush(self):
        self.out.flush()
        self.fh.flush()

    def isatty(self):
        return False


def jsonable(o):
    return B._jsonable(o)
