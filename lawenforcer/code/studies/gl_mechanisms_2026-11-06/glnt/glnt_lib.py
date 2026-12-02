"""glnt_lib.py -- Test GL-NT (N/gl_mechanisms_2026-11-06/working/GLNT_PROTOCOL.txt): non-thermal leptogenesis (history
H3, inflaton -> N_p N_p) at the gauge-loop window, under the window's own premises X1 (Lambda_beta = Lambda_b(k)) and
X2 (M_Delta >= the window's scalar floor).

What this module does (it only computes; rules and labels are in the protocol):
- loads the record's code through glnr/glnr_lib.py (GL-NR's loader, imported read-only: bau_common is GL-NR's adapted
  copy glnr_bau_common.py; bau_run, bau_sign_common, bau_delta_common are the record's files in SR/scripts; no
  SR/scripts/_deps on sys.path; no bytecode);
- the frame (set_frame / restore): M_WR = k m_R as GL-NR's set_k (w, M_WR, T_g, H1, tail rule M_WR/3, vt chart, window
  cap m3max(k)), plus the triplet band ('x2': M_Delta in [FLOOR M_WR, 3 M_WR]; 'abs', 'mov' as GL-NR) and Lambda_beta's
  band ('lb': [Lambda_b,min(k), Lambda_b,max(k)] = X1; 'rec': the record's [Lambda, Mbar_Pl]; 'lbtop': [Lambda_b,min(k),
  the largest Lambda_b of any window row]);
- Lambda_b(k) from glw/glw_windows.json (linear interpolation in k, as working/main_checks/check_glnr_mustfix.py);
- the K0 feasibility margin F (fast, double precision, vectorised; and exact, mpmath reconstruction + P_F record);
- the normalisation between Y = n/s and the engine's N, and the H3 abundance per unit BR;
- prefix hash / witness, Tee, json helpers.
"""
import sys
import os
import math
import json
import time
import hashlib
import pathlib

sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '2')

GLNT = pathlib.Path(__file__).resolve().parent
NOTE_DIR = GLNT.parent                                  # N/gl_mechanisms_2026-11-06
GLNR_DIR = NOTE_DIR / 'glnr'
GLW_JSON = NOTE_DIR / 'glw' / 'glw_windows.json'
WORKING = NOTE_DIR / 'working'
PROTO = WORKING / 'GLNT_PROTOCOL.txt'
WITNESS = WORKING / 'GLNT_FREEZE_WITNESS.txt'
MARKER = b'----- marker: everything above this line is frozen -----'

if str(GLNR_DIR) not in sys.path:
    sys.path.insert(0, str(GLNR_DIR))
import glnr_lib as GL          # noqa: E402  (GL-NR's loader; read only)

B, S, R, D = GL.B, GL.S, GL.R, GL.D
np, mp = GL.np, GL.mp
assert not any('_deps' in p for p in sys.path), 'SR/scripts/_deps on sys.path'
assert '_deps' not in np.__file__ and '_deps' not in B.scipy.__file__ and '_deps' not in mp.__file__

PINS = {
    'glnr/glnr_lib.py': 'd0bf9d9b7c52661c8dc30f28f056af83cd1f5a6c394e0d1db112c51c04036458',
    'glnr/glnr_bau_common.py': '1bd2bfc9f7c04d49a00666f8671cfcf5aaf47ac508e7dd70812fd026a02a418c',
    'glnr/kappa_tables.pkl': '18c1d4fd3ef50bb38d6981f36f19aace303b325b08758d95dc35cc515002b297',
    'glw/glw_windows.json': '0c4296f739d399ecd90f826b15772cde4a83b0cebb2e670a61a58db20ac8a47e',
    'SR/scripts/bau_common.py': '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da',
    'SR/scripts/bau_run.py': 'ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621',
    'SR/scripts/bau_sign_common.py': '988ab7575efd0fc81e24f9a4be4bdc47a52e1a045eca213372859d15d5ab2af6',
    'SR/scripts/bau_delta_common.py': '0bc29683bdad76afa2bf4c4ebc999599d93644c5371581205e36c240a5a4002b',
}


def sha256_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def _pin_path(name):
    if name.startswith('SR/'):
        return GL.SR / name[3:]
    return NOTE_DIR / name


def pins_check():
    return {n: (sha256_file(_pin_path(n)) == h) for n, h in PINS.items()}


def environment():
    import platform
    return dict(python=platform.python_version(), executable=sys.executable, numpy=np.__version__,
                scipy=B.scipy.__version__, mpmath=mp.__version__, numpy_file=np.__file__,
                deps_on_path=[p for p in sys.path if '_deps' in p], dont_write_bytecode=sys.dont_write_bytecode,
                threads={k: os.environ.get(k) for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')},
                pins=pins_check())


# ======================================================================================================================
# constants
# ======================================================================================================================
MR0 = GL.MR0                     # the record's m_R = M_WR at k = 1 (4.5179895e13 GeV)
W0 = GL.W0
FCAP = GL.FCAP                   # W1's Majorana grid cap 0.5681
GR_W1 = GL.GR_W1                 # W1's g_R at m_R 0.540755
FLOOR_BRIEF = 0.635              # the brief's rounded value of X2's floor (FLOOR below is the exact lowest value)
GZ_D5 = 0.95                     # GL-Z's D5 limit (reading only)
M_PHI_MAX = 1.0e14               # declared inflaton-mass cap (protocol s.3): m_phi <= 2 H_* <= 9.4e13, rounded up
M_PHI_R2 = 3.0e13                # benchmark: R^2 (Starobinsky) scalaron mass (protocol s.3)
PHI_THRESH = 1.001               # m_phi = 2 M_p x 1.001 (strictly above threshold; protocol s.3)
T_RH_MIN = 1.0e3                 # GeV: lowest reheating temperature evaluated (sphalerons active; protocol s.4)
A_SPH = 28.0 / 79.0              # SM sphaleron conversion n_B = (28/79) n_{B-L}
ZETA3 = 1.2020569031595942
S0_NGAMMA0 = math.pi ** 4 * 43.0 / (45.0 * 11.0 * ZETA3)        # s_0/n_gamma,0 = 7.0394 (g*s,0 = 43/11)
Y1 = B.CONV / (A_SPH * S0_NGAMMA0)                               # n/s of one engine unit N = 1 (3.848e-3)
GSTAR_Y1 = (135 * ZETA3 / (4 * math.pi ** 4)) / Y1               # the g*s that makes n_N^eq(T >> M)/s = Y1


def m3max(k, fcap=FCAP):
    return fcap * k * MR0 / GR_W1


def n1_per_br(T_RH, m_phi):
    """Engine abundance N_p of the producer per unit branching ratio: Y_N,p = (3/2) BR T_RH/m_phi, N = Y/Y1."""
    return 1.5 * T_RH / m_phi / Y1


# ======================================================================================================================
# Lambda_b(k) from GL-W's windows (own reader; linear interpolation in k, top tolerance 2e-3, as the main check)
# ======================================================================================================================
_GLW = json.loads(GLW_JSON.read_text(encoding='utf-8'))
_ROWS = []
_FLOORS = []
for _r in _GLW['rows']:
    _w = _r['window']
    _pts = []
    for _p in ('pt_LO', 'pt_Lc', 'pt_HI'):
        _q = _w.get(_p)
        if _q and _q.get('MWR') and _q.get('Lb'):
            _pts.append((_q['MWR'] / MR0, _q['Lb']))
            if _q.get('sph_min_nondoublet') is not None and _q.get('v'):
                _FLOORS.append(math.sqrt(_q['sph_min_nondoublet']) * _q['v'] / _q['MWR'])
    for _q in _r.get('inside', []):
        _pts.append((_q['MWR'] / MR0, _q['Lb']))
    _pts.sort()
    _ROWS.append(dict(case=tuple(_r['case']), fit=_r['fit'], k=[x[0] for x in _pts], lb=[x[1] for x in _pts]))
LB_MAX_ALL = max(x for r in _ROWS for x in r['lb'])
LB_MIN_ALL = min(x for r in _ROWS for x in r['lb'])
FLOOR_MIN = min(_FLOORS)
FLOOR_MAX = max(_FLOORS)
FLOOR = FLOOR_MIN                # X2: the window's lowest scalar floor M_min/M_WR (0.63485; GL-W's 108 window points)
K_TOP_TOL = 2e-3


def lb_at(k):
    vals = []
    for r in _ROWS:
        if r['k'][0] - 1e-9 <= k <= r['k'][-1] + K_TOP_TOL:
            kk = min(max(k, r['k'][0]), r['k'][-1])
            vals.append(float(np.interp(kk, r['k'], r['lb'])))
    return (min(vals), max(vals), len(vals)) if vals else None


# ======================================================================================================================
# the frame
# ======================================================================================================================
_ORIG = dict(IN=dict(B.IN), M_WR=B.M_WR, G_R=B.G_R, T_G=B.T_G, H1=B.HISTORIES['H1'], H2=B.HISTORIES['H2'],
             M_DELTA=B.M_DELTA, TAIL_M=B.TAIL_M, VT_LO=B.VT_LO, VT_HI=B.VT_HI, MD_LO=S.MD_LO, MD_HI=S.MD_HI,
             LAMBDA_U=S.LAMBDA_U, MBAR_PL=S.MBAR_PL)
FRAME = {}


def set_frame(k, band='x2', lam='lb', tail='mov', cap='window', chart=True):
    """M_WR = k m_R (GL-NR's set_k image) with the triplet band and Lambda_beta band of the protocol.
    band: 'x2'  M_Delta bracket (FLOOR, sqrt(3 FLOOR), 3) x M_WR, central sqrt(3 FLOOR) M_WR, P_F window [FLOOR, 3] M_WR;
          'abs' the record's (m_R/3, m_R, 3 m_R); 'mov' (M_WR/3, M_WR, 3 M_WR).
    lam:  'lb' [Lambda_b,min(k), Lambda_b,max(k)] (X1); 'rec' the record's [Lambda, Mbar_Pl]; 'lbtop' [Lambda_b,min(k),
          LB_MAX_ALL].
    tail: 'mov' (M_i > M_WR/3) or 'abs' (M_i > m_R/3).  cap: 'window' (m3max(k)) or 'record' (k f_max w_0)."""
    restore()
    k = float(k)
    mwr = k * MR0
    B.IN['w'] = k * W0
    B.IN['cap'] = m3max(k) if cap == 'window' else k * _ORIG['IN']['cap']
    B.M_WR = mwr
    B.G_R = math.sqrt(2.0) * B.M_WR / B.IN['w']
    B.T_G = B.M_WR / 13.0
    B.HISTORIES['H1'] = dict(T_starts=(B.T_G / B.T_G_BAND, B.T_G, B.T_G * B.T_G_BAND), T_c=B.T_G, init='thermal')
    if band == 'x2':
        lo, mid, hi = FLOOR * mwr, math.sqrt(3.0 * FLOOR) * mwr, 3.0 * mwr
    elif band == 'mov':
        lo, mid, hi = mwr / 3.0, mwr, 3.0 * mwr
    elif band == 'abs':
        lo, mid, hi = MR0 / 3.0, MR0, 3.0 * MR0
    else:
        raise ValueError(band)
    B.IN['mR'] = mid                 # read in the evaluation path only as the central M_Delta (and P_F's c_at_mR)
    B.M_DELTA = (lo, mid, hi)
    S.MD_LO, S.MD_HI = lo, hi
    B.TAIL_M = (mwr if tail == 'mov' else MR0) / 3.0
    if chart:
        B.VT_LO = _ORIG['VT_LO'] + math.log10(k)
        B.VT_HI = _ORIG['VT_HI'] + math.log10(k)
    if lam == 'lb':
        l0, l1, _ = lb_at(k)
    elif lam == 'lbtop':
        l0, l1 = lb_at(k)[0], LB_MAX_ALL
    elif lam == 'rec':
        l0, l1 = _ORIG['LAMBDA_U'], _ORIG['MBAR_PL']
    else:
        raise ValueError(lam)
    S.LAMBDA_U, S.MBAR_PL = float(l0), float(l1)
    FRAME.clear()
    FRAME.update(k=k, band=band, lam=lam, tail=tail, cap=cap, M_WR=mwr, w=B.IN['w'], cap_value=B.IN['cap'],
                 T_G=B.T_G, M_DELTA=tuple(B.M_DELTA), MD_band=(S.MD_LO, S.MD_HI), Lambda_beta=(S.LAMBDA_U, S.MBAR_PL),
                 TAIL_M=B.TAIL_M, VT=(B.VT_LO, B.VT_HI))
    return dict(FRAME)


def restore():
    B.IN.clear()
    B.IN.update(_ORIG['IN'])
    B.M_WR, B.G_R, B.T_G = _ORIG['M_WR'], _ORIG['G_R'], _ORIG['T_G']
    B.HISTORIES['H1'] = _ORIG['H1']
    B.HISTORIES['H2'] = _ORIG['H2']
    B.M_DELTA, B.TAIL_M = _ORIG['M_DELTA'], _ORIG['TAIL_M']
    B.VT_LO, B.VT_HI = _ORIG['VT_LO'], _ORIG['VT_HI']
    S.MD_LO, S.MD_HI = _ORIG['MD_LO'], _ORIG['MD_HI']
    S.LAMBDA_U, S.MBAR_PL = _ORIG['LAMBDA_U'], _ORIG['MBAR_PL']
    FRAME.clear()


def is_restored():
    return (B.IN == _ORIG['IN'] and B.M_WR == _ORIG['M_WR'] and B.G_R == _ORIG['G_R'] and B.T_G == _ORIG['T_G']
            and B.HISTORIES['H1'] is _ORIG['H1'] and B.HISTORIES['H2'] is _ORIG['H2']
            and B.M_DELTA == _ORIG['M_DELTA'] and B.TAIL_M == _ORIG['TAIL_M'] and B.VT_LO == _ORIG['VT_LO']
            and B.VT_HI == _ORIG['VT_HI'] and S.MD_LO == _ORIG['MD_LO'] and S.MD_HI == _ORIG['MD_HI']
            and S.LAMBDA_U == _ORIG['LAMBDA_U'] and S.MBAR_PL == _ORIG['MBAR_PL'])


# ======================================================================================================================
# K0: the feasibility margin F = min(ln(whi/vt), ln(vt/wlo), ln(cap/M_3), ln(10/Delta)); a fit iff F >= 0 (exact)
# ======================================================================================================================
def k0_fast(card, U, cls):
    """Fast (double) K0 margin for chart points U (n, dim) of class cls (vt > 0 classes only).  Returns a dict of
    arrays: F (-inf where the point does not exist, is not sign-consistent or has M_1 <= 0), and its parts."""
    U = np.atleast_2d(np.asarray(U, float))
    n = len(U)
    p = card.point(U, cls)
    w = B.IN['w']
    vt = np.real(p['vt'])
    out = dict(F=np.full(n, -np.inf), f_hi=np.full(n, np.nan), f_lo=np.full(n, np.nan), f_cap=np.full(n, np.nan),
               M=np.full((n, 3), np.nan), vt=vt, Tb=np.full(n, np.nan), whi=np.full(n, np.nan),
               wlo=np.full(n, np.nan), exists=np.zeros(n, bool))
    G, ok, cm = B.g_from_takagi(p['sig'], p['UZ'], p['V'], card.D, p['vt'], w, cls[2])
    ok = ok & p['exists']
    out['exists'] = ok
    if not ok.any():
        return out
    mD = S.dirac(p['V'], card.D)
    Gs = np.where(ok[:, None, None], G, np.eye(3)[None])
    with np.errstate(all='ignore'):
        Tb, s, Ls, M = S.closed_shares(Gs, mD, w)
        lo, hi = S.c_band(S.c_eff(Ls, S.LAMBDA_U), S.c_eff(Ls, S.MBAR_PL))
        sok, pok, wlo, whi = S.pf_decide(vt, Tb, lo, hi, w)
        Delta = np.max(cm, axis=-1)
        f_hi = np.log(whi / vt)
        f_lo = np.where(wlo > 0, np.log(vt / np.where(wlo > 0, wlo, 1.0)), np.inf)
        f_cap = np.log(B.IN['cap'] / M[:, 2])
        f_tune = np.log(B.TUNE / Delta)
        F = np.minimum(np.minimum(f_hi, f_lo), np.minimum(f_cap, f_tune))
    good = ok & sok & (vt > 0) & np.isfinite(M).all(-1) & (M[:, 0] > 0) & np.isfinite(Tb) & (Tb > 0) & np.isfinite(F)
    out.update(F=np.where(good, F, -np.inf), f_hi=f_hi, f_lo=f_lo, f_cap=f_cap, M=M, Tb=Tb, whi=whi, wlo=wlo,
               Delta=Delta)
    return out


def k0_exact(card, u, cls):
    """Exact K0 record of one chart point: mpmath reconstruction, heavy basis, the P_F record (frame's Lambda_beta and
    M_Delta band), the margin F and the fit flag."""
    pt = card.point(np.atleast_2d(np.asarray(u, float)), cls)
    spec = card.spec(pt, 0, cls)
    G, ok, vt, cm = B.reconstruct_mp(pt['mh'][0], pt['V'][0], card.D, spec, B.IN['w'], cls[2])
    rec = dict(u=list(map(float, np.ravel(u))), cls=int(cls[0]), sgn=int(cls[1]), bits=list(cls[2]), exists=bool(ok),
               ml=float(pt['ml'][0]), delta=float(pt['delta'][0]), s23=float(pt['s23'][0]), rho=float(pt['rho'][0]),
               sigma=float(pt['sigma'][0]), rhoL=float(pt['rhoL'][0]), sigmaL=float(pt['sigmaL'][0]),
               Sigma=float(pt['m'][0].sum()), mbb=float(abs(np.sum(pt['U'][0, 0, :] ** 2 * pt['m'][0]))),
               F=-math.inf, fit=False)
    if not ok:
        return rec
    M, mDp, Gd = B.heavy_basis_mp(G, pt['V'][0], card.D, B.IN['w'])
    vtr = float(np.real(vt))
    Delta = float(max(cm))
    pf = S.pf_record(vt, Gd, pt['V'][0], card.D)
    wlo, whi = pf['window_abs_vt']
    f_hi = math.log(whi / vtr) if vtr > 0 and whi > 0 else -math.inf
    f_lo = (math.log(vtr / wlo) if wlo > 0 else math.inf) if vtr > 0 else -math.inf
    f_cap = math.log(B.IN['cap'] / M[2]) if M[2] > 0 else -math.inf
    F = min(f_hi, f_lo, f_cap, math.log(B.TUNE / Delta))
    if not (pf['sign_consistent'] and vtr > 0 and M[0] > 0):
        F = -math.inf
    fit = bool(vtr > 0 and M[0] > 0 and M[2] <= B.IN['cap'] and pf['pf_consistent'] and Delta <= B.TUNE)
    rec.update(vt=vtr, M=[float(x) for x in M], Delta=Delta, pf=pf, f_hi=f_hi, f_lo=f_lo, f_cap=f_cap, F=F, fit=fit,
               M3_over_m3max=float(M[2] / m3max(FRAME.get('k', 1.0))) if FRAME else None,
               f_need=float(GR_W1 * M[2] / B.M_WR))
    return rec


# ======================================================================================================================
# prefix hash, witness, output helpers
# ======================================================================================================================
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
    if not WITNESS.exists():
        raise SystemExit('ABORT: no freeze witness (%s)' % WITNESS)
    wit = WITNESS.read_text(encoding='utf-8')
    if n != 1 or h is None or h not in wit:
        raise SystemExit('ABORT: protocol prefix hash %s (marker count %d) not in the witness' % (h, n))
    return h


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


def out_path(name):
    """A run-output path in glnt/; refuses to overwrite (failed runs are kept under a new run number)."""
    p = GLNT / name
    if p.exists():
        raise SystemExit('ABORT: %s exists' % p)
    return p
