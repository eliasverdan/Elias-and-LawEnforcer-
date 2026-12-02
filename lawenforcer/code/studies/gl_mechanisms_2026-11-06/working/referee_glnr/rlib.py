"""rlib.py -- referee of Test GL-NR (8 Nov 2026): an independent loader of the record's leptogenesis code and an
independent implementation of the M_WR = k m_R frame.  Written by the referee; it does not import glnr_lib.

Loader
- bau_common: the record's source SR/scripts/bau_common.py is read as text, its sha256 is checked against the record's
  pin, and it is executed in memory as module 'bau_common' with exactly two edits (asserted): the sys.path insertion of
  SR/scripts/_deps is removed (Python 3.12 wheels; python 3.11 uses its own numpy/scipy/mpmath), and RESULTS points to
  a dummy folder inside working/referee_glnr (never written).  No file is copied or written.
- bau_run, bau_sign_common, bau_delta_common: the record's files, loaded read-only by importlib (no bytecode).

The frame (derived from the record's equations, Test BAU sec. 1.3-1.8 and Test BAU-S sec. 1.4):
- M_WR = g_R w / sqrt2.  At fixed g_R, M_WR = k m_R means w = k w_0.
- Every module-level name of the record that is a function of M_WR (grep of bau_common / bau_sign_common for IN['mR'],
  IN['w'], IN['cap'], M_WR, G_R, T_G, HISTORIES, M_DELTA, TAIL_M, VT_LO, VT_HI, MD_LO, MD_HI):
  w, M_WR (gauge dilution), G_R (unchanged), T_G and HISTORIES['H1'] (T_g = M_WR/13, band x/1.4), TAIL_M
  (tail rule; 'mov' = M_WR/3, 'lit' = m_R/3), M_DELTA and IN['mR'] (the type-II bracket and its central value; IN['mR']
  is read in the evaluation path only as the central M_Delta), MD_LO/MD_HI (the P_F size window), the acceptance cap
  (the record's f_max w scales with w), and the vt chart (only for chart-route evaluations: its image under the H2
  scaling is the chart shifted by log10 k; the existence bound w sigma_1^2/4 scales with w automatically).
- Optional (referee reading): LAMBDA_U of bau_sign_common, the lower end of Lambda_beta's band, and MBAR_PL, its upper
  end, can be set to a narrower interval (e.g. the gauge-loop window's Lambda_b).
"""
import sys
import os
import math
import json
import time
import types
import hashlib
import pathlib
import importlib.util

sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '2')

HERE = pathlib.Path(__file__).resolve().parent                    # working/referee_glnr
NOTE = HERE.parent.parent                                         # N/gl_mechanisms_2026-11-06
SR = NOTE.parent.parent                                           # spectral_route_2026-09
SCRIPTS = SR / 'scripts'
RESULTS_REC = SR / 'results'
GLNR = NOTE / 'glnr'
DUMMY = HERE / 'rec_out_dummy'

PIN_BAU_COMMON = '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da'
PIN = {'bau_run.py': 'ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621',
       'bau_sign_common.py': '988ab7575efd0fc81e24f9a4be4bdc47a52e1a045eca213372859d15d5ab2af6',
       'bau_delta_common.py': '0bc29683bdad76afa2bf4c4ebc999599d93644c5371581205e36c240a5a4002b'}


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


assert not any('_deps' in p for p in sys.path), '_deps on sys.path'
assert 'numpy' not in sys.modules, 'numpy imported before the record module'


def _load_bau_common():
    src_path = SCRIPTS / 'bau_common.py'
    raw = src_path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PIN_BAU_COMMON, 'bau_common.py differs from the record pin'
    src = raw.decode('utf-8')
    old1 = "if str(_DEPS) not in sys.path:\n    sys.path.insert(0, str(_DEPS))\n"
    new1 = "pass  # referee: _deps NOT put on sys.path\n"
    old2 = "RESULTS = SR / 'results'\n"
    new2 = "RESULTS = pathlib.Path(%r)  # referee: dummy, never written\n" % str(DUMMY)
    assert src.count(old1) == 1 and src.count(old2) == 1
    src = src.replace(old1, new1).replace(old2, new2)
    mod = types.ModuleType('bau_common')
    mod.__file__ = str(src_path)
    sys.modules['bau_common'] = mod
    exec(compile(src, str(src_path), 'exec'), mod.__dict__)
    return mod


def _load(name):
    path = SCRIPTS / (name + '.py')
    assert sha(path) == PIN[name + '.py'], name
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


B = _load_bau_common()
R = _load('bau_run')
S = _load('bau_sign_common')
D = _load('bau_delta_common')
np = B.np
mp = B.mp
assert '_deps' not in np.__file__ and '_deps' not in B.scipy.__file__ and '_deps' not in mp.__file__
assert not any('_deps' in p for p in sys.path)

# ---- the record at k = 1 (captured before any change) ----------------------------------------------------------------
REC = dict(IN=dict(B.IN), M_WR=B.M_WR, G_R=B.G_R, T_G=B.T_G, H1=B.HISTORIES['H1'], H2=B.HISTORIES['H2'],
           M_DELTA=B.M_DELTA, TAIL_M=B.TAIL_M, VT_LO=B.VT_LO, VT_HI=B.VT_HI, MD_LO=S.MD_LO, MD_HI=S.MD_HI,
           LAMBDA_U=S.LAMBDA_U, MBAR_PL=S.MBAR_PL)
MR = REC['IN']['mR']            # 4.5179895e13 GeV (the record's m_R = M_WR at k = 1)
W0 = REC['IN']['w']
CAP0 = REC['IN']['cap']
GR = math.sqrt(2.0) * MR / W0   # record's g_R (0.540761)
# the window's M_3 cap (GL-N R2, M_N = f M_WR / g_R, f_max = 0.5681 on W1's grid, g_R = W1's 0.540755)
F_MAX_W1 = 0.5681
GR_W1 = 0.540755


def m3max(k, fmax=F_MAX_W1):
    return fmax * k * MR / GR_W1


class Frame:
    """M_WR = k m_R.  band: 'abs' (M_Delta bracket {m_R/3, m_R, 3 m_R}, P_F window [m_R/3, 3 m_R]) or 'mov' (both x k).
    tail: 'mov' (M_i > M_WR/3) or 'lit' (M_i > m_R/3).  cap: None (the record's f_max w = k CAP0) or a number (GeV).
    lam: None (Lambda_beta in [Lambda, Mbar_Pl], the record) or (lo, hi) in GeV.  Use as a context manager."""

    def __init__(self, k, band='abs', tail='mov', cap=None, lam=None, chart=True):
        self.k, self.band, self.tail, self.cap, self.lam, self.chart = float(k), band, tail, cap, lam, chart

    def __enter__(self):
        k = self.k
        mwr = k * MR
        w = k * W0
        B.IN['w'] = w
        B.IN['cap'] = k * CAP0 if self.cap is None else float(self.cap)
        B.M_WR = mwr
        B.G_R = math.sqrt(2.0) * mwr / w
        tg = mwr / 13.0
        B.T_G = tg
        B.HISTORIES['H1'] = dict(T_starts=(tg / B.T_G_BAND, tg, tg * B.T_G_BAND), T_c=tg, init='thermal')
        md = MR * (k if self.band == 'mov' else 1.0)
        B.M_DELTA = (md / 3.0, md, 3.0 * md)
        B.IN['mR'] = md
        S.MD_LO, S.MD_HI = md / 3.0, 3.0 * md
        B.TAIL_M = (mwr if self.tail == 'mov' else MR) / 3.0
        if self.chart:
            B.VT_LO = REC['VT_LO'] + math.log10(k)
            B.VT_HI = REC['VT_HI'] + math.log10(k)
        if self.lam is not None:
            S.LAMBDA_U, S.MBAR_PL = float(self.lam[0]), float(self.lam[1])
        return self

    def __exit__(self, *a):
        restore()
        return False


def restore():
    B.IN.clear()
    B.IN.update(REC['IN'])
    B.M_WR, B.G_R, B.T_G = REC['M_WR'], REC['G_R'], REC['T_G']
    B.HISTORIES['H1'] = REC['H1']
    B.M_DELTA, B.TAIL_M = REC['M_DELTA'], REC['TAIL_M']
    B.VT_LO, B.VT_HI = REC['VT_LO'], REC['VT_HI']
    S.MD_LO, S.MD_HI = REC['MD_LO'], REC['MD_HI']
    S.LAMBDA_U, S.MBAR_PL = REC['LAMBDA_U'], REC['MBAR_PL']


def is_record():
    return (B.IN == REC['IN'] and B.M_WR == REC['M_WR'] and B.G_R == REC['G_R'] and B.T_G == REC['T_G']
            and B.HISTORIES['H1'] is REC['H1'] and B.M_DELTA == REC['M_DELTA'] and B.TAIL_M == REC['TAIL_M']
            and B.VT_LO == REC['VT_LO'] and B.VT_HI == REC['VT_HI'] and S.MD_LO == REC['MD_LO']
            and S.MD_HI == REC['MD_HI'] and S.LAMBDA_U == REC['LAMBDA_U'] and S.MBAR_PL == REC['MBAR_PL'])


# ---- points ----------------------------------------------------------------------------------------------------------
def num(e):
    e = dict(e)
    for kk, v in list(e.items()):
        if isinstance(v, str) and v in ('inf', '-inf', 'nan'):
            e[kk] = float(v)
    return e


def vt_signed(e):
    return e['sgn'] * e['avt']


def bits_from_cls(c):
    c = int(c) % 8
    return ((c >> 2) & 1, (c >> 1) & 1, c & 1)


def light(e):
    """mhat (GeV, at m_R), V_L, U, light masses (eV) from the physical parameters of a point (normal ordering)."""
    P = B.OSC['NO']
    mh, U, m = B.mhat_batch('NO', np.array([e['ml']]), np.array([e['rho']]), np.array([e['sigma']]),
                            np.array([e['s23']]), np.array([e['delta']]), P, B.IN['eta'])
    V = B.ckm() @ B.phase_diag(np.array([e['rhoL']]), np.array([e['sigmaL']]))
    return mh[0], V[0], U[0], m[0]


def evaluate(e, vt, history, with_pf=True):
    """The record's exact evaluator (exact_from_mhat, every configuration) at the current frame, at the physical point
    e with the given real vt (GeV); P_F record from reconstruct_mp and S.pf_record at the same frame."""
    mh, V, U, m = light(e)
    bits = tuple(e['bits']) if 'bits' in e else bits_from_cls(e['cls'])
    spec = ('fixed', vt)
    out = B.exact_from_mhat(mh, V, B.IN['MD'], spec, bits, history, True)
    out['vt_real'] = float(np.real(complex(out['vt'])))
    out['Sigma'] = float(np.sum(m))
    out['ml'] = float(e['ml'])
    if with_pf and out.get('exists') and out.get('accepted'):
        G, ok, vtu, cm = B.reconstruct_mp(mh, V, B.IN['MD'], spec, B.IN['w'], bits)
        Gd = np.array([[complex(G[i, j]) for j in range(3)] for i in range(3)])
        out['pf'] = S.pf_record(vtu, Gd, V, B.IN['MD'])
        out['G'] = Gd
        out['V'] = V
        out['mh'] = mh
    return out


def strict(o):
    if not o.get('accepted'):
        return False
    p, g = B.passes(o)
    return bool(p and g)


def conditions(o, k, fmax=F_MAX_W1):
    """Every admission condition, separately."""
    pf = o.get('pf') or {}
    M = o.get('M') or [math.nan] * 3
    win = pf.get('window_abs_vt') or (math.nan, math.nan)
    return dict(accepted=bool(o.get('accepted')), R_lo=o.get('R_lo'), R_core_lo=o.get('R_core_lo'),
                R_ok=bool(o.get('accepted') and o['R_lo'] >= B.R_THR), core_ok=bool(o.get('accepted') and
                                                                                  o['R_core_lo'] >= B.R_THR / 2),
                not_DL2=(not o.get('DL2')) if o.get('accepted') else None, DL2_max=o.get('DL2_max'),
                hier=o.get('hierarchical'), Delta=o.get('Delta'), strict=strict(o), vt_pos=o.get('vt_real', 0) > 0,
                pf_ok=bool(pf.get('pf_consistent')), pf_verdict=pf.get('verdict'), win=win,
                pf_margin_hi=(win[1] / abs(o['vt_real'])) if pf else math.nan,
                pf_margin_lo=(abs(o['vt_real']) / win[0]) if pf else math.nan,
                tail=o.get('tail'), staged=o.get('staged'), M=M, ratio=M[2] / m3max(k, fmax),
                in_window_cap=bool(M[2] <= m3max(k, fmax)),
                admitted=bool(strict(o) and o.get('vt_real', 0) > 0 and pf.get('pf_consistent')))


def load_job(idx):
    return json.loads((GLNR / 'search_out' / ('job_%02d.json' % idx)).read_text(encoding='utf-8'))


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
