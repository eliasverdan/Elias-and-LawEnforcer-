"""Test SP: the retargeting shim, imported FIRST by the riders' two-loop drivers (copied verbatim into this folder).
Same patches as the riders' twoloop/tl_target.py (PROTOCOL_TL s.2.1), with one change: the point set is Test SP's
(sp_common.POINTS): Test WR's stored points (boundary rebuilt by wr_lib.boundary from WR's stored (a, y, s, t84)),
'Hb' = H_b through the same path (the control). Engine bs_eng.make_R('bsx') (stored m_x fit), Lambda_b = H_b's,
f_in = K1's (as Test WR held them). Outputs (drivers' T.OUT) go to ../out/tl/. This process only."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import sys, json, pathlib, hashlib, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[3]   # referee: one level deeper
sys.path.insert(0, str(HERE.parents[1]))   # referee: working/ for sp_common
import sp_common as SC        # noqa: E402
BSW = SC.BSW
OUT = HERE / 'out'; OUT.mkdir(parents=True, exist_ok=True)   # referee
POINT = os.environ.get('TL_POINT', '')
assert POINT in SC.POINTS, 'set TL_POINT to a Test SP point'
os.environ['VC_CACHE'] = str(HERE / 'cache' / f'tl_{POINT}')
(HERE / 'cache' / f'tl_{POINT}').mkdir(parents=True, exist_ok=True)   # referee: fresh cache
PREFIX = SC.prefix()
assert PREFIX != 'MISMATCH', 'PROTOCOL_SP changed after the freeze'

sys.path.insert(0, str(BSW))
_t0 = time.time()
import bs_eng as BE          # noqa: E402 (Test BS, read-only)
HE = BE.HE; E4 = BE.E4; C4 = BE.C4; EN = BE.EN
MODE = 'bsx'
PT, LB, MARGIN, SPEC, XSOL, WR = SC.point_inputs(POINT)
R = BE.make_R(MODE)
LOAD_SEC = round(time.time() - _t0, 1)

_orig_make_HR = HE.make_HR


def _make_HR(key='191', *a, **k):
    return R


HE.make_HR = _make_HR
_orig_load = C4.load


def _load(p, *a, **k):
    pp = pathlib.Path(p)
    if pp.name == 'S2_c1_it1.json':
        return json.loads(json.dumps(PT))
    if pp.name == 'M_c1_it1.json':
        return json.loads(json.dumps(MARGIN))
    return _orig_load(p, *a, **k)


C4.load = _load
_orig_restore = EN.restore_setting


def _restore():
    st = _orig_restore()
    HE.LB = LB
    HE.LN = 1.0
    return st


EN.restore_setting = _restore
HE.LB = LB
HE.LN = 1.0


def info():
    return dict(point=POINT, spec=list(SPEC), x=list(XSOL), mode=MODE, Lb=LB, K=int(R.S.K), n=int(R.C.n),
                load_sec=LOAD_SEC, protocol_prefix=PREFIX, f_in=PT['f_in'], wr=WR)


def tag():
    return POINT


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


print(f'[tl_target SP] point {POINT} spec {SPEC} mode {MODE} Lambda_b {LB:.10e} K {R.S.K} n {R.C.n} load {LOAD_SEC} s',
      flush=True)
