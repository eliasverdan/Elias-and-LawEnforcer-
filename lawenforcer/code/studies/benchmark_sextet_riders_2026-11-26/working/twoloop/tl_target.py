"""Test TL: the retargeting shim (PROTOCOL_TL s.2.1). Import FIRST in every driver. TL_POINT in {K1rec, K1p191, H_b, H_a2}.
Builds R with Test BS's bs_eng.make_R(mode) and makes the record's checks' libraries (bv_common, ri_common, vc_common;
imported read-only from their folders) build on it and on the point's boundary, f_in and Lambda_b. This process only."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import sys, json, pathlib, hashlib, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
BSW = NOTES / 'benchmark_sextet_bs_2026-11-25' / 'working'
J4OUT = NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out'
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
POINT = os.environ.get('TL_POINT', '')
assert POINT in ('K1rec', 'K1p191', 'H_b', 'H_a2'), 'set TL_POINT'
os.environ['VC_CACHE'] = str(HERE / f'cache_{POINT}')
(HERE / f'cache_{POINT}').mkdir(exist_ok=True)

_b = (HERE / 'PROTOCOL_TL.txt').read_bytes()
_M = b'----- marker: everything above this line is frozen -----'
PREFIX = hashlib.sha256(_b[:_b.index(_M)]).hexdigest()
assert PREFIX in (HERE / 'FREEZE_TL.txt').read_text(encoding='utf-8'), 'PROTOCOL_TL prefix changed'

sys.path.insert(0, str(BSW))
_t0 = time.time()
import bs_eng as BE          # noqa: E402 (Test BS, read-only; puts the record's engine folders on sys.path)
HE = BE.HE; E4 = BE.E4; C4 = BE.C4; EN = BE.EN

MODE = {'K1rec': 'record', 'K1p191': 'patched191', 'H_b': 'bsx', 'H_a2': 'bsx'}[POINT]
if POINT.startswith('K1'):
    _d = json.loads((J4OUT / 'S2_c1_it1.json').read_text(encoding='utf-8'))
    PT = dict(final_boundary=_d['final_boundary'], f_in=_d['f_in'])
    LB = 1.5e15
    MARGIN = json.loads((J4OUT / 'M_c1_it1.json').read_text(encoding='utf-8'))
else:
    _d = json.loads((BSW / 'out' / f'S2H_{POINT}.json').read_text(encoding='utf-8'))
    PT = dict(final_boundary=_d['s2']['final_boundary'], f_in=_d['f_in'])
    LB = float(_d['Lb'])
    MARGIN = json.loads((BSW / 'out' / f'M2H_{POINT}.json').read_text(encoding='utf-8'))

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
    return st


EN.restore_setting = _restore
HE.LB = LB


def info():
    return dict(point=POINT, mode=MODE, Lb=LB, K=int(R.S.K), n=int(R.C.n), load_sec=LOAD_SEC, protocol_prefix=PREFIX,
                f_in=PT['f_in'])


def tag():
    return POINT


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


print(f'[tl_target] point {POINT} mode {MODE} Lambda_b {LB:.10e} K {R.S.K} n {R.C.n} load {LOAD_SEC} s', flush=True)
