"""Check IH-R: constants, inputs and helpers, no engine import (PROTOCOL_IHR.txt, frozen 2026-11-24T10:33:30Z, prefix
sha256 b15e53d1...acc31). The drivers import Check IH's code read-only (ih_x for Part A, ih_sm_lib for the SM side)."""
import hashlib
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
OWN_PREFIX = 'b15e53d1a79f2eb41316c76046f50320ca0fa6c687348378a7ee4923cb6acc31'
_b = (HERE.parent / 'PROTOCOL_IHR.txt').read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == OWN_PREFIX, 'PROTOCOL_IHR prefix changed'
assert OWN_PREFIX in (HERE.parent / 'FREEZE_WITNESS_IHR.txt').read_text(encoding='utf-8')

IHW = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
OUT = HERE / 'out'
OUT.mkdir(exist_ok=True)
K_ALL = (0.5, 1.0, 2.0)
H_K1 = 1.3494e10 / 2
LAM_BRACKET = 0.004               # s.2.4: M_h,req bisection on lambda(mu_m) +- 0.004
C3_REL, C3_ABS = 1e-3, 2e-5
WAY_I = dict(Mt_lo=dict(Mt=172.28), Mt_hi=dict(Mt=172.86), als_lo=dict(als=0.1171), als_hi=dict(als=0.1189))
Q3_RANGES = {0.5: (-0.035, -0.020), 1.0: (-0.015, -0.008), 2.0: (-0.004, -0.001)}


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def file_sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def provenance(*paths):
    return {pathlib.Path(p).name: file_sha(p) for p in paths}


def key(x):
    return f'{float(x):g}'


def clean(x):
    import numpy as np
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        x = float(x)
    if isinstance(x, float) and math.isnan(x):
        return None
    if isinstance(x, float) and math.isinf(x):
        return 'inf' if x > 0 else '-inf'
    return x


def save(path, obj):
    pathlib.Path(path).write_text(json.dumps(clean(obj), indent=1), encoding='utf-8')


def ri_F(k):
    """Check LD's RG-improved matching along r1 at k (out/ld_ri_k<k>.json, block 'F')."""
    F = load(LDW / 'out' / f'ld_ri_k{k:g}.json')['F']
    return dict(tau=float(F['tau']), x=math.exp(float(F['tau'])), lam=float(F['lam']), Mh=float(F['Mh']),
                K=float(F['K']), B=float(F['B']), K2B=float(F['K']) / (2 * float(F['B'])), s0=float(F['s0']),
                mt2=float(F['mt2']))


def ri_point(k):
    """Check LD's RI point at k (ld_dir.json 'ri'): x = e^tau_vac (Check RI's stored two-loop value), s0, m_t^2."""
    e = load(LDW / 'out' / 'ld_dir.json')['ri'][key(k)]
    return dict(x=float(e['x']), tau_vac=float(e['tau_vac']), s0=float(e['s0']), mt2=float(e['mt2']))
