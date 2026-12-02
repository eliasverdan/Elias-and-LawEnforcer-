"""Check IH: shared constants, inputs and helpers, no engine import (PROTOCOL_IH.txt, frozen 2026-11-24T09:04:01Z, prefix
sha256 47213826...557b8b). The drivers import the earlier checks' code read-only (ld_x / vc_common for Part A, glh_lib
for the SM side)."""
import hashlib
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
OWN_PREFIX = '472138265083ab0baeff2de3ad5fdd94528f921d7daec31932bcf3c615557b8b'
_b = (HERE.parent / 'PROTOCOL_IH.txt').read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == OWN_PREFIX, 'PROTOCOL_IH prefix changed'
assert OWN_PREFIX in (HERE.parent / 'FREEZE_WITNESS_IH.txt').read_text(encoding='utf-8')

LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
VCW = NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'
BVW = NOTES / 'benchmark_check_bv_2026-11-22' / 'working'
GLH = NOTES / 'gl_mechanisms_2026-11-06' / 'glh'
OUT = HERE / 'out'
OUT.mkdir(exist_ok=True)

# ---------------------------------------------------------------- PROTOCOL_IH constants
M_PHI = 1.3494e10                 # GeV, K1's inflaton (GLJN4_REPORT l.152; DISPOSITIONS_VC F1)
H_K1 = M_PHI / 2                  # 6.747e9 GeV, plateau inflaton at the producer threshold
H_CLASS_TOP = 3e11                # GeV, the declared class at BR = 1 (DISPOSITIONS_VC F1)
N_E = 60
B_CRIT = 3 * N_E                  # 180
MT0 = 172.57
ALS0 = 0.1180
MH_OBS = 125.20
X_ALL = (0.5, 1.0, 2.0)
H_PROBE = (0.005, 0.01, 0.02)     # m_R units (s.2.1)
XI_CONF = 1.0 / 6.0
C1_TARGET = dict(K2B=1.2210, K2B_tol=5e-5, m2H2=-0.44208, m2H2_tol=2e-5)   # vc_h_diag_run1_output.txt
C2_REL, C2_ABS, C2_PLANE = 1e-3, 2e-5, 2e-3
H_GRID = (1e7, 1e12, 101)          # GeV, s.2.3
H_LO_FAC = 1e-2                   # h grid from 1e-2 H ...
H_HI_FAC = 0.2                    # ... to 0.2 x m_R
N_H = 4000
DLN = 1e-4
XI_REQ_BRACKET = (None, 0.3)       # lower end: the case's xi_eff
MT_REQ_BRACKET = (168.0, 172.57)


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
    if isinstance(x, complex):
        return [x.real, x.imag]
    if isinstance(x, float) and math.isnan(x):
        return None
    if isinstance(x, float) and math.isinf(x):
        return 'inf' if x > 0 else '-inf'
    return x


def save(path, obj):
    pathlib.Path(path).write_text(json.dumps(clean(obj), indent=1), encoding='utf-8')


# ---------------------------------------------------------------- inputs from Checks LD, VC, BV (read-only)
def ld_matching():
    """the matching cases of s.2.1 / s.2.5 from Check LD's outputs: K, B, lambda at x m_R (and M_h)."""
    bv = {round(float(r['x']), 6): r for r in load(LDW / 'out' / 'ld_bv_r1.json')['scales']}
    bt = {round(float(r['x']), 6): r for r in load(LDW / 'out' / 'ld_btreat.json')['rows']}
    two, one = bv[1.0]['two'], bv[1.0]['one']
    return {
        'two_x1': dict(x=1.0, K=two['K_eff'], B=two['B_eff'], lam=two['lam'], Mh=two['Mh'], src='ld_bv_r1 x=1 two'),
        'one_x1': dict(x=1.0, K=one['K_eff'], B=one['B_eff'], lam=one['lam'], Mh=one['Mh'], src='ld_bv_r1 x=1 one'),
        'b_x0.5': dict(x=0.5, K=bt[0.5]['K'], B=bt[0.5]['B'], lam=bt[0.5]['lam_b'], Mh=bt[0.5]['Mh_b'],
                       src='ld_btreat x=0.5'),
        'b_x2': dict(x=2.0, K=bt[2.0]['K'], B=bt[2.0]['B'], lam=bt[2.0]['lam_b'], Mh=bt[2.0]['Mh_b'],
                     src='ld_btreat x=2'),
        'one_plane': {x: dict(K=bv[x]['one']['K_eff'], B=bv[x]['one']['B_eff']) for x in X_ALL},
    }


def ld_joint(x):
    """Check LD's X joint vacuum and tuning (projection on r1) at x, m_R units."""
    j = load(LDW / 'out' / 'ld_dir.json')['bv'][key(x)]['joint']
    return float(j['s']), float(j['mt2'])


def vc_lambda_I():
    return load(VCW / 'out' / 'vc_h.json')['H4']['Lambda_I']


def xi_tree(K, B):
    return XI_CONF * (1.0 - K / (2.0 * B))
