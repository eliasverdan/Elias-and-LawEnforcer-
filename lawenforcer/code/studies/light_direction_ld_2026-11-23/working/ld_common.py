"""Check LD: shared constants and helpers, no engine import (PROTOCOL_LD.txt, frozen 2026-11-23T20:01:13Z, prefix sha256
3aab84a0...efe47). Each driver imports one of the earlier checks' engines (bv_common, ri_common or vc_common) read-only."""
import hashlib
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
OWN_PREFIX = '3aab84a095aa4b454f524b1dde00b630ca974110a935e958fc0a87a715eefe47'
_b = (HERE.parent / 'PROTOCOL_LD.txt').read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == OWN_PREFIX, 'PROTOCOL_LD prefix changed'
assert OWN_PREFIX in (HERE.parent / 'FREEZE_WITNESS_LD.txt').read_text(encoding='utf-8')

BVW = NOTES / 'benchmark_check_bv_2026-11-22' / 'working'
RIW = NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working'
VCW = NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'
OUT = HERE / 'out'
OUT.mkdir(exist_ok=True)
WINDOW = (122.2, 128.2)
BV_X = (0.5, 1.0, 2.0)
RI_K = (0.5, 1.0, 2.0)
# LD-C2's targets (Check VC, working/vc_c3_diag_run1_output.txt): lowest doublet level (m_R^2) and r's weight in it
VC_C3 = {0.5: (-2.2288e-03, 0.9968), 1.0: (-1.5114e-03, 0.9973), 2.0: (-1.8645e-02, 0.9709)}
VC_VALLEY_X1 = -0.009788          # Q2: Check VC's referee valley quartic after the correct tuning (x = 1, H)


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def file_sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def provenance(*paths):
    return {pathlib.Path(p).name: file_sha(p) for p in paths}


def key(x):
    return f'{float(x):g}'


def bv_rows():
    return {round(float(r['x']), 6): r for r in load(BVW / 'out' / 'bv_run_K1.json')['scales']}


def bv_btreat():
    return load(BVW / 'out' / 'bv_btreat_K1.json')


def ri_stored(k):
    return load(RIW / 'out' / f'ri_run_k{k:g}.json')


def ri_referee(k):
    return load(RIW / 'referee_ri' / 'out' / f'ref_ri_dir_k{k:g}.json')


def in_window(m):
    return m is not None and WINDOW[0] <= m <= WINDOW[1]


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
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return None
    return x


def save(path, obj):
    pathlib.Path(path).write_text(json.dumps(clean(obj), indent=1), encoding='utf-8')
