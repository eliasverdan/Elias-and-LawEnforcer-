"""Test SP: shared definitions (points, paths, the stored Test WR boundaries). Light module: imports nothing heavy at
import time. Nothing outside this folder is written. Rules: ../PROTOCOL_SP.txt."""
import json
import pathlib
import hashlib

HERE = pathlib.Path(__file__).resolve().parent          # .../strip_predictions_sp_2026-11-28/working
SP = HERE.parent
NOTES = SP.parent
WRW = NOTES / 'weight_region_wr_2026-11-27' / 'working'
BSW = NOTES / 'benchmark_sextet_bs_2026-11-25' / 'working'
RIDW = NOTES / 'benchmark_sextet_riders_2026-11-26' / 'working'
OUT = HERE / 'out'
TLOUT = OUT / 'tl'
JOBS = OUT / 'jobs'
LOGS = HERE / 'logs'
CACHE = HERE / 'cache'
MARK = b'----- marker: everything above this line is frozen -----'

# name -> (pF, pS, role, source file). 'Hb' is H_b through the Test WR path (the control); the others are Test WR's
# stored points (out/WR_<name>.json), and the referee's (0.575, 0.575) (referee/REF_f0575_s0575.json).
POINTS = {
    'Hb':          (0.30, 0.90, 'strip (H_b, control)', None),
    'f0300_s1000': (0.30, 1.00, 'strip (tie)', 'out/WR_f0300_s1000.json'),
    'f0200_s1400': (0.20, 1.40, 'strip (corner, thin)', 'out/WR_f0200_s1400.json'),
    'f0330_s1250': (0.33, 1.25, 'strip (upper edge)', 'out/WR_f0330_s1250.json'),
    'f0250_s1000': (0.25, 1.00, 'strip (HB point)', 'out/WR_f0250_s1000.json'),
    'f0200_s1000': (0.20, 1.00, 'strip (lower edge)', 'out/WR_f0200_s1000.json'),
    'f0270_s0900': (0.27, 0.90, 'strip (low-pS tip)', 'out/WR_f0270_s0900.json'),
    'f0250_s1250': (0.25, 1.25, 'strip (interior)', 'out/WR_f0250_s1250.json'),
    'f0330_s1000': (0.33, 1.00, 'strip edge (knife edge, WORKS-FLAGS by 0.044 GeV)', 'out/WR_f0330_s1000.json'),
    'f0230_s0850': (0.23, 0.85, 'contrast (Casimir point, R-FLAGS only)', 'out/WR_f0230_s0850.json'),
    'f0400_s1000': (0.40, 1.00, 'contrast (R-FLAGS only)', 'out/WR_f0400_s1000.json'),
    'f0575_s0575': (0.575, 0.575, 'contrast (diagonal, R-FLAGS only)', 'referee/REF_f0575_s0575.json'),
}
STRIP = [p for p, v in POINTS.items() if v[2].startswith('strip')]
CONTRAST = [p for p, v in POINTS.items() if v[2].startswith('contrast')]


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def wr_json(P):
    """Test WR's stored point (for Hb: WR's CTRL_C1 margin and the stored H_b solve)."""
    if P == 'Hb':
        return None
    return load(WRW / POINTS[P][3])


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix():
    """sha256 of PROTOCOL_SP.txt above the marker if FREEZE_SP.txt holds it, else None (before the freeze)."""
    w = SP / 'FREEZE_SP.txt'; pr = SP / 'PROTOCOL_SP.txt'
    if not (w.exists() and pr.exists()):
        return None
    b = pr.read_bytes()
    if MARK not in b:
        return None
    h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
    return h if h in w.read_text(encoding='utf-8') else 'MISMATCH'


def point_inputs(P):
    """(final_boundary, f_in, Lambda_b, margin) of point P, built exactly as Test WR built it: wr_lib.boundary(spec, x)
    with x = (a, y, s, t84) stored by WR (H_b: WR's X_HB). Imports wr_lib (read-only; it imports bs_eng)."""
    import sys
    sys.path.insert(0, str(WRW))
    import wr_lib as W                                # noqa (Test WR, read-only)
    pF, pS = POINTS[P][0], POINTS[P][1]
    spec = (1.0, pF, pS)
    if P == 'Hb':
        x = W.X_HB
        margin = W.M2H
        wr = dict(k=float(W.HB_FINAL['MWR_over_mR']), Mh_dK1=W.MH_HB, label='WORKS-STANDING (H_b)')
    else:
        d = wr_json(P)
        bd = d['boundary']
        x = (bd['a'], bd['y'], bd['s'], bd['t84'])
        margin = d['margin']
        wr = dict(k=d['k'], Mh_dK1=d['Mh_dK1'], label=d['label'])
    fb = W.boundary(spec, x)
    return dict(final_boundary=json.loads(json.dumps(fb)), f_in=list(W.F_IN)), float(W.LB_B), margin, spec, x, wr
