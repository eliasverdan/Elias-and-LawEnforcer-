"""Test GL-JN4: helpers shared by the engine side (gljn4_eng.py, gljn4_rule.py, gljn4_extra.py; python 3.12 with
SR/scripts/_deps), the neutrino side (gljn4_nu.py, python 3.11 without _deps) and the summary. Standard library only.
After GL-JN3's gljn3_common.py (N/gl_joint_nt3_2026-11-11/gljn3/, sha256 3fc99792...f575), with this test's paths,
constants, seeds and source list.
Protocol: ../working/GLJN4_PROTOCOL.txt; witness: ../working/GLJN4_FREEZE_WITNESS.txt.
Nothing outside N/gl_joint_nt4_2026-11-11/ is written. Every other folder is a read-only source; the sha256 values
are listed in SOURCES and checked by check_sources() in every decisive job."""
import sys, json, time, hashlib, pathlib
sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent       # N/gl_joint_nt4_2026-11-11/gljn4
NOTE = HERE.parent                                   # N/gl_joint_nt4_2026-11-11
WORK = NOTE / 'working'
PROTO = WORK / 'GLJN4_PROTOCOL.txt'
WITNESS = WORK / 'GLJN4_FREEZE_WITNESS.txt'
MARKER = b'----- marker: everything above this line is frozen -----'
NOTES = NOTE.parent
J1 = NOTES / 'gl_joint_nt_2026-11-10'                # Test GL-JN (read-only)
J2 = NOTES / 'gl_joint_nt2_2026-11-11'               # Test GL-JN2 (read-only)
J2OUT = J2 / 'gljn2' / 'out'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'               # Test GL-JN3 (read-only)
J3OUT = J3 / 'gljn3' / 'out'
J3REF = J3 / 'working' / 'referee_gljn3'             # its referee's folder (read-only)
PP = NOTES / 'parity_partner_check_2026-11-11'       # Check PP (read-only)
PPOUT = PP / 'working' / 'out'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
OUT = HERE / 'out'
JOBS = HERE / 'jobs'

# fixed inputs of the test (protocol s.3, s.4)
LB_A = 1.5e15                      # Lambda_b of point A (GeV)
SRC = (84, 85, 86, 93)             # the four PQ-charged entries of point A
PART = (125, 127, 128, 136)        # their parity partners
EPSJ = 1e-3                        # GL-HE's finite-difference step of the response (glhe_run.py, EPSJ)
RULE_RES_TOL = 1e-6                # the rule fails if |J' b' - E_R6| / |E_R6| exceeds this, or rank J' < 4
RULE_RANK_TOL = 1e-8               # singular values above this fraction of the largest count (GL-HE's)
MH_WINDOW = (122.2, 128.2)         # N3: the record's window 125.2 +- 3 GeV
MH_ROOM = (123.2, 127.2)           # N3R (reported): V0-V3 at least 1 GeV inside either edge
MH_TARGET = 125.0                  # S2c's target
MH_TOL = 1.0                       # S2c's acceptance
T84_BOUNDS = (0.5, 2.0)            # S2c: the factor t on the b84 component of the direction (partner tied)
T84_SLOPE = 18.0                   # GeV per unit of t: the secant's first step (from the referee's post-hoc points)
T84_GRID = (0.9, 1.1, 0.8, 1.2, 0.7, 1.35, 0.6, 1.5, 0.5, 1.75, 2.0)
BUDGET_TRIALS = 40
BUDGET_SEC = 5400.0
N6_REL = 0.02
N6_ABS = 0.002
N6_SPLIT = 0.01
MT0, ALS0 = 172.57, 0.1180         # central SM inputs of the record
DMT, DALS = 0.30, 0.0009           # V4-V7
SCALE_X = (0.5, 0.7, 0.85, 1.0, 1.25, 1.5, 2.0)
PAR_TOL = 1e-12                    # the parity control: max |V(P phi) - V(phi)| on the unit sphere at Lambda_b
# seeds of this test (none used before: GL-JN 77 / 31337; its referee 20261111, 5150 / 424242; GL-JN2 20261147 /
# 4711147; Check PP 1184125, 20261184, 8486931, 1251271; GL-JN3 31184127, 31185127, 20261193, 5527193, 7719311; its
# referee 60211117, 9311119)
PAR_SEED = 41184131                # the parity control's field points
CTL_SEED = 51184133                # control C4's own points and random tied boundaries
ORDER_NRAND = 24                   # ORDER: 24 random + 11 special + 9 Sigma starts = 44
ORDER_SEED = 20261211
KICK_SEED = 6638207
MIX_SEED = 8820413
UNEQ_SEED = 9931517                # the twelve starts with both triplets non-zero and unequal
N_STARTS = 103                     # 44 + 15 + 5 + 19 + 8 + 12
FINE_T = (0.9, 0.95, 1.05, 1.1)    # how finely the direction must be set: factors on the b84 component
V2_SPREAD_DL = 3e-4                # exact spectra usable iff the fit spreads are below these (about 0.1 GeV each)
V2_SPREAD_DK = 6e-5

# this test's code: every job output carries these hashes (code_hashes()); the witness pins them
CODE = ('gljn4/gljn4_common.py', 'gljn4/gljn4_eng.py', 'gljn4/gljn4_rule.py', 'gljn4/gljn4_extra.py',
        'gljn4/gljn4_nu.py', 'gljn4/gljn4_server.py', 'gljn4/gljn4_summary.py', 'gljn4/gljn4_freeze.py',
        'gljn4/start_worker.ps1', 'gljn4/start_nu.ps1')
# the files whose code produces a control's numbers (the freeze requires every control output to carry these hashes)
ENGINE_CODE = ('gljn4/gljn4_common.py', 'gljn4/gljn4_eng.py', 'gljn4/gljn4_rule.py', 'gljn4/gljn4_extra.py',
               'gljn4/gljn4_server.py')
NU_CODE = ('gljn4/gljn4_common.py', 'gljn4/gljn4_nu.py')

# read-only sources: path relative to N/ -> sha256 (hashed before the freeze; listed in the witness)
SOURCES = {
    # GL-JN3's own list (its gljn3_common.SOURCES), unchanged
    'gl_joint_nt_2026-11-10/gljn/gljn_common.py': '73d9cfe8850fcd2d6225c6d16a777cc745b56fb0c813eb50ef6397ac7a55ec08',
    'gl_joint_nt_2026-11-10/gljn/gljn_eng.py': '4ef4f454c76e64d9a2f16f8aa17e758df72152d130fbea9bb08cc1bf74092af8',
    'gl_joint_nt_2026-11-10/gljn/gljn_s2.py': '2a9258fd33914898291b5901c60f19148acb021cde6690302bc428d1ec1d594f',
    'gl_joint_nt_2026-11-10/gljn/gljn_nu.py': '552efd70ac90f29212b5e9c544c8d9825380b7752edb1f71d97415324890598e',
    'gl_joint_nt_2026-11-10/working/referee_gljn/ref_lib.py':
        '28d19be0fc687a75eb83c2b6606a6d91a7416372e94e39bb0daf76df8e6d44ff',
    'gl_joint_nt_2026-11-10/working/GLJN_FRAME_A.json':
        'd10affb9bbaa5627f844a437cac7cc6aea969c4a274d63a838ed587161c279aa',
    'gl_joint_nt_2026-11-10/working/GLJN_C_SCALE.txt':
        '5717e7c840171019a4eeab5b79a7f894a4986eaff93d04ec5b12c9a189f594bf',
    'gl_mechanisms_2026-11-06/glhe/glhe_lib.py': '457f29a5d7a7314cd1ab2824f9c8d5e2c15e1af0e374dcc2867fe7cbacfdc987',
    'gl_mechanisms_2026-11-06/glhe/out/A.json': '253fc141918439b86f8768a3f7a9c764ee2b6264a3ebe1d90fc04177a5d7725c',
    'gl_mechanisms_2026-11-06/glhe/basis_191.pkl': 'f0eed402c48126d29f622ebfdd2118e4f3ac8299f627405ae4e063b74bcbe4e1',
    'gl_mechanisms_2026-11-06/glhe/m191/gls_fit_sigma.npz':
        '752e6ccdb2713ee1fca9a158142ff80042a9631e90d39fadb25ea426ec12cf91',
    'gl_mechanisms_2026-11-06/glhr/glhr_lib.py': '9a16343e11518b4a145190f75c54b8e4260f4010786132201f9e910fc8987488',
    'gl_mechanisms_2026-11-06/glhs/glhs_lib.py': '858136effeb069b6fbbd81c968f279618c08627b50b19323c355a19ebce9817b',
    'gl_mechanisms_2026-11-06/glh/glh_lib.py': 'd6502562e1a78e05725920558890c18f76636393ac6011a87ba853d8093c5b72',
    'gl_mechanisms_2026-11-06/gls/gls_rg.py': '82a25cbc8aa78aea1616449918d854d8db0d1ad82ed7742ef888275cdec7be08',
    'gl_mechanisms_2026-11-06/gls/gls_model.py': '4080e820fa81a21930a8be58f7fb966e119269bfb3c1dc77f12e11d552c9c4b2',
    'gl_mechanisms_2026-11-06/glw/glw_lib.py': 'cc360b151605363266b1f5c6a50ed628dbf08844781a425e5b64390763db7a77',
    'gl_mechanisms_2026-11-06/glnt/glnt_lib.py': 'a277f3c8e484883fcad76b4e6269db7dab62fe9970e6584e1c8fd63c93892a7e',
    'gl_mechanisms_2026-11-06/glnt/glnt_engine.py': '28160d7de9daf1356af1b54b7ef1f07745dc45b70552572974b8015ffdab5e79',
    'gl_mechanisms_2026-11-06/glnt/glnt_search.py': 'bdd71288d624291dee26d2130cee7429baf898c3a10728c973a4ba783ed702df',
    'gl_mechanisms_2026-11-06/glnt/glnt_fast.py': '31090ed4f5e5ff371b5d3b6e34aa197e2ebc4f66e7f4ea5a5c18a4fb065a1a35',
    'gl_joint_nt2_2026-11-11/gljn2/gljn2_common.py': '03fe828a1272d0bd0798d3fe33807a51b2a8eaf6c2a81e4de617a168b765f017',
    'gl_joint_nt2_2026-11-11/gljn2/gljn2_eng.py': 'e56f65363f0c1822606cf41307ff88943ec3a612381fe1df7ea9c57a1f190602',
    'gl_joint_nt2_2026-11-11/gljn2/gljn2_nu.py': 'ab5b29be2622afd0905c273bed727b484de050b21b9ca49bab26bbab9e2cab09',
    'gl_joint_nt2_2026-11-11/gljn2/out/S1_candidates_run1.json':
        '0b5ccb307cc4d26248f8dc4beead0710a0369cc6a4167a010870eb53e9882c84',
    'gl_joint_nt2_2026-11-11/gljn2/out/S2_c1_it0.json':
        '404b5cc3ad14daab2d187276425924f898c3e1ede0fddebf447a86cf34ac9a5c',
    'gl_joint_nt2_2026-11-11/gljn2/out/S2_c1_it1.json':
        '37e24a1b42eaad6194513e21d38abbe9053622ed40291695b23df3d16f27ba4e',
    'gl_joint_nt2_2026-11-11/gljn2/out/S3_c1_it1.json':
        '38c62963c14ff1fdb21f60706cba732f88101e5df63350a492fb0a4a53c49e59',
    'gl_joint_nt2_2026-11-11/gljn2/out/M_c1_it1.json':
        '5269bac91c68daf3952b508882040d9f6c42102c323953f14a78f54e941a86af',
    'parity_partner_check_2026-11-11/working/out/S2_K1_run1.json':
        '7054e915a98af26ad5c96df9d0a180744f463469a31f9ab79779e778a387098e',
    # new here: the referees' libraries (imported read-only) and the stored records the controls compare with
    'gl_joint_nt2_2026-11-11/working/referee_gljn2/rg2_lib.py':
        '5f96da2bf6243ee6100863ca2babb07a44579d18f46a47e330bee579d82dee4d',
    'gl_joint_nt3_2026-11-11/working/referee_gljn3/rf3_lib.py':
        'd9f214e019ae0f96db7258d1f1f74fb5b98961ed212e6bdb0d83641f49812eaf',
    'gl_joint_nt3_2026-11-11/gljn3/out/S2_c1_it1.json':
        '92cf347d176d63d273a0eacd8242d130582a816706666cd1ca9a531a3d2c2ae7',
    'gl_joint_nt3_2026-11-11/gljn3/out/S3_c1_it1.json':
        '45b0d002945d62df17996e588677f24882a094d2603f95329a04b7d12adc7d72',
    'gl_joint_nt3_2026-11-11/working/referee_gljn3/out/a07_pp_points_run1.json':
        '09f466bfb3b0798730ed9fa1346e66e7576cfcaf8a441fc72df2085dbfd5d0d2',
    'gl_joint_nt3_2026-11-11/working/referee_gljn3/out/a03_flip_run1.json':
        '5c7cdccbdd8a20def9d820eb7205a74c4eb4c462803bca55795a0f6012c92e17',
}
# code that was COPIED into this folder with changes (not imported): source -> sha256 of the source as copied
COPIED = {
    'gl_joint_nt3_2026-11-11/gljn3/gljn3_common.py': '33a2f1e1b6ffd6e7a00daa05a0204277d1db0ba9987ef691e71b4dcf74a437ae',
    'gl_joint_nt3_2026-11-11/gljn3/gljn3_eng.py': 'd3defbdc06bc1439e372a9b6b0d6af031f2e016c8ce643e1d729a0be45eef84e',
    'gl_joint_nt3_2026-11-11/gljn3/gljn3_nu.py': 'a8a65eeb9538500d9fc1db23fbc9bc769403d0d9ab491404786ecb27ea7250e6',
    'gl_joint_nt3_2026-11-11/gljn3/gljn3_server.py': 'a2c6022acf10604b08b9c20a44af6a2e16e2a933c7ef2fad512492bd1bb4ca4e',
    'gl_joint_nt3_2026-11-11/gljn3/gljn3_summary.py':
        '56c81b43e90b4856a350b929fafc2a9c727178f6c0e5a3fc127bf3b576081d1d',
    'gl_joint_nt3_2026-11-11/gljn3/gljn3_freeze.py': 'aa0f56942aa6a0ec4b2a4109d5408c979f606ee5cbde6c1119dc5b97d62a6d98',
    'gl_joint_nt3_2026-11-11/gljn3/start_worker.ps1':
        '0150fb2a42661080e95c07dbbf47aff435e4aeda080751c5c50e51db061411f7',
    'gl_joint_nt3_2026-11-11/gljn3/start_nu.ps1': '764d1bcd2d5263d87a3a2bfb5a1c924afefe25eaccbd370eab3af690b9d669a4',
    'gl_mechanisms_2026-11-06/glhe/glhe_run.py': '3700a8253b1595c9ee1b854f367065a1b2fa89ee0f556d18f07ce3ef12459d21',
}
_NU_ONLY = ('glnt', 'gljn_nu', 'gljn2_nu', 'GLJN_FRAME_A', 'GLJN_C_SCALE', 'S3_c1_it1')
ENGINE_SOURCES = tuple(k for k in SOURCES if not any(x in k for x in _NU_ONLY))
NU_SOURCES = tuple(k for k in SOURCES if any(x in k for x in _NU_ONLY)) + (
    'gl_joint_nt_2026-11-10/gljn/gljn_common.py', 'gl_joint_nt2_2026-11-11/gljn2/gljn2_common.py',
    'gl_joint_nt2_2026-11-11/gljn2/out/S1_candidates_run1.json',
    'gl_joint_nt3_2026-11-11/gljn3/out/S2_c1_it1.json')
ALWAYS = ('gljn4/gljn4_common.py',)


def utc():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def sha256_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def code_hashes():
    """sha256 of this test's code files as they are on disk now (every job output stores it)."""
    return {k: (sha256_file(NOTE / k) if (NOTE / k).exists() else None) for k in CODE}


def check_sources(which=None):
    """every read-only source named in which (default: all, and the copied ones) has the listed sha256; else abort."""
    bad = []
    for k in (SOURCES if which is None else which):
        s = sha256_file(NOTES / k)
        if s != SOURCES[k]:
            bad.append((k, s))
    if which is None:
        for k, v in COPIED.items():
            s = sha256_file(NOTES / k)
            if s != v:
                bad.append((k, s))
    if bad:
        raise SystemExit('ABORT: read-only sources changed: %s' % bad)
    return True


def prefix_hash(path=PROTO):
    if not pathlib.Path(path).exists():
        return None, 0
    data = pathlib.Path(path).read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest(), n


def assert_frozen(pins=(), sources=None):
    """Decisive jobs call this first: the protocol prefix hash must be in the witness, every file named in pins
    (paths relative to the test's folder) must have the sha256 that the witness lists for it, and the read-only
    sources must be unchanged."""
    h, n = prefix_hash()
    if not WITNESS.exists():
        raise SystemExit('ABORT: no freeze witness')
    wit = WITNESS.read_text(encoding='utf-8')
    if n != 1 or h is None or h not in wit:
        raise SystemExit('ABORT: protocol prefix hash %s (marker count %s) not in the witness' % (h, n))
    for name in tuple(pins) + ALWAYS:
        s = sha256_file(NOTE / name)
        if ('%s  %s' % (s, name)) not in wit:
            raise SystemExit('ABORT: %s has sha256 %s, not pinned in the witness' % (name, s))
    check_sources(sources)
    return h


def n6_ok(f_used, f_need):
    """N6 for one coupling: |f_used - f_need| <= 2 % of f_need if f_need > 0.01, else <= 0.002 absolute."""
    if f_need > N6_SPLIT:
        return abs(f_used - f_need) <= N6_REL * f_need
    return abs(f_used - f_need) <= N6_ABS


def in_window(x, w=MH_WINDOW):
    return bool(x is not None and w[0] <= x <= w[1])


def clean(x):
    """json-able copy (numpy scalars and arrays, complex numbers, non-finite floats as strings)."""
    try:
        import numpy as np
    except Exception:                                # pragma: no cover
        np = None
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items() if not str(k).startswith('_')}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if np is not None:
        if isinstance(x, np.ndarray):
            return clean(x.tolist())
        if isinstance(x, np.bool_):
            return bool(x)
        if isinstance(x, np.integer):
            return int(x)
        if isinstance(x, np.floating):
            x = float(x)
        if isinstance(x, np.complexfloating):
            x = complex(x)
    if isinstance(x, complex):
        return [clean(x.real), clean(x.imag)]
    if isinstance(x, float) and (x != x or x in (float('inf'), float('-inf'))):
        return repr(x)
    return x


def dump(path, obj):
    """write json; never overwrites."""
    p = pathlib.Path(path)
    if p.exists():
        raise SystemExit('ABORT: %s exists' % p)
    tmp = p.with_suffix(p.suffix + '.part')
    tmp.write_text(json.dumps(clean(obj), indent=1), encoding='utf-8', newline='\n')
    tmp.rename(p)
    return p


def load(path):
    return json.loads(pathlib.Path(path).read_text(encoding='utf-8'))


def candidates():
    """GL-JN2's two candidates, as stored (K1 = id 1, K2 = id 2)."""
    cs = load(J2OUT / 'S1_candidates_run1.json')['candidates']
    return {int(c['id']): c for c in cs if int(c['id']) in (1, 2)}
