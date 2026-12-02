"""Test GL-JN3: helpers shared by the engine side (gljn3_eng.py, python 3.12 with SR/scripts/_deps), the neutrino
side (gljn3_nu.py, python 3.11 without _deps) and the summary. Standard library only.
Protocol: ../working/GLJN3_PROTOCOL.txt; witness: ../working/GLJN3_FREEZE_WITNESS.txt.
Nothing outside N/gl_joint_nt3_2026-11-11/ is written. Every other folder is a read-only source; the sha256 values
are listed in SOURCES and checked by check_sources() in every decisive job."""
import sys, json, time, hashlib, pathlib
sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent       # N/gl_joint_nt3_2026-11-11/gljn3
NOTE = HERE.parent                                   # N/gl_joint_nt3_2026-11-11
WORK = NOTE / 'working'
PROTO = WORK / 'GLJN3_PROTOCOL.txt'
WITNESS = WORK / 'GLJN3_FREEZE_WITNESS.txt'
MARKER = b'----- marker: everything above this line is frozen -----'
NOTES = NOTE.parent
J1 = NOTES / 'gl_joint_nt_2026-11-10'                # Test GL-JN (read-only)
J2 = NOTES / 'gl_joint_nt2_2026-11-11'               # Test GL-JN2 (read-only)
J2OUT = J2 / 'gljn2' / 'out'
PP = NOTES / 'parity_partner_check_2026-11-11'       # Check PP (read-only)
PPOUT = PP / 'working' / 'out'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
OUT = HERE / 'out'
JOBS = HERE / 'jobs'

# fixed inputs of the test (protocol s.3, s.4)
LB_A = 1.5e15                      # Lambda_b of point A (GeV)
MH_WINDOW = (122.2, 128.2)         # N3: the record's window 125.2 +- 3 GeV
MH_ROOM = (123.2, 127.2)           # N3R (reported): V0-V3 at least 1 GeV inside either edge
MH_TARGET = 125.0                  # S2b's target
MH_TOL = 1.0                       # S2b's acceptance
SAF_BOUNDS = (0.90, 1.10)          # GL-JN's S2b (gljn_s2.py), unchanged
SAF_GRID = (0.99, 1.01, 0.98, 1.02, 0.97, 1.03, 0.95, 1.05, 0.93, 1.07, 0.90, 1.10)
SAF_SLOPE = 400.0                  # GL-HE's slope, GeV per unit of sAF (secant's first step)
T84 = (0.9, 1.1, 0.8, 1.2)
BUDGET_TRIALS = 40
BUDGET_SEC = 5400.0
N6_REL = 0.02
N6_ABS = 0.002
N6_SPLIT = 0.01
MT0, ALS0 = 172.57, 0.1180         # central SM inputs of the record
DMT, DALS = 0.30, 0.0009           # V4-V7
SCALE_X = (0.5, 0.7, 0.85, 1.0, 1.25, 1.5, 2.0)
PAR_TOL = 1e-12                    # the parity control: max |V(P phi) - V(phi)| on the unit sphere at Lambda_b
# seeds of this test (none used by an earlier test: GL-JN 77 / 31337; its referee 20261111, 5150 / 424242;
# GL-JN2 20261147 / 4711147; its referee's own; Check PP 1184125, 20261184, 8486931, 1251271)
PAR_SEED = 31184127                # the parity control's field points
ORDER_NRAND = 24                   # ORDER: 24 random + 11 special + 9 Sigma starts = 44
ORDER_SEED = 20261193
KICK_SEED = 5527193
MIX_SEED = 7719311
FINE_STEPS = (-0.011, -0.005, 0.005, 0.011)          # the sAF interval: extra solves at sAF* + these
FINE_EXTRA = 0.016                 # one more on a side whose window edge is not bracketed
V2_SPREAD_DL = 3e-4                # exact spectra usable iff the fit spreads are below these (about 0.1 GeV each)
V2_SPREAD_DK = 6e-5

# read-only sources: path relative to N/ -> sha256 (hashed before the freeze; listed in the protocol s.11)
SOURCES = {
    # GL-JN2's own list (its gljn2_common.SOURCES), unchanged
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
    # GL-JN2's code (imported read-only) and its stored records (the candidates; the controls)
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
    # Check PP: the stored re-solved K1 record (control C2)
    'parity_partner_check_2026-11-11/working/out/S2_K1_run1.json':
        '7054e915a98af26ad5c96df9d0a180744f463469a31f9ab79779e778a387098e',
}
# code that was COPIED into this folder with changes (not imported): source -> sha256 of the source as copied
COPIED = {
    'parity_partner_check_2026-11-11/working/pp_lib.py': '20004e163e4c9072d7f9d99087f516b3d8d0e131166475ecf2c63611002eab18',
    'parity_partner_check_2026-11-11/working/pp_diag.py':
        '59852442efe1bc728aa61a96ee5aa0606039d2e4be02c5a40f121ef59ca27fbd',
    'parity_partner_check_2026-11-11/working/pp_nu.py': 'c63d2406aafa49ac5a5888e22a15efc2124b46163a98725c67caf3dcfb64a5e7',
    'parity_partner_check_2026-11-11/working/pp_server.py':
        '1995e4db2dc9a9150bbdd5b35af81e099ca1dcf13c1db84b6ba20f501a0afc74',
}
_NU_ONLY = ('glnt', 'gljn_nu', 'gljn2_nu', 'GLJN_FRAME_A', 'GLJN_C_SCALE', 'S3_c1_it1')
ENGINE_SOURCES = tuple(k for k in SOURCES if not any(x in k for x in _NU_ONLY))
NU_SOURCES = tuple(k for k in SOURCES if any(x in k for x in _NU_ONLY)) + (
    'gl_joint_nt_2026-11-10/gljn/gljn_common.py', 'gl_joint_nt2_2026-11-11/gljn2/gljn2_common.py',
    'gl_joint_nt2_2026-11-11/gljn2/out/S1_candidates_run1.json',
    'gl_joint_nt2_2026-11-11/gljn2/out/S2_c1_it1.json')
ALWAYS = ('gljn3/gljn3_common.py',)


def utc():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def sha256_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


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
