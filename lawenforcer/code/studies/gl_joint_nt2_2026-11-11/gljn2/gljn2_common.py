"""Test GL-JN2: helpers shared by the engine side (gljn2_eng.py, python 3.12 with SR/scripts/_deps) and the neutrino
side (gljn2_nu.py, python 3.11 without _deps, as GL-NT's code requires). Standard library only.
Protocol: ../working/GLJN2_PROTOCOL.txt; witness: ../working/GLJN2_FREEZE_WITNESS.txt.
Nothing outside N/gl_joint_nt2_2026-11-11/ is written. GL-JN's folder (J1) and GL's folders are read-only sources;
their sha256 values are listed in SOURCES and checked by check_sources() in every decisive job."""
import sys, json, time, hashlib, pathlib
sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent       # N/gl_joint_nt2_2026-11-11/gljn2
NOTE = HERE.parent                                   # N/gl_joint_nt2_2026-11-11
WORK = NOTE / 'working'
PROTO = WORK / 'GLJN2_PROTOCOL.txt'
WITNESS = WORK / 'GLJN2_FREEZE_WITNESS.txt'
MARKER = b'----- marker: everything above this line is frozen -----'
NOTES = NOTE.parent
J1 = NOTES / 'gl_joint_nt_2026-11-10'                # Test GL-JN (read-only)
J1OUT = J1 / 'gljn' / 'out'
REF = J1 / 'working' / 'referee_gljn'                # GL-JN's referee code (read-only)
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
OUT = HERE / 'out'
JOBS = HERE / 'jobs'

# fixed inputs of the test (protocol s.3, s.4)
LB_A = 1.5e15                      # Lambda_b of point A (GeV)
T_F3 = 0.40                        # the candidate rule's target: A's own Majorana coupling
F3_RANGE = (0.20, 0.5682)          # the range in which K3 and K4 are allowed, and the pool condition of NEUTRINO
BR_K4 = 1e-2                       # K4: the nearest fit with a branching ratio below this
MH_WINDOW = (122.2, 128.2)         # N3: the record's window 125.2 +- 3 GeV
MH_ROOM = (123.2, 127.2)           # N3R: V0-V3 at least 1 GeV inside either edge
N6_REL = 0.02
N6_ABS = 0.002
N6_SPLIT = 0.01
MT0, ALS0 = 172.57, 0.1180         # central SM inputs of the record
DMT, DALS = 0.30, 0.0009           # V4-V7
ORDER_NRAND = 24                   # ORDER: 24 random + 11 special + 9 Sigma starts = 44
ORDER_SEED = 20261147              # this test's seed (GL-JN: 77; its referee: 20261111 and 5150)
KICK_SEED = 4711147                # kicked starts (GL-JN: 31337; its referee: 424242)
SCALE_X = (0.5, 0.7, 0.85, 1.0, 1.25, 1.5, 2.0)      # the matching-scale tables (the referee's grid of job j06)

# read-only sources: path relative to N/ -> sha256 (hashed before the freeze; listed in the protocol s.10)
SOURCES = {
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
    'gl_joint_nt_2026-11-10/gljn/out/S1_candidates_run1.json':
        '570a1015c1a335807714318766e5e7ed7113e654227fa30214222b631f5f2515',
    'gl_joint_nt_2026-11-10/gljn/out/S1_candidates_run2.json':
        '0105488883775cc6d47e1b85a1c1806c20e1a9407b1ead1df0f521dfdd1f0a15',
    'gl_joint_nt_2026-11-10/gljn/out/S2_c5_it0.json': '528313a4a3420f3d33229cb3dba5e8872ef7950e5b9d545e9d9f185b162af179',
    'gl_joint_nt_2026-11-10/gljn/out/S3_c5_it0.json': 'd9e4bd7d69471f643af65baaab345044a46634f2f9a419f8fd79014b0d50bfdb',
    'gl_joint_nt_2026-11-10/gljn/out/S2_c1_it1.json': '9e19d5d168c314a4074d5517c1e3b7d15f8feacce5609ef132f98022210c7c6f',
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
}
ENGINE_SOURCES = tuple(k for k in SOURCES if 'glnt' not in k and 'gljn_nu' not in k)
NU_SOURCES = tuple(k for k in SOURCES if k.startswith('gl_joint_nt_2026-11-10') and 'ref_lib' not in k
                   and 'gljn_eng' not in k and 'gljn_s2' not in k) + tuple(k for k in SOURCES if 'glnt' in k)


def utc():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def sha256_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def check_sources(which=None):
    """every read-only source named in which (default: all) has the sha256 listed in SOURCES; else abort."""
    bad = []
    for k in (SOURCES if which is None else which):
        s = sha256_file(NOTES / k)
        if s != SOURCES[k]:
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
    (paths relative to the test's folder, e.g. 'gljn2/gljn2_eng.py') must have the sha256 that the witness lists
    for it, and the read-only sources must be unchanged."""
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


ALWAYS = ('gljn2/gljn2_common.py',)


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
