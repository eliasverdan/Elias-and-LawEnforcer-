"""Test GL-JN: helpers shared by the engine side (gljn_eng.py, python 3.12 with SR/scripts/_deps) and the neutrino
side (gljn_nu.py, python 3.11 without _deps, as GL-NT's code requires). Standard library only.
Protocol: ../working/GLJN_PROTOCOL.txt; witness: ../working/GLJN_FREEZE_WITNESS.txt."""
import sys, json, time, hashlib, pathlib
sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent
NOTE = HERE.parent                                   # N/gl_joint_nt_2026-11-10
WORK = NOTE / 'working'
PROTO = WORK / 'GLJN_PROTOCOL.txt'
WITNESS = WORK / 'GLJN_FREEZE_WITNESS.txt'
MARKER = b'----- marker: everything above this line is frozen -----'
GLMF = NOTE.parent / 'gl_mechanisms_2026-11-06'
OUT = HERE / 'out'

# point A (GL-HE out/A.json; GL-J0's control gj/control_run1_output.txt), fixed inputs of the test
LB_A = 1.5e15                      # Lambda_b of point A (GeV)
MH_WINDOW = (122.0, 128.0)         # N3 (the brief's window; GL-HE's own C4 window is 122.2-128.2, also reported)
N6_REL = 0.02                      # N6: relative tolerance for couplings above N6_SPLIT
N6_ABS = 0.002                     # N6: absolute tolerance for couplings at or below N6_SPLIT
N6_SPLIT = 0.01


def utc():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def sha256_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix_hash(path=PROTO):
    data = pathlib.Path(path).read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest(), n


def assert_frozen(pins=()):
    """Decisive jobs call this first: the protocol prefix hash must be in the witness, and every file named in pins
    (paths relative to the test's folder, e.g. 'gljn/gljn_eng.py') and every file of ALWAYS must have the sha256 that
    the witness lists for it."""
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
    return h


ALWAYS = ('working/GLJN_FRAME_A.json', 'working/GLJN_C_SCALE.txt')


def n6_ok(f_used, f_need):
    """N6 for one coupling: |f_used - f_need| <= 2 % of f_need if f_need > 0.01, else <= 0.002 absolute."""
    if f_need > N6_SPLIT:
        return abs(f_used - f_need) <= N6_REL * f_need
    return abs(f_used - f_need) <= N6_ABS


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
    p.write_text(json.dumps(clean(obj), indent=1), encoding='utf-8', newline='\n')
    return p
