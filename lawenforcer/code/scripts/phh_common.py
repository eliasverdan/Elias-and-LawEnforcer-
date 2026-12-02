"""phh_common.py -- start-up helpers for the frozen protocol RESULTS_2026-09-27_physical_hierarchy_hessian.md
(the Majorana Hessian at the physical hierarchy; the CCvS tension).

startup(script_file) recomputes the sha256 of the protocol's frozen prefix (up to and including the marker text) and
aborts on mismatch; it prints the sha256 of the calling script and of this module, and the interpreter and library
versions. No corpus engine is imported by this protocol.
"""
import sys, pathlib, hashlib, json, time
HERE = pathlib.Path(__file__).resolve().parent
if str(HERE / '_deps') not in sys.path:
    sys.path.insert(0, str(HERE / '_deps'))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import numpy as np

ROOT = HERE.parent
RESULTS = ROOT / 'results'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
PROTOCOL = 'RESULTS_2026-09-27_physical_hierarchy_hessian.md'
PREFIX_SHA = '638e65049022bba5d8ed8583c0ca9e6235a7e4d71cab0fa1b31555c5e9a082c9'


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix_hash(path):
    data = pathlib.Path(path).read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def startup(script_file):
    h = prefix_hash(ROOT / PROTOCOL)
    say('protocol', PROTOCOL)
    say('frozen_prefix_sha256 =', h)
    if h != PREFIX_SHA:
        say('ABORT: frozen prefix hash differs from', PREFIX_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    for f in (script_file, __file__):
        p = pathlib.Path(f).resolve()
        say('source_sha256', p.name, '=', sha_file(p))
    say('python', sys.version.split()[0], 'numpy', np.__version__)
    say('interpreter', sys.executable)
    say('run_started', time.strftime('%Y-%m-%d %H:%M:%S'))


def save_json(name, obj):
    def conv(o):
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, complex):
            return [o.real, o.imag]
        if isinstance(o, np.ndarray):
            return conv(o.tolist())
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        return o
    RESULTS.mkdir(exist_ok=True)
    p = RESULTS / name
    p.write_text(json.dumps(conv(obj), indent=1), encoding='utf-8')
    say('record written:', p.name)
