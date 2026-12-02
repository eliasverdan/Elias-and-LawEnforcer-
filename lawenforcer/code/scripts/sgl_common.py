"""sgl_common.py -- start-up helpers for the frozen protocol RESULTS_2026-09-27_sigma2_gauss_lead.md
(the sigma_2 lead: can a Gauss block supply Reading A's Li term?).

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
PROTOCOL = 'RESULTS_2026-09-27_sigma2_gauss_lead.md'
PREFIX_SHA = '0d80a32259eabbb9966575acc1436c22d8498a4cf8d5dff8fef7564934d010f5'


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
