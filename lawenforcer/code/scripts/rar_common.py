"""rar_common.py -- start-up helpers for the frozen protocol RESULTS_2026-09-26_reading_A_lorentzian_repair.md
(reading A's Lorentzian repair: Q1 classification of eight finite data, Q2 the repaired reading (J-, gamma_F)).

startup(script_file, imports) recomputes the sha256 of the protocol's frozen prefix (up to and including the marker
line) and aborts on mismatch; it prints the sha256 of the calling script, of this module and of every named imported
module (engines with a committed hash are checked), and the interpreter and library versions.
"""
import sys, pathlib, hashlib, json, time
HERE = pathlib.Path(__file__).resolve().parent
if str(HERE / '_deps') not in sys.path:
    sys.path.insert(0, str(HERE / '_deps'))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import numpy as np
import scipy

ROOT = HERE.parent
RESULTS = ROOT / 'results'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
PROTOCOL = 'RESULTS_2026-09-26_reading_A_lorentzian_repair.md'
PREFIX_SHA = '8af4bec5cfc50cc651909936bd8454b400862ec0e8338a498f45add17a6b3e73'
ENGINE_SHA = {
    'jl_common.py': '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69',
}


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix_hash(path):
    data = pathlib.Path(path).read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def startup(script_file, imports=()):
    h = prefix_hash(ROOT / PROTOCOL)
    say('protocol', PROTOCOL)
    say('frozen_prefix_sha256 =', h)
    if h != PREFIX_SHA:
        say('ABORT: frozen prefix hash differs from', PREFIX_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    ok = True
    for f in imports:
        s = sha_file(HERE / f)
        exp = ENGINE_SHA.get(f)
        tag = '' if exp is None else (' -> PASS' if s == exp else ' -> FAIL (expected %s)' % exp)
        say('imported_sha256 %s = %s%s' % (f, s, tag))
        ok = ok and (exp is None or s == exp)
    if not ok:
        say('ABORT: an imported engine differs from its committed hash')
        sys.exit(3)
    for f in (script_file, __file__):
        p = pathlib.Path(f).resolve()
        say('source_sha256', p.name, '=', sha_file(p))
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)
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
    (RESULTS / name).write_text(json.dumps(conv(obj), indent=1), encoding='utf-8')
