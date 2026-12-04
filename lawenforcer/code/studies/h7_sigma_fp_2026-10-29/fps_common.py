"""fps_common.py -- start-up helpers for the frozen protocol RESULTS_2026-10-29_testFPS_sigma_fierz_pauli_window.md
(Test FPS: the soldering field's Fierz-Pauli branch). Modelled on scripts/psl_common.py.

startup(script_file, mode) recomputes the sha256 of the protocol's frozen prefix (up to and including the marker text)
and aborts on mismatch; it prints the sha256 of the calling script and of the modules, and the interpreter and library
versions. Output is tee'd to a numbered log: out/fps_run_runN_output.txt for runs of record, dev/ for the development
checks of the control cards (protocol sec. 6).
"""
import sys, pathlib, hashlib, json, time
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent                      # spectral_route_2026-09
DEPS = ROOT / 'scripts' / '_deps'
if str(DEPS) not in sys.path:
    sys.path.insert(0, str(DEPS))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import numpy as np

OUT = HERE / 'out'
DEV = HERE / 'dev'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
PROTOCOL = 'RESULTS_2026-10-29_testFPS_sigma_fierz_pauli_window.md'
PREFIX_SHA = '0dc823f0785e9c8780681e027303eda5d4c2c45588c2059a4f00b63ae64a0b93'
MODULES = ('fps_common.py', 'fps_vacuum.py', 'fps_engine.py', 'fps_run.py')


class Tee:
    def __init__(self, path):
        self.f = open(path, 'w', encoding='utf-8', newline='\n')
        self.stdout = sys.stdout

    def write(self, s):
        self.stdout.write(s)
        self.f.write(s)

    def flush(self):
        self.stdout.flush()
        self.f.flush()


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix_hash(path):
    data = pathlib.Path(path).read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def next_run(folder, stem):
    folder.mkdir(exist_ok=True)
    n = 1
    while (folder / f'{stem}_run{n}_output.txt').exists():
        n += 1
    return n


def startup(script_file, mode):
    """mode 'run' (a run of record, log in out/) or 'dev' (control cards only, log in dev/)."""
    folder = OUT if mode == 'run' else DEV
    stem = 'fps_run' if mode == 'run' else 'fps_dev'
    n = next_run(folder, stem)
    log = folder / f'{stem}_run{n}_output.txt'
    sys.stdout = Tee(log)
    say(f'Test FPS -- {mode} {n} -- log {log.name}')
    h = prefix_hash(ROOT / PROTOCOL)
    say('protocol', PROTOCOL)
    say('frozen_prefix_sha256 =', h)
    if h != PREFIX_SHA:
        say('ABORT: frozen prefix hash differs from', PREFIX_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    for name in MODULES:
        p = HERE / name
        if p.exists():
            say('source_sha256', name, '=', sha_file(p))
    import scipy, mpmath, sympy
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__,
        'mpmath', mpmath.__version__, 'sympy', sympy.__version__)
    say('numpy from', pathlib.Path(np.__file__).parent)
    say('interpreter', sys.executable)
    say('run_started', time.strftime('%Y-%m-%d %H:%M:%S'))
    return n, folder


def save_json(folder, name, obj):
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
        if isinstance(o, float) and (o != o or o in (float('inf'), float('-inf'))):
            return str(o)
        return o
    folder.mkdir(exist_ok=True)
    p = folder / name
    p.write_text(json.dumps(conv(obj), indent=1), encoding='utf-8')
    say('record written:', p.name)
