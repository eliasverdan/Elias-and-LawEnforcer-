"""spsf_common.py -- start-up helpers for Test SPS-F (../PROTOCOL.txt, sha256 in ../FREEZE.txt).

startup(script_file) recomputes the sha256 of PROTOCOL.txt and aborts on a mismatch. It prints the sha256 of the calling
script and of the other spsf_*.py modules, and the interpreter and library versions.
"""
import hashlib
import json
import pathlib
import sys
import time

import numpy as np
import scipy

HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'PROTOCOL.txt'
PROTO_SHA = 'af2905e714c31c1a0529b60f268b5a195b3d121027103dffaa030c1da7c730da'
MODULES = ('spsf_common.py', 'spsf_groups.py', 'spsf_engine.py', 'spsf_rge.py')


def say(*a):
    print(*a, flush=True)


def line(tag, ok, detail=''):
    say(f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}")
    return bool(ok)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def startup(script_file):
    h = sha_file(PROTO)
    say('protocol PROTOCOL.txt sha256 =', h)
    if h != PROTO_SHA:
        say('ABORT: PROTOCOL.txt differs from the frozen hash', PROTO_SHA)
        sys.exit(2)
    say('frozen protocol check = PASS')
    names = [pathlib.Path(script_file).name] + [m for m in MODULES if m != pathlib.Path(script_file).name]
    for n in names:
        p = HERE / n
        if p.exists():
            say('source', n, 'sha256 =', sha_file(p))
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)
    say('interpreter', sys.executable)
    say('run started', time.strftime('%Y-%m-%d %H:%M:%S'))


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


def save_json(path, obj):
    pathlib.Path(path).write_text(json.dumps(conv(obj), indent=1), encoding='utf-8')
    say('record written:', pathlib.Path(path).name)
