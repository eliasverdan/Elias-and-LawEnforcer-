"""dt_common.py -- start-up helpers shared by the frozen dynamics tests T1-T4 of 25 September 2026
(FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md).

Every dt script calls startup(__file__, key) first. It recomputes the sha256 of the frozen prefix of its protocol
(up to and including the marker line), prints it and aborts on mismatch; it prints the sha256 of the script, of this
module and of every imported programme module named in `imports`, and the interpreter and library versions.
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

# protocol file and expected frozen-prefix sha256, per test
PROTOS = {
    'T1': ('RESULTS_2026-09-25_T1_topology_check.md',
           'e40a7ece5beb33693345e67b450bb0e70556ac52ac0e0d84a3666491e1aaf2a9'),
    'T2': ('RESULTS_2026-09-25_T2_planck_orientation.md',
           'd8e337c4c5eb04cdd336475a5c2258f7e44203f323846059521af2b0b57b0db6'),
    'T3A': ('RESULTS_2026-09-25_T3A_principles_for_n.md',
            '4e998f611c3783b811f386a5b14f8669c998c17a901ae97a3f6bdcc3fc4759f9'),
    'T4': ('RESULTS_2026-09-25_T4_testM_robustness.md',
           '0f06fc2b004f3172eba23c86c8fa117cab6d9b978cfe9bf12664b430f8674be1'),
    'T3B': ('RESULTS_2026-09-25_T3B_zero_parameter_testM.md',
            '0529cfbb4a74a165af53652c0edcb1ba4740a4a07985ce949b8566bf555a2dbf'),
}

# the engines named in the follow-on prompt, with their committed hashes
ENGINE_SHA = {
    'pt_engine.py': '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777',
    'pl_common.py': 'd3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e',
    'jl_common.py': '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69',
    'mp_common.py': '9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0',
    'dt2_quartics.py': 'fcc2e27f7d6a9fe832da39db59dd86e5e369eac7e1767be6025f0d2be9f1b859',
}


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix_hash(proto_path):
    data = pathlib.Path(proto_path).read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def startup(script_file, key, imports=()):
    name, expected = PROTOS[key]
    h = prefix_hash(ROOT / name)
    say('protocol', name)
    say('frozen_prefix_sha256 =', h)
    if h != expected:
        say('ABORT: frozen prefix hash differs from', expected)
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
    return h


def _default(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, complex):
        return [o.real, o.imag]
    return str(o)


def save_json(name, obj):
    (RESULTS / name).write_text(json.dumps(obj, indent=1, default=_default), encoding='utf-8')
