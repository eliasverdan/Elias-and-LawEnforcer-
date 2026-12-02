"""ref_record.py -- read-only, in-memory load of the record's SR/scripts/bau_common.py (and bau_sign_common.py) for
comparisons only.  The source is read and executed with the two lines that put SR/scripts/_deps on sys.path removed
(python 3.11 here; _deps holds 3.12 wheels).  Nothing is written to disk; no bytecode."""
import sys
import types
import pathlib
import hashlib

sys.dont_write_bytecode = True
import numpy  # noqa: E402,F401   (3.11's own numpy first)

SCRIPTS = pathlib.Path(__file__).resolve().parents[4] / 'scripts'
assert SCRIPTS.name == 'scripts' and (SCRIPTS / 'bau_common.py').exists(), SCRIPTS
PIN_BAU_COMMON = '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da'
PIN_BAU_SIGN = '988ab7575efd0fc81e24f9a4be4bdc47a52e1a045eca213372859d15d5ab2af6'


def load():
    if 'bau_common' in sys.modules:
        return sys.modules['bau_common'], sys.modules.get('bau_sign_common')
    raw = (SCRIPTS / 'bau_common.py').read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PIN_BAU_COMMON, 'bau_common.py changed'
    src = raw.decode('utf-8')
    old = ("if str(_DEPS) not in sys.path:\n    sys.path.insert(0, str(_DEPS))\n"
           "if 'numpy' in sys.modules:\n")
    assert src.count(old) == 1
    src = src.replace(old, "if False:\n    pass\nif False:\n")
    mod = types.ModuleType('bau_common')
    mod.__file__ = str(SCRIPTS / 'bau_common.py')
    sys.modules['bau_common'] = mod
    exec(compile(src, str(SCRIPTS / 'bau_common.py'), 'exec'), mod.__dict__)
    assert not any('_deps' in p for p in sys.path)
    raw2 = (SCRIPTS / 'bau_sign_common.py').read_bytes()
    assert hashlib.sha256(raw2).hexdigest() == PIN_BAU_SIGN, 'bau_sign_common.py changed'
    if str(SCRIPTS) not in sys.path:
        sys.path.append(str(SCRIPTS))
    import bau_sign_common as S   # noqa: E402  (imports bau_run, which imports bau_common from sys.modules)
    assert not any('_deps' in p for p in sys.path)
    assert '_deps' not in numpy.__file__
    return mod, S
