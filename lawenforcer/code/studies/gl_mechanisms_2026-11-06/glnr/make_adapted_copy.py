"""GL-NR: make glnr_bau_common.py, an adapted copy of SR/scripts/bau_common.py (the original is read only).

Only two changes, both in the module header, and nothing else:
 (1) the record's scripts/_deps directory (Python 3.12 wheels) is NOT put on sys.path, and the check that numpy came
     from _deps is removed; python 3.11 uses its own numpy/scipy/mpmath.  _SCRIPTS is the record's scripts directory
     (so SR, PROTO and dip_run.json resolve to the record, for reading);
 (2) RESULTS points to glnr/rec_out, so that no record writer can write into SR/results.
The script asserts that the rest of the file is byte-identical and prints both sha256 values.
Run 1 of an earlier version of this script (written through a shell heredoc) mangled the backslashes of the two new
paths; its output is kept as make_adapted_copy_run1_output_mangled_paths.txt and the copy it wrote was overwritten.
"""
import sys
import hashlib
import pathlib
sys.dont_write_bytecode = True
GLNR = pathlib.Path(__file__).resolve().parent
SR = GLNR.parent.parent.parent
SRC = SR / 'scripts' / 'bau_common.py'
DST = GLNR / 'glnr_bau_common.py'
data = SRC.read_bytes()
old1 = (b"_SCRIPTS = pathlib.Path(__file__).resolve().parent\n"
        b"_DEPS = _SCRIPTS / '_deps'\n"
        b"if str(_DEPS) not in sys.path:\n"
        b"    sys.path.insert(0, str(_DEPS))\n"
        b"if 'numpy' in sys.modules:\n"
        b"    _npf = os.path.normcase(os.path.abspath(str(getattr(sys.modules['numpy'], '__file__', ''))))\n"
        b"    if not _npf.startswith(os.path.normcase(str(_DEPS))):\n"
        b"        raise ImportError('bau_common: numpy imported before the _deps path was set (%s)' % _npf)\n")
new1 = ("_SCRIPTS = pathlib.Path(r'%s')  # GL-NR: the record's scripts (read only)\n" % str(SR / 'scripts')
        + "_DEPS = _SCRIPTS / '_deps'                 # GL-NR: NOT put on sys.path (Python 3.12 wheels); 3.11's own numpy\n"
        ).encode('utf-8')
old2 = b"RESULTS = SR / 'results'\n"
new2 = ("RESULTS = pathlib.Path(r'%s')  # GL-NR: no writes into SR/results\n" % str(GLNR / 'rec_out')).encode('utf-8')
assert data.count(old1) == 1 and data.count(old2) == 1
out = data.replace(old1, new1).replace(old2, new2)
assert out.replace(new1, old1).replace(new2, old2) == data          # the rest is byte-identical
assert b'\\TOE\\v94\\' in out and b'\\notes\\gl_mechanisms_2026-11-06\\glnr\\rec_out' in out
DST.write_bytes(out)
print('source  %s sha256 %s (%d bytes)' % (SRC, hashlib.sha256(data).hexdigest(), len(data)))
print('adapted %s sha256 %s (%d bytes)' % (DST, hashlib.sha256(out).hexdigest(), len(out)))
pin = '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da'
print('record pin of bau_common.py (Test BAU-S PINS): %s ; source matches: %s' % (pin, hashlib.sha256(data).hexdigest() == pin))
