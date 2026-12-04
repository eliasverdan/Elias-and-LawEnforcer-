"""Referee check r0: rerun the note's snc_checks.py with the system Python 3.11 and system numpy/scipy.

The note's script inserts scripts/_deps into sys.path and writes its log into its own folder. To follow the referee
rules (no scripts/_deps on sys.path; edit nothing outside referee_checks/), this wrapper:
  1. reads ../snc_checks.py and prints its sha256;
  2. removes exactly the one sys.path.insert line (asserted present once);
  3. redirects the output file to referee_checks/snc_checks_rerun_output.txt;
  4. execs the patched source with __file__ set to the original path (so HERE/ROOT resolve as in the note), cwd = the
     note's working folder;
  5. diffs the new log against the note's snc_checks_output.txt.
"""
import hashlib, os, sys, difflib, io, contextlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / 'snc_checks.py'
ORIG_OUT = HERE.parent / 'snc_checks_output.txt'
NEW_OUT = HERE / 'snc_checks_rerun_output.txt'
LOG = HERE / 'r0_rerun_note_script_output.txt'

src = SRC.read_text(encoding='utf-8')
lines_out = []
def p(s=''):
    print(s); lines_out.append(s)

p(f'sha256 snc_checks.py         = {hashlib.sha256(src.encode("utf-8")).hexdigest()}')
p(f'sha256 snc_checks_output.txt = {hashlib.sha256(ORIG_OUT.read_bytes()).hexdigest()}')
dep_line = "sys.path.insert(0, str(ROOT / 'scripts' / '_deps'))"
assert src.count(dep_line) == 1, 'sys.path line not found exactly once'
patched = src.replace(dep_line, "pass  # referee: scripts/_deps NOT added")
out_expr = "(HERE / 'snc_checks_output.txt')"
assert patched.count(out_expr) == 1
patched = patched.replace(out_expr, f"Path(r'{NEW_OUT}')")
import numpy, scipy
p(f'python {sys.version.split()[0]}, numpy {numpy.__version__}, scipy {scipy.__version__}')
p(f'numpy from {Path(numpy.__file__).parent}')
os.chdir(SRC.parent)
g = {'__file__': str(SRC), '__name__': '__main__'}
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    exec(compile(patched, str(SRC), 'exec'), g)
new = NEW_OUT.read_text(encoding='utf-8').splitlines()
old = ORIG_OUT.read_text(encoding='utf-8').splitlines()
diff = list(difflib.unified_diff(old, new, 'note log', 'referee rerun', lineterm='', n=0))
p(f'lines: note {len(old)}, rerun {len(new)}; differing hunks below (empty = identical)')
for d in diff:
    p(d)
if not diff:
    p('IDENTICAL')
LOG.write_text('\n'.join(lines_out) + '\n', encoding='utf-8')
