"""Patch e3f_bands.py after bands runs 1-5 (memory-lean Setup; engine records from any n1 run; --kref-only N2 mode).
The arithmetic of the ray criteria is unchanged. Writes the unified diff to dev/e3f_bands_diff_after_run5.txt."""
import pathlib
import difflib
W = pathlib.Path(__file__).resolve().parents[1]
p = W / 'e3f_bands.py'
s = p.read_text(encoding='utf-8')
a = s.index('class Setup:')
b = s.index('def summary(r):')
new_setup = (W / 'dev' / 'bands_setup_new.txt').read_text(encoding='utf-8')
s = s[:a] + new_setup + s[b:]
rep = [
    ("ALT = '--alt-scale' in sys.argv\n", "ALT = '--alt-scale' in sys.argv\nKREF_ONLY = '--kref-only' in sys.argv\n"),
    ("TAG = f'{TREAT}_{CFG}' + ('_alt' if ALT else '')",
     "TAG = f'{TREAT}_{CFG}' + ('_alt' if ALT else '') + ('_kref' if KREF_ONLY else '')"),
    ("OUT = dict(protocol_sha256=C.protocol_sha(), treatment=TREAT, config=CFG, alt_scale=ALT, argv=sys.argv[1:],",
     "OUT = dict(protocol_sha256=C.protocol_sha(), treatment=TREAT, config=CFG, alt_scale=ALT, kref_only=KREF_ONLY,\n"
     "           argv=sys.argv[1:],"),
    ("ENGINE_JSON = HERE / 'e3f_engine_n1_run1.json'\n", ""),
    ("--alt-scale (Q8): r_w = w/(sqrt8 g) instead of w/yhat_max.\n",
     "--alt-scale (Q8): r_w = w/(sqrt8 g) instead of w/yhat_max.\n"
     "--kref-only (N2, Q3): only the direct flow at kappa_ref = 1.07 (n_RK4 = 2); RC there and its multi-start task.\n"),
    ("  python e3f_bands.py <run_id> N2 R <texture> [<texture> ...]\n",
     "  python e3f_bands.py <run_id> N2 R <texture> [<texture> ...] [--kref-only]\n"),
]
for o, n in rep:
    assert o in s, o
    s = s.replace(o, n)
old_head = "def run(name):\n    S = Setup(name)\n"
assert old_head in s
s = s.replace(old_head, (W / 'dev' / 'bands_runkref_new.txt').read_text(encoding='utf-8')
              + "def run(name):\n    if KREF_ONLY:\n        return run_kref(name)\n    S = Setup(name)\n")
p.write_text(s, encoding='utf-8')
old = (W / 'dev' / 'e3f_bands_as_used_by_bands_runs_1-5.py').read_text(encoding='utf-8')
d = ''.join(difflib.unified_diff(old.splitlines(True), s.splitlines(True), 'e3f_bands.py (bands runs 1-5)',
                                 'e3f_bands.py (from bands run 6)'))
(W / 'dev' / 'e3f_bands_diff_after_run5.txt').write_text(d, encoding='utf-8')
print(len(d.splitlines()), 'diff lines')
