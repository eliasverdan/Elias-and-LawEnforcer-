"""Path set-up for the two-loop direction audit (24 Nov 2026). Read-only imports of GL-C (glc/) and W1 (w1/)."""
import sys, pathlib
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
GLC = NOTES / 'gl_mechanisms_2026-11-06' / 'glc'
W1DIR = NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'
RGDIR = HERE.parent / 'rg'
for p in (GLC,):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
