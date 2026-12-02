"""Referee check rc3d: the minimal F-term set that makes the SM point the unique zero of the tree potential.

Follow-up to rc3c: is (45,1,3) needed, or do (20',1,5) and (35,1,1) suffice? 20 starts, tight convergence, and an
orbit-invariant SM test (hw = 1 and Delta-bar proportional to conj Delta); non-SM zeros are refined once more.
"""
import contextlib
import io
import numpy as np
from scipy.optimize import minimize

with contextlib.redirect_stdout(io.StringIO()):
    import rc3c_selecting_channels as C
from rc_common import orbit_diagnostics

TESTS = [
    ("(20',1,5) + (35,1,1)", {("20'", 2): 1, ("35", 0): 1}),
    ("(20',1,1) + (20',1,5) + (35,1,1)", {("20'", 0): 1, ("20'", 2): 1, ("35", 0): 1}),
    ("(20',1,5) + (35,1,1) + (45,1,3)", {("20'", 2): 1, ("35", 0): 1, ("45", 1): 1}),
]
print("rc3d DD and DbarDbar couplings only (mirrored), D-terms on, Delta-bar free, 20 starts")
for label, dd in TESTS:
    pot = C.Pot2(dd, {})
    res = C.minimise_free(pot, nstart=20, seed=23)
    zeros = [r for r in res if r[0] < 1e-9]
    sm = [r for r in zeros if C.is_sm_type(r[1], r[2])]
    print(f"     {label}: starts with V < 1e-9: {len(zeros)}/20, SM-type among them: {len(sm)}; lowest V {res[0][0]:.1e}")
    others = [r for r in zeros if not C.is_sm_type(r[1], r[2])]
    for r in others[:2]:
        print("        non-SM zero: " + orbit_diagnostics(r[1], r[2], lambda u: C.F.f_dd("35", 2, u)))
    stuck = [r for r in res if r[0] >= 1e-9]
    if stuck:
        print(f"        starts ending above 1e-9: lowest {min(r[0] for r in stuck):.1e} (local minima or slow convergence)")
print("\nrc3d DONE")
