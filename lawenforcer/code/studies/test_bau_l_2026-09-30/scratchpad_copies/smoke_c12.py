"""Development smoke test of baul_controls C1 and C2 (synthetic inputs only; no T0 asymmetry)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import os
import sys
import time
os.environ['BAUL_DRY'] = '1'
sys.path.insert(0, str(_REPO / "code/scripts"))
import baul_controls as C
L = C.L
print('constants: vt_EW', L.VT_EW, 'VT_HI_L', L.VT_HI_L, 'W_D', L.W_D, 'SIN2_YT1', L.SIN2_YT1, flush=True)
print('restored at import:', L.is_restored(), flush=True)
t = time.time()
r1 = C.c1()
print('C1', r1['pass_'], '%.0f s' % (time.time() - t), flush=True)
t = time.time()
r2 = C.c2()
print('C2', r2['pass_'], '%.0f s' % (time.time() - t), flush=True)
print('restored after:', L.is_restored(), flush=True)
