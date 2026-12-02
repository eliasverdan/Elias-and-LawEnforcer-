"""Development smoke test after the round-1 fixes: C1 (with (d)), C2 and C5 (b) in process (synthetic/unit-free only)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import os
import sys
import time
os.environ['BAUL_DRY'] = '1'
sys.path.insert(0, str(_REPO / "code/scripts"))
import baul_controls as C
L = C.L
print('VT_YT1 %.16e VT_HI_Y %.16f UNTUNED_K %.2f' % (L.VT_YT1, L.VT_HI_Y, L.UNTUNED_K), flush=True)
mine, other = L.scan_seed_sets()
print('seeds', len(mine), 'overlap', len(mine & other), 'max', max(mine), flush=True)
for name, fn in (('C1', C.c1), ('C2', C.c2), ('C5b', C.c5b)):
    t = time.time()
    r = fn()
    print(name, r['pass_'], '%.0f s' % (time.time() - t), flush=True)
print('restored', L.is_restored())
