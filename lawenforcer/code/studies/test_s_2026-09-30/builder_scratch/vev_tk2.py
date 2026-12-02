_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts"))
import tss_common as T
import mpmath as mp
mp.mp.dps = 40
coefs = T.tower_coefs()
for x in (0.2, 0.4, 0.6, 1.0):
    d = 3 * x
    for key in (('s', 1), ('co', 1)):
        co, nu0, c0 = coefs[key]
        A = T.zeta_closed(co, nu0, c0 - d)
        B = T.zeta_mellin(co, nu0, c0 - d)
        print('x %.2f %s: A (%s, %s) B (%s, %s)' % (x, key, mp.nstr(A[0], 8), mp.nstr(A[1], 14), mp.nstr(B[0], 8), mp.nstr(B[1], 14)))
