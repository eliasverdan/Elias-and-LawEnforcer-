"""Referee r1 scratch 3 (synthetic inputs ONLY; see r1_shares.py): window-level superset property of the S2 pre-filter
on vt > 0 classes, larger sample, closed-form shares. Exact window c in [max(c_eff(L)/1.5, 0), 1.5 c_eff(MPl)];
pre-filter c in [min_i c_i(L)/3, 3 max_i c_i(MPl)]; the M_Delta factors are common to both and cancel."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
import time
import pathlib

SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import bau_sign_common as S   # noqa: E402
from r1_shares import analytic, small_angle_unitary, W, CAP, K32   # noqa: E402

B = S.B
np = B.np

if __name__ == '__main__':
    t0 = time.time()
    n = lo_v = hi_v = 0
    small = []
    for kind, seed in (('haar', 20260930401), ('small-angle', 20260930402)):
        r = np.random.default_rng(seed)
        for t in range(400):
            V = B.haar_unitary(r) if kind == 'haar' else small_angle_unitary(r)
            D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * r.normal(size=3))
            card = B.Card('synth', 'R', history='H1', VLbase=V, D=D)
            for cls in [c for c in card.classes if c[1] > 0]:
                u = r.uniform(size=(1500, card.dim))
                p = card.point(u, cls)
                G, ok, cm = B.g_from_takagi(p['sig'], p['UZ'], p['V'], card.D, p['vt'], W, cls[2])
                ok &= p['exists']
                if not ok.any():
                    continue
                mD = S.dirac(p['V'][ok], D)
                with np.errstate(all='ignore'):
                    M, s, Tbh = analytic(G[ok], mD)
                acc = np.isfinite(M).all(-1) & (M[:, 2] <= CAP) & (M[:, 0] > 0)
                M, s = M[acc], s[acc]
                if not len(M):
                    continue
                ciL = np.log(S.LAMBDA_U ** 2 / M ** 2) / K32
                ciP = np.log(S.MBAR_PL ** 2 / M ** 2) / K32
                cL = (s * ciL).sum(-1)
                cP = (s * ciP).sum(-1)
                n += len(M)
                lv = np.maximum(cL / 1.5, 0) < ciL.min(-1) / 3
                hv = 1.5 * cP > 3 * ciP.max(-1)
                lo_v += int(lv.sum())
                hi_v += int(hv.sum())
                small.extend(cL[cL < 0.003].tolist())
    print('vt > 0 accepted synthetic points: %d ; pre-filter lower edge not a superset: %d ; upper edge: %d ; '
          'c_eff(Lambda) < 0.003 (below the MSbar/cutoff constant 1/32pi^2 = 0.0032): %d, min %s'
          % (n, lo_v, hi_v, len(small), min(small) if small else None))
    print('elapsed %.0f s' % (time.time() - t0))
