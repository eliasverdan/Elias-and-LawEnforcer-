"""Referee r1 scratch 2 (synthetic inputs ONLY; see r1_shares.py): where does c_eff(Lambda) <= 0 occur?
Bins in the cancellation measure Delta and |vt|, vt < 0 and vt > 0 classes; larger sample with the closed-form shares
(validated against shares_mp in r1_shares.py to 1e-14 in L_s)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
import math
import time
import pathlib

SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import bau_sign_common as S   # noqa: E402
from r1_shares import analytic, small_angle_unitary, W, CAP, K32   # noqa: E402

B = S.B
np = B.np


def run(kind, ntex, npts, seed):
    r = np.random.default_rng(seed)
    out = []
    for t in range(ntex):
        V = B.haar_unitary(r) if kind == 'haar' else small_angle_unitary(r)
        D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * r.normal(size=3))
        card = B.Card('synth', 'R', history='H1', VLbase=V, D=D)
        for cls in card.classes:
            u = r.uniform(size=(npts, card.dim))
            p = card.point(u, cls)
            G, ok, cm = B.g_from_takagi(p['sig'], p['UZ'], p['V'], card.D, p['vt'], W, cls[2])
            ok &= p['exists']
            if not ok.any():
                continue
            G, Vb, vt, Dl = G[ok], p['V'][ok], np.real(p['vt'][ok]), cm[ok].max(-1)
            mD = S.dirac(Vb, D)
            with np.errstate(all='ignore'):
                M, s, Tbh = analytic(G, mD)
            acc = np.isfinite(M).all(-1) & (M[:, 2] <= CAP) & (M[:, 0] > 0)
            if not acc.any():
                continue
            M, s, Tbh, vt, Dl = M[acc], s[acc], Tbh[acc], vt[acc], Dl[acc]
            cL = (s * np.log(S.LAMBDA_U ** 2 / M ** 2)).sum(-1) / K32
            cP = (s * np.log(S.MBAR_PL ** 2 / M ** 2)).sum(-1) / K32
            # a negative induced vt is allowed by P_F at this point iff c_eff(Lambda) < 0; its size window is then
            # |vt| <= 4 (1.5 |c_eff(Lambda)|) w T_b / (m_R/3)^2 (lower edge 0 by continuity in Lambda_beta)
            negwin = np.where(cL < 0, 4 * 1.5 * np.abs(cL) * W * Tbh / S.MD_LO ** 2, 0.0)
            for k in range(len(vt)):
                out.append((cls[1], vt[k], Dl[k], cL[k], cP[k], negwin[k], s[k].min()))
    return np.array(out)


if __name__ == '__main__':
    t0 = time.time()
    allr = []
    for kind, seed in (('haar', 20260930201), ('small-angle', 20260930202)):
        a = run(kind, ntex=250, npts=400, seed=seed)
        allr.append(a)
        print('ensemble %s: %d accepted points' % (kind, len(a)))
    a = np.vstack(allr)
    for sg in (1, -1):
        b = a[a[:, 0] == sg]
        print('vt %s 0: %d accepted points; c_eff(Lambda) <= 0 at %d; c_eff(MPl) <= 0 at %d; min c_eff(Lambda) %.4f'
              % ('>' if sg > 0 else '<', len(b), int((b[:, 3] <= 0).sum()), int((b[:, 4] <= 0).sum()), b[:, 3].min()))
        for lo, hi in ((1.0, 1.0 + 1e-9), (1.0 + 1e-9, 1.8), (1.8, 10.0), (10.0, 1e99)):
            m = (b[:, 2] >= lo) & (b[:, 2] < hi)
            if m.sum() == 0:
                continue
            n0 = int((b[m, 3] <= 0).sum())
            print('   Delta in [%g, %g): n %6d, c_eff(Lambda) <= 0: %4d (%.3f%%), min c_eff(Lambda) %.4f'
                  % (lo, hi, int(m.sum()), n0, 100.0 * n0 / m.sum(), b[m, 3].min()))
        for lo, hi in ((1e-14, 1e-11), (1e-11, 1e-10), (1e-10, 5e-10)):
            m = (np.abs(b[:, 1]) >= lo) & (np.abs(b[:, 1]) < hi)
            if m.sum() == 0:
                continue
            n0 = int((b[m, 3] <= 0).sum())
            nsz = int(((b[m, 3] < 0) & (np.abs(b[m, 1]) <= b[m, 5])).sum())
            print('   |vt| in [%.0e, %.0e): n %6d, c_eff(Lambda) <= 0: %4d (%.3f%%), of them |vt| inside the negative-sign '
                  'size window: %d' % (lo, hi, int(m.sum()), n0, 100.0 * n0 / m.sum(), nsz))
    print('elapsed %.0f s' % (time.time() - t0))
