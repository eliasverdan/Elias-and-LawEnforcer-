"""Referee r1 scratch for Test BAU-S (synthetic inputs ONLY: random V_L (Haar, or random small-angle unitaries with
random phases) and D = (1e-3, 0.3, 80) GeV x exp(0.3 N(0,1)); no T0 Dirac mass, no V_CKM, no recorded T0 point).

(1) An independent closed form of the shares, from leading-order seesaw perturbation theory in the heavy basis:
      M_R = w G = U diag(M) U^T,  Q = U^T m_D U^*  (Hermitian),
      T_b = sum_ij M_i M_j Re(Q_ij^2) / w^2,     s_i = M_i Re(sum_j M_j Q_ij^2) / (w^2 T_b)
    checked against bau_sign_common.shares_mp (dps 160).
(2) How often shares are negative, c_eff(Lambda) <= 0 or c_eff(Mbar_Pl) <= 0, and c_eff leaves [min c_i, max c_i],
    over accepted random chart points of all 16 classes.
(3) Window-level violations of the claimed pre-filter superset (vt-independent).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
import math
import time
import pathlib

SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import bau_sign_common as S   # noqa: E402

B = S.B
np = B.np
mp = B.mp

W = B.IN['w']
CAP = B.IN['cap']
L2 = math.log(S.LAMBDA_U ** 2)
P2 = math.log(S.MBAR_PL ** 2)
K32 = 32 * math.pi ** 2


def small_angle_unitary(r):
    t12, t23, t13 = r.uniform(0, 0.35), r.uniform(0, 0.1), r.uniform(0, 0.03)
    V = B.pdg(t12, t13, t23, r.uniform(0, 2 * math.pi))
    ph = np.exp(1j * r.uniform(0, 2 * math.pi, 3))
    return np.diag(ph) @ V


def analytic(G, mD):
    """Batched closed-form shares: returns M (n,3), s (n,3), T_b (n,)."""
    M, UM = B.takagi(W * G)
    Q = np.einsum('nji,njk,nkl->nil', UM, mD, UM.conj())
    num = M[:, :, None] * M[:, None, :] * np.real(Q ** 2)
    tot = num.sum(axis=(1, 2))
    return M, num.sum(axis=2) / tot[:, None], tot / W ** 2


def study(kind, ntex, npts, seed):
    r = np.random.default_rng(seed)
    rows = []
    mp_checks = []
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
            G, Vb, vt = G[ok], p['V'][ok], np.real(p['vt'][ok])
            mD = S.dirac(Vb, D)
            with np.errstate(all='ignore'):
                M, s, Tbh = analytic(G, mD)
            acc = np.isfinite(M).all(-1) & (M[:, 2] <= CAP) & (M[:, 0] > 0)
            if not acc.any():
                continue
            G, Vb, vt, mD, M, s, Tbh = G[acc], Vb[acc], vt[acc], mD[acc], M[acc], s[acc], Tbh[acc]
            Tb = S.tb_of(G, Vb, D)
            ci_L = np.log(S.LAMBDA_U ** 2 / M ** 2) / K32
            ci_P = np.log(S.MBAR_PL ** 2 / M ** 2) / K32
            cL = (s * ci_L).sum(-1)
            cP = (s * ci_P).sum(-1)
            for k in range(len(vt)):
                rows.append(dict(sgn=cls[1], cls=cls[0], vt=vt[k], Tb=Tb[k], Tbh=Tbh[k], smin=s[k].min(),
                                 smax=s[k].max(), cL=cL[k], cP=cP[k], ciLmin=ci_L[k].min(), ciLmax=ci_L[k].max(),
                                 ciPmin=ci_P[k].min(), ciPmax=ci_P[k].max(), M=M[k].copy(), s=s[k].copy()))
                if len(mp_checks) < 60 and (len(rows) % 7 == 0 or s[k].min() < -0.05):
                    Ls, s2, Tbtr, heavy = S.shares_mp(G[k], mD[k], W)
                    Ls_an = float((s[k] * np.log(M[k] ** 2)).sum())
                    mp_checks.append((Ls, Ls_an, s2 / (-4 * W * Tb[k]), s[k].min()))
    return rows, mp_checks


def report(kind, rows, mp_checks):
    print('==== ensemble %s: %d accepted random chart points (all 16 classes)' % (kind, len(rows)))
    tbdev = max(abs(q['Tbh'] - q['Tb']) / q['Tb'] for q in rows)
    print('  T_b heavy-basis closed form vs tb_of: max rel dev %.2e ; min T_b %.3e (all > 0: %s)'
          % (tbdev, min(q['Tb'] for q in rows), all(q['Tb'] > 0 for q in rows)))
    if mp_checks:
        d = max(abs(a - b) for a, b, _, _ in mp_checks)
        rc = max(abs(c - 1) for _, _, c, _ in mp_checks)
        print('  closed-form L_s vs shares_mp (dps 160) on %d points (incl. negative-share ones): max |dL_s| %.2e ;'
              ' shares_mp response check max |.-1| %.2e ; most negative share among them %.3f'
              % (len(mp_checks), d, rc, min(x[3] for x in mp_checks)))
    for sg in (+1, -1):
        R = [q for q in rows if q['sgn'] == sg]
        if not R:
            continue
        n = len(R)
        neg = sum(q['smin'] < 0 for q in R)
        neg10 = sum(q['smin'] < -0.1 for q in R)
        cL0 = sum(q['cL'] <= 0 for q in R)
        cP0 = sum(q['cP'] <= 0 for q in R)
        outL = sum((q['cL'] < q['ciLmin'] * (1 - 1e-9)) or (q['cL'] > q['ciLmax'] * (1 + 1e-9)) for q in R)
        out15 = sum((q['cL'] < q['ciLmin'] / 1.15) or (q['cL'] > q['ciLmax'] * 1.15) for q in R)
        # pre-filter superset at window level: exact [max(cL/1.5,0), 1.5 cP] must lie inside [min ci_L/3, 3 max ci_P]
        pf_lo = sum(max(q['cL'] / 1.5, 0.0) < q['ciLmin'] / 3 for q in R)
        pf_hi = sum(1.5 * q['cP'] > 3 * q['ciPmax'] for q in R)
        print('  vt %s0: n %d | min share < 0: %d (%.1f%%), < -0.1: %d | c_eff(Lambda) <= 0: %d (%.2f%%) | '
              'c_eff(MPl) <= 0: %d | c_eff(Lambda) outside [min c_i, max c_i]: %d, beyond 15%%: %d | pre-filter not a '
              'superset: lower edge %d, upper edge %d'
              % ('>' if sg > 0 else '<', n, neg, 100.0 * neg / n, neg10, cL0, 100.0 * cL0 / n, cP0, outL, out15,
                 pf_lo, pf_hi))
        worst = sorted(R, key=lambda q: q['cL'])[:3]
        for q in worst:
            print('     most negative c_eff(Lambda): %.4f (c_eff(MPl) %.4f) shares %s M %s vt %.2e cls %d'
                  % (q['cL'], q['cP'], np.array2string(q['s'], precision=3), np.array2string(q['M'], precision=2),
                     q['vt'], q['cls']))


if __name__ == '__main__':
    t0 = time.time()
    for kind, seed in (('haar', 20260930101), ('small-angle', 20260930102)):
        rows, chk = study(kind, ntex=60, npts=400, seed=seed)
        report(kind, rows, chk)
    print('elapsed %.0f s' % (time.time() - t0))
