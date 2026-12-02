"""Referee GL-HS: the model-G family toward tan b -> 1, where the declared mixing |E| grows and lowers K = lam_h/2.
Exact continuation along the family (fixed tan b, root of R_G in u near the previous root), with S1, |E|, Lam_h,
K, B, the two-field part, the referee's own tree exchange (~0) and one-loop threshold dl_1loop (r_item1's method),
the own two-loop SM side (electroweak vacuum iff lambda(mu_m) > lambda_SM(mu_m; lambda(M_t) = 1e-4); long-lived iff
the tunnelling margin >= 0), and M_WR / m_R. Purpose: how large |E| must be for an electroweak vacuum, against S2's
|E| <= 0.01.
Usage: python r_tb1.py <setting> <point> <sig> <y_start> <s_start> <tb_start> -> printed output, r_tb1_<...>.jsonl"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R

SET, PT, SIG = sys.argv[1], sys.argv[2], int(sys.argv[3])
y0, s0, tb0 = float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
fm = float(SET.split('_')[0][:-1]); pat = SET.split('_')[0][-1]
mp = np.load(R.GLHS / 'maps' / f'{SET}_B1.npz', allow_pickle=True)
combos = mp['combos']; k = {'LO': 0, 'Lc': 1, 'HI': 2, 'SC': 0}[PT] if len(combos) == 3 else 0
Lb = float(combos[k][0]); mend = R.MR
P = R.Ref(fast=True); S = P.S; C = P.C; n = P.nD5
c0 = P.c0(1e4, 1.0, 1.0)
XD, YD = R.branch(SIG)
DOUB = list(range(C.off['P'], C.off['P'] + 8)) + [C.off['S'] + 56 + q for q in range(4)] + [C.off['S'] + 60 + 56 + q for q in range(4)]
Tn = (C.t @ n)
fout = open(HERE / f'r_tb1_{SET}_{PT}_{SIG:+d}.jsonl', 'w', encoding='utf-8')
lth = R.sm_run(1e-4, mu1=mend).y[4, -1]
print(f'{SET} {PT} sig {SIG:+d}: Lambda_b {Lb:.4e}; SM electroweak-vacuum threshold lambda(m_R) > {lth:.5f}', flush=True)


def curve(tb, u):
    sb = tb / math.sqrt(1 + tb * tb); q = math.sqrt(1 + u * u)
    return YD * q / sb, abs(XD) * q / (sb * u)


def ev(y, s):
    su, ok = P.up(fm, pat, y, s, Lb)
    if not ok:
        return None
    sd = P.down(su, c0, Lb, nsave=200)
    cm = sd.sol(math.log(mend))
    Mu, Md, Hm = P.blocks(cm)
    return dict(Mu=np.real(Mu), Md=np.real(Md), H=Hm, cm=cm, su=su, sd=sd)


def RG(y, s):
    e = ev(y, s); f = R.fit_G(y, s, SIG)
    w, U = np.linalg.eigh(e['Mu']); u0 = U[:, 0]
    return f['cb'] * abs(y * u0[0] + R.KQ * s * u0[1]) - R.YT


def dl1(e, LS, rdir, v):
    """one-loop threshold: p^4 coefficient of V1_heavy(v n + p r), heavy subspace fixed at p = 0 (as r_item1)."""
    E = LS['E']
    HE = np.zeros((C.n, C.n)); he = 1e-3
    for a_ in DOUB:
        for b_ in DOUB:
            ea = np.zeros(C.n); eb = np.zeros(C.n); ea[a_] = 1; eb[b_] = 1
            f4 = lambda x, y_: P.E_term(E, n + x * ea + y_ * eb)
            HE[a_, b_] = (f4(he, he) - f4(he, -he) - f4(-he, he) + f4(-he, -he)) / (4 * he * he)
    g_m, fam_m = P.couplings(e['su'], math.log(mend)); gg = {0: g_m['4'], 1: g_m['L'], 2: g_m['R']}
    Gs = np.concatenate([Tn.T, n[:, None], rdir[:, None]], axis=1)
    Uq, sv, _ = np.linalg.svd(Gs, full_matrices=False); Uq = Uq[:, sv > 1e-9 * sv.max()]
    Pp = np.eye(C.n) - Uq @ Uq.T
    def Hs_at(phi):
        Hm = np.tensordot(e['cm'], np.array(S.M.B.hess(phi)), axes=1); Hm = 0.5 * (Hm + Hm.T) + HE * v * v
        for i_ in DOUB:
            Hm[i_, i_] -= LS['lam'] * v * v
        return Hm
    H0 = Hs_at(v * n) / v ** 2
    w0, V0 = np.linalg.eigh(Pp @ H0 @ Pp); Qs = V0[:, np.abs(w0) > 1e-6]
    MV0 = C.mass2(v * n, gg); wv, Vv = np.linalg.eigh(MV0); Qv = Vv[:, wv > 1e-8 * v * v]
    Qf = []
    for cp in fam_m:
        MF = sum(cp[q] * S.M.ys[q](v * n) for q in S.names); A2 = MF @ MF.conj().T
        wf, Uf = np.linalg.eigh(A2); Qf.append(Uf[:, wf > 1e-8 * v * v])
    def V1(p):
        phi = v * n + p * rdir; tot = 0.0
        ms = np.linalg.eigvalsh(Qs.T @ Hs_at(phi) @ Qs); mvv = np.linalg.eigvalsh(Qv.T @ C.mass2(phi, gg) @ Qv)
        mf = []
        for cp, Qk in zip(fam_m, Qf):
            MF = sum(cp[q] * S.M.ys[q](phi) for q in S.names); A2 = MF @ MF.conj().T
            mf += list(np.linalg.eigvalsh(Qk.conj().T @ A2 @ Qk))
        for m2, cst, mult in ((ms, 1.5, 1.0), (mvv, 5 / 6, 3.0), (np.array(mf), 1.5, -2.0)):
            m2 = m2[np.abs(m2) > 1e-30]
            tot += mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mend ** 2) - cst))
        return R.K64 * tot
    ts = (0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04)
    vals = np.array([V1(t * v) for t in ts]); X = np.array([[1, t ** 2, t ** 4, t ** 6] for t in ts])
    co, *_ = np.linalg.lstsq(X, vals, rcond=None)
    return 4 * co[2] / v ** 4


def margin_LL(lmt):
    s_ = R.sm_run(lmt, mu1=mend, dense=True)
    tt = np.linspace(math.log(172.57), math.log(mend), 600)
    lam = s_.sol(tt)[4]
    return float(np.min(lam - np.array([R.lam_crit(math.exp(t_)) for t_ in tt])))


u_prev = y0 * abs(XD) / (s0 * YD)
tbs = [tb0, 0.9, 0.95, 0.97, 0.98, 0.985, 0.99, 0.9925, 0.995, 0.9965, 0.998, 0.999, 0.9995]
t0 = time.time()
for tb in tbs:
    fr = lambda lu: RG(*curve(tb, math.exp(lu)))
    a = math.log(u_prev)
    root = None
    for dl in (0.002, 0.01, 0.05, 0.2):
        try:
            fa, fb = fr(a - dl), fr(a + dl)
        except Exception:
            continue
        if fa * fb < 0:
            root = brentq(fr, a - dl, a + dl, xtol=1e-12, rtol=1e-12); break
    if root is None:
        print(f'  tan b {tb}: no root near the previous one', flush=True); continue
    u_prev = math.exp(root)
    y, s = curve(tb, u_prev)
    e = ev(y, s); f = R.fit_G(y, s, SIG)
    w, U = np.linalg.eigh(e['Mu']); u0 = U[:, 0] * (1 if y * U[0, 0] + R.KQ * s * U[1, 0] > 0 else -1)
    LS = R.light_state(e['Mu'], e['Md'], u0, f['d'], f['sb'], f['cb'])
    rdir = P.real_dir(LS['h'][:2], LS['h'][2:])
    Lam = P.V4(e['cm'], rdir); K = LS['lam'] / 2
    gw = P.gw(e['sd'], e['su'])
    M2 = C.mass2(gw['v'] * n, {0: gw['g']['4'], 1: gw['g']['L'], 2: gw['g']['R']}); MWR = math.sqrt(M2[18, 18]) / R.MR
    two = 4 * (Lam - K * K / (4 * gw['B']))
    d1 = dl1(e, LS, rdir, gw['v'])
    lam = two + d1
    Mh = None; ll = None
    if lam > lth:
        lmt = brentq(lambda x: R.sm_run(x, mu1=mend).y[4, -1] - lam, 1e-4, 0.4, xtol=1e-12)
        Mh = 125.15 + (lmt - 0.12604 + 0.00004 * (172.57 - 173.34)) / 0.00206
        ll = margin_LL(lmt)
    rec = dict(tanb=tb, y=y, s=s, S1=LS['S1'], S1_gap=LS['S1_gap'], E=LS['Enorm'], lam_h=LS['lam'], M4=LS['eig'],
               sigma_u=float(u0[1] ** 2), Lam_h=Lam, K=K, B=gw['B'], two_field=two, dl_1loop=d1, lam_mR=lam, Mh=Mh,
               LL_margin=ll, MWR_mR=MWR)
    R.emit(fout, rec)
    print(f"  tan b {tb:.4f}: y {y:.5f} s {s:.5f} | S1 {LS['S1']} gap {LS['S1_gap']:+.2e} |E| {LS['Enorm']:.4f} lam_h {LS['lam']:.5f} "
          f"| Lam_h {Lam:.5f} K {K:.5f} B {gw['B']:.5f} two-field {two:+.5f} dl_1loop {d1:+.5f} lambda(m_R) {lam:+.5f} "
          f"M_h {('%.1f' % Mh) if Mh else None} LL margin {('%+.3f' % ll) if ll is not None else None} M_WR/m_R {MWR:.3f} "
          f"({time.time() - t0:.0f} s)", flush=True)
fout.close()
print('done')
