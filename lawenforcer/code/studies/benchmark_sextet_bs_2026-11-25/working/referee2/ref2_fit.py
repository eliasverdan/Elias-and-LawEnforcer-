"""Referee BS2 spot checks on the extended engine (bsx), reusing bs_eng (read-only import; nothing written outside
referee2/). One engine load, then:
 (1) the rule's target E_R6 and the dominant tied column (u_86) of J' recomputed at GL-HE's setting (Lambda_b 1.5e15,
     Majorana 0.4 x (1,1,1)), compared with the stored J of S2H_H_a.json;
 (2) at H_b and H_a2: the engine run at the stored final (a, y, s), Majorana f_in, Lambda_b; own light-state read-out
     (lowest eigenvector of the 4x4 block, own code) -> y_t, y_b, y_tau at m_R vs the record's targets YT, YB, YTAU;
     M_WR/m_R, |E|, E_ud, tan beta vs the stored record;
 (3) at H_b: the SM side mh_of(lambda_V0, m_R) from the stored V0 lambda (with dK1) and without dK1, vs V0 and Mh.
Usage: py -3.11 -u -B ref2_fit.py > ref2_fit_log.txt 2>&1"""
import sys, os, json, math, time, pathlib
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import numpy as np
import bs_eng as BE
HE = BE.HE; E4 = BE.E4; EN = BE.EN; RL = HE.RL
O = W / 'out'
ld = lambda p: json.loads(p.read_text(encoding='utf-8'))
t0 = time.time()
R = BE.make_R('bsx')
print(f'engine bsx K {R.S.K} load {R.load_sec:.0f} s', flush=True)
A = EN.point_A(R); sig = A['sig']

# (1) rule pieces at GL-HE's setting
EN.restore_setting(); HE.LB = 1.5e15
import gljn4_rule as RU
setg = RU.ghe_setting(); p = setg['p']
ER6 = np.asarray(RU.r6_target(R, p)).reshape(-1)
ra = ld(O / 'S2H_H_a.json')['rule']
print('(1) E_R6 own', ER6.tolist(), ' stored', np.asarray(ra['E_R6']).reshape(-1).tolist(),
      ' max abs diff', float(np.abs(ER6 - np.asarray(ra['E_R6']).reshape(-1)).max()), flush=True)
eps = 1e-3
u86 = np.asarray(E4.u_vec(86, 1.0, True), float)
r0 = HE.evaluate(R, HE.c0_L1(R, p), setg['y'], setg['s'], want_gw=False)
r1 = HE.evaluate(R, HE.c0_L1(R, p, eps * u86), setg['y'], setg['s'], want_gw=False)
col = (RU.vecE(r1['E']) - RU.vecE(r0['E'])) / eps
Js = np.array(ra['J'])[:, RU.SUB.index(86)]
print('    J column u86 own', col.tolist(), ' stored', Js.tolist(), ' max rel', float(np.abs(col - Js).max() / np.abs(Js).max()),
      f'[{time.time() - t0:.0f} s]', flush=True)

# (2) third-family closure, own light read-out
YT, YB, YTAU, KQ, KL = HE.YT, HE.YB, HE.YTAU, HE.KQ, HE.KL
print('targets YT YB YTAU', YT, YB, YTAU, 'KQ KL', KQ, KL, flush=True)
for tag in ('H_b', 'H_a2'):
    d = ld(O / f'S2H_{tag}.json'); fbo = d['s2']['final_boundary']; fin = d['s2']['final']
    fb = E4._base_of(fbo)
    EN.restore_setting(); EN.set_majorana(d['f_in']); HE.LB = float(d['Lb'])
    c0 = E4.c0_of(R, fb)
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    Mu, Md, E = np.real(r['Mu']), np.real(r['Md']), np.real(r['E'])
    M4 = np.block([[Mu, E], [E.T, Md]])
    w, U = np.linalg.eigh(M4); h = U[:, 0]
    cb, sb = np.linalg.norm(h[:2]), np.linalg.norm(h[2:])
    u, dd = h[:2] / cb, h[2:] / sb
    y, s = fb['y'], fb['s']
    yt = abs(cb * (y * u[0] + KQ * s * u[1])); yb = abs(sb * (y * dd[0] + KQ * s * dd[1]))
    ytau = abs(sb * (y * dd[0] + KL * s * dd[1]))
    gw = r['gw']
    print(f"(2) {tag}: Lb {HE.LB:.6e} a {fb['a']:.10f} y {y:.10f} s {s:.10f}", flush=True)
    print(f"    own y_t {yt:.12f} (target {YT:.12f}, rel {yt / YT - 1:+.2e}); y_b {yb:.12f} (target {YB:.12f}, rel "
          f"{yb / YB - 1:+.2e}); y_tau {ytau:.12f} (target {YTAU:.12f}, rel {ytau / YTAU - 1:+.2e})", flush=True)
    cl = E4.closes(R, fb, sig)
    print(f"    engine closure test {cl}", flush=True)
    print(f"    M_WR/m_R {gw['MWR'] / BE.MR:.8f} (stored {fin['MWR_over_mR']:.8f}); tan beta {sb / cb:.6f} (stored "
          f"{fin['lowE']['tb']:.6f}); |E| {np.linalg.norm(E):.6f} E_ud {E[0, 1]:.6f} (stored |E| {fin['lowE']['Enorm']:.6f}); "
          f"lam_h {w[0]:.6f}; gap {w[1] - w[0]:.6f} [{time.time() - t0:.0f} s]", flush=True)
    if tag == 'H_b':
        import ref_lib as RF
        m = ld(O / f'M2H_{tag}.json')
        lam = m['V']['V0']['lam']
        mh, l = RF.mh_of(lam, HE.ST.mend)
        print(f"(3) mh_of(lambda_V0 {lam:+.9f}, m_R) = {mh:.6f} (V0 stored {m['V']['V0']['Mh']:.6f})", flush=True)
        # without dK1 from the dK1 algebra: lam_noK1 = lam + ((K + dK)^2 - K^2) / B, K, dK from the doublet point
        dp = m['doublet_point']
        lam0 = lam + ((dp['K'] + dp['dK1']) ** 2 - dp['K'] ** 2) / dp['B']
        mh0, _ = RF.mh_of(lam0, HE.ST.mend)
        print(f"    own lambda without dK1 {lam0:+.9f} -> {mh0:.6f} (stored Mh without dK1 {fin['Mh']:.6f}); dK1 "
              f"{dp['dK1']:+.4e} = {dp['dK1'] / dp['K']:+.4f} K", flush=True)
EN.restore_setting()
print(f'done {time.time() - t0:.0f} s', flush=True)
