"""psc_controls.py -- Test PSC controls C1, C2, C3 (protocol sec. 3).  C4 is in psc_family.py.

C1  H = 0, f_L != f_R: the engine's 21x21 kernel equals (4/16pi^2) q [lamL pi_fL W^L + pi_fR W^R] with pi_f from an
    independent scipy quadrature of RS's definition, W^s = -tr_s(T_a T_b); weight table per sector; U(1)_Y.
C2  f_L = f_R = e^{-u} at D5: unbroken 12 have zero q=0 kernel, broken 9 massive; q=0 mass matrix vs the record's
    M_V^2 = 2 Re tr(dH_a dH_b^dag) (P1 p1_bosonic.py) and the 2c4 convention; Ward: pure-gauge vector null in the full
    (longitudinal vector + scalar) form with the fixed-norm multiplier, and not without it.
C3  independent evaluation: S2 = int d^4k/(2pi)^4 sum_ab g'[lam_a(k+p), lam_b(k)] |<a,k+p|O|b,k>|^2 in the eigenbasis of
    D_0(k) (no Duhamel, no Feynman parameter), g(x) = exp(-x^2), direct 2D momentum quadrature, at D5 with M = 0.3,
    three momenta, for W_R (broken) and Y (unbroken) transverse; extras: longitudinal Y (Ward) and W_R, scalars.
Run: python psc_controls.py  (writes psc_controls_output.txt, psc_controls.json)
"""
import sys
import os
import json
import time
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from psc_common import *  # noqa

LOG = []


def log(s=''):
    print(s)
    LOG.append(s)


res = {}
t0 = time.time()
md = build_model(31101)
d5 = d5_data(md)
gl = md['glabel']
UNB = list(range(12))
BRK = list(range(12, 21))

# ------------------------------------------------------------------------------------------------ C1
log('C1  symmetric phase (H = 0), sector by sector')
iT = md['iT']
# su(4) and su(2)_R spans mix Y/Zp: report per class the average of 4 x (-tr_s T T) over an orthonormal basis of the span
# rebuild T3R and T15 generators from Y, Zp: Y = (T3R + r T15)/n, Zp = (r T3R - T15)/n with r = sqrt(2/3), n = sqrt(5/3)
r, nn = np.sqrt(2 / 3), np.sqrt(5 / 3)
Yg, Zg = md['gens'][11], md['gens'][12]
T3Rg = (Yg + r * Zg) * nn / (1 + r * r)
T15g = (r * Yg - Zg) * nn / (1 + r * r)
span = {'su(4)': [md['gens'][i] for i in list(range(8)) + list(range(15, 21))] + [T15g],
        'su(2)_L': [md['gens'][i] for i in (8, 9, 10)], 'su(2)_R': [T3Rg] + [md['gens'][i] for i in (13, 14)],
        'U(1)_Y': [Yg]}
wt_table = {}
for nm, lst in span.items():
    row = []
    for s in ('L', 'R', 'Lb', 'Rb'):
        row.append(float(np.mean([np.real(-np.trace(md['P'][s] @ t @ t)) for t in lst])) * 4)
    wt_table[nm] = row
    log(f'    weight 4*(-tr_s T T) [L, R, Lb, Rb]  {nm:8s}: ' + ', '.join(f'{x:6.3f}' for x in row))
ratioY = wt_table['U(1)_Y'][0] / wt_table['U(1)_Y'][1]
log(f'    U(1)_Y = T3R + (B-L)/2: L:R weight ratio {ratioY:.6f} (expect 1/4), so the Y form factor is '
    f'lamL pi_fL + 4 pi_fR up to a positive factor')
res['C1_weights'] = wt_table
# engine at H = 0 with f_L = (1+u)^-3, f_R = e^{-u} - 2 e^{-2u}, lamL = 3
fL = cut_cm3()
fR = Cutoff([('exp', 1.0, 1.0), ('exp', -2.0, 2.0)], 'R1test')
lamL = 3.0
qs = np.array([1e-4, 0.03, 0.4, 2.5, 9.0])
K0 = pair_kernels(fR, qs, 0.0)
KL = L_kernel(fL, qs)
WR = np.real(np.einsum('ij,ajk,bki->ab', d5['PRb'], iT, iT))       # -tr_Rblock(T_a T_b) = tr(iT_a iT_b)
WL = np.real(np.einsum('ij,ajk,bki->ab', d5['PLb'], iT, iT))


def piq(f, q):
    return 4 * quad(lambda x: x * (1 - x) * f.f(x * (1 - x) * q), 0, 1, limit=400, epsabs=1e-15, epsrel=1e-13)[0]


worst = 0.0
worstL = 0.0
for iq, q in enumerate(qs):
    G = assemble_T(d5, K0, KL, lamL, iq)
    ref = 4 / PI16 * q * (lamL * piq(fL, q) * WL + piq(fR, q) * WR)
    worst = max(worst, mx(G - ref) / mx(ref))
    worstL = max(worstL, mx(assemble_L(d5, K0, iq)))
ok1 = worst < 1e-10 and worstL < 1e-14 and abs(ratioY - 0.25) < 1e-12 and \
    np.allclose(wt_table['su(4)'], [4, 4, 4, 4]) and np.allclose(wt_table['su(2)_L'], [8, 0, 8, 0]) and \
    np.allclose(wt_table['su(2)_R'], [0, 8, 0, 8])
log(f'    engine vs (4/16pi^2) q [lamL pi_fL W^L + pi_fR W^R] (pi by scipy quad): max rel dev {worst:.2e}; '
    f'longitudinal part max {worstL:.1e}')
log(f'[{"PASS" if ok1 else "FAIL"}] C1: weights su(4) 4,4,4,4; su(2)_L 8,0,8,0; su(2)_R 0,8,0,8 (P1 l.65-77); '
    f'SU(4) form factor ~ pi_fL + pi_fR, SU(2)_L ~ pi_fL, SU(2)_R ~ pi_fR, U(1)_Y ~ pi_fL + 4 pi_fR')
res['C1'] = dict(ok=bool(ok1), maxreldev=worst, long_max=worstL, Y_LR_ratio=ratioY)

# ------------------------------------------------------------------------------------------------ C2
log('')
log('C2  D5, f_L = f_R = e^{-u}: q = 0 mass matrix, record structure, Ward identity')
fe = cut_exp()
c2 = {}
H0u = d5['H0']
MV2u = np.zeros((21, 21))
dHs = []
for a, t in enumerate(md['gens']):
    w = md['wmat'](t)
    dHs.append(w @ H0u + H0u @ w.T)
for a in range(21):
    for b in range(21):
        MV2u[a, b] = 2 * np.real(np.trace(dHs[a] @ dHs[b].conj().T))
trMV2 = np.trace(MV2u)
ev_rec = np.linalg.eigvalsh(MV2u[np.ix_(BRK, BRK)])
log(f'    record structure M_V^2 = 2 Re tr(dH_a dH_b^dag) at unit D5: tr M_V^2 = {trMV2:.6f} ||H||^2 '
    f'(P1 l.139: 13 z^2 at d = 0); broken eigenvalues ' + ' '.join(f'{x:.4f}' for x in ev_rec))
for M in (1e-6, 1e-2, 0.3):
    K = pair_kernels(fe, np.array([0.0]), M)
    KLz = L_kernel(fe, np.array([0.0]))
    G0 = np.real(assemble_T(d5, K, KLz, 1.0, 0))
    unb = mx(G0[np.ix_(UNB, range(21))])
    evb = np.linalg.eigvalsh(G0[np.ix_(BRK, BRK)])
    ratio = G0[np.ix_(BRK, BRK)] / (4 / PI16 * M * MV2u[np.ix_(BRK, BRK)] + 1e-300)
    diag_ratio = np.diag(G0)[BRK] / (4 / PI16 * M * np.diag(MV2u)[BRK])
    # exact predictions: (m,0) pairs  (8/(16pi^2 m^2)) int_0^M w f ;  (m,-m) pairs (16/16pi^2) M f(M)
    log(f'    M = {M:g}: max |Gamma_T(0)| on unbroken rows {unb:.1e}; broken eigenvalues (x 16pi^2/M) '
        + ' '.join(f'{x * PI16 / M:.5f}' for x in evb)
        + f'; diag ratio Gamma_T(0)/(2c4 M_V^2): WR {diag_ratio[1]:.6f}, LQ {diag_ratio[3]:.6f}, Zp {diag_ratio[0]:.6f}')
    c2[str(M)] = dict(unbroken_max=unb, broken_eigs=list(evb), ratio_WR=diag_ratio[1], ratio_LQ=diag_ratio[3],
                      ratio_Zp=diag_ratio[0])
# exact finite-M ratios from the closed forms: WR, LQ: (2/M^2) int_0^M w e^-w dw ; Zp: e^{-M}
for M in (1e-6, 1e-2, 0.3):
    pr = 2 / M ** 2 * (1 - np.exp(-M) * (1 + M))
    log(f'    closed-form expectation at M = {M:g}: WR/LQ ratio (2/M^2) int_0^M w e^-w = {pr:.6f}; Zp ratio e^-M = '
        f'{np.exp(-M):.6f}')
ok2a = all(c2[k]['unbroken_max'] < 1e-14 * 1 + 1e-18 for k in c2) and all(min(c2[k]['broken_eigs']) > 0 for k in c2) \
    and abs(trMV2 - 13) < 1e-10 and abs(c2['1e-06']['ratio_WR'] - 1) < 1e-5 and abs(c2['1e-06']['ratio_Zp'] - 1) < 1e-5
# Ward identity / pure-gauge null vector in the full longitudinal+scalar form
gold = d5['gold']
wd = []
for M in (1e-2, 0.3):
    for q in (0.01, 0.5, 4.0):
        for mult in (True, False):
            K = pair_kernels(fe, np.array([q]), M, mult=mult)
            GL_ = assemble_L(d5, K, 0)
            GS_ = assemble_S(d5, K, 0)
            GVS_ = assemble_VS(d5, K, 0)
            pm = np.sqrt(q)
            Mfull = np.block([[GL_, pm * GVS_], [pm * GVS_.conj().T, GS_]])
            Mform = np.conj(Mfull)
            worst_null = 0.0
            for a in BRK:
                alpha = np.zeros(21)
                alpha[a] = 1.0
                v = np.concatenate([-1j * pm * alpha, (gold.T @ alpha).astype(complex) * np.sqrt(M)])
                rr = np.linalg.norm(Mform @ v) / (np.linalg.norm(Mform) * np.linalg.norm(v))
                worst_null = max(worst_null, rr)
            unbL = mx(GL_[np.ix_(UNB, range(21))])
            wd.append(dict(M=M, q=q, mult=mult, null_resid=worst_null, unbroken_long=unbL))
            log(f'    Ward: M = {M:g}, q = {q:g}, multiplier {"on " if mult else "off"}: pure-gauge residual '
                f'|M v|/(|M||v|) = {worst_null:.2e}; unbroken longitudinal max {unbL:.1e}')
ok2b = all(w['null_resid'] < 1e-12 for w in wd if w['mult']) and all(w['null_resid'] > 1e-6 for w in wd if not w['mult'])
ok2 = ok2a and ok2b
log(f'[{"PASS" if ok2 else "FAIL"}] C2: 12 unbroken massless, 9 broken massive; Gamma_T(0) -> 2c4 M_V^2 as M -> 0 '
    f'(2c4 = f0/4pi^2 = 4 f0/16pi^2), tr M_V^2 = 13; pure gauge null with the multiplier (stationary background), '
    f'not without it')
res['C2'] = dict(ok=bool(ok2), trMV2=trMV2, rec_broken_eigs=list(ev_rec), byM=c2, ward=wd)

# ------------------------------------------------------------------------------------------------ C3
log('')
log('C3  independent direct momentum integration (D-eigenbasis, divided differences), M = 0.3, f = e^{-u}')
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
gam = [np.kron(s1, s) for s in (s1, s2, s3)] + [np.kron(s2, I2)]
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]
assert all(np.allclose(gam[m] @ gam[n] + gam[n] @ gam[m], 2 * (m == n) * np.eye(4)) for m in range(4) for n in range(4))
M3 = 0.3
s3v = np.sqrt(M3)
DF = d5['DF1'] * s3v
tau = 1.0
tg, wg = np.polynomial.legendre.leggauss(16)
tg = 0.5 * (tg + 1)
wg = 0.5 * wg


def gpp(z):
    return (4 * tau ** 2 * z * z - 2 * tau) * np.exp(-tau * z * z)


def gp(z):
    return -2 * tau * z * np.exp(-tau * z * z)


def gdd(la, lb):
    """divided difference g'[a,b]: explicit quotient when |a-b| > 0.05, GL integral of g'' otherwise."""
    X = la[:, None]
    Yv = lb[None, :]
    dif = X - Yv
    close = np.abs(dif) <= 0.05
    quot = (gp(X) - gp(Yv)) / np.where(close, 1.0, dif)
    integ = np.sum(wg[None, None, :] * gpp(Yv[:, :, None] + tg[None, None, :] * dif[:, :, None]), axis=2)
    return np.where(close, integ, quot)


def block_basis(Pb):
    w, V = np.linalg.eigh(Pb)
    return V[:, w > 0.5]


blocks = {'L': block_basis(d5['PLb']), 'R': block_basis(d5['PRb'])}


def direct(ops, q, nk0=56, nkp=48, Lk=7.0):
    """ops: dict name -> (block, list of 4x4-structure (gamma, finite op on C^32))"""
    pm = np.sqrt(q)
    x0, w0 = np.polynomial.legendre.leggauss(nk0)
    k0s, wk0 = Lk * x0, Lk * w0
    xp, wpp = np.polynomial.legendre.leggauss(nkp)
    kps, wkp = 0.5 * Lk * (xp + 1), 0.5 * Lk * wpp
    out = {nm: 0.0 for nm in ops}
    for bname, Bm in blocks.items():
        DFb = Bm.conj().T @ DF @ Bm
        nb = DFb.shape[0]
        Ib = np.eye(nb)
        gb = [np.kron(g, Ib) for g in gam]
        G5 = np.kron(g5, DFb)
        opsb = {}
        for nm, (blk, lst) in ops.items():
            if blk != bname and blk != 'both':
                continue
            opsb[nm] = [np.kron(gm, Bm.conj().T @ X @ Bm) for (gm, X) in lst]
        if not opsb:
            continue
        for i0, k0 in enumerate(k0s):
            for ip, kp in enumerate(kps):
                Db = -(k0 * gb[0] + kp * gb[1]) + G5
                Da = -((k0 + pm) * gb[0] + kp * gb[1]) + G5
                la, Ua = np.linalg.eigh(Da)
                lb, Ub = np.linalg.eigh(Db)
                W = gdd(la, lb)
                wt = wk0[i0] * wkp[ip] * 4 * np.pi * kp * kp / (2 * np.pi) ** 4
                for nm, lst in opsb.items():
                    acc = 0.0
                    for O in lst:
                        Ot = Ua.conj().T @ O @ Ub
                        acc += np.sum(W * np.abs(Ot) ** 2)
                    out[nm] += wt * acc / len(lst)
    return out


iWR = md['iT'][13]
iY = md['iT'][11]
r_part = [i for i, l in enumerate(md['Elab']) if l == 'partner'][0]
r_rad = md['Elab'].index('radial')
ops = {'WR_T': ('R', [(gam[m], iWR) for m in (1, 2, 3)]), 'Y_T': ('both', [(gam[m], iY) for m in (1, 2, 3)]),
       'Y_L': ('both', [(gam[0], iY)]), 'WR_L': ('R', [(gam[0], iWR)]),
       'S_partner': ('R', [(g5, md['DS'][r_part])]), 'S_radial': ('R', [(g5, md['DS'][r_rad])])}
c3 = []
okc3 = True
for q in (0.1, 0.8, 3.0):
    Kc = pair_kernels(fe, np.array([q]), M3, mult=False)
    KLc = L_kernel(fe, np.array([q]))
    GT = assemble_T(d5, Kc, KLc, 1.0, 0)
    GLc = assemble_L(d5, Kc, 0)
    GSc = assemble_S(d5, Kc, 0)
    closed = {'WR_T': np.real(GT[13, 13]), 'Y_T': np.real(GT[11, 11]), 'Y_L': np.real(GLc[11, 11]),
              'WR_L': np.real(GLc[13, 13]), 'S_partner': np.real(GSc[r_part, r_part]),
              'S_radial': np.real(GSc[r_rad, r_rad])}
    dA = direct(ops, q)
    dB = direct(ops, q, nk0=72, nkp=60, Lk=8.0)
    for nm in ops:
        rel = abs(dA[nm] - closed[nm]) / max(abs(closed[nm]), 1e-300)
        conv = abs(dA[nm] - dB[nm]) / max(abs(dB[nm]), 1e-300)
        relB = abs(dB[nm] - closed[nm]) / max(abs(closed[nm]), 1e-300)
        if nm == 'Y_L':
            log(f'    q = {q:4.2f}  {nm:10s}: direct {dB[nm]:+.3e} (closed form 0 by Ward); |direct|/|Y_T| = '
                f'{abs(dB[nm]) / abs(closed["Y_T"]):.1e}')
            c3.append(dict(q=q, op=nm, direct=dB[nm], closed=closed[nm], rel_to_YT=abs(dB[nm]) / abs(closed['Y_T'])))
            okc3 = okc3 and abs(dB[nm]) / abs(closed['Y_T']) < 1e-7
            continue
        log(f'    q = {q:4.2f}  {nm:10s}: closed {closed[nm]:+.10e}  direct {dB[nm]:+.10e}  rel.dev {relB:.1e} '
            f'(grid-convergence {conv:.1e})')
        c3.append(dict(q=q, op=nm, closed=closed[nm], direct=dB[nm], reldev=relB, conv=conv))
        if nm in ('WR_T', 'Y_T'):
            okc3 = okc3 and relB < 1e-6
log(f'[{"PASS" if okc3 else "FAIL"}] C3: closed form = direct evaluation to < 1e-6 relative at three momenta for W_R '
    f'(broken) and Y (unbroken); Y longitudinal vanishes (Ward, non-tautological)')
res['C3'] = dict(ok=bool(okc3), rows=c3)
log(f'\nSUMMARY controls: C1 {res["C1"]["ok"]}, C2 {res["C2"]["ok"]}, C3 {res["C3"]["ok"]}   ({time.time() - t0:.0f} s)')
with open(os.path.join(HERE, 'psc_controls_output.txt'), 'w') as fh:
    fh.write('\n'.join(LOG) + '\n')
with open(os.path.join(HERE, 'psc_controls.json'), 'w') as fh:
    json.dump(res, fh, indent=1, default=float)
