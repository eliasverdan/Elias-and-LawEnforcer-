"""Item 2 (a) diagnostics at H*: where dK1 comes from, and why the full-spectrum variant differs from GL-HS's projected
convention. dK1 = w2'(1) / (2 v^4), w2(a) the b^2 coefficient of the heavy one-loop potential on phi = v (a n + b r).
Decomposition: (i) by part (scalars, vectors, fermions) and, for the scalars, by sector of the heavy states; (ii) the
full scalar space with heavy-light mixing allowed for one light class at a time (Goldstones G, radial n, light r, the
three zero modes Z = h's SU(2)_L / CP partners), with the light masses as they are at m_R or set to zero.
Usage: python rb2_dk1diag.py [P1|P2]"""
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rb_lib as R
import rb_eval as EV

P = sys.argv[1] if len(sys.argv) > 1 else 'P1'
HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
H = [json.loads(l) for l in open(OUT / f'E2_{P}.jsonl') if json.loads(l)['kind'] == 'H'][-1]
rc = H['rec']
st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0) if P == 'P1' else dict(fm=1e-5, pat='H', mend=R.MR, g0=R.G0)
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
o = EV.evaluate(S, ix, be, st, H['Lb'], rc['y'], rc['s'], rc['sig'], rc['b_nonzero'], item2=False, keep=True)
kp = o['_keep']; HP = kp['HP']; PH = kp['PH']; v = kp['gw']['v']; mu = st['mend']; lam_h = kp['lf']['lam_h']
K = o['K']; B = o['B']
N = S.C.n; n = S.nD5; r = kp['r']
G9 = R.goldstones(S)
# light classes at (1, 0): G (9), n, r, Z (zero modes of the tuned Hessian on the complement)
Lv = np.concatenate([G9, n[:, None], r[:, None]], axis=1)
U0, sv, _ = np.linalg.svd(Lv, full_matrices=False); U0 = U0[:, sv > 1e-9 * sv.max()]
Pc = np.eye(N) - U0 @ U0.T
Hvac = PH(1, 0) - lam_h * np.diag(HP.PD)
w, V = np.linalg.eigh(Pc @ Hvac @ Pc)
Zm = V[:, np.abs(w) <= 1e-6]
print(f'zero modes on the complement: {Zm.shape[1]}; their doublet weight {np.round(np.sum(Zm[ix.DOUB] ** 2, axis=0), 12)}')
classes = dict(G=G9, n=n[:, None], r=r[:, None], Z=Zm)


def scal_parts(a, allow=(), zero_light=False):
    """scalar part of d^2 W/db^2 at b = 0 in the full space; heavy-heavy pairs always; heavy-light pairs for the light
    classes in allow; light-light never; diagonal terms heavy only."""
    M0 = v * v * (a * a * PH.Hn - lam_h * np.diag(HP.PD)); M1 = 2 * a * v * v * PH.Hnr; M2 = v * v * PH.Hr
    wv, Uv = np.linalg.eigh(M0)
    lab = np.array(['H'] * N, dtype=object)
    for nm, Qc in classes.items():
        ov = np.sum((Qc.T @ Uv) ** 2, axis=0)
        idx = np.argsort(-ov)[:Qc.shape[1]]
        lab[idx] = nm
    wl = wv.copy()
    if zero_light:
        wl[lab != 'H'] = 0.0
    A1 = Uv.T @ M1 @ Uv; A2 = Uv.T @ M2 @ Uv
    fp = EV.Fp_cw(wl, mu, 1.5); fpp = EV.Fpp_cw(wl, mu, 1.5)
    dw = wl[:, None] - wl[None, :]
    deg = np.abs(dw) < 1e-10 * max(1.0, np.abs(wl).max())
    with np.errstate(divide='ignore', invalid='ignore'):
        Gm = (fp[:, None] - fp[None, :]) / dw
    Gm[deg] = (0.5 * (fpp[:, None] + fpp[None, :]))[deg]
    heavy = lab == 'H'
    t1 = 2 * np.sum(fp[heavy] * np.diag(A2)[heavy])
    pair = heavy[:, None] & heavy[None, :]
    for nm in allow:
        li = lab == nm
        pair = pair | (heavy[:, None] & li[None, :]) | (li[:, None] & heavy[None, :])
    t2 = np.sum((Gm * A1 ** 2)[pair])
    return 0.5 * R.K64 * (t1 + t2), lab, wv


def w2_parts(a):
    tot, parts = HP.w2(a)
    return tot, parts


def dK(fun, das=(1e-3, 5e-4)):
    D = [(fun(1 + d) - fun(1 - d)) / (2 * d) / (2 * v ** 4) for d in das]
    return (4 * D[1] - D[0]) / 3


print(f'\n{P} H*: K {K:.8f} B {B:.8f} lam_h {lam_h:.8f} v {v:.6e} mu {mu:.4e}')
res = {}
# (i) projected (GL-HS convention) by part
for part in ('S', 'V', 'F'):
    res[f'proj_{part}'] = dK(lambda a: HP.w2(a)[1][part])
res['proj_total'] = dK(lambda a: HP.w2(a)[0])
print('projected (GL-HS convention): dK1 by part  S {proj_S:+.7f}  V {proj_V:+.7f}  F {proj_F:+.7f}  total '
      '{proj_total:+.7f}'.format(**res))
# full scalar space, heavy-heavy only (should equal the projected scalar part)
res['full_S_HH'] = dK(lambda a: scal_parts(a)[0])
for allow in (('G',), ('n',), ('r',), ('Z',), ('G', 'n', 'r', 'Z')):
    for zl in (False, True):
        key = 'full_S_' + ''.join(allow) + ('_m0' if zl else '')
        res[key] = dK(lambda a: scal_parts(a, allow=allow, zero_light=zl)[0])
for k in sorted(k for k in res if k.startswith('full_S')):
    print(f'  {k:22s} dK1 scalar part {res[k]:+.7f}')
# scalar part by sector of the heavy states (projected): the f'.M2 and pair terms attributed by the heavy eigenvector's
# weight on DOUB / Delta_R / Delta_L / coloured Sigma
_, lab, wv = scal_parts(1.0)
M0 = v * v * (PH.Hn - lam_h * np.diag(HP.PD)); wv, Uv = np.linalg.eigh(M0)
blocks = {'DOUB': ix.DOUB, 'R': list(range(S.C.off['R'], S.C.off['R'] + 60)),
          'L': list(range(S.C.off['L'], S.C.off['L'] + 60)), 'COLS': ix.COLB}
heavy = (lab == 'H')
wt = {b: np.sum(Uv[idx][:, :] ** 2, axis=0) for b, idx in blocks.items()}
print('\nheavy scalar states at (1, 0): count and mass^2/v^2 range by block (dominant weight):')
for b in blocks:
    sel = heavy & (wt[b] > 0.5)
    if sel.any():
        print(f'  {b:5s} {int(sel.sum()):4d}  {wv[sel].min() / v / v:+.5f} .. {wv[sel].max() / v / v:+.5f}')


def scal_sector(a, bname):
    M0 = v * v * (a * a * PH.Hn - lam_h * np.diag(HP.PD)); M1 = 2 * a * v * v * PH.Hnr; M2 = v * v * PH.Hr
    Q = HP.Q
    w_, U_ = np.linalg.eigh(Q.T @ M0 @ Q)
    Uf = Q @ U_
    A1 = Uf.T @ M1 @ Uf; A2 = Uf.T @ M2 @ Uf
    fp = EV.Fp_cw(w_, mu, 1.5); fpp = EV.Fpp_cw(w_, mu, 1.5)
    dw = w_[:, None] - w_[None, :]; deg = np.abs(dw) < 1e-10 * max(1.0, np.abs(w_).max())
    with np.errstate(divide='ignore', invalid='ignore'):
        Gm = (fp[:, None] - fp[None, :]) / dw
    Gm[deg] = (0.5 * (fpp[:, None] + fpp[None, :]))[deg]
    wb = np.sum(Uf[blocks[bname]] ** 2, axis=0)
    t1 = 2 * np.sum(fp * np.diag(A2) * wb)
    t2 = np.sum(Gm * A1 ** 2 * 0.5 * (wb[:, None] + wb[None, :]))
    return 0.5 * R.K64 * (t1 + t2)


for b in blocks:
    res[f'proj_S_{b}'] = dK(lambda a: scal_sector(a, b))
print('projected scalar part by block (weights): ' + '  '.join(f'{b} {res["proj_S_" + b]:+.7f}' for b in blocks))
# the tuned doublets alone vs untuned (what the tuning does to dK1)
lam_save = HP.lam_h
HP.lam_h = 0.0
res['proj_total_untuned_doublets'] = dK(lambda a: HP.w2(a)[0])
HP.lam_h = lam_save
print(f'projected total with the doublets untuned in the loop (lam_h -> 0; the light states still out): '
      f'{res["proj_total_untuned_doublets"]:+.7f}')
lamfun = lambda dk1: 4 * (o['Lam_h'] - (K + dk1) ** 2 / (4 * B)) + o['dl_mf'] + o['dl_1loop']
res['lambda_GLHS'] = lamfun(0.0)
for k in ('proj_total', 'full_S_GnrZ', 'full_S_GnrZ_m0'):
    dk1 = res[k] if k == 'proj_total' else res[k] + res['proj_V'] + res['proj_F']
    lam = lamfun(dk1); Mh, _ = R.Mh_of(lam)
    res[f'Mh_{k}'] = Mh
    print(f'  with dK1 = {dk1:+.7f} ({k}{"" if k == "proj_total" else " + projected V, F"}): lambda {lam:+.6f}, M_h {Mh}')
R.jdump(res, HERE / f'rb2_dk1diag_{P}.json')
