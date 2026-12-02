"""Item 2 (a): dK1 by part (scalars, vectors, fermions), GL-HS's projected heavy subspaces against exact heavy
eigenvalues (heavy-light mixing kept, light-light pairs excluded), at the H record of P1 or P2; also dl_1loop (the b^4
coefficient) with exact heavy fermion eigenvalues (the seesaw mixing), by a polynomial fit of W along b.
Usage: python rb2b_fullparts.py [P1|P2]"""
import sys, json, pathlib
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
kp = o['_keep']; HP = kp['HP']; v = kp['gw']['v']; K = o['K']; B = o['B']


def dK(fun, das=(1e-3, 5e-4)):
    D = [(fun(1 + d) - fun(1 - d)) / (2 * d) / (2 * v ** 4) for d in das]
    return (4 * D[1] - D[0]) / 3


res = {}
for part in ('S', 'V', 'F'):
    res['proj_' + part] = dK(lambda a: HP.w2(a)[1][part])
    res['full_' + part] = dK(lambda a: HP.w2_full(a, parts=True)[1][part])
res['proj'] = res['proj_S'] + res['proj_V'] + res['proj_F']
res['full'] = res['full_S'] + res['full_V'] + res['full_F']
print(f'{P}: K {K:.8f}  dK1 by part (projected | exact eigenvalues):')
for part in ('S', 'V', 'F'):
    print(f'  {part}: {res["proj_" + part]:+.7f} | {res["full_" + part]:+.7f}')
print(f'  total: {res["proj"]:+.7f} | {res["full"]:+.7f}   (dK1/K {res["proj"] / K:+.4f} | {res["full"] / K:+.4f})')
# w2 at a = 1 by part, for orientation
w2p, pp = HP.w2(1.0); w2f, pf = HP.w2_full(1.0, parts=True)
print('  w2(1)/v^4 by part (projected | exact): ' + '  '.join(f'{k} {pp[k] / v ** 4:+.6e} | {pf[k] / v ** 4:+.6e}' for k in pp))
res['w2_proj'] = {k: x / v ** 4 for k, x in pp.items()}; res['w2_full'] = {k: x / v ** 4 for k, x in pf.items()}
# the fermion mass spectrum at v n (per v^2) and the third family's Dirac masses along r (per v^2, per b^2)
for i, (Mn, Mr) in enumerate(zip(HP.MFn, HP.MFr)):
    wn = np.linalg.eigvalsh(Mn @ Mn.conj().T); wr = np.linalg.eigvalsh(Mr @ Mr.conj().T)
    print(f'  family {i}: heavy mass^2/v^2 at n {np.round(wn[wn > 1e-8], 6).tolist()};  Dirac mass^2/(b v)^2 along r '
          f'(nonzero) {np.round(wr[wr > 1e-12], 6).tolist()}')


# dl_1loop with the exact heavy fermion eigenvalues (the projected scalars and vectors kept): W_exactF(1, b)
def W_exactF(a, b):
    v_, mu = HP.v, HP.mu
    Ms = v_ * v_ * (HP.PH(a, b) - HP.lam_h * np.diag(HP.PD))
    ms = np.linalg.eigvalsh(HP.Q.T @ Ms @ HP.Q)
    MV = v_ * v_ * (a * a * HP.MVn + b * b * HP.MVr + 2 * a * b * HP.MVnr)
    mv = np.linalg.eigvalsh(HP.Qv.T @ MV @ HP.Qv)
    mf = []
    for Mn, Mr in zip(HP.MFn, HP.MFr):
        MF = v_ * (a * Mn + b * Mr); A = MF @ MF.conj().T
        wf = np.linalg.eigvalsh(A)
        A0 = v_ * v_ * a * a * (Mn @ Mn.conj().T); w0 = np.linalg.eigvalsh(A0)
        nh = int((w0 > 1e-8 * v_ * v_).sum())                    # the heavy count at b = 0: take the largest nh
        mf += list(wf[len(wf) - nh:]) if nh else []
    return R.K64 * (R.part_cw(ms, 1.5, 1, mu) + R.part_cw(mv, 5 / 6, 3, mu) + R.part_cw(np.array(mf), 1.5, -2, mu))


ts = (0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04)
X = np.array([[1, t ** 2, t ** 4, t ** 6] for t in ts])
for tag, fn in (('projected', lambda t: HP.W(1.0, t)), ('exact heavy fermions', lambda t: W_exactF(1.0, t))):
    co, *_ = np.linalg.lstsq(X, np.array([fn(t) for t in ts]), rcond=None)
    res['dl_1loop_' + tag.split()[0]] = 4 * co[2] / v ** 4
    res['w2fit_' + tag.split()[0]] = co[1] / v ** 4
    print(f'  dl_1loop ({tag}) {4 * co[2] / v ** 4:+.7f}; w2(1)/v^4 by the fit {co[1] / v ** 4:+.6e}')
lamf = lambda dk, dl1: 4 * (o['Lam_h'] - (K + dk) ** 2 / (4 * B)) + o['dl_mf'] + dl1
for tag, dk, dl1 in (('GL-HS formula', 0.0, o['dl_1loop']), ('+ dK1 projected', res['proj'], o['dl_1loop']),
                     ('+ dK1 exact', res['full'], o['dl_1loop']),
                     ('+ dK1 exact, dl_1loop exact-F', res['full'], res['dl_1loop_exact'])):
    lam = lamf(dk, dl1); Mh, _ = R.Mh_of(lam)
    print(f'  {tag:32s} lambda {lam:+.6f}  M_h {Mh}')
    res['Mh_' + tag] = Mh; res['lam_' + tag] = lam
R.jdump(res, HERE / f'rb2b_fullparts_{P}.json')
