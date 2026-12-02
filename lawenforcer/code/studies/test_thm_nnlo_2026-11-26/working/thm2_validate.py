"""Test THM2 controls C2 (Buttazzo validation) and C3 (three-loop gauge vs MSS 1201.5868). Single process.
EXPECTED (before first run): C3 rel < 1e-10; C2 couplings at 1.22e19 within 3e-4 of the paper, lambda(M_Pl) -0.0143 +-
2e-4; M_t,stab(lambda_eff) ~171.5, M_t,stab(MS-bar lambda) ~171.1-171.2."""
import sys
sys.dont_write_bytecode = True
import math, pathlib, time
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import nnlo_lib as N

OUT = pathlib.Path(__file__).resolve().parent / 'out'
OUT.mkdir(exist_ok=True)
res = {}
t0 = time.time()


# ---------------- C3: MSS three-loop gauge, nG = 3, nt = 1, converted to Buttazzo form
def mss3(g1, g2, g3, yt, lam):
    a1, a2, a3 = [g * g / (4 * math.pi ** 2) for g in (g1, g2, g3)]
    at = yt * yt / (4 * math.pi ** 2); L = lam / (4 * math.pi ** 2); nG, nt = 3, 1
    b1 = a1 ** 2 * (a1 ** 2 * (489 / 512000 - 29 * nG / 2400 - 209 * nG ** 2 / 8640) + a1 * a2 * (783 / 51200 - 7 * nG / 6400)
                    - a1 * a3 * 137 * nG / 14400 + a2 ** 2 * (3401 / 20480 + 83 * nG / 1920 - 11 * nG ** 2 / 960)
                    - a2 * a3 * nG / 320 + a3 ** 2 * (275 * nG / 576 - 121 * nG ** 2 / 2160)
                    + nt * at * (-a1 * 2827 / 51200 - a2 * 471 / 2048 - a3 * 29 / 320 + at * (339 / 5120 + 303 * nt / 2560))
                    + L * (a1 * 27 / 3200 + a2 * 9 / 640 - L * 9 / 320))
    b2 = a2 ** 2 * (a1 ** 2 * (163 / 102400 - 7 * nG / 960 - 11 * nG ** 2 / 2880) + a1 * a2 * (561 / 10240 + 13 * nG / 1280)
                    - a1 * a3 * nG / 960 + a2 ** 2 * (-667111 / 110592 + 1603 * nG / 432 - 415 * nG ** 2 / 1728)
                    + a2 * a3 * 13 * nG / 64 + a3 ** 2 * (125 * nG / 192 - 11 * nG ** 2 / 144)
                    + nt * at * (-a1 * 593 / 10240 - a2 * 729 / 2048 - a3 * 7 / 64 + at * (57 / 1024 + 45 * nt / 512))
                    + L * (a1 * 3 / 640 + a2 * 3 / 128 - L * 3 / 64))
    b3 = a3 ** 2 * (a1 ** 2 * (-13 * nG / 7680 - 121 * nG ** 2 / 17280) - a1 * a2 * nG / 2560 + a1 * a3 * 77 * nG / 2880
                    + a2 ** 2 * (241 * nG / 1536 - 11 * nG ** 2 / 384) + a2 * a3 * 7 * nG / 64
                    + a3 ** 2 * (-2857 / 128 + 5033 * nG / 576 - 325 * nG ** 2 / 864)
                    + nt * at * (-a1 * 101 / 2560 - a2 * 93 / 512 - a3 * 5 / 8 + at * (9 / 128 + 21 * nt / 128)))
    return [4 * math.pi ** 2 * b for b in (b1, b2, b3)]


rng = np.random.default_rng(2611)
worst = 0.0
for _ in range(20):
    c = rng.uniform([0.4, 0.4, 0.4, 0.3, -0.05], [0.7, 0.7, 1.2, 1.0, 0.15])
    o = N.X_terms(*c)
    mine = [N.P16 ** 3 * o[k][2] for k in ('g1', 'g2', 'g3')]
    ref = mss3(*c)
    worst = max(worst, max(abs(m - r) / abs(r) for m, r in zip(mine, ref)))
res['C3'] = dict(max_rel=worst, PASS=bool(worst < 1e-10))
print('C3 three-loop gauge vs MSS: max rel', worst, res['C3']['PASS'], flush=True)

# ---------------- C2: Buttazzo inputs
BI = dict(Mt=173.34, Mh=125.15, als=0.1184, MW=80.384)
PAPER = dict(g1=0.6154, g2=0.5055, g3=0.4873, yt=0.3825, lam=-0.0143)
names = ['g1', 'g2', 'g3', 'yt', 'lam']


def at_mu(mu, **kw):
    a = dict(BI); a.update(kw)
    s = N.run(a.pop('Mt'), a.pop('Mh'), a.pop('als'), mu, **a)
    return dict(zip(names, s.y[:5, -1]))


rows = {}
for mu in (1.22e19, 1.2e19, 2.435e18):
    for lab, kw in (('NNLO', {}), ('NNLO_no_ybt', dict(ybt=False)), ('NNLO_no_g3_4', dict(g3_4=False)),
                    ('NLO', dict(L=2, g3_4=False)), ('NLO_no_ybt', dict(L=2, g3_4=False, ybt=False))):
        rows[f'{mu:.4g} {lab}'] = at_mu(mu, **kw)
        print(f'mu {mu:.4g} {lab:14s}', {k: round(float(v), 5) for k, v in rows[f"{mu:.4g} {lab}"].items()}, flush=True)
res['C2_couplings'] = rows
c = rows['1.22e+19 NNLO']
dev = {k: float(c[k] - PAPER[k]) for k in names}
res['C2_dev_1.22e19'] = dev
okc = all(abs(dev[k]) <= (2e-4 if k == 'lam' else 3e-4) for k in names)
print('C2 deviation from paper at 1.22e19:', dev, 'PASS' if okc else 'FAIL', flush=True)

# slopes at 1.22e19
def lamMPl(**kw):
    return at_mu(1.22e19, **kw)
base = lamMPl()
sl = dict(
    lam_Mt=(lamMPl(Mt=174.34)['lam'] - lamMPl(Mt=172.34)['lam']) / 2,
    lam_als=(lamMPl(als=0.1191)['lam'] - lamMPl(als=0.1177)['lam']) / 2,
    lam_Mh=(lamMPl(Mh=126.15)['lam'] - lamMPl(Mh=124.15)['lam']) / 2,
    yt_Mt=(lamMPl(Mt=174.34)['yt'] - lamMPl(Mt=172.34)['yt']) / 2,
    yt_als=(lamMPl(als=0.1191)['yt'] - lamMPl(als=0.1177)['yt']) / 2)
ref = dict(lam_Mt=-0.0066, lam_als=0.0018, lam_Mh=0.0029, yt_Mt=0.0051, yt_als=-0.0021)
res['C2_slopes'] = dict(code=sl, paper=ref, PASS=bool(all(abs(sl[k] / ref[k] - 1) <= 0.15 for k in ref)))
print('C2 slopes', sl, 'PASS' if res['C2_slopes']['PASS'] else 'FAIL', flush=True)


# M_t,stab
def mtstab(crit, **kw):
    def f(mt):
        ts, lam, le, s = N.lambda_eff_profile(mt, BI['Mh'], BI['als'], BI['MW'], **kw)
        return float((le if crit == 'eff' else lam).min())
    return brentq(f, 169.0, 174.0, xtol=1e-3)


st = {}
for lab, kw in (('NNLO', {}), ('NLO', dict(L=2, g3_4=False)), ('NLO_no_ybt', dict(L=2, g3_4=False, ybt=False))):
    for crit in ('eff', 'msbar'):
        st[f'{lab} {crit}'] = mtstab(crit, **kw)
        print(f'M_t,stab {lab:10s} {crit:5s} = {st[lab + " " + crit]:.3f}', flush=True)
st['NNLO eff, M_Pl=2.435e18'] = mtstab('eff', mu1=2.435e18)
print('M_t,stab NNLO eff to reduced M_Pl', st['NNLO eff, M_Pl=2.435e18'], flush=True)
res['C2_stab'] = dict(code=st, paper=171.53, PASS=bool(abs(st['NNLO eff'] - 171.53) <= 0.15))
print('C2 stab PASS' if res['C2_stab']['PASS'] else 'C2 stab FAIL', flush=True)
res['E6c_input'] = dict(dlam=dev['lam'], slope=sl['lam_Mt'], dMt=abs(dev['lam'] / sl['lam_Mt']))
res['sec'] = time.time() - t0
N.save(OUT / 'thm2_validate.json', res)
print('done', res['sec'], flush=True)
