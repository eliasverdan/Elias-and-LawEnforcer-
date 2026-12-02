"""Test THM controls C1 (Check IH-R reproduced), C2 (two-loop SM betas), C4 (external Buttazzo numbers, feeds E6).
EXPECTED (written before first run): C1 within tolerances (M_t* k=1 172.37 +- 0.01); C2 two-loop gauge/top parts agree
to 1e-12 relative; C4 lambda(M_Pl) within ~0.002 of -0.0143, M_t,stab within ~0.3 GeV of 171.53.
Usage: py -3.11 -u thm_controls.py > thm_controls_run1_output.txt"""
import sys
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import math, time, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import thm_lib as T
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
GH, SL = T.GH, T.SL
t0 = time.time()
out = {}
log = lambda m: print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)

# ---------------- C2: two-loop betas, independent transcription (g1 GUT-normalised)
k1 = 1 / (16 * math.pi ** 2)


def beta_mine(y):
    g1, g2, g3, yt, lam = y
    G1, G2, G3, Y = g1 * g1, g2 * g2, g3 * g3, yt * yt
    b1 = [41 / 10, -19 / 6, -7]
    bij = [[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]]
    dt = [17 / 10, 3 / 2, 2]
    gs, Gs = [g1, g2, g3], [G1, G2, G3]
    one = [k1 * b1[i] * gs[i] ** 3 for i in range(3)]
    two = [k1 * k1 * gs[i] ** 3 * (sum(bij[i][j] * Gs[j] for j in range(3)) - dt[i] * Y) for i in range(3)]
    one.append(k1 * yt * (4.5 * Y - 17 / 20 * G1 - 9 / 4 * G2 - 8 * G3))
    two.append(k1 * k1 * yt * (-12 * Y * Y + Y * (393 / 80 * G1 + 225 / 16 * G2 + 36 * G3 - 12 * lam) + 6 * lam ** 2
                               + 1187 / 600 * G1 ** 2 - 9 / 20 * G1 * G2 + 19 / 15 * G1 * G3 - 23 / 4 * G2 ** 2
                               + 9 * G2 * G3 - 108 * G3 ** 2))
    return np.array(one), np.array(two)


def split_glh(y):
    """separate GH.beta_sm into loop orders: scale gauge, yt by s, lambda by s^2; 1-loop ~ s^3 (s^4 for lambda)."""
    y = np.array(y)
    def sc(s):
        z = y.copy(); z[:4] *= s; z[4] *= s * s
        return np.array(GH.beta_sm(0, z))
    s = 2.0
    b1v, b2v = sc(1.0), sc(s)
    pw1 = np.array([3, 3, 3, 3, 4.]); pw2 = pw1 + 2
    two = (b2v - s ** pw1 * b1v) / (s ** pw2 - s ** pw1)
    one = b1v - two
    return one, two


rng = np.random.default_rng(2611)
worst = [0, 0]
for _ in range(6):
    y = [rng.uniform(.3, .7), rng.uniform(.4, .7), rng.uniform(.5, 1.2), rng.uniform(.4, 1.), rng.uniform(-.02, .13)]
    o1, o2 = split_glh(y); m1, m2 = beta_mine(y)
    worst[0] = max(worst[0], float(np.max(np.abs(o1[:4] - m1) / np.abs(m1))))
    worst[1] = max(worst[1], float(np.max(np.abs(o2[:4] - m2) / np.abs(m2))))
out['C2'] = dict(worst_rel_one=worst[0], worst_rel_two=worst[1], PASS=bool(max(worst) < 1e-8),
                 lambda_note='two-loop lambda coefficients: GL-C sm_twoloop_control (21 coefficients, CONTROL PASS)')
log(f'C2: gauge+top one-loop worst rel {worst[0]:.1e}, two-loop worst rel {worst[1]:.1e}: PASS {out["C2"]["PASS"]}')

# ---------------- C4: external numbers (Buttazzo et al. 1307.3536, recalled)
MPL = 1.2209e19


def run_to(lMt, Mt, als, mu, dense=False):
    return solve_ivp(GH.beta_sm, (math.log(Mt), math.log(mu)), GH.sm_init(lMt, Mt=Mt, als=als), method='DOP853',
                     rtol=1e-11, atol=1e-14, dense_output=dense)


def lam_mpl(Mt, als, Mh):
    return float(run_to(SL.lam_Mt_observed(Mh, Mt), Mt, als, MPL).y[4, -1])


def lam_min(Mt, als, Mh):
    s = run_to(SL.lam_Mt_observed(Mh, Mt), Mt, als, MPL, True)
    ts = np.linspace(math.log(1e8), math.log(MPL), 800)
    return float(s.sol(ts)[4].min())


lp = lam_mpl(173.34, 0.1184, 125.15)
dl_dmt = (lam_mpl(173.84, .1184, 125.15) - lam_mpl(172.84, .1184, 125.15))
mt_stab = brentq(lambda m: lam_min(m, 0.1184, 125.15), 168, 176, xtol=1e-4)
E6_from_lpl = abs(lp - (-0.0143)) / abs(dl_dmt)
out['C4'] = dict(lam_MPl=lp, buttazzo=-0.0143, dlam_dMt=dl_dmt, buttazzo_slope=-0.0066, Mt_stab=mt_stab,
                 Mt_stab_buttazzo=171.53, E6_stab=abs(mt_stab - 171.53), E6_lpl=E6_from_lpl,
                 E6=max(abs(mt_stab - 171.53), E6_from_lpl))
log(f'C4: lambda(M_Pl) {lp:+.5f} (Buttazzo -0.0143), dlam/dMt {dl_dmt:+.5f} (-0.0066); M_t,stab {mt_stab:.3f} '
    f'(171.53): E6 = {out["C4"]["E6"]:.3f} GeV')
T.save(T.OUT / 'thm_controls.json', out)

# ---------------- C1: Check IH-R reproduced
tgt = {0.5: 3.4310e9, 1.0: 1.2195e10, 2.0: 2.2019e10}
tgt_ii = {0.5: 0.42, 1.0: 0.46, 2.0: 0.42}
c1 = {}
for k in (0.5, 1.0, 2.0):
    F = T.ri_F(k)
    p = SL.Profile(F['x'], T.xi_eff(k), 'i', lam_x=F['lam'])
    h = SL.H_scan(p, 1.0, True)['H_max']
    hii, _ = T.hmax_ii(k, 172.57)
    c1[str(k)] = dict(H_max_i=h, target=tgt[k], rel=abs(h / tgt[k] - 1), ratio_ii=hii / T.H_K1, target_ii=tgt_ii[k],
                      Mh_i=p.Mh)
    log(f'C1 k={k}: H_max(i) {h:.4e} (target {tgt[k]:.4e}, rel {abs(h / tgt[k] - 1):.1e}), M_h {p.Mh:.4f}; '
        f'measured-M_h ratio {hii / T.H_K1:.3f} (target {tgt_ii[k]})')
m1 = T.mt_star(1.0)
c1['Mt_star_k1'] = m1
c1['PASS'] = bool(all(c1[str(k)]['rel'] < 1e-4 and abs(c1[str(k)]['ratio_ii'] - tgt_ii[k]) < 0.006
                      for k in (0.5, 1.0, 2.0)) and abs(m1 - 172.37) <= 0.01)
log(f'C1: M_t* (k=1) {m1:.4f} (172.37): PASS {c1["PASS"]}')
out['C1'] = c1
out['sec'] = time.time() - t0
T.save(T.OUT / 'thm_controls.json', out)
log('done')
