"""Test THM2: M_t* on NNLO couplings, control C1, C4 and the budget (PROTOCOL_THM2 s.3-s.6). One process.
EXPECTED (before first run): C1 172.344; central 172.4-172.6; E5c ~0.2; E4 small.
Usage: py -3.11 -u thm2_budget.py > thm2_budget_run1_output.txt"""
import sys
sys.dont_write_bytecode = True
import math, pathlib, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
W = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(W))
import nnlo_lib as N
sys.path.insert(0, str(N.NOTES / 'test_thm_2026-11-26' / 'working'))
import thm_lib as T   # read-only (asserts THM's own freeze)
SL, IC, GH = T.SL, T.IC, T.GH
K16 = SL.K16


class Profile2(SL.Profile):
    def __init__(self, x, xi_x, Mt, als, Mh, L=3, g3_4=True, ybt=True, dlam=0.0, dyt=0.0):
        self.x = float(x); self.mu1 = self.x * SL.MR; self.Mt = Mt; self.als = als; self.way = 'ii'
        self.t0 = math.log(Mt); self.t1 = math.log(self.mu1)
        self.sol = N.run(Mt, Mh, als, self.mu1, L=L, g3_4=g3_4, ybt=ybt, dlam=dlam, dyt=dyt, dense=True)
        self.lam_Mt = float(self.sol.y[4, 0]); self.lam_x = float(self.sol.y[4, -1]); self.Mh = Mh
        self.xi_x = float(xi_x)

        def dxi(t, z):   # identical to Check IH's one-loop xi running
            g1, g2, g3, yt, lam = self.sol.sol(t)[:5]
            return [(z[0] - 1.0 / 6.0) * (12 * lam + 6 * yt * yt - 4.5 * g2 * g2 - 1.5 * 0.6 * g1 * g1) * K16]
        self.xsol = solve_ivp(dxi, (self.t1, self.t0), [self.xi_x], method='DOP853', rtol=1e-11, atol=1e-14,
                              dense_output=True)

    def at(self, t):
        t = np.asarray(t, float)
        if np.any(t > self.t1 + 1e-9) or np.any(t < self.t0 - 1e-9):
            raise ValueError('scale outside the profile')
        g1, g2, g3, yt, lam = self.sol.sol(t)[:5]
        xi = self.xsol.sol(t)[0]
        return dict(g2s=g2 * g2, gps=0.6 * g1 * g1, yt2=yt * yt, lam=lam, xi=xi, g1=g1, g2=g2, g3=g3, yt=yt)


def V2(h, H, prof, kmu2=1.0):
    """THM potential + flat two-loop lambda_eff^(2) h^4/4 (E4 sizing)."""
    h = np.asarray(h, float)
    R = 12.0 * H * H; mu2 = kmu2 * (h * h + R)
    c = prof.at(0.5 * np.log(mu2))
    s = np.log(h * h / mu2)
    return SL.V(h, H, prof, kmu2) + 0.25 * h ** 4 * N.lam_eff_2(c['g1'], c['g2'], c['g3'], c['yt'], s)


def lnB(prof, kmu2=1.0, Bc=IC.B_CRIT, two=False):
    if two:
        st = SL.stationary(lambda h: V2(h, T.H_K1, prof, kmu2), IC.H_LO_FAC * T.H_K1, IC.H_HI_FAC * prof.mu1)
        B = 0.0 if st['dV'] is None else (float('inf') if math.isinf(st['dV']) else
                                          8 * math.pi ** 2 * st['dV'] / (3 * T.H_K1 ** 4))
    else:
        B = SL.B_of(T.H_K1, prof, kmu2)['B']
    if math.isinf(B):
        return 50.0
    return float(np.clip(math.log(max(B, 1e-300) / Bc), -50, 50))


def prof(k=1.0, Mt=172.5, als=T.ALS0, Mh=T.MH0, dxi=0.0, **kw):
    F = T.ri_F(k)
    return Profile2(F['x'], T.xi_eff(k) + dxi, Mt, als, Mh, **kw)


def mt_star(k=1.0, als=T.ALS0, Mh=T.MH0, dxi=0.0, kmu2=1.0, Bc=IC.B_CRIT, two=False, **kw):
    f = lambda mt: lnB(prof(k, mt, als, Mh, dxi, **kw), kmu2, Bc, two)
    return brentq(f, 168.0, 178.0, xtol=1e-3)


if __name__ == '__main__':
    t0 = time.time()
    res = {}
    # C1a: beta identity with glh_lib at two loops
    rng = np.random.default_rng(7)
    b2 = N.make_beta(2, False)
    worst = 0.0
    for _ in range(20):
        y = list(rng.uniform([0.4, 0.4, 0.5, 0.3, -0.05], [0.7, 0.7, 1.2, 1.0, 0.15]))
        a = np.array(b2(0, y + [0.0, 0.0])[:5]); b = np.array(GH.beta_sm(0, y))
        worst = max(worst, float(np.max(np.abs(a - b) / np.abs(b))))
    res['C1_beta'] = dict(max_rel=worst, PASS=bool(worst < 1e-12))
    print('C1 beta identity max rel', worst, flush=True)
    NLO_OFF = dict(L=2, g3_4=False, ybt=False)
    TASKS = {
        'C1_nlo_off': NLO_OFF,
        'central': {},
        'L2_ybt': dict(L=2, g3_4=False), 'L1_ybt': dict(L=1, g3_4=False),
        'no_ybt': dict(ybt=False), 'no_g3_4': dict(g3_4=False),
        'k0.5': dict(k=0.5), 'k2': dict(k=2.0),
        'xi_corr_k1': dict(dxi=T.XI_SHIFT[1.0]),
        'mu2_q': dict(kmu2=0.25), 'mu2_4': dict(kmu2=4.0),
        'two_loop_V': dict(two=True),
        'lamth_up': dict(dlam=0.0003), 'lamth_dn': dict(dlam=-0.0003),
        'ytth_up': dict(dyt=0.0005), 'ytth_dn': dict(dyt=-0.0005),
        'yt_4loopQCD': dict(dyt=-0.00244),
        'Mh_p1': dict(Mh=125.31), 'Mh_m1': dict(Mh=125.09),
        'als_m2': dict(als=0.1162), 'als_m1': dict(als=0.1171), 'als_p1': dict(als=0.1189), 'als_p2': dict(als=0.1198),
        'Ne50': dict(Bc=150.0), 'Ne70': dict(Bc=210.0),
    }
    for name, kw in TASKS.items():
        t = time.time()
        m = mt_star(**kw)
        res[name] = dict(kw=kw, Mt_star=m)
        print(f'[{time.time() - t0:6.0f} s] {name:12s} {kw} -> M_t* {m:.4f} ({time.time() - t:.0f} s)', flush=True)
        N.save(W / 'out' / 'thm2_budget.json', res)
    c = res['central']['Mt_star']
    p0 = prof(Mt=c)
    sc = SL.H_scan(p0, 1.0, True)
    res['C4'] = dict(H_max=sc['H_max'], ratio=sc['H_max'] / T.H_K1, PASS=bool(abs(sc['H_max'] / T.H_K1 - 1) < 0.01),
                     flags=sc['flags'])
    print('C4', res['C4'], flush=True)
    res['sec'] = time.time() - t0
    N.save(W / 'out' / 'thm2_budget.json', res)
    print('done', flush=True)
