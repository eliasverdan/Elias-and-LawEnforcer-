"""Item 2, scale test at H* (or P2's H record): the matching done at mu in {m_R/2, m_R/sqrt2, m_R, sqrt2 m_R, 2 m_R}
with the full-theory couplings run to mu (above m_R the down-run itself; below m_R the gauge/Yukawa and quartic runs
continued down), the light state recomputed at mu (lowest M4 state of c(mu)), the tuning re-set to make it massless at
mu, every log at mu, v and the GW stiffness B held, the SM side matched at mu. If the one-loop cubic is the missing
same-order piece, GL-HS's formula should drift with mu and the corrected one should not.
Usage: python rb4_scale.py [P1|P2]  -> rb4_scale_<P>.json"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import solve_ivp
import rb_lib as R
import rb_eval as EV

P = sys.argv[1] if len(sys.argv) > 1 else 'P1'
HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
H = [json.loads(l) for l in open(OUT / f'E2_{P}.jsonl') if json.loads(l)['kind'] == 'H'][-1]
rc = H['rec']
st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0) if P == 'P1' else dict(fm=1e-5, pat='H', mend=R.MR, g0=R.G0)
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
Lb = H['Lb']; y, s, sig = rc['y'], rc['s'], rc['sig']
su = R.up_run(S, st, y, s, 1.05 * Lb)
# gauge/Yukawa below m_R: the same right-hand side integrated downward from m_R
names = S.names


def rhs_gy(t, vv):
    g, fam = su.unpack(vv)
    dg, dfam, _ = S.beta_gy(g, fam)
    return np.array([dg['4'], dg['L'], dg['R']] + [dfam[i][x] for i in range(3) for x in names])


tm = math.log(R.MR); tlo = math.log(R.MR / 2.0) - 0.01
sl = solve_ivp(rhs_gy, (tm, tlo), su.sol(tm), method='DOP853', rtol=1e-11, atol=1e-13, dense_output=True)
gy = lambda t: (su.sol(t) if t >= tm else sl.sol(t))
c0 = 1e4 * S.cN.copy(); c0[R.NN:] = 0.0
for k, v in rc['b_nonzero'].items():
    c0[int(k)] = float(v)
sd = solve_ivp(lambda t, c: be(c, gy(t)), (math.log(Lb), tlo), c0, method='DOP853', rtol=1e-11, atol=1e-14,
               dense_output=True)
assert sd.status == 0
# GW point and B from the record's construction (own code; the crossing lies above m_R)
gw = R.gw_point(S, sd, su, S.vD5)                    # the crossing mu* lies above m_R (up-run solution valid)
v = gw['v']; B = gw['B']
R.log(f'{P}: GW mu* {gw["mu"]:.6e} B {B:.8f} v {v:.6e} (record B {rc["GW"]["B"]:.8f})')
res = dict(P=P, B=B, v=v, mu_star=gw['mu'], rows=[])
for fac in (0.5, 2 ** -0.5, 1.0, 2 ** 0.5, 2.0):
    mu = fac * R.MR; t = math.log(mu)
    c = sd.sol(t); g, fam = su.unpack(gy(t))
    Vpp = np.tensordot(c, S.H_D5, axes=1)
    Mu, Md, E, _ = R.light_block(Vpp, ix)
    lf = R.light_fit(Mu, Md, E, sig)
    r = R.real_dir(lf['h'], ix)
    pc = R.plane_coefs(S, c, r)
    PH = R.PlaneH(S, c, r)
    PD = np.zeros(S.C.n); PD[ix.DOUB] = 1.0
    dl_mf, _, _ = EV.tree_exchange(S, PH, lf['lam_h'], r, PD)
    HP = EV.HeavyPlane(S, ix, PH, g, fam, v, lf['lam_h'], r, mu)
    bf = HP.b_fit(1.0); dl1 = 4 * bf['w4'] / v ** 4
    dK1, _ = EV.dK1_of(HP, v, steps=(1e-3, 5e-4))
    stf = EV.stiffness_tuned(S, ix, c, v, lf['lam_h'], mu, B)
    K, Lh = pc['K'], pc['Lam']
    row = dict(fac=fac, mu=mu, lam_h=lf['lam_h'], tb=lf['tb'], E=lf['Enorm'], K=K, Lam_h=Lh, lD=pc['lD'], dl_mf=dl_mf,
               dl_1loop=dl1, dK1=dK1, K_plus_dK1=K + dK1, B_t=stf['B_t'])
    for tag, dk, Bx in (('GLHS', 0.0, B), ('a', dK1, B), ('ab', dK1, stf['B_t'])):
        lam = 4 * (Lh - (K + dk) ** 2 / (4 * Bx)) + dl_mf + dl1
        Mh, _ = R.Mh_of(lam, mu)
        row['lam_' + tag] = lam; row['Mh_' + tag] = Mh
    lam_s = 4 * Lh - K * K / B * (1 + 2 * dK1 / K) + dl_mf + dl1
    row['lam_strict_a'] = lam_s; row['Mh_strict_a'] = R.Mh_of(lam_s, mu)[0]
    res['rows'].append(row)
    R.log(f'  mu = {fac:.4f} m_R: lam_h {lf["lam_h"]:.6f} tb {lf["tb"]:.6f} |E| {lf["Enorm"]:.6f}  K {K:.6f} Lam_h {Lh:.6f} '
          f'dK1 {dK1:+.6f} K+dK1 {K + dK1:.6f}  dl_1loop {dl1:+.6f}  M_h: GL-HS {row["Mh_GLHS"]}, +dK1 {row["Mh_a"]}, '
          f'+dK1+B_t {row["Mh_ab"]}, strict {row["Mh_strict_a"]}')
R.jdump(res, HERE / f'rb4_scale_{P}.json')
