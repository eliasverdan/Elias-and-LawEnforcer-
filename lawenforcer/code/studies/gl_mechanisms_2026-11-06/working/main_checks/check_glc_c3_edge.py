"""Main-session cross-check of the GL-C referee's MUST-FIX 1 with GL-C's own code (read-only import).
(0.5681, D): below C1's M1 lower edge (9.0999e15), after the rematch at m_R(own), does method 1 (D5 zero above
mu_m) hold, and is rho' = M_WR'/m_R(own) inside the own band |ln rho'| <= u?  Referee: yes on 8.7345-8.8468e15."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, os, math, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
GLC = str(_REPO / "code/studies/gl_mechanisms_2026-11-06/glc")
sys.path.insert(0, GLC)
import numpy as np
import glc_common as G
import glc_thresholds as T

print('frozen prefix', G.assert_frozen(), flush=True)
t0 = time.time()
m = G.Model(npts=44)
w = m.w
emb = T.SMEmbed(m)
sm = T.sm_solution()


def gw_limit(su, Lb, mu_match):                     # copied from glc/c3_thresholds.py
    tm = math.log(mu_match)
    sd = m.run_down_1L(su, 1e4 * w.cN, Lb, tm)
    r = m.gw_method1(sd, su)
    if r is not None and 'MWR' in r:
        return dict(crossing=True, MWR=r['MWR'], v=r['v'], t_eval=r['tstar'], c=r['cs'], g=r['g'], fam=r['fam'], B=r['B'], sd=sd)
    r2 = m.gw_method2(sd, su, tm)
    g, fam = su.unpack(su.sol(tm))
    return dict(crossing=False, MWR=r2['MWR'], v=r2['v'], t_eval=tm, c=sd.sol(tm), g=g, fam=fam, B=r2['B'], sd=sd)


def own(gw, su, at_v=False, ln_kappa=0.0):            # copied from glc/c3_thresholds.py (second='portal')
    if at_v:
        tv = min(max(math.log(gw['v']), gw['sd'].t[-1]), gw['sd'].t[0])
        c = gw['sd'].sol(tv); g, fam = su.unpack(su.sol(tv))
    else:
        c, g = gw['c'], gw['g']
    sp = T.spectrum(m, emb, c, g, gw['v'], second='portal')
    D = T.thresholds_D(sp['heavy'], sp['rLQ'], ln_kappa=ln_kappa)
    r = T.mR_own(sm, D, ln_kappa=ln_kappa)
    r['spec'] = sp
    return r


case = (0.5681, 'D')
su = m.run_up(G.fam0_of(*case), 2.435e18)
for Lb in (8.70e15, 8.79e15, 8.84e15, 8.90e15, 9.0999e15):
    t1 = time.time()
    gw = gw_limit(su, Lb, G.MR)
    o = own(gw, su)
    o_v = own(gw, su, at_v=True)
    o_k = [own(gw, su, ln_kappa=math.log(k)) for k in (0.5, 2.0)]
    u = abs(math.log(o_v['MWR'] / o['MWR'])) + max(abs(math.log(x['MWR'] / o['MWR'])) for x in o_k)
    mu_m = o['mu']
    su_m = m.run_up(G.fam0_of(case[0], case[1], y3=o['yt']), 2.435e18, g0={'4': o['g4'], 'L': o['gL'], 'R': o['gL']}, mR=mu_m)
    gw2 = gw_limit(su_m, Lb, mu_m)
    rho_p = gw2['MWR'] / o['MWR']
    print(f"Lb {Lb:.4e}: crossing at W1's m_R {gw['crossing']}; m_R(own) {o['MWR']:.5e} (mu_m {mu_m:.5e}); "
          f"rematched crossing {gw2['crossing']} (mu*' {math.exp(gw2['t_eval']):.5e}); rho' {rho_p:.5f}; u {u:.5f}; "
          f"|ln rho'| {abs(math.log(rho_p)):.5f} -> {'IN' if abs(math.log(rho_p)) <= u else 'out'}; B' {gw2['B']:.5f}; "
          f"{time.time() - t1:.0f} s", flush=True)
print(f'done in {time.time() - t0:.0f} s')
