"""GL-I estimates (scoping; every number here is an ESTIMATE unless it is a plain conversion).

E1  r <-> V^(1/4): V = (3 pi^2/2) A_s r Mbar_Pl^4, A_s = 2.1e-9 (brief), Mbar_Pl = 2.435e18 GeV; H = sqrt(V/3)/Mbar_Pl.
    r window for Lambda_b = V^(1/4) in NOTE.md's window [0.4, 1.5]e16 GeV; Starobinsky r = 12/N^2 and the record's R6
    scalaron r = 8/N^2 (Test QG-I) for N = 50-60.
E2  W1's GW vacuum along the window: v, B, M_WR, scalon mass M_s = sqrt(8B) v, for lambda_N = 30 (the strong-coupling,
    compositeness reading) and lambda_N = 1, patterns (0.5681, D) and (0.5681, S), Lambda_b from 3e15 to 2e16 GeV.
    Below 1e16 GeV the GW scale mu* falls below m_R, so W1's flow is continued below m_R with W1's own PS RGEs (gauge
    and Yukawas run down from W1's m_R values to 5e12 GeV, then the usual up-run from there). W1 did not run there.
E3  Inflation with Lambda_b = V^(1/4): Hubble rate H(Lambda_b); the shape-blind Hubble mass 12 xi H^2 against the GW
    well. With V_GW = B phi^4 (ln(phi^2/v^2) - 1/2) + 6 xi H^2 phi^2 the broken minimum exists iff 6 xi H^2 < (2/e) B v^2
    and is the global minimum iff 6 xi H^2 < e^(-1/2) B v^2.  At xi = 1/6 (the record's conformal coupling of the spectral
    scalars) these read H < 0.858 sqrt(B) v and H < 0.779 sqrt(B) v.  xi_max = e^(-1/2) B v^2/(6 H^2) in general.
E4  Restoration after reheating: (a) high-T expansion, V_T = c_T T^2 phi^2 with c_T = [tr V'' + 3 tr M_V^2 + tr M_F M_F^dag]
    /24 per unit phi^2 from W1's spectrum at mu*: T_c = v sqrt(e^(-1/2) B/c_T), spinodal T_sp = v sqrt(2B/(e c_T));
    (b) free energy: (pi^2/90) g_heavy T^4 = B v^4/2.  Then the perturbative-reheating maximum temperature
    T_max = 0.449 (T_RH^2 H Mbar_Pl)^(1/4) (record: topology_cosmology SCOPING s.3.3 correction) must stay below T_c:
    T_RH < (T_c/0.449)^2/sqrt(H Mbar_Pl).
E5  Heavy neutrino masses at the GW vacuum (W1's Majorana structure, f pattern) and T_g = M_WR/13 (Test BAU's H1).
Usage: python gli_estimates.py (from scope/)."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glo_common as GC

PI = math.pi; MPL = 2.435e18; AS = 2.1e-9
out = {}

# ---------------- E1 ----------------
def V14(r):
    return (1.5 * PI * PI * AS * r * MPL ** 4) ** 0.25
def r_of(L):
    return L ** 4 / (1.5 * PI * PI * AS * MPL ** 4)
def H_of(L):
    return L * L / (math.sqrt(3.0) * MPL)
print(f'E1 V^(1/4) = {V14(0.01):.4e} (r/0.01)^(1/4) GeV; H = {H_of(V14(0.01)):.3e} (r/0.01)^(1/2) GeV', flush=True)
for L in (0.4e16, 0.5e16, 0.6e16, 0.8e16, 1.0e16, 1.2e16, 1.5e16):
    print(f'   Lambda_b = V^(1/4) = {L:.2e}: r = {r_of(L):.3e}, H = {H_of(L):.3e} GeV', flush=True)
for name, rb in (('BK18 r < 0.036', 0.036), ('Planck PR4 + BK18 r < 0.032', 0.032), ('P-ACT-LB-BK18 r < 0.038', 0.038),
                 ('LiteBIRD 5 sigma at sigma_r = 1e-3: r = 5e-3', 5e-3), ('LiteBIRD 3 sigma: r = 3e-3', 3e-3)):
    print(f'   {name}: V^(1/4) = {V14(rb):.3e} GeV', flush=True)
for N in (50, 55, 60):
    print(f'   N = {N}: Starobinsky r = 12/N^2 = {12 / N ** 2:.4f}, V^(1/4) = {V14(12 / N ** 2):.3e}; '
          f'R6 scalaron r = 8/N^2 = {8 / N ** 2:.4f}, V^(1/4) = {V14(8 / N ** 2):.3e}; n_s = 1 - 2/N = {1 - 2 / N:.4f}', flush=True)
out['E1'] = dict(V14_r001=V14(0.01), r_window=[r_of(0.4e16), r_of(1.5e16)], Lb_BK18=V14(0.036))

# ---------------- E2-E5 ----------------
g = GC.GLO(); w = g.w; C = g.C
mlow = 5.0e12
def pack_up(fm, pat):
    fam0 = [{'f': fm * GC.PATS[pat][i], 'y': (GC.Y3 if i == 2 else 0.0)} for i in range(3)]
    sdn = w.run_up(GC.MR, GC.G0, fam0, mlow)                  # W1's PS RGEs run down to mlow
    gl, faml = w.unpack(sdn.y[:, -1])
    return w.run_up(mlow, gl, faml, GC.LB_TOP)               # and back up: one up-run covering [mlow, Mbar_Pl]
def spectrum_traces(cs, gg, fam):
    Vpp = np.tensordot(cs, g.H_D5, axes=1)
    trS = float(np.trace(Vpp))
    trV = float(np.trace(C.mass2(g.n, {0: gg['4'], 1: gg['L'], 2: gg['R']})))
    trF = 0.0; Mi = []
    for cp in fam:
        MF = cp['f'] * w.M.ys['f'](g.n) + cp['y'] * w.M.ys['y'](g.n)
        sv = np.linalg.svd(MF, compute_uv=False)
        trF += float(np.sum(sv ** 2)); Mi.append(float(sv.max()))
    return trS, trV, trF, Mi
rows = []
for (fm, pat) in ((0.5681, 'D'), (0.5681, 'S'), (0.5681, 'H')):
    su = pack_up(fm, pat)
    for lN in (30.0, 1.0):
        for Lb in (3e15, 4e15, 5e15, 6e15, 8e15, 1e16, 1.2e16, 1.5e16, 2e16):
            sd = w.run_down(su, lN * w.cN, Lb, mlow)
            r = g.gw(su, sd)
            if r is None or r['B'] <= 0:
                print(f'E2 f {fm} {pat} lN {lN} Lb {Lb:.1e}: no GW point above {mlow:.0e}', flush=True); continue
            B, v = r['B'], r['v']
            trS, trV, trF, Mi = spectrum_traces(r['cs'], r['g'], r['fam'])
            cT = (trS + 3 * trV + trF) / 24.0
            Tc = v * math.sqrt(math.exp(-0.5) * B / cT); Tsp = v * math.sqrt(2 * B / (math.e * cT))
            gh = 119 + 27 + 7 / 8 * 6
            TcFE = v * (45 * B / (PI * PI * gh)) ** 0.25
            H = H_of(Lb)
            Ms = math.sqrt(8 * B) * v
            xi_max = math.exp(-0.5) * B * v * v / (6 * H * H)
            Hmax_conf = 0.779 * math.sqrt(B) * v
            TRH_max = (Tc / 0.449) ** 2 / math.sqrt(H * MPL)
            TRH_maxFE = (TcFE / 0.449) ** 2 / math.sqrt(H * MPL)
            MN = [m * v for m in Mi]
            row = dict(fmax=fm, pattern=pat, lambdaN=lN, Lb=Lb, mustar=r['mustar'], B=B, v=v, MWR=r['MWR'],
                       inband=GC.BAND_WR[0] <= r['MWR'] <= GC.BAND_WR[1], Ms=Ms, H=H, H_over_v=H / v,
                       Hmax_xi_conformal=Hmax_conf, conformal_ok=H < Hmax_conf, xi_max=xi_max, cT=cT, trS=trS, trV=trV,
                       trF=trF, Tc=Tc, Tsp=Tsp, TcFE=TcFE, TRH_max=TRH_max, TRH_maxFE=TRH_maxFE, MN=MN, Tg=r['MWR'] / 13,
                       r=r_of(Lb))
            rows.append(row)
            print(f"E2 f {fm} {pat} lN {lN:<4g} Lb {Lb:.1e}: mu* {r['mustar']:.2e} B {B:.5f} v {v:.3e} M_WR {r['MWR']:.3e} "
                  f"{'IN ' if row['inband'] else 'out'} M_s {Ms:.2e} | H {H:.2e} H/v {H / v:.3f} H_max(xi=1/6) {Hmax_conf:.2e} "
                  f"{'ok' if row['conformal_ok'] else 'RESTORED'} xi_max {xi_max:.3f} | c_T {cT:.3f} T_c {Tc:.2e} "
                  f"(T_sp {Tsp:.2e}, free-energy {TcFE:.2e}) T_RH,max {TRH_max:.1e}-{TRH_maxFE:.1e} | "
                  f"M_N {', '.join(f'{m:.2e}' for m in MN)} T_g {r['MWR'] / 13:.2e} | r {r_of(Lb):.2e}", flush=True)
out['rows'] = rows
json.dump(out, open(HERE / 'gli_estimates_output.json', 'w'), indent=1, default=float)
print('done', flush=True)
