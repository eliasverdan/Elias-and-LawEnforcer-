"""GL-O post-hoc checks (written after run 2 of glo_run.py; they cannot change the frozen verdict).

P1  Independent extraction of (lambda_D5, K, Lam_h) at m_R from values V_4(a n + b n_h) (basis values, not D3).
P2  Two-field check of the scalon formula with the GW radial potential itself:
      V(a, b) = B a^4 (ln(a^2/v^2) - 1/2) + K a^2 b^2 + Lam_h b^4 - K v^2 b^2   (declared H_u mass tunes b massless),
    minimise over a at small b and read the b^4 coefficient; compare with Lam_h - K^2/(4B).  Also follow the valley to
    show where the tuned point flows (b at the global minimum of the two-field potential).
P3  Where the small tangent part T_t comes from: D3's tangent component by field block.
P4  Reading T4 under the variation set V1-V7 (is "above the band" robust?), and the fraction x of the scalon term that
    would put M_h at 125.20 GeV.
P5  Input (ii): portal(up) - portal(down) at m_R; with one common Phi mass tuned for H_u, the down doublet's mass^2.
P6  Class S / Class I B split (scalar, vector, fermion shares) at mu*.
Usage: python glo_check.py  (from scope/)."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize_scalar
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glo_common as GC
import glo_sm as S

MR = GC.MR
g = GC.GLO()
out = {}
lam_target = S.lam_at(MR, S.buttazzo_couplings(172.57, 125.20, 0.1180, 80.3692)['lam'])[0]
print(f'target lambda_SM(m_R) for M_h = 125.20: {lam_target:+.5f}', flush=True)
for (lN, fm, pat) in ((1.0, 0.5681, 'D'), (1.0, 0.4, 'D'), (30.0, 0.5681, 'D'), (30.0, 0.5681, 'S')):
    su = g.up_run(fm, pat); sd = g.down_run(su, lN, 1.0e16); gw = g.gw(su, sd)
    cs, B, v = gw['cs'], gw['B'], gw['v']
    cm = sd.sol(math.log(MR))
    rec = dict(lambdaN=lN, fmax=fm, pattern=pat, B=B, Bparts=gw['Bparts'], v=v)
    # P1
    pts = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1)]
    A = []; y = []
    for a, b in pts:
        x = a * g.n + b * g.nh
        A.append([a ** 4, a * a * b * b, b ** 4]); y.append(float(cm @ g.w.M.B.val(x)))
    sol, res, *_ = np.linalg.lstsq(np.array(A, float), np.array(y), rcond=None)
    mp = g.match(cm, g.heavy_M2(cs, B))
    rec['P1'] = dict(lamD5=sol[0], K=sol[1], Lam_h=sol[2], fit_res=float(np.sqrt(res[0])) if len(res) else 0.0,
                     K_D3=mp['K'], Lam_h_D3=mp['Lam_h'])
    print(f"[{lN:g} {fm:g} {pat}] P1 values fit at m_R: lambda_D5 {sol[0]:+.6f} K {sol[1]:+.6f} Lam_h {sol[2]:+.6f} "
          f"(D3 path: K {mp['K']:+.6f} Lam_h {mp['Lam_h']:+.6f}); residual {rec['P1']['fit_res']:.1e}", flush=True)
    # P2 (single scale mu*: K and Lam_h at mu*)
    ms = g.match(cs, g.heavy_M2(cs, B))
    K, Lh = ms['K'], ms['Lam_h']
    def V2(a, b):
        return B * a ** 4 * (math.log(a * a) - 0.5) + K * a * a * b * b + Lh * b ** 4 - K * b * b   # units v = 1
    bs = np.array([1e-3, 2e-3, 4e-3])
    Vmin = []
    for b in bs:
        r = minimize_scalar(lambda a: V2(a, b), bounds=(0.5, 1.5), method='bounded', options=dict(xatol=1e-14))
        Vmin.append(r.fun - V2(1.0, 0.0))
    coef = np.polyfit(bs ** 2, np.array(Vmin) / bs ** 2, 1)    # Vmin/b^2 = c2 + c4 b^2
    pred = Lh - K * K / (4 * B)
    # global minimum of the two-field potential on a grid, then polish
    best = (0.0, 1.0, V2(1.0, 0.0))
    for a in np.linspace(0.0, 1.6, 321):
        for b in np.linspace(0.0, 2.0, 401):
            vv = V2(max(a, 1e-12), b)
            if vv < best[2]:
                best = (b, a, vv)
    rec['P2'] = dict(K_mustar=K, Lam_h_mustar=Lh, b4_numeric=coef[0], b2_numeric=coef[1], b4_formula=pred,
                     global_min=dict(b=best[0], a=best[1], V=best[2], V_D5=V2(1.0, 0.0)))
    print(f"   P2 two-field GW check at mu*: K {K:+.5f} Lam_h {Lh:+.5f} B {B:.5f}: b^4 coefficient numeric {coef[0]:+.5f} "
          f"vs Lam_h - K^2/4B = {pred:+.5f} (b^2 residual {coef[1]:+.1e}); global minimum at b = {best[0]:.3f} v, "
          f"a = {best[1]:.3f} v, V = {best[2]:+.5f} v^4 (D5 point: {V2(1.0, 0.0):+.5f} v^4)", flush=True)
    # P3
    D3 = cm @ g.D3m
    t = D3 - (D3 @ g.n) * g.n
    o = g.C.off
    blocks = {'R': slice(o['R'], o['R'] + 60), 'L': slice(o['L'], o['L'] + 60), 'P': slice(o['P'], o['P'] + 8)}
    rec['P3'] = {k: float(np.linalg.norm(t[s])) for k, s in blocks.items()}
    rec['P3']['radial'] = float(D3 @ g.n)
    idx = np.argsort(-np.abs(t))[:4]
    print(f"   P3 D3 at m_R: radial {D3 @ g.n:+.5f}; tangent norm by block R {rec['P3']['R']:.2e} L {rec['P3']['L']:.2e} "
          f"P {rec['P3']['P']:.2e}; largest tangent components at {idx.tolist()} = {t[idx].round(6).tolist()}", flush=True)
    # P4
    lam_T4 = mp['lam_T4']
    T4 = dict(prim=S.Mh_from_lambda_match(MR, lam_T4),
              V1=S.Mh_from_lambda_match(gw['mustar'], g.match(sd.sol(gw['tstar']), g.heavy_M2(cs, B))['lam_T4']),
              V2=S.Mh_from_lambda_match(v, g.match(sd.sol(math.log(v)), g.heavy_M2(cs, B))['lam_T4']),
              V5=S.Mh_from_lambda_match(MR, lam_T4, loops=3),
              V6a=S.Mh_from_lambda_match(MR, lam_T4, Mt=172.28), V6b=S.Mh_from_lambda_match(MR, lam_T4, Mt=172.86),
              V7a=S.Mh_from_lambda_match(MR, lam_T4, alphas=0.1171), V7b=S.Mh_from_lambda_match(MR, lam_T4, alphas=0.1189))
    rec['P4'] = {k: (r['Mh'] if r['status'] == 'ok' else r['status']) for k, r in T4.items()}
    x = (4 * mp['Lam_h'] - lam_target) / (4 * mp['T_s'])
    rec['P4']['scalon_fraction_for_125'] = x
    rec['P4']['B_factor_for_125'] = 1 / x
    print('   P4 T4 under V1-V7: ' + ', '.join(f"{k} {(f'{val:.2f}' if isinstance(val, float) else val)}"
                                              for k, val in rec['P4'].items() if k.startswith(('prim', 'V'))) +
          f"; scalon fraction needed for 125.20 GeV: x = {x:.3f} (B x {1 / x:.2f})", flush=True)
    # P5
    Vpp = np.tensordot(cm, g.H_D5, axes=1)
    pu = np.mean([Vpp[i, i] for i in g.up]); pdn = np.mean([Vpp[i, i] for i in g.dn])
    rec['P5'] = dict(portal_up=pu, portal_dn=pdn, split=pu - pdn, m2_down_common_mass=pdn - pu)
    print(f"   P5 portal at m_R (per v^2, Hessian units): up {pu:+.6f} down {pdn:+.6f}; up - down {pu - pdn:+.2e}; "
          f"with one Phi mass tuning H_u massless, m^2(H_d) = {pdn - pu:+.2e} v^2", flush=True)
    rec['P6'] = gw['Bparts']
    out[f'{lN:g}_{fm:g}_{pat}'] = rec
json.dump(out, open(HERE / 'glo_check_output.json', 'w'), indent=1, default=float)
print('done', flush=True)
