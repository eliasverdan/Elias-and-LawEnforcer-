"""Referee check: the one-scale GW estimate of the depth ratio, R = k^2/(32 B d) (tree tuning, untuned D5 depth), against
the stored numbers; and the portal size that would give R = 1. Read-only."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json, math, pathlib
H = pathlib.Path(str(_REPO / "code/studies/q9_gw_2026-11-15/working"))
R = pathlib.Path(str(_REPO / "code/studies/vacuum_su16_gw_race_2026-10/working"))
r2 = json.loads((R/'race_run2.json').read_text(encoding='utf-8'))
P64 = 64*math.pi**2
print('kappa    block  k_B      B(t1)      d(t*)     R_est=k^2/(32Bd)  R_stored(tree-tuned,untuned)  R(1-loop tuned m0, untuned)  '
      'k for R=1   Sigma=64pi^2 B   U_D5')
for k in ['1.025000', '1.030000', '1.040000', '1.050000', '1.055000', '1.056250', '1.056875']:
    d = json.loads((H/f'tvr_C_{k}_run1.json').read_text(encoding='utf-8'))
    a = r2['T2'][k]['a']
    B = a['analytic']['B']
    s = a['analytic']['s']
    blk = d['frame']['canonical']['light']
    kB = d['portals_tstar']['k_u'] if blk == 'up' else d['portals_tstar']['k_d']
    rho = d['D5']['radial']['rho_eq']
    Vs = d['D5']['radial']['V'] - d['D5']['V0']
    # one-scale tree doublet depth at t* with the tree tuning m_phi = -k rho^2 (d along e(t*))
    if 'doublet_one_scale' in d:
        dmin = d['doublet_one_scale']['d_min']
    else:
        dmin = None
    Rest = kB**2/(32*B*dmin) if dmin else None
    # stored: one-scale tree depth with the tuned m0, rescaled to the tree tuning
    if d.get('tuning', {}).get('status') == 'TUNED':
        dep1 = d['doublet_one_scale']['depth_tree']
        r_t = d['tuning']['m_tune_over_tree']
        Rtree = abs(dep1/r_t**2)/abs(Vs)
        R1 = abs(dep1)/abs(Vs)
    else:
        Rtree = R1 = None
    kthr = math.sqrt(32*B*dmin) if dmin else None
    print(f"{float(k):.6f} {blk:5s} {kB:.4f}  {B:.4e}  {dmin if dmin is None else round(dmin,5)}  "
          f"{Rest if Rest is None else round(Rest,2)}  {Rtree if Rtree is None else round(Rtree,2)}  {R1 if R1 is None else round(R1,2)}  "
          f"{kthr if kthr is None else round(kthr,4)}  {B*P64:.3f}  {d['U_tstar']['D5']:+.4f}  (check -B s^4/2 = {-B*s**4/2:.4e} vs V* {Vs:.4e})")
