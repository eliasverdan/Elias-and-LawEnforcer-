"""Referee r7b: the symmetric point H = 0 as a competitor in r7's resummed NLL potential (r0_indep CW functions only).
V(0) = sum_72 fs(m0^2 u_r) [60 modes in the 10 (u10), 12 in the 6 (u6)] + 8 fs(u_phi m0^2), at mu = w; vectors and
fermions are massless there.  D7 needs V_D5 < V(0) (the record's D7 counts a minimiser at H ~ 0 below V_D5 as 'bad',
as in its Q4 upper edge).  Inputs: r7_resummed_nll_run1.json (m0^2 tuned at NLL, u, V_D5)."""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import r0_indep as I  # noqa: E402

w2 = I.cfg('R')['w']**2
d = json.loads((HERE/'r7_resummed_nll_run1.json').read_text(encoding='utf-8'))
rows = {}
for k in sorted(d, key=float):
    z = d[k]
    m0 = z['m0_NLL']
    u10, u6, uphi = z['u']
    V0 = float(60*I.fs(np.array([m0*u10]), w2)[0] + 12*I.fs(np.array([m0*u6]), w2)[0] + 8*I.fs(np.array([m0*uphi]), w2)[0])
    rows[k] = dict(V_D5=z['V_D5'], V0=V0, D5_minus_V0=z['V_D5'] - V0, NLL_d2=z['NLL_d2'], D5_vacuum=z['NLL_vacuum'],
                   V_C4=z['V_C4'], r_C4=z['r_C4'], D5_below_C4=z['V_D5'] < z['V_C4'])
    ok = z['NLL_vacuum'] and z['V_D5'] < V0 and z['V_D5'] < z['V_C4']
    print(f"k={k}: m0^2(NLL) {m0:+.4e}, u {np.round(z['u'], 4).tolist()}; V_D5 {z['V_D5']:+.4e}, V(0) {V0:+.4e} "
          f"(V_D5 - V(0) {z['V_D5'] - V0:+.3e}); D5 radial vacuum {z['NLL_vacuum']} (d2 {z['NLL_d2']:+.2e}); "
          f"C4 ray min {z['V_C4']:+.4e} at {z['r_C4']:.3f} r_w -> D7 on these criteria: {ok}", flush=True)
(HERE/'r7b_symmetric_point_run1.json').write_text(json.dumps(rows, indent=1), encoding='utf-8')
