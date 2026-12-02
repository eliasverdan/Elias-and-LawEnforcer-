"""Referee r6b: the symmetric point H = 0 in r6's one-step NLL potential (r0_indep CW functions only).
V(0) = 60 fs(u10 m0^2) + 12 fs(u6 m0^2) at mu = w (bidoublet mass a = 0 there: fs(0) = 0; vectors, fermions massless).
Gives the kappa where V_D5 crosses V(0) (the D7 upper edge if it comes before D5 loses radial stability)."""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import r0_indep as I  # noqa: E402

w2 = I.cfg('R')['w']**2
d = json.loads((HERE/'r6_nll_multistart_run1.json').read_text(encoding='utf-8'))
ks, diffs = [], []
for k in sorted(d, key=float):
    z = d[k]
    m0 = z['m0sq']
    V0 = float(60*I.fs(np.array([m0*z['u10']]), w2)[0] + 12*I.fs(np.array([m0*z['u6']]), w2)[0])
    ks.append(float(k)); diffs.append(z['V_D5'] - V0)
    print(f"k={k}: m0^2 {m0:+.4e}; V_D5 {z['V_D5']:+.4e}; V(0) {V0:+.4e}; V_D5 - V(0) {z['V_D5'] - V0:+.3e}; "
          f"d2 {z['d2']:+.3e}; D7 (multi-start) {z['D7']}", flush=True)
for i in range(len(ks) - 1):
    if diffs[i] < 0 <= diffs[i + 1]:
        print(f"V_D5 = V(0) at kappa ~ {ks[i] + (ks[i + 1] - ks[i])*(-diffs[i])/(diffs[i + 1] - diffs[i]):.4f}", flush=True)
