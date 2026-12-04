# the author's msc_rank at all 40 of its points (same seed, same order: quarks-only loop first, then with leptons)
import sys, pathlib, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import msc_lib as L
rng = np.random.default_rng(5)
def obs(x, lept):
    tau = complex(x[10], x[11]); Yp, Ys = L.tex(x[0:5], tau), L.tex(x[5:10], tau)
    Mu, Md, Me = L.quark_masses(Yp, Ys, L.H_B); mu, md, s12, s23, s13, J = L.ckm(Mu, Md)
    o = list(np.log(mu)) + list(np.log(md)) + [s12, s23, s13, J * 1e3]
    if lept: o += list(np.log(np.linalg.svd(Me, compute_uv=False)))
    return np.array(o)
for lept in (False, True):
    for i in range(40):
        x = np.concatenate([rng.normal(size=10), [rng.uniform(-0.45, 0.45), rng.uniform(0.7, 2.0)]])
        J = np.array([(obs(x + 1e-6 * e, lept) - obs(x - 1e-6 * e, lept)) / 2e-6 for e in np.eye(12)]).T
        s = np.linalg.svd(J, compute_uv=False); rk = int((s > 1e-6 * s[0]).sum())
        if lept and rk > 10:
            J2 = np.array([(obs(x + 1e-5 * e, lept) - obs(x - 1e-5 * e, lept)) / 2e-5 for e in np.eye(12)]).T
            s2 = np.linalg.svd(J2, compute_uv=False)
            print(f'lept point {i}: rank {rk}; s11/s1 = {s[10]/s[0]:.1e} at h=1e-6, {s2[10]/s2[0]:.1e} at h=1e-5; tau = {x[10]:+.3f}{x[11]:+.3f}i; '
                  f'min light mass ratios mu1/mu3 {np.exp(obs(x,True)[0]-obs(x,True)[2]):.1e}, me1/me3 {np.exp(obs(x,True)[10]-obs(x,True)[12]):.1e}')
