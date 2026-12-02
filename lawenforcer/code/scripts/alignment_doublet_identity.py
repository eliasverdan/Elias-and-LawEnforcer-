# The alignment term is the doublet-splitting term: one polynomial read two ways.  All prints prefixed '##'.
import json
import numpy as np
import align_onefamily as AL
from align_onefamily import E_up, E_dn, ell, Dmaj, Vtree, gU
def P(*a): print("##", *a, flush=True)
out = {}
c = 0.25 ** 2
def V(ku, kd, theta, w): return Vtree(ku * E_up + kd * E_dn + Dmaj(ell([0, 0, 0, 1], [np.cos(theta), np.sin(theta)]), w))
def hessian(theta, w, h=1e-4):
    f = lambda ku, kd: V(ku, kd, theta, w)
    Huu = (f(h, 0) - 2 * f(0, 0) + f(-h, 0)) / h ** 2; Hdd = (f(0, h) - 2 * f(0, 0) + f(0, -h)) / h ** 2
    Hud = (f(h, h) - f(h, -h) - f(-h, h) + f(-h, -h)) / (4 * h ** 2)
    return np.array([[Huu, Hud], [Hud, Hdd]])
for w in (1.0, 3.0):
    Hn = hessian(0.0, w) - hessian(0.0, 0.0); He = hessian(np.pi / 2, w) - hessian(np.pi / 2, 0.0)
    pred = 4 * gU ** 2 * w ** 2 * c
    P(f"D1 w = {w}: Majorana-induced Hessian at the nu_R slot {np.round(Hn, 8).tolist()} vs diag({pred:.8f}, 0); at the e_R slot {np.round(He, 8).tolist()} vs diag(0, {pred:.8f}); residuals {abs(Hn[0,0]-pred)/pred:.1e}, {abs(Hn[1,1])/pred:.1e}, {abs(He[1,1]-pred)/pred:.1e}, {abs(He[0,0])/pred:.1e}")
    ku, kd = 0.42, 0.907
    th = np.linspace(0, np.pi / 2, 9); vals = np.array([V(ku, kd, t, w) for t in th]); s2 = np.sin(th) ** 2
    A = np.vstack([np.ones_like(s2), s2]).T; coef, *_ = np.linalg.lstsq(A, vals, rcond=None); fitres = np.linalg.norm(A @ coef - vals) / abs(coef[1])
    slope = coef[1]; pred2 = 0.5 * (kd ** 2 - ku ** 2) * Hn[0, 0]
    P(f"D2 w = {w}: alignment slope dV/d(sin^2 theta) at kappa = ({ku}, {kd}) = {slope:+.8f} (fit residual {fitres:.1e}); (1/2)(kappa_d^2 - kappa_u^2) H_uu^(nu_R) = {pred2:+.8f}; ratio {slope / pred2:.10f}")
    out[str(w)] = dict(Hn=Hn.tolist(), He=He.tolist(), pred=pred, slope=float(slope), pred2=float(pred2))
json.dump(out, open("../results/alignment_doublet_identity_numbers.json", "w"), indent=1)
P("saved ../results/alignment_doublet_identity_numbers.json")
