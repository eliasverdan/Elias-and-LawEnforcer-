# Q4: which Euclideanisation data (delta', S) give polarisations of the Lorentzian DeWitt form?  All prints prefixed '##'.
import json, itertools
import numpy as np
np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(4)
out = {}
def P(*a): print("##", *a, flush=True)
LAM = -0.5
eta = np.diag([1.0, -1.0, -1.0, -1.0]); delta = np.eye(4)
pairs = [(m, n) for m in range(4) for n in range(m, 4)]
Bv = []
for (m, n) in pairs:
    E = np.zeros((4, 4))
    if m == n: E[m, m] = 1.0
    else: E[m, n] = E[n, m] = 1 / np.sqrt(2)
    Bv.append(E)
def vec(h): return np.array([np.trace(E @ h) for E in Bv])
def mat(c): return sum(ci * E for ci, E in zip(c, Bv))
def gram(g):
    gi = np.linalg.inv(g)
    return np.array([[np.trace(gi @ a @ gi @ b) + LAM * np.trace(gi @ a) * np.trace(gi @ b) for b in Bv] for a in Bv])
Geta, Gdel = gram(eta), gram(delta)
def absform(G):
    w, U = np.linalg.eigh(G); return U @ np.diag(np.abs(w)) @ U.T
def reflect(G, v):   # G-orthogonal reflection in the line v: S v = -v, S w = w for G(v,w) = 0
    Gv = G @ v; return np.eye(10) - 2 * np.outer(v, Gv) / (v @ Gv)
def inv_dev(R):
    R2 = R @ R; mu = np.trace(R2) / 10; return np.linalg.norm(R2 / mu - np.eye(10)), mu
# ---------- Q4.1: Kontsevich-Segal calibration ----------
def ks_angle_diag(lams): return float(np.sum(np.abs(np.angle(lams))))
def pform_ok(g, sqrtdet):   # Re(sqrt(det g) Lambda^p g^{-1}) > 0 for p = 0..4 (complex symmetric g)
    gi = np.linalg.inv(g); ok = True; worst = np.inf
    for p in range(5):
        idx = list(itertools.combinations(range(4), p))
        M = np.array([[np.linalg.det(gi[np.ix_(I, J)]) if p else 1.0 for J in idx] for I in idx])
        H = sqrtdet * M; H = (H + H.conj().T) / 2
        ev = np.linalg.eigvalsh(H); worst = min(worst, ev.min()); ok = ok and bool(np.all(ev > 0))
    return ok, worst
etaP = -eta   # mostly-plus for the criterion
rows = []
for th in [0.0, 0.05, 0.2, 0.5, 1.0, np.pi / 2]:
    g = np.diag([-np.exp(-2j * th), 1, 1, 1]); sd = np.exp(1j * (np.pi / 2 - th))
    rows.append((th, ks_angle_diag(np.diag(g)), pform_ok(g, sd)))
P("Q4.1 Wick rotation g_theta = diag(-e^{-2i theta},1,1,1): theta, sum|arg|, p-form allowable: " + "; ".join(f"{th:.2f}: {s:.4f}, {ok}" for th, s, (ok, w) in rows))
rows = []
for ph in [0.0, 0.1, np.pi / 8 - 0.01, np.pi / 8 + 0.01, 0.6, np.pi / 2]:
    g = np.exp(2j * ph) * np.eye(4); sd = np.exp(4j * ph)
    rows.append((ph, ks_angle_diag(np.diag(g)), pform_ok(g, sd)))
P("      Euclidean conformal rotation e^{2i phi} delta: phi, sum|arg| (= 8|phi|), allowable: " + "; ".join(f"{ph:.3f}: {s:.4f}, {ok}" for ph, s, (ok, w) in rows))
rows = []
for s in [-1.0, -0.3, -0.05, 0.05, 0.3, 1.0]:
    g = (1 + 1j * s) * etaP; sd = 1j * (1 + 1j * s) ** 2
    rows.append((s, ks_angle_diag(np.diag(g)), pform_ok(g, sd)))
P("      Lorentzian conformal direction (1+is) eta-prime: s, sum|arg| (= pi + 2 arctan|s|), allowable: " + "; ".join(f"{s:+.2f}: {a:.4f}, {ok}" for s, a, (ok, w) in rows))
for eps in (0.05, -0.05):
    g = etaP.astype(complex); g[0, 1] = g[1, 0] = 1j * eps
    sd = 1j * np.sqrt(1 - eps ** 2)
    ok, w = pform_ok(g, sd)
    P(f"      imaginary shift direction eta-prime + i({eps:+.2f})(dt dx + dx dt): no real diagonal form; p-form allowable: {ok} (worst Hermitian eigenvalue {w:.3e}); this direction lies in every observer contour")
# ---------- Q4.2: Euclidean-side contour family, fixed observer ----------
tl = vec(delta) / np.linalg.norm(vec(delta))
u1 = vec(np.diag([1.0, 0, 0, 0])); u2 = vec(np.diag([0, 1.0, 1, 1])) / np.sqrt(3)
blk = np.array([u1, u2]).T
Gb = blk.T @ Gdel @ blk; wb, Ub = np.linalg.eigh(Gb)
uhat = blk @ Ub[:, wb > 0][:, 0]; uhat /= np.linalg.norm(uhat)
P(f"Q4.2 block check: G_delta on the (h00,s) plane has eigenvalues {np.round(wb, 4)}; its negative direction is the trace: {abs(abs(tl @ (blk @ Ub[:, wb < 0][:, 0])) - 1) < 1e-10}")
scan = []
for deg in range(-40, 41, 5):
    ph = np.deg2rad(deg); v = np.cos(ph) * tl + np.sin(ph) * uhat
    R = np.linalg.solve(Geta, Gdel @ reflect(Gdel, v))
    scan.append((deg, float(np.linalg.norm(R @ R - np.eye(10))), float(v @ Gdel @ v)))
P("      SO(3)-invariant Euclidean flips v = cos(phi) delta-hat + sin(phi) u-hat: phi [deg]: ||R^2 - 1|| (G_delta(v,v)): " + "; ".join(f"{d}: {dv:.3e} ({gv:+.3f})" for d, dv, gv in scan))
devs = []
for ph in (-1e-4, 1e-4):
    v = np.cos(ph) * tl + np.sin(ph) * uhat; R = np.linalg.solve(Geta, Gdel @ reflect(Gdel, v)); devs.append(float(np.linalg.norm(R @ R - np.eye(10))))
P(f"      ||R^2 - 1|| at phi = -1e-4, +1e-4 rad: {devs[0]:.3e}, {devs[1]:.3e} (linear in |phi|: a simple zero)")
rnd = []
for _ in range(20):
    while True:
        w = rng.normal(size=10); v = tl + rng.uniform(0.1, 0.6) * w / np.linalg.norm(w)
        if v @ Gdel @ v < 0: break
    R = np.linalg.solve(Geta, Gdel @ reflect(Gdel, v)); rnd.append(float(np.linalg.norm(R @ R - np.eye(10))))
P(f"      20 random Euclidean flips (random negative lines of G_delta): ||R^2 - 1|| min {min(rnd):.3e}, median {np.median(rnd):.3e}, max {max(rnd):.3e}")
# ---------- Q4.3: Euclidean-metric family, GHP flip fixed ----------
def delta_n(n):
    nb = eta @ n; return 2 * np.outer(nb, nb) - eta
def ghp(dp):   # GHP flip in the frame of dp itself: G-orthogonal reflection in the trace direction of dp (frame independent)
    G = gram(dp); return G @ reflect(G, vec(dp))
# (the first run used absform(gram(dp)), the modulus in the e0 frame, which is wrong for boosted observers; corrected 2026-09-18)
ctrl = []
for _ in range(10):
    xi = rng.uniform(0, 2); e = rng.normal(size=3); e /= np.linalg.norm(e)
    n = np.concatenate([[np.cosh(xi)], np.sinh(xi) * e]); dn = delta_n(n)
    assert abs(n @ eta @ n - 1) < 1e-12 and np.all(np.linalg.eigvalsh(dn) > 0)
    R = np.linalg.solve(Geta, ghp(dn)); ctrl.append(float(np.linalg.norm(R @ R - np.eye(10))))
P(f"Q4.3 observers delta_n (10 random boosts, rapidity up to 2): ||R^2 - 1|| max {max(ctrl):.3e} (control)")
gen = []
for _ in range(20):
    L = rng.normal(size=(4, 4)); dp = L @ L.T + 0.1 * np.eye(4); dp /= np.linalg.det(dp) ** 0.25
    R = np.linalg.solve(Geta, ghp(dp)); gen.append(float(inv_dev(R)[0]))
P(f"      20 random positive-definite delta-prime (unit determinant): ||R^2/mu - 1|| min {min(gen):.3e}, median {np.median(gen):.3e}, max {max(gen):.3e}")
for b in (0.5, 2.0):
    dp = np.diag([1.0, b, b, b]); R = np.linalg.solve(Geta, ghp(dp)); ev = np.sort(np.linalg.eigvals(R @ R).real)
    P(f"      isotropic spatial rescaling diag(1,{b},{b},{b}): eigenvalues of R^2 {np.round(ev, 4)} (expect b^-4 = {b ** -4:.4f} x5 on the traceless block, b^-2 = {b ** -2:.4f} x3 on the shifts)")
# ---------- Q4.4: local rigidity ----------
def F(p, v):
    G = gram(mat(p)); R = np.linalg.solve(Geta, G @ reflect(G, v)); R2 = R @ R
    return (R2 - np.trace(R2) / 10 * np.eye(10)).ravel()
p0 = vec(delta); v0 = tl.copy()
assert np.linalg.norm(F(p0, v0)) < 1e-12
hstep = 1e-5; cols = []
for i in range(20):
    e = np.zeros(20); e[i] = hstep
    cols.append((F(p0 + e[:10], v0 + e[10:]) - F(p0 - e[:10], v0 - e[10:])) / (2 * hstep))
Jm = np.array(cols).T
u, s, vt = np.linalg.svd(Jm)
P(f"Q4.4 Jacobian of F(delta-prime, v) at (delta, delta-hat), 100 x 20: singular values {np.round(s, 7)}")
kdim = int(np.sum(s < 1e-6 * s[0])); ker = vt[20 - kdim:] if kdim else np.zeros((0, 20))
P(f"      kernel dimension {kdim} (predicted 5: two scalings + three boosts); smallest nonzero singular value {s[19 - kdim]:.3e}, largest kernel singular value {(s[19] if kdim else float('nan')):.3e}")
expected = [np.concatenate([p0, np.zeros(10)]), np.concatenate([np.zeros(10), v0])]
for i in (1, 2, 3):
    dd = np.zeros((4, 4)); dd[0, i] = dd[i, 0] = -2.0
    dv = vec(dd) / np.linalg.norm(vec(delta)); dv = dv - (dv @ v0) * v0
    expected.append(np.concatenate([vec(dd), dv]))
res = []
for ev_ in expected:
    ev_ = ev_ / np.linalg.norm(ev_); proj = ker.T @ (ker @ ev_) if kdim else 0 * ev_
    res.append(float(np.linalg.norm(ev_ - proj)))
P(f"      residual of the five expected kernel vectors (scale of delta-prime, scale of v, boosts x, y, z) outside the numerical kernel: {np.round(res, 8)}")
fam = []
for i in (1, 2, 3):
    t = 1e-3; n = np.array([np.cosh(t), 0, 0, 0.0]); n[i] = np.sinh(t); dn = delta_n(n)
    fam.append(float(np.linalg.norm(F(vec(dn), vec(dn) / np.linalg.norm(vec(dn))))))
P(f"      |F| along the boost family at rapidity 1e-3 (exact zeros expected): {['%.1e' % r for r in fam]}")
if kdim > 5:
    extra = ker.copy()
    for ev_ in expected:
        ev_ = ev_ / np.linalg.norm(ev_)
        extra = extra - np.outer(extra @ ev_, ev_)
    ue, se, vte = np.linalg.svd(extra); P(f"      EXTRA kernel directions beyond the five expected: singular values of the residual {np.round(se, 6)}")
out.update(scan=scan, rnd=rnd, ctrl=ctrl, gen=gen, singular=s.tolist(), kdim=kdim, expected_residuals=res, fam=fam)
json.dump(out, open("../results/qg_q4_numbers.json", "w"), indent=1, default=str)
P("saved ../results/qg_q4_numbers.json")
