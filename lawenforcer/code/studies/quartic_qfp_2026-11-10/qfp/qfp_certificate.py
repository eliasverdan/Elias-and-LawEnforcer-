"""Test QFP, added after the run (deviations D1, D2 below the protocol's marker).
D1  Positive control K-pos: with the source scaled to 1e-3 s at P1 a real zero near c = -s/d must exist; the A1
    solver and the A3 flow search must find zeros there (they found none anywhere in the frozen run).
D2  Certificate of no real zero. For a field direction phi with invariants p = I(phi),
        p.F(c) = 16 pi^2 dV_c(phi)/dt = (1/2) c^T A c + b.c + s0,   A = sum_m p_m Gm[m],  b = p*d,  s0 = p.s .
    If A is positive definite then p.F(c) >= m(phi) := s0 - (1/2) b^T A^-1 b for every real c, so m(phi) > 0 proves
    that F has no real zero at these couplings: the quartic along phi falls towards the infrared whatever the
    quartics are. Directions: W1's special starts and IRU's library of 20000 random unit vectors.
Usage: python qfp_certificate.py"""
import sys, json
import numpy as np
from scipy.optimize import root
from scipy.integrate import solve_ivp
from qfp_lib import QFP, HERE

sys.stdout.reconfigure(encoding='utf-8')
q = QFP(); u = q.u; nN = q.nN
names = list(u.sp)
out = {}

# ---- D1: positive control ----
g, fam = q.couplings('P1'); s, d = q.system(g, fam); s1 = 1e-3 * s
for W in ('E0', 'E', 'F'):
    Q = q.Q[W]; dim = Q.shape[1]; FW, JW, _, _ = q.reduced(W, s1, d); ns = np.linalg.norm(s1)
    rng = np.random.default_rng(99); zeros = []; nconv = 0
    for k in range(400):
        v = rng.normal(size=dim); v /= np.linalg.norm(v); x0 = nN * 10 ** rng.uniform(-3.0, 0.5) * v
        r = root(FW, x0, jac=JW, method='hybr', tol=1e-13); r2 = root(FW, r.x, jac=JW, method='lm', tol=1e-15); x = r2.x
        if np.linalg.norm(FW(x)) <= 1e-9 * (ns + np.linalg.norm(x)):
            nconv += 1
            if not any(np.linalg.norm(x - z) <= 1e-6 * (np.linalg.norm(x) + np.linalg.norm(z)) for z in zeros):
                zeros.append(x)
    xp = Q.T @ (-s1 / d)
    near = min((np.linalg.norm(z - xp) / np.linalg.norm(xp) for z in zeros), default=None)
    nst = sum(q.stability(Q @ z, d, W)['stable'] for z in zeros)
    cnt = {'CONVERGED': 0, 'RUNAWAY': 0, 'UNCONVERGED': 0}
    cap = lambda sg, x: np.linalg.norm(x) - 1e3 * nN
    cap.terminal = True
    rng = np.random.default_rng(100)
    for k in range(100):
        v = rng.normal(size=dim); v /= np.linalg.norm(v); x0 = nN * 10 ** rng.uniform(-3.0, 0.5) * v
        sol = solve_ivp(lambda sg, x: -FW(x), (0.0, 20.0), x0, method='LSODA', rtol=1e-9, atol=1e-12 * nN, events=cap, jac=lambda sg, x: -JW(x))
        xe = sol.y[:, -1]
        cnt['RUNAWAY' if sol.status == 1 else ('CONVERGED' if np.linalg.norm(FW(xe)) <= 1e-8 * (ns + np.linalg.norm(xe)) else 'UNCONVERGED')] += 1
    ok = nconv > 0 and near is not None and near < 0.05
    out[f'Kpos_{W}'] = dict(converged=nconv, distinct=len(zeros), nearest_to_minus_s_over_d=near, stable=nst, flows=cnt, ok=bool(ok))
    print(f"K-pos {W}: source 1e-3 s at P1: A1 converged {nconv} of 400, distinct zeros {len(zeros)}, nearest to -s/d at relative distance "
          f"{near}, infrared-stable {nst}; A3 flows {cnt}: {'PASS' if ok else 'FAIL'}", flush=True)

# ---- D2: certificate ----
PTS = ['P1', 'P2', 'P3', 'P4', 'P0'] + [f'scan:{f}' for f in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2)]
LibI = u.LibI; nsp = len(names)
rng = np.random.default_rng(7)
for name in PTS:
    g, fam = q.couplings(name); s, d = q.system(g, fam)
    best = None
    for j in range(len(LibI)):
        p = LibI[j]; A = np.einsum('m,mkl->kl', p, q.Gm); A = 0.5 * (A + A.T)
        lam = np.linalg.eigvalsh(A)
        if lam[0] <= 1e-10 * lam[-1]:
            continue
        b = p * d; m = float(p @ s - 0.5 * b @ np.linalg.solve(A, b))
        if best is None or m > best[0]:
            best = (m, j, float(lam[0]), float(p @ s))
    nPD = sum(1 for j in range(0, len(LibI), 200) if np.linalg.eigvalsh(0.5 * (np.einsum('m,mkl->kl', LibI[j], q.Gm) + np.einsum('m,mkl->lk', LibI[j], q.Gm)))[0] > 0)
    m, j, lam0, s0 = best
    p = LibI[j]; lab = names[j] if j < nsp else 'random'
    L, sig, _ = u.label(u.LibX[j])
    # independent check of the bound on random c, and at the minimiser
    A = np.einsum('m,mkl->kl', p, q.Gm); A = 0.5 * (A + A.T); cmin = -np.linalg.solve(A, p * d)
    vals = [p @ q.Feng(cmin + nN * 10 ** rng.uniform(-3, 1) * rng.normal(size=q.K) / 6.0, g, fam) for _ in range(2000)]
    vmin_at = float(p @ q.Feng(cmin, g, fam))
    ok = m > 0 and min(vals) >= m - 1e-9 * abs(m) and abs(vmin_at - m) < 1e-8 * max(1.0, abs(m))
    out[f'cert_{name}'] = dict(m=m, direction=lab, label=L, sig=sig, lam_min=lam0, source=s0, engine_min_at_cmin=vmin_at, min_random=float(min(vals)), certified=bool(ok))
    print(f"certificate {name}: best direction {lab} ({L} {sig}); A positive definite (lowest eigenvalue {lam0:.3e}); p.s = {s0:.4f}; "
          f"min over c of p.F = {m:.4f}; engine at the minimiser {vmin_at:.4f}; lowest of 2000 random c {min(vals):.4f}; "
          f"{'CERTIFIED: no real zero' if ok else 'NO CERTIFICATE'}   [A positive definite at {nPD} of {len(range(0, len(LibI), 200))} sampled directions]", flush=True)
# the special directions at P1, for the record
g, fam = q.couplings('P1'); s, d = q.system(g, fam)
for j in range(nsp):
    p = LibI[j]; A = np.einsum('m,mkl->kl', p, q.Gm); A = 0.5 * (A + A.T); lam = np.linalg.eigvalsh(A)
    if lam[0] <= 1e-10 * lam[-1]:
        print(f'  P1 {names[j]}: A not positive definite (lowest {lam[0]:.2e}); p.s = {p @ s:.4f}'); continue
    b = p * d; print(f'  P1 {names[j]}: p.s = {p @ s:.4f}, min over c of p.F = {p @ s - 0.5 * b @ np.linalg.solve(A, b):.4f}')
json.dump(out, open(HERE / 'certificate.json', 'w'))
