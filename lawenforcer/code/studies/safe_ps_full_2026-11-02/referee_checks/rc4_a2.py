"""rc4_a2.py -- referee check 4 (brief items 1, 6): Part A2 re-done for B0 and BSr with the referee's own engine.

Democratic ansatz F_k = y_k 1_rho on the first rho copies. With all F_k proportional to the same projector P_rho, the
explicit beta is P_rho (x) beta_1, where beta_1 is the single-family beta with the scalar wave function Y2S multiplied
by rho (Tr P_rho = rho), and S_a = rho S_a(single family). The cubic coefficients are extracted from the referee's
explicit MV engine (rc_lib.beta_explicit, single family) by least squares and checked.

(a) Grid search as PROTOCOL 2.5 (28 alphahat points, spacing 1/6) but with 64 random starts per point (the run uses
    32 Sobol starts), and the solution sets compared with the run's checkpoint (best min L per rho, per grid point).
(b) A continuous search: maximise z subject to z <= L_a (a in NAF), beta(y, alphahat) = 0, alphahat on the simplex
    (SLSQP from the best grid solutions), to see whether the 1/6 grid misses a better point between grid nodes.
Run:  python -u rc4_a2.py BASE [rho list, e.g. 3] > rc4_a2_BASE_out.txt
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import json
import pathlib
import sys
import time
import warnings

import numpy as np
from scipy.optimize import least_squares, minimize

import rc_lib as L

warnings.filterwarnings('ignore')
FACT = L.FACT
rng = np.random.default_rng(31337)
BASE = sys.argv[1] if len(sys.argv) > 1 else 'B0'
SC = {'B0': ['DR', 'DL', 'Phi'], 'BSr': ['DR', 'DL', 'Phi', 'Sr']}[BASE]
T0 = time.time()

M = L.Model({('4', 2, 1): 1, ('4b', 1, 2): 1}, SC, rng)
S = M.structures()
ns = len(S)
print(f'{BASE}: single-family structures {[(M.scal[s["mi"]].name, s["kind"]) for s in S]}')
fam = [(('4', 2, 1), 3), (('4b', 1, 2), 3)]
scal = [((M.scal[i].s4, M.scal[i].dL, M.scal[i].dR), 2 if M.scal[i].field == 'complex' else 1) for i in range(len(SC))]
b0, b1 = L.exact_b(fam, scal)
NAF = [a for a in FACT if b0[a] < 0]
b1f = {k: float(v) for k, v in b1.items()}
print('  b0', {a: str(b0[a]) for a in FACT}, 'NAF', NAF)


def beta1(y, alpha, rho):
    Y = M.assemble(S, [np.array([[v]]) for v in y])
    Yd = np.conj(np.transpose(Y, (0, 2, 1)))
    Y2F = np.einsum('aij,ajk->ik', Yd, Y)
    Y2S = np.real(np.einsum('aij,bij->ab', Y.conj(), Y))
    Ch = sum(alpha[f] * M.C2F[f] for f in FACT)
    n = Y.shape[1]
    Kr = np.einsum('bij,bkl->ikjl', Y, np.transpose(Y, (0, 2, 1))).reshape(n * n, n * n)  # sum_b Y_b x Y_b^T
    V = (Yd.reshape(Y.shape[0], -1) @ Kr.T).reshape(Y.shape)      # V_a = sum_b Y_b Yd_a Y_b (row-major vec)
    B = (0.5 * (np.einsum('ji,ajk->aik', Y2F, Y) + np.einsum('aij,jk->aik', Y, Y2F)) + 2 * V
         + rho * np.einsum('ab,bij->aij', Y2S, Y) - 3 * (np.einsum('ji,ajk->aik', Ch, Y) + np.einsum('aij,jk->aik', Y, Ch)))
    return np.array([d[0, 0] for d in M.project(B, S)]), Y2F


# S_a is a Hermitian form in y: S_a = rho * sum_kl conj(y_k) y_l Q^a_kl, Q^a_kl = Tr(C2_a sum_c G_k^c+ G_l^c)/d_a
_G = [M.assemble(S, [np.array([[1.0 if q == k else 0.0]]) for q in range(len(S))]) for k in range(len(S))]
QF = {a: np.array([[np.trace(M.C2F[a] @ np.einsum('cji,cjk->ik', _G[k].conj(), _G[l])) / L.DG[a]
                    for l in range(len(S))] for k in range(len(S))]) for a in FACT}


def Sshift(y, rho):
    return {a: rho * float(np.real(np.conj(y) @ QF[a] @ y)) for a in FACT}


def Sshift_explicit(y, rho):
    _, Y2F = beta1(y, {f: 0.0 for f in FACT}, 0.0)
    return {a: rho * np.real(np.trace(M.C2F[a] @ Y2F)) / L.DG[a] for a in FACT}


# ---- extract the reduced form: beta_n = sum C[n,i,j,m] conj(y_i) y_j y_m (+ rho C1) + sum_f G[n,f] alpha_f y_n
mons = [(i, j, m) for i in range(ns) for j in range(ns) for m in range(j, ns)]


def fit(rho):
    pts = [(rng.normal(size=ns) + 1j * rng.normal(size=ns)) for _ in range(int(1.5 * len(mons)) + 4)]
    A = np.array([[np.conj(y[i]) * y[j] * y[m] for (i, j, m) in mons] for y in pts])
    Bv = np.array([beta1(y, {f: 0.0 for f in FACT}, rho)[0] for y in pts])
    coef, *_ = np.linalg.lstsq(A, Bv, rcond=None)
    res = np.abs(A @ coef - Bv).max() / np.abs(Bv).max()
    return coef, res


c0, r0 = fit(0.0)
c1p, r1 = fit(1.0)
c1 = c1p - c0
G = np.zeros((ns, 3))
y1 = rng.normal(size=ns) + 1j * rng.normal(size=ns)
base_b = beta1(y1, {f: 0.0 for f in FACT}, 0.0)[0]
for q, f in enumerate(FACT):
    al = {g: (1.0 if g == f else 0.0) for g in FACT}
    G[:, q] = np.real((beta1(y1, al, 0.0)[0] - base_b) / y1)
print(f'  cubic fit residuals {r0:.1e}, {r1:.1e}; gauge coefficients G (n x (4,L,R)) =\n{np.round(G, 6)}')


_I = np.array([t[0] for t in mons]); _J = np.array([t[1] for t in mons]); _K = np.array([t[2] for t in mons])


def red(y, ah, rho):
    mon = np.conj(y[_I]) * y[_J] * y[_K]
    return mon @ (c0 + rho * c1) + (G @ ah) * y


# check the reduced form against the explicit engine at a random point
yt = rng.normal(size=ns) + 1j * rng.normal(size=ns)
at = rng.uniform(0.1, 1, 3)
chk = np.abs(red(yt, at, 3.0) - beta1(yt, dict(zip(FACT, at)), 3.0)[0]).max() / np.abs(red(yt, at, 3.0)).max()
print(f'  reduced vs explicit at a random point (rho = 3): {chk:.1e}')
s1, s2 = Sshift(yt, 3.0), Sshift_explicit(yt, 3.0)
print(f"  S_a quadratic form vs explicit: {max(abs(s1[a] - s2[a]) for a in FACT) / max(abs(s2[a]) for a in FACT):.1e}")


def Lvals(y, ah, rho):
    Sv = Sshift(y, rho)
    return {a: sum(b1f[(a, b)] * ah[q] for q, b in enumerate(FACT)) + Sv[a] for a in FACT}


def grid():
    return [np.array([i, j, 6 - i - j], float) / 6 for i in range(7) for j in range(7 - i)]


# ---- (a) grid search
ck = None
p = pathlib.Path(__file__).resolve().parent.parent / 'working' / 'spsf_a2_checkpoint.jsonl'
for ln in p.read_text(encoding='utf-8').splitlines():
    r = json.loads(ln)
    if r['label'] == BASE:
        ck = r
NSTART = 64
best_sols = []
summary = {}
RHOS = tuple(int(x) for x in sys.argv[2].split(',')) if len(sys.argv) > 2 else (1, 2, 3)
for rho in RHOS:
    allmax = -np.inf
    per_grid = {}
    for gi, ah in enumerate(grid()):
        sols = {}
        for s in range(NSTART):
            x0 = rng.normal(size=2 * ns) * rng.choice([0.5, 1.5, 3.0])
            f = lambda x: np.concatenate([red(x[:ns] + 1j * x[ns:], ah, rho).real, red(x[:ns] + 1j * x[ns:], ah, rho).imag])
            r = least_squares(f, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            y = r.x[:ns] + 1j * r.x[ns:]
            ny = np.linalg.norm(y)
            if np.linalg.norm(red(y, ah, rho)) >= 1e-12 * (1 + ny ** 3):
                continue
            Lv = Lvals(y, ah, rho)
            key = (round(Lv['4'], 6), round(Lv['L'], 6), round(Lv['R'], 6), round(ny ** 2, 6))
            sols[key] = (min(Lv[a] for a in NAF), y)
        mx = max([v[0] for v in sols.values()], default=-np.inf)
        per_grid[gi] = (mx, len(sols))
        allmax = max(allmax, mx)
        for v in sols.values():
            best_sols.append((v[0], rho, gi, v[1]))
    run_mx = ck['rho'][str(rho)]['max_minL'] if ck else None
    run_pg = {}
    if ck:
        for (g, mL, *_rest) in ck['rho'][str(rho)]['sols']:
            if g < 28:
                run_pg[g] = max(run_pg.get(g, -np.inf), mL)
    worse = [(gi, round(per_grid[gi][0], 4), round(run_pg.get(gi, -np.inf), 4)) for gi in per_grid
             if abs(per_grid[gi][0] - run_pg.get(gi, -np.inf)) > 1e-6]
    print(f'  rho {rho}: referee max min L {allmax:.6f}  (run: {run_mx});  grid points where the best min L differs '
          f'from the run: {worse if worse else "none"}  [{time.time() - T0:.0f} s]')
    summary[rho] = allmax

# ---- (b) continuous search over alphahat
best_sols.sort(key=lambda t: -t[0])
print('  best grid solutions (min L, rho, grid):', [(round(b[0], 4), b[1], b[2]) for b in best_sols[:6]])
seen = set()
results = []
for mL, rho, gi, y in best_sols[:40]:
    if (rho, gi) in seen:
        continue
    seen.add((rho, gi))
    ah0 = grid()[gi]
    x0 = np.concatenate([y.real, y.imag, ah0[:2], [mL]])

    def unpack(x):
        return x[:ns] + 1j * x[ns:2 * ns], np.array([x[2 * ns], x[2 * ns + 1], 1 - x[2 * ns] - x[2 * ns + 1]])
    cons = [{'type': 'eq', 'fun': lambda x: np.concatenate([red(*unpack(x), rho).real, red(*unpack(x), rho).imag])},
            {'type': 'ineq', 'fun': lambda x: np.array([Lvals(*unpack(x), rho)[a] - x[-1] for a in NAF])},
            {'type': 'ineq', 'fun': lambda x: np.array([x[2 * ns], x[2 * ns + 1], 1 - x[2 * ns] - x[2 * ns + 1]])}]
    r = minimize(lambda x: -x[-1], x0, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
    yv, ah = unpack(r.x)
    resid = np.linalg.norm(red(yv, ah, rho)) / (1 + np.linalg.norm(yv) ** 3)
    Lv = Lvals(yv, ah, rho)
    mLv = min(Lv[a] for a in NAF)
    ok = resid < 1e-9 and ah.min() > -1e-9
    results.append((mLv if ok else None, rho, np.round(ah, 4), resid))
    if len(results) >= 12:
        break
good = [r for r in results if r[0] is not None]
print('  continuous search (SLSQP), local maxima of min L over (y, alphahat):')
for r in results:
    print(f'    rho {r[1]} start grid -> min L {r[0] if r[0] is None else round(r[0], 4)} at alphahat {r[2]} '
          f'(FP residual {r[3]:.1e})')
if good:
    print(f'  best continuous min L {max(g[0] for g in good):.4f} vs best grid {max(summary.values()):.4f}')
print(f'rc4 {BASE} done ({time.time() - T0:.0f} s)')
