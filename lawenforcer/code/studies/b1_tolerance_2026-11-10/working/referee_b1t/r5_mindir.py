"""Referee check 2, step 2: the tightest direction at W. (Run 1 was stopped by the referee: its Nelder-Mead on the slow
invariant evaluator would have taken over half an hour. This version fits the 21 quartic forms on the bidoublet.)
A. Minimise the linearised tolerance G_y(0)/|g_y| (r2_linear) over the pure-bidoublet 7-sphere: the 21 functions
   y -> V_v(y), v in {c(0.999 x_D5), dc/da_i}, are quartic forms in the 8 bidoublet components; they are fitted exactly
   on the 6000 samples of r2_linear and minimised from 400 starts (BFGS). Then a check that leaving the bidoublet
   subspace does not lower the value (admixtures of the triplets at angle 0.1).
B. Measure the tolerance along the resulting M-normals with B1T's OWN outcome test (bisection to 1.2 %), then the
   referee's larger search on the last pass.
D. Parity-odd departures: six directions, cheap certified bisection (library + certificates + bidoublet samples), then
   the larger search on the last cheap pass.
Usage: python r5_mindir.py  -> r5_mindir.json"""
import sys, json, time, math, itertools
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh, null_space
from ref_lib import Ref, SETS, LB, STOP, RH
sys.stdout.reconfigure(encoding='utf-8')
R = Ref(); b = R.b; u = R.u; w = R.w; n = u.n; K = u.K
lamN, fm, pat = SETS['W']
z = np.load(RH / 'r2_linear_W.npz', allow_pickle=True)
YX, YI, fam, G0, g, CD, c999, sc, elin = z['YX'], z['YI'], z['fam'], z['G0'], z['g'], z['CD'], z['c999'], float(z['sc']), z['elin']
basis = np.array(b.basis); M = b.M
Bval = w.M.B.val


def lin(y):
    y = y / np.linalg.norm(y); I = Bval(y); return float((I @ c999) / np.linalg.norm(CD @ I))


out = {}
# ---- A1: the bidoublet 7-sphere, exact quartic forms ----
P = np.arange(120, 128); nP = np.linalg.norm(YX[:, P], axis=1)
isphi = nP > 0.999999
Xp = YX[isphi][:, P]; Fv = YI[isphi] @ np.vstack([c999, CD]).T            # N x 21
idx = np.array(list(itertools.combinations_with_replacement(range(8), 4)))  # 330 x 4
mono = lambda Pm: np.prod(Pm[:, idx], axis=2)                                # N x 330
Tc, res_, rk, _ = np.linalg.lstsq(mono(Xp), Fv, rcond=None)
print('quartic-form fit on the bidoublet: samples', Xp.shape[0], 'monomials', idx.shape[0], 'rank', rk, 'max residual', float(np.abs(mono(Xp) @ Tc - Fv).max()), flush=True)


def linP(p):
    p = p / np.linalg.norm(p); F = np.prod(p[idx], axis=1) @ Tc; return F[0] / np.linalg.norm(F[1:])


def normalP(p):
    p = p / np.linalg.norm(p); F = np.prod(p[idx], axis=1) @ Tc; return -F[1:] / np.linalg.norm(F[1:])


rng0 = np.random.default_rng(5); t0 = time.time(); sols = []
for k in range(400):
    p0 = rng0.normal(size=8)
    r_ = minimize(linP, p0 / np.linalg.norm(p0), method='BFGS', options=dict(gtol=1e-10, maxiter=2000))
    p = r_.x / np.linalg.norm(r_.x); sols.append((float(linP(p)), p))
sols.sort(key=lambda q: q[0])
vals = np.array([s[0] for s in sols])
faces = []
for v, p in sols:
    a = normalP(p)
    if all(a @ f_[2] < 0.99 for f_ in faces):
        faces.append((v, p, a, int(sum(1 for v2, p2 in sols if normalP(p2) @ a >= 0.99))))
print(f'A1: 400 BFGS starts on the bidoublet sphere, sec {time.time() - t0:.0f}; values: min {vals.min():.6e}, 5% {np.percentile(vals, 5):.6e}, median {np.median(vals):.6e}, max {vals.max():.6e}')
print(f'    distinct local minima by normal (cos < 0.99): {len(faces)}')
for v, p, a, cnt in faces[:8]:
    y = np.zeros(n); y[P] = p; lab = u.label(y)
    print(f'    {v:.6e} ({cnt} starts) {lab[0]} {lab[1]}; check with the engine {lin(y):.6e}; Phi comps {np.round(p, 3)}; normal ' + ' '.join(f'{x:+.2f}' for x in a), flush=True)
yP = np.zeros(n); yP[P] = faces[0][1]; aP = faces[0][2]
out['A1'] = dict(faces=[dict(lin=v, p=[float(x) for x in p], a=[float(x) for x in a], starts=cnt) for v, p, a, cnt in faces[:8]])
second = next(((v, p, a) for v, p, a, cnt in faces[1:] if a @ aP < 0.9), None)
# ---- A2: leaving the bidoublet subspace ----
rngA = np.random.default_rng(8); base = lin(yP); worst = 0.0
for blk in (np.arange(0, 60), np.arange(60, 120), np.arange(0, 120)):
    for _ in range(8):
        d = np.zeros(n); d[blk] = rngA.normal(size=len(blk)); d /= np.linalg.norm(d)
        for th in (0.03, 0.1):
            worst = min(worst, lin(math.cos(th) * yP + math.sin(th) * d) / base - 1)
print(f'A2: admixtures of the triplets to the best bidoublet direction (24 directions, angles 0.03 and 0.1): lowest relative change of the linearised tolerance {worst:+.3e} (negative = lower)', flush=True)
out['A2'] = worst
print('non-bidoublet faces in the scan (|P| < 0.9): smallest linearised tolerance', float(np.where(nP < 0.9, elin, np.inf).min()), flush=True)


# ---- B: B1T's own outcome along the normals ----
def measure(a, lo, hi, nbis, rng, carried, yface):
    e = a @ basis; assert abs(e @ M @ e - 1) < 1e-8
    olo = b.outcome(lamN, e, lo, fm, pat, carried, rng); ohi = b.outcome(lamN, e, hi, fm, pat, carried, rng)
    trail = [(lo, olo['out']), (hi, ohi['out'])]
    if olo['out'] != 'D5-FIRST' or ohi['out'] == 'D5-FIRST':
        return dict(bracket_failed=True, trail=trail)
    x, y = math.log(lo), math.log(hi); L = (lo, olo); H = (hi, ohi)
    for _ in range(nbis):
        mid = math.exp(0.5 * (x + y)); o = b.outcome(lamN, e, mid, fm, pat, carried, rng); trail.append((mid, o['out']))
        if o['out'] == 'D5-FIRST':
            x = math.log(mid); L = (mid, o)
        else:
            y = math.log(mid); H = (mid, o)
    sol, _ = R.flow(b.start(lamN, e, L[0]), fm, pat); xD = R.xD5(sol); big = 'D5-FIRST'
    for fr in (0.999, 0.9, 0.95):
        val, xx, _ = R.big_search(sol.sol(fr * xD), rng, nlib=16, nrand=24, ncert=16)
        if val < STOP:
            big = f'NOT-D5 at {fr}'; break
    c0 = b.start(lamN, e, L[0]); rel = (u.LibI @ c0) / (u.LibI @ (lamN * b.cN)) - 1
    yv = Bval(yface)
    return dict(eps_star=L[0], first_fail=H[0], fail_label=f"{H[1].get('label')} {H[1].get('sig')}", mustar=L[1].get('mustar'), big_on_last_pass=big, trail=trail,
                euclid=float(np.linalg.norm(c0 - lamN * b.cN) / np.linalg.norm(lamN * b.cN)),
                dV_special={nm: float(rel[b.names.index(nm)]) for nm in ('D5_R', 'Sinv_R', 'S8_R', 'Phi_diag', 'Phi_up', 'Phi_dn')},
                dV_on_the_face_direction=float((yv @ c0) / (yv @ (lamN * b.cN)) - 1), dV_max_library=float(np.abs(rel).max()),
                dV_rms_random=float(np.sqrt((rel[11:] ** 2).mean())))


rng = np.random.default_rng(99); carried = []
todo = [('normal of the tightest bidoublet face', aP, yP)]
if second:
    y2 = np.zeros(n); y2[P] = second[1]; todo.append(('normal of the second face', second[2], y2))
for tag, a, yf in todo:
    t0 = time.time(); m = measure(a, 2.0e-3, 4.3e-3, 6, rng, carried, yf); out[f'B {tag}'] = m
    print(f'B: {tag}: {json.dumps({k: v for k, v in m.items() if k != "trail"})}; trail {[(float("%.4g" % x), o) for x, o in m["trail"]]}; sec {time.time() - t0:.0f}', flush=True)
json.dump(out, open(RH / 'r5_mindir.json', 'w'))

# ---- D: parity-odd departures ----
PT = u.PT; Qo = null_space(PT + np.eye(K), rcond=1e-9); print('parity-odd dimension', Qo.shape[1], flush=True)
Lm = np.einsum('mkl,l->mk', b.Gm, b.cN); Mo = Qo.T @ M @ Qo; S = Mo @ (np.linalg.lstsq(Qo, Lm @ Qo, rcond=None)[0])
lam, V = eigh(0.5 * (S + S.T), Mo); lam = lam / 272.0; print('odd spectrum/272', np.round(lam, 5), flush=True)
ob = [Qo @ V[:, i] for i in range(len(lam))]
un = [i for i in range(len(lam)) if abs(lam[i] - 24 / 272) < 1e-6]; st = [i for i in range(len(lam)) if abs(lam[i] - 288 / 272) < 1e-6]
rgo = np.random.default_rng(2024); odirs = []
for k in range(4):
    cf = rgo.normal(size=len(un)); cf /= np.linalg.norm(cf); odirs.append((f'odd r{k + 1}', sum(cf[i] * ob[j] for i, j in enumerate(un))))
odirs += [(f'odd stable {k + 1}', ob[j]) for k, j in enumerate(st)]


def cheap(e, eps):
    c0 = b.start(lamN, e, eps)
    if (YI @ c0).min() <= 0:
        return False, 'UNBOUNDED-START', None
    sol, _ = R.flow(c0, fm, pat); xD = R.xD5(sol)
    if xD is None:
        return False, 'NO-EXIT', None
    for fr in (0.999, 0.9, 0.6, 0.3):
        v = YI @ sol.sol(fr * xD); j = int(np.argmin(v))
        if v[j] < -1e-9 * np.abs(v).mean():
            return False, f'negative {fam[j]} at {fr}', (sol, xD)
    return True, 'pass', (sol, xD)


for tag, e in odirs:
    e = e / math.sqrt(e @ M @ e)
    assert np.linalg.norm(PT @ e + e) < 1e-7, np.linalg.norm(PT @ e + e)
    t0 = time.time(); eps = 1e-4; lo = hi = None; why = None
    while eps <= 10:
        ok, wh, _ = cheap(e, eps)
        if ok:
            lo = eps; eps *= 10 ** 0.5
        else:
            hi = eps; why = wh; break
    big = None; which = None
    if lo and hi:
        x, y = math.log(lo), math.log(hi)
        for _ in range(4):
            mid = math.exp(0.5 * (x + y)); ok, wh, _ = cheap(e, mid)
            if ok:
                x = math.log(mid); lo = mid
            else:
                y = math.log(mid); hi = mid; why = wh
        ok, wh, sx = cheap(e, lo); sol, xD = sx; big = 'D5-FIRST'
        for fr in (0.999, 0.9):
            val, xx, _ = R.big_search(sol.sol(fr * xD), rng, nlib=16, nrand=24, ncert=16)
            if val < STOP:
                vp, xp = R.polish(sol.sol(fr * xD), xx); big = f'NOT-D5 at {fr}: {u.label(xp)[:2]}'; break
        cD = sol.sol(xD); which = 'D5_R' if (b.ID5 @ cD)[0] < (b.ID5 @ cD)[1] else 'D5_L'
    out[f'D {tag}'] = dict(cheap_last_pass=lo, cheap_first_fail=hi, why=why, big_on_last_pass=big, first=which)
    print(f'D: {tag}: cheap last pass {lo}, cheap first failure {hi} ({why}); larger search on the last pass: {big}; flat first: {which}; sec {time.time() - t0:.0f}', flush=True)
json.dump(out, open(RH / 'r5_mindir.json', 'w'))
