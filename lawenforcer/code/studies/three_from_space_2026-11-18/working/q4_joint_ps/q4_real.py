# Q4 step 5b: the REAL data. To be run only after q4_null.py has finished for the same sub-case.
# Part 1 ("same code"): exactly the call the null test made (chart solver with 384 starts for b, d; engine with NST
#   starts for the rest). This number is the one ranked against the null distribution.
# Part 2 ("best effort"): more starts, seeds from the sub-cases contained in this one (b, d inside b2; b, d, b2, r0 inside a),
#   and differential evolution in the engine coordinates. The lower of all is quoted as the sub-case's chi^2 (an upper
#   bound on the true minimum).
# Predictions: see the header of q4_engine.py (not repeated, not edited).
# Run: py -3.11 q4_real.py CASE SCALE NST [NDE] > out/real_CASE_SCALE.txt
import sys, os, json, time, numpy as np
import q4_engine as E, q4_chart as C
case, scale, nst = sys.argv[1], sys.argv[2], int(sys.argv[3]); nde = int(sys.argv[4]) if len(sys.argv) > 4 else 2
tg = E.target(scale); t0 = time.time(); here = os.path.dirname(os.path.abspath(__file__)); build, bnd, cp_even, nh, lay = E.CASES[case]
rng = np.random.default_rng(9000 + sum(map(ord, case)))      # seed 0 of the null numbering
def load(c):
    p = os.path.join(here, 'out', f'best_{c}_{scale}.json')
    return np.array(json.load(open(p))['x']) if os.path.exists(p) else None
def to_b2(c, x):
    if c == 'b': return np.concatenate([x[:10], [0.0, x[10]]])
    if c == 'd': return np.concatenate([x[:10], [x[10], 0.0]])
    if c == 'r0': return np.concatenate([x[:10], [0.0, 0.0]])
    return x
def b2_to_a(x):
    A = E.re(x[0:4]).copy(); B = E.re(x[4:8]).copy(); rho = E.rho_re(x[9]); fu, fd = x[10], x[11]
    for i in (2, 1, 3):
        s = 1.0 if A[i] >= 0 else -1.0
        if i == 2: A *= s; B *= s
        else: A[i] *= s; B[i] *= s
    lm = lambda v: np.log(np.clip(np.abs(v), 2e-7, 590))
    return np.concatenate([lm(A), [0.0 if A[0] > 0 else np.pi], lm(B), np.where(B > 0, 0.0, np.pi) + fu, [x[8], np.log(np.clip(abs(rho), 1.1e-4, 9e7)), (0.0 if rho > 0 else np.pi) + fd - fu]])
print(f'=== sub-case {case} at {scale}: raw parameters {len(bnd)}, hand count {nh}, observables {12 if cp_even else 13}')
if case in ('b', 'd'):
    c1, xc, br, pool = C.fit(case, tg, rng, 384); x1 = C.to_engine(xc, case, br); vals = np.array(sorted(p[0] for p in pool))
    print(f'PART 1 (same code as the null test: chart solver, {len(pool)} starts): chi^2 = {c1:.4f}; five lowest raw {np.round(vals[:5], 3)}; branch {br}')
    print(f'   chart point re-evaluated in engine coordinates: {float((E.resid(x1, tg, build) ** 2).sum()):.4f}')
    c2, xc2, br2, pool2 = C.fit(case, tg, np.random.default_rng(31337), nst, npolish=12, early=-1.0)
    vals2 = np.array(sorted(p[0] for p in pool2)); print(f'PART 2: chart solver, {len(pool2)} further starts: chi^2 = {c2:.4f}; five lowest raw {np.round(vals2[:5], 3)}; branch {br2}')
    print(f'   distinct local minima below 30 (raw values rounded to 0.01): {np.unique(np.round(vals2[vals2 < 30], 2))[:25]}')
    best = (c1, x1) if c1 <= c2 else (c2, C.to_engine(xc2, case, br2)); extra = [best[1]]
else:
    c1, x1, vals = E.fit(case, tg, rng, nst)
    print(f'PART 1 (same code as the null test: engine, {len(vals)} starts): chi^2 = {c1:.4f}; five lowest raw {np.round(vals[:5], 3)}')
    best = (c1, x1); extra = []
    if case in ('b2', 'a'):
        for c in (('b', 'd', 'r0') if case == 'b2' else ('b', 'd', 'r0', 'b2')):
            xs = load(c)
            if xs is not None: extra.append(to_b2(c, xs) if case == 'b2' else b2_to_a(to_b2(c, xs)))
        for xs in extra: print(f'   seed from a contained sub-case evaluates to chi^2 = {float((E.resid(xs, tg, build, cp_even) ** 2).sum()):.4f}')
c3, x3, vals3 = E.fit(case, tg, np.random.default_rng(4242), nst if case not in ('b', 'd') else 200, npolish=10, early=-1.0, x_extra=extra)
print(f'PART 2: engine coordinates, seeds + {len(vals3) - len(extra)} starts: chi^2 = {c3:.4f}; five lowest raw {np.round(vals3[:5], 3)}')
if c3 < best[0]: best = (c3, x3)
for seed in range(1, nde + 1):
    if best[0] < 1e-3: break
    f, cd, xd = E.de(case, tg, seed); print(f'PART 2: differential evolution seed {seed}: {f:.4f}; after polish {cd:.4f}', flush=True)
    if cd < best[0]: best = (cd, xd); print('   LOWER than the multi-start.')
c, x = best
print(f'FINAL chi^2 = {c:.4f}  (upper bound on the minimum)   [{time.time() - t0:.0f} s]')
print(E.describe(x, case, tg))
if cp_even: print(f'   with J = 0 counted as a 13th observable: {c + (1 / E.SIG[12]) ** 2:.1f}')
Mu, Md, Me, Mn = build(x)
def rk(xx):
    f = lambda y: E.resid(y, tg, build, cp_even); Jm = np.zeros((len(f(xx)), len(xx)))
    for i in range(len(xx)):
        e = np.zeros(len(xx)); e[i] = 1e-6; Jm[:, i] = (f(xx + e) - f(xx - e)) / 2e-6
    sv = np.linalg.svd(Jm, compute_uv=False); return int((sv > 1e-6 * sv[0]).sum()), sv
r, sv = rk(x); print(f'   Jacobian rank at the best point: {r}; singular values {np.array2string(sv, precision=2, max_line_width=200)}')
print('   A (a0,a1,a2,c):', np.array2string(np.array([E.CASES[case][0](x)[0][1, 1]]), precision=4), ' best x:', np.array2string(x, precision=8, max_line_width=250))
os.makedirs(os.path.join(here, 'out'), exist_ok=True)
json.dump(dict(case=case, scale=scale, chi2=float(c), chi2_same_code=float(c1), x=[float(v) for v in x]), open(os.path.join(here, 'out', f'best_{case}_{scale}.json'), 'w'))
