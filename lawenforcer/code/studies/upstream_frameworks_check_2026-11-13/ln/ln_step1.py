"""Check LN, Step 1: reproduce the record's maximal reach Lambda_b/M_WR = 29-34 (GL-W, W-A) with the record engine,
and print the normalisation checks and the norm coupling along the trajectory.
Usage: python -E ln_step1.py > ln_step1_run<N>_output.txt"""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import ln_common as C
L = C.L

t0 = time.time()
print('record protocol prefix sha256 (GL-W)', L.assert_frozen(L.FROZEN))
W = L.GLW('sigma'); F = C.Flow(W)
print(f'engine built in {time.time() - t0:.0f} s; n = {W.n} real scalars; K = {W.FB.K} quartic coefficients')

# ---- normalisation checks
print('\n[normalisation]')
print(f'cN.vD5 = {F.nv:.12f}  (V_4 on the unit vector n_D5 for lambda_N = 1; 1/4 means V = (lambda_N/4)(phi.phi)^2)')
rng = np.random.default_rng(1)
vals = []
for _ in range(5):
    x = rng.normal(size=W.n); x /= np.linalg.norm(x)
    vals.append(float(W.S.M.B.val(x) @ F.cN))
print('V_4(cN) on 5 random unit vectors:', ' '.join(f'{v:.12f}' for v in vals))
nv = 3 + 3 * W.FB.ns
for lam in (0.3, 1.0, 7.0):
    b = W.FB.beta(lam * F.cN, np.zeros(nv))
    coef = float(b @ F.cN) / F.nn / lam ** 2
    res = float(np.abs(b - coef * lam ** 2 * F.cN).max()) / (abs(coef) * lam ** 2 * np.abs(F.cN).max())
    print(f'pure norm, g = y = 0, lambda = {lam}: beta = {coef:.9f} lambda^2 cN, relative residual off the norm {res:.2e}')
print(f'2(n+8)/16pi^2 = {C.B1:.9f}; -12(3n+14)/(16pi^2)^2 = {C.B2:.9f}; ratio b2/b1 = {C.B2 / C.B1:.6f}; '
      f'two-loop zero at lambda = {-C.B1 / C.B2:.4f}')

# ---- reproduction
st = C.stored()
print('\n[reproduction] lambda_N = 1e4, record engine scan_point (W1 method 1)')
ok = True; res = []
for case, fit, key in C.POINTS:
    w = st[(case, fit)]; p = w[key]; Lb = p.get('Lb', w['L_c'] if key == 'pt_Lc' else None)
    fitd = L.fit_by_label(fit)
    su, info = W.up(case[0], case[1], fitd, 3e16)
    q, raw = L.scan_point(W, su, Lb, 1e4)
    rel = q['Lb_over_MWR'] / p['Lb_over_MWR'] - 1
    ok &= abs(rel) < 1e-4
    Lrec = math.log(q['Lb_over_MWR'])
    print(f'{case} {fit} {key}: Lambda_b {Lb:.6e}  M_WR {q["MWR"]:.6e} (stored {p["MWR"]:.6e})  '
          f'ratio {q["Lb_over_MWR"]:.4f} (stored {p["Lb_over_MWR"]:.4f}, rel {rel:+.1e})  L = {Lrec:.4f}')
    print(f'    mu* {q["mustar"]:.5e}  v {q["v"]:.5e}  ln(Lambda_b/mu*) {math.log(Lb / q["mustar"]):.4f}  '
          f'ln(mu*/M_WR) {math.log(q["mustar"] / q["MWR"]):+.4f}  B {q["B"]:.5f}  A {q["A"]:+.5f}')
    # trajectory with my own wrapper (must agree), and the norm coupling along it
    sd = F.down(su, 1e4, Lb, K=1)
    g = F.gw(sd, su, Lb)
    print(f'    own wrapper: ratio {g["ratio"]:.4f} (rel to engine {g["ratio"] / q["Lb_over_MWR"] - 1:+.1e})')
    cst = g['c']
    print(f'    at mu*: lam_eff(P) {F.lamP(cst):.5f}  lam_eff(D) {F.lamD(cst):+.2e}  one-loop pure-norm value '
          f'1/(b1 ln(Lambda_b/mu*)) {1 / (C.B1 * math.log(Lb / g["mustar"])):.5f};  g4,gL,gR at mu*: '
          + ', '.join(f'{x:.4f}' for x in su.sol(g['tstar'])[:3]))
    row = []
    for tgt in (8.8887, 4.0, 2.0, 1.0, 0.5, 0.25):
        tp = F.t_cross(sd, tgt, 'P'); td = F.t_cross(sd, tgt, 'D')
        row.append((tgt, tp, td, 1 / (C.B1 * tgt)))
    print('    e-folds below Lambda_b at which lam_eff falls to x [x: (P), (D), pure one-loop 1/(b1 x)]: '
          + '; '.join(f'{a:g}: {b:.4f}, {c:.4f}, {d:.4f}' for a, b, c, d in row))
    res.append(dict(case=list(case), fit=fit, key=key, Lb=Lb, ratio=q['Lb_over_MWR'], stored=p['Lb_over_MWR'],
                    L=Lrec, MWR=q['MWR'], mustar=q['mustar'], lamP_star=F.lamP(cst),
                    tcross={str(a): [b, c] for a, b, c, d in row}))
r = [x['ratio'] for x in res]
print(f'\nreproduced range of Lambda_b/M_WR at the stored extremes: {min(r):.2f} - {max(r):.2f} (record: 28.85-33.74; '
      f'"29-34"); L = {math.log(min(r)):.4f} - {math.log(max(r)):.4f}')
print('needed (brief): ln 350 = %.4f to ln 740 = %.4f; ratio to L: %.3f (350 vs max reach), %.3f (350 vs min reach), '
      '%.3f (740 vs min reach)' % (math.log(350), math.log(740), math.log(350) / math.log(max(r)),
                                   math.log(350) / math.log(min(r)), math.log(740) / math.log(min(r))))
print('STEP 1:', 'REPRODUCED' if ok else 'NOT REPRODUCED')
json.dump(res, open(C.HERE / 'ln_step1_output.json', 'w'), indent=1)
print(f'done in {time.time() - t0:.0f} s')
