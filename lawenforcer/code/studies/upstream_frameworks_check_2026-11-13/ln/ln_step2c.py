"""Check LN, Step 2 supplement: the engine's response to a shift of the strong phase.
One loop, record engine, fixed Lambda_b, boundary coupling lambda_0 varied: L(lambda_0) - L(1e4) against the pure-norm
time shift 1/(b1 lambda_0) - 1/(b1 1e4). Gives (a) how L falls for a finite boundary coupling (is the pole the maximum?),
(b) the response dL/dT of the reach to time gained or lost at strong coupling.
Usage: python -E ln_step2c.py > ln_step2c_run<N>_output.txt"""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import ln_common as C
L = C.L

W = L.GLW('sigma'); F = C.Flow(W)
st = C.stored()
out = []
for case, fit, key in [((1e-5, 'H'), 'F:0.5', 'pt_Lc'), ((0.5681, 'D'), 'F:0.5', 'pt_Lc'), ((1e-5, 'H'), "F':0.5", 'pt_HI')]:
    w = st[(case, fit)]; Lb = w[key]['Lb']
    su, info = W.up(case[0], case[1], L.fit_by_label(fit), 3e16)
    base = F.gw(F.down(su, 1e4, Lb), su, Lb); L0 = base['Lrec']
    print(f'\n{case} {fit} {key}: Lambda_b {Lb:.6e}, L(1e4) = {L0:.4f}')
    for l0 in (1e3, 1e2, 30.0, 10.0, 5.0, 2.0, 1.0, 0.5):
        g = F.gw(F.down(su, l0, Lb), su, Lb)
        dT = -(1 / (C.B1 * l0) - 1 / (C.B1 * 1e4))
        if g is None:
            print(f'  lambda_0 = {l0:g}: no method-1 point'); continue
        dL = g['Lrec'] - L0
        print(f'  lambda_0 = {l0:g}: ratio {g["ratio"]:.3f}  L {g["Lrec"]:.4f}  dL {dL:+.5f} ({100 * dL / L0:+.2f} %)  pure-norm time shift '
              f'{dT:+.5f}  response dL/dT {dL / dT:.3f}')
        out.append(dict(case=list(case), fit=fit, key=key, lam0=l0, L=g['Lrec'], dL=dL, dT=dT, resp=dL / dT))
json.dump(out, open(C.HERE / 'ln_step2c_output.json', 'w'), indent=1)
