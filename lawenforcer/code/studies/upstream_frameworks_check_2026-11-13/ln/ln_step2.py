"""Check LN, Step 2 (i) and part of (ii), in the record engine: L = ln(Lambda_b/M_WR) with
 (a) the O(248) two-loop norm term b_2 lam_eff^3 cN, matched start at lambda_1 (one loop above, two loops below);
 (b) the record's pole-type three- and five-loop O(248) truncations from lambda_N = 1e4;
 (c) the leading large-n rate for the norm term (n+8 -> n), at one loop.
lam_eff: (P) projection on cN in the coefficient basis, (D) the D5 quartic in norm units. Protocol s.3-4.
Usage: python -E ln_step2.py > ln_step2_run<N>_output.txt"""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import ln_common as C
L = C.L

t0 = time.time()
W = L.GLW('sigma'); F = C.Flow(W)
st = C.stored()
out = []
print('b_k used (n = 248):', C.B1, C.B2, C.BREC[2:], flush=True)
for case, fit, key in C.POINTS:
    w = st[(case, fit)]; Lb = w[key]['Lb']
    su, info = W.up(case[0], case[1], L.fit_by_label(fit), 3e16)
    base = F.gw(F.down(su, 1e4, Lb, K=1), su, Lb)
    L0 = base['Lrec']
    print(f'\n{case} {fit} {key}: Lambda_b {Lb:.6e}; one loop: ratio {base["ratio"]:.4f}, L0 = {L0:.4f}, '
          f'ln(Lambda_b/mu*) = {math.log(Lb / base["mustar"]):.4f}', flush=True)
    rec = dict(case=list(case), fit=fit, key=key, Lb=Lb, L0=L0, runs=[])

    def run(label, **kw):
        try:
            sd = F.down(su, 1e4, Lb, **kw)
            if not sd.success:
                print(f'  {label}: integration failed ({sd.message})', flush=True); return
            g = F.gw(sd, su, Lb)
        except Exception as e:                                   # report, do not hide
            print(f'  {label}: error {type(e).__name__}: {e}', flush=True); return
        if g is None:
            print(f'  {label}: no D5 zero above m_R with B > 0 (no method-1 point)', flush=True)
            rec['runs'].append(dict(label=label, L=None)); return
        dL = g['Lrec'] - L0
        print(f'  {label}: ratio {g["ratio"]:.4f}  L {g["Lrec"]:.4f}  dL {dL:+.4f}  dL/L0 {100 * dL / L0:+.2f} %  '
              f'(M_WR x {math.exp(-dL):.4f}; ln(Lambda_b/mu*) {math.log(Lb / g["mustar"]):.4f}; B {g["B"]:.5f})', flush=True)
        rec['runs'].append(dict(label=label, L=g['Lrec'], dL=dL, pct=100 * dL / L0, ratio=g['ratio'], B=g['B']))

    for proj in ('P', 'D'):
        for lam1 in (0.5, 1.0, 2.0, 4.0, 8.0):
            run(f'two loops below lambda_1 = {lam1:g} [{proj}]', K=2, lam1=lam1, proj=proj)
    for proj in ('P', 'D'):
        run(f'leading large-n norm rate (n+8 -> n), one loop [{proj}]', K=1, proj=proj, db1=-16 / C.K16)
    for K in (3, 5):
        run(f'{K}-loop O(248) norm series from lambda_N = 1e4 [P]', K=K, lam1=None, proj='P', method='LSODA')
    for K in (3, 5):
        for lam1 in (1.0, 2.0):
            run(f'{K} loops below lambda_1 = {lam1:g} [P]', K=K, lam1=lam1, proj='P')
    out.append(rec)
    json.dump(out, open(C.HERE / 'ln_step2_output.json', 'w'), indent=1)
print(f'\ndone in {time.time() - t0:.0f} s')
