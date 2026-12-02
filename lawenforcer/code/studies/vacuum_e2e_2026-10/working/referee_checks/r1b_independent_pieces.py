"""Referee r1b: independent reproduction (r0_indep only; no e2e_common, no ro_common) of
  (a) own analytic tree Hessian vs own finite-difference Hessian;
  (b) Casimirs of the 10 and 6 under the own generators;
  (c) V_eff pieces at three generic points vs the r1a dump of e2e_common;
  (d) Q1c tilts 4[V_X(E) - V_X(D5)]/w^4 at the tree vacuum (R, kappa = 1.07) vs e2e_run1.json;
  (e) tuned m0^2, V_D5 and d2V/dr2 for 12 (configuration, kappa) points vs e2e_run1.json (own radial tuning);
  (f) the A2 table (radial first/second derivatives per piece) vs e2e_addA2_run1.json.
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import r0_indep as I  # noqa: E402

WK = HERE.parent
res = {}
fails = []


def rep(name, ok, detail):
    print(('[PASS] ' if ok else '[FAIL] ') + name + ' | ' + detail, flush=True)
    res[name] = dict(ok=bool(ok), detail=detail)
    if not ok:
        fails.append(name)


# (a) Hessian
rng = np.random.default_rng(5)
X = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8))
H = 0.1*I.unitT((X + X.T)/2)
Ha = I.hess_tree(H, -2.9e-3, 1.07)
Hf = I.hess_tree_fd(H, -2.9e-3, 1.07, h=1e-4)
err = np.max(np.abs(Ha - Hf))/np.max(np.abs(Ha))
rep('(a) own analytic tree Hessian = own FD Hessian', err < 1e-6, f'max rel {err:.1e}')

# (b) Casimirs
c10 = I.casimir(I.D5, I.GEN4), I.casimir(I.D5, I.GEN2)
S6 = np.zeros((8, 8), complex); S6[0, 3] = S6[3, 0] = 1; S6[1, 2] = S6[2, 1] = -1
c6 = I.casimir(S6, I.GEN4), I.casimir(S6, I.GEN2)
rep('(b) C2(SU4) on 10 = 9/2, C2(SU2R) on 3 = 2; on the 6: 5/2 and 0',
    abs(c10[0] - 4.5) < 1e-12 and abs(c10[1] - 2) < 1e-12 and abs(c6[0] - 2.5) < 1e-12 and abs(c6[1]) < 1e-12,
    f'10: {c10[0]:.12f}, {c10[1]:.12f}; 6: {c6[0]:.12f}, {c6[1]:.2e}')

# (c) pieces at the dumped points
dump = json.loads((HERE/'r1a_reference_dump.json').read_text(encoding='utf-8'))
cR, cA = I.cfg('R'), I.cfg('A')
worst = 0.0
lines = []
for key, d in dump.items():
    Hd = np.array(d['H_re']) + 1j*np.array(d['H_im'])
    p = I.pieces(Hd, d['m0sq'], d['kappa'], cR)
    pA = I.pieces(Hd, d['m0sq'], d['kappa'], cA)
    for k in ('tree', 'vec', 'ferm', 'phi', 'hloop'):
        e_ = abs(p[k] - d['pieces_R'][k])/abs(d['pieces_R'][k])
        worst = max(worst, e_)
    e_ = abs(pA['phi'] - d['phi_A'])/abs(d['phi_A'])
    worst = max(worst, e_)
    ev = np.linalg.eigvalsh(I.hess_tree(Hd, d['m0sq'], d['kappa']))
    worst = max(worst, np.max(np.abs(ev - np.array(d['hess_eigs'])))/np.max(np.abs(ev)))
    vm = I.vec_m2(Hd)
    worst = max(worst, np.max(np.abs(np.sort(vm) - np.sort(d['vec_m2'])))/np.max(vm))
    lines.append(f"{key}: hloop {p['hloop']:.10e} (ref {d['pieces_R']['hloop']:.10e}), vec {p['vec']:.10e} (ref {d['pieces_R']['vec']:.10e})")
for ln in lines:
    print('     ' + ln)
rep('(c) tree, vector, fermion, bidoublet (a = 0, sigma), H-loop pieces + Hessian and vector spectra at 3 generic points x 2 kappa',
    worst < 1e-10, f'max rel {worst:.1e}')

# (d) Q1c tilts
run1 = json.loads((WK/'e2e_run1.json').read_text(encoding='utf-8'))
r = cR['r_w']
kap = 1.07
mt = -(2/I.B)*(1 - 7*kap/8)*r*r
w4 = cR['w']**4
pD, pE = I.pieces(r*I.D5, mt, kap, cR), I.pieces(r*I.E_pt, mt, kap, cR)
pDA, pEA = I.pieces(r*I.D5, mt, kap, cA), I.pieces(r*I.E_pt, mt, kap, cA)
eta = {k: 4*(pE[k] - pD[k])/w4 for k in pD}
etaA = 4*(pEA['phi'] - pDA['phi'])/w4
ref = run1['Q1c']['eta_R']
ok = (abs(eta['vec'] - ref['vec'])/ref['vec'] < 1e-10 and abs(eta['phi'] - ref['phi'])/ref['phi'] < 1e-10
      and abs(etaA - run1['Q1c']['eta_A']['phi'])/etaA < 1e-10 and abs(eta['hloop']) < 1e-12 and abs(eta['ferm']) < 1e-12)
rep('(d) Q1c tilts at the tree vacuum (R, kappa = 1.07)', ok,
    f"vec {eta['vec']:.15f} (ref {ref['vec']:.15f}); phi {eta['phi']:.15f} (ref {ref['phi']:.15f}); phi_A {etaA:.15f}; "
    f"hloop {eta['hloop']:.1e}; ferm {eta['ferm']:.1e}")

# (e) tuned points
cases = [('R', 1.07, True), ('R', 1.03, True), ('R', 1.02, True), ('R', 1.04, True), ('R', 1.05, True),
         ('M1', 1.05, True), ('M1', 1.07, True), ('M2', 1.02, True), ('W', 1.03, True), ('A', 1.04, True),
         ('R', 1.07, False), ('R', 1.12875, False)]
worst = 0.0
for cfg_, k, hl in cases:
    c = I.cfg(cfg_)
    sp = I.ray_spectrum(I.D5, k)
    m, p, V, d2 = I.tune_ray(sp, c, k, hloop=hl)
    tag = f'{cfg_}|main' if hl else 'R|Q4'
    tu = run1['scan'][tag][str(k)]['tune'] if str(k) in run1['scan'][tag] else None
    if tu is None:
        print(f'     {cfg_} {k} hloop={hl}: no reference entry'); continue
    em = abs(m - tu['m0sq'])/abs(tu['m0sq'])
    eV = abs(V - tu['V_D5'])/abs(tu['V_D5'])
    ed = abs(d2 - tu['d2'])/abs(tu['d2'])
    worst = max(worst, em, eV)
    print(f"     {cfg_:2s} k={k:<8} hloop={hl!s:5}: m0^2 {m:+.10e} (ref {tu['m0sq']:+.10e}); V_D5 {V:+.10e} (ref {tu['V_D5']:+.10e}); "
          f"d2 {d2:+.6e} (ref FD {tu['d2']:+.6e}, rel {ed:.1e}); vacuum {d2 > 0} (ref {tu['vacuum']})", flush=True)
rep('(e) own radial tuning reproduces m0^2 and V_D5 of run 1 (12 points, 5 configurations, with and without H loop)',
    worst < 1e-8, f'max rel {worst:.1e}')

# (f) A2 table
A2 = json.loads((WK/'e2e_addA2_run1.json').read_text(encoding='utf-8'))
worst1 = worst2 = 0.0
for kap in (1.03, 1.07):
    c = cR
    sp = I.ray_spectrum(I.D5, kap)
    for label in ('tuned', 'tree'):
        row = A2[f'{kap}|{label}']
        p = I.ray_pieces(sp, r, row['m0sq'], c)
        for k in ('tree', 'vec', 'ferm', 'phi', 'hloop'):
            fd1, fd2 = row['dVdr'][k], row['d2Vdr2'][k]
            e1 = abs(p[k][1] - fd1)/abs(fd1) if abs(fd1) > 1e-9 else abs(p[k][1] - fd1)/1e-3   # tree d1 = 0 at tree m0^2
            worst1 = max(worst1, e1)
            if not (label == 'tree' and k == 'hloop'):
                worst2 = max(worst2, abs(p[k][2] - fd2)/abs(fd2))
        print(f"     k={kap} {label}: " + ', '.join(f"{k} d1 {p[k][1]:+.4e}/d2 {p[k][2]:+.4e} (A2 {row['dVdr'][k]:+.4e}/{row['d2Vdr2'][k]:+.4e})"
                                               for k in ('tree', 'vec', 'ferm', 'phi', 'hloop')), flush=True)
rep('(f) A2 radial derivatives (exact mode sums vs A2 finite differences; H-loop d2 at the tree m0^2 excluded: IR log)',
    worst1 < 1e-5 and worst2 < 1e-5, f'max rel d1 {worst1:.1e}, d2 {worst2:.1e}')
(HERE/'r1b_independent_pieces_run2.json').write_text(json.dumps(res, indent=1), encoding='utf-8')
print(f"\n{len(res) - len(fails)}/{len(res)} PASS", flush=True)
