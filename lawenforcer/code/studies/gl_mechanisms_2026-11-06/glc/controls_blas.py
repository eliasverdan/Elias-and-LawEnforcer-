"""Test GL-C machinery control K9 (before the freeze): the BLAS form of the two-loop functional (twoloop.functional_terms)
equals the reference form (twoloop.functional_terms_ref, validated on the SM in sm_twoloop_control_run1) term by term
in W1's model, at random points, couplings at m_R, Majorana pattern (0.5681, H) and a generic quartic; and timing.
Usage: python controls_blas.py > controls_blas_run<N>_output.txt"""
import sys, time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G
import twoloop as TL

m = G.Model(npts=44, verbose=False)
w = m.w
rng = np.random.default_rng(9)
c = 0.3 * w.cN + 0.01 * rng.normal(size=w.K); c[w.pq != 0] = 0.0
P = rng.normal(size=(4, m.C.n))
V3 = G.V3Eval(w, c).v3(P); V2 = 0.5 * np.einsum('xabc,xc->xab', V3, P, optimize=True)
gA = m.gA(G.G0); Yf = m.Yfams(G.fam0_of(0.5681, 'H'))
C2S, C2Sf = TL.scalar_casimir(m.gd, gA); C2F = TL.fermion_casimir(m.gd, gA)
inv = TL.yukawa_invariants(Yf, C2F, diag_only=True)
t0 = time.time(); fn, pn = TL.functional_terms(P, V2, V3, m.gd, gA, Yf, inv, C2S, C2F, return_parts=True); tn = time.time() - t0
t0 = time.time(); fr, pr = TL.functional_terms_ref(P, V2, V3, m.gd, gA, Yf, inv, C2S, C2F, return_parts=True); tr_ = time.time() - t0
worst = 0.0
for k in pr:
    d = np.abs(pn[k] - pr[k]).max() / max(np.abs(pr[k]).max(), 1e-300)
    worst = max(worst, d)
    print(f'K9 {k:8s}: BLAS vs reference max rel. dev. {d:.1e}  (size {np.abs(pr[k]).max():.3e})')
print(f'K9 worst {worst:.1e}; time for 4 points: BLAS {tn:.2f} s, reference {tr_:.2f} s')
t0 = time.time(); b2, dg = m.beta2(c, G.G0, G.fam0_of(0.5681, 'H')); t1 = time.time() - t0
print(f'K9 one production two-loop beta evaluation (44 points): {t1:.1f} s; fit residual {dg["fit_res"]:.1e}; PQ leak {dg["pq_leak"]:.1e}; parity leak {dg["parity_leak"]:.1e}')
print('CONTROL', 'PASS' if worst < 1e-11 else 'FAIL')
