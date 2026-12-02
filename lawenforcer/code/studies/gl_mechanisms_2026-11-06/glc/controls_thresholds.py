"""Test GL-C machinery controls for C3 (run BEFORE the freeze; no GW limit point is used).
T1  the SM generators built from W1's (SU(3) in SU(4), SU(2)_L, Y = T3R + sqrt6/3 T15) annihilate n_D5.
T2  record reproduction (i4_thresholds_dim5.py T2, K1 content): every heavy scalar at mu_R and the vectors at their
    tree masses give m_R = 4.618e13 GeV; no thresholds give 4.518e13 GeV.
T3  quantum numbers: at a control quartic with D5 a critical point (W1's C6 control functional, couplings at m_R),
    the heavy eigenspaces found by spectrum() carry in total the b-coefficients of i4's K1 heavy component list;
    9 Goldstones; vector multiplicities 2 (W_R), 6 (LQ), 1 (Z').
T4  one-loop consistency of Hall's formula: with ONE-loop SM running the matching scale kappa = 1/2, 1, 2 gives the
    same M_WR to 1e-9 (relative), for an arbitrary spectrum; with two-loop running the residual is reported.
Usage: python controls_thresholds.py > controls_thresholds_run<N>_output.txt"""
import sys, math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G
import glc_thresholds as T

m = G.Model(npts=40, verbose=True)
emb = T.SMEmbed(m)
print('T1 SM generators on n_D5 (max abs):', emb.check)
sm2 = T.sm_solution(loops=2); sm1 = T.sm_solution(loops=1)
# T2
comps = []
for (r4, rL, rR, nn) in T.A.BASE['K1']:
    cs = T.A.sm_components(r4, rL, rR, float(nn))
    if (r4, rL, rR) == ('10', '1', '3'):
        cs = [c for c in cs if not ((c['r3'] == '1' and abs(c['Y'] + 1) < 1e-9) or (c['r3'] == '3' and abs(c['Y'] - 2 / 3) < 1e-9))]
    if (r4, rL, rR) == ('1', '2', '2'):
        cs = cs[1:]
    comps += cs
bsum_i4 = sum(T.A.comp_b(c) for c in comps)
heavy0 = [(T.A.comp_b(c), 0.0, None) for c in comps]
g3R = sm2.sol(math.log(G.MR))
rLQ = g3R[2] / g3R[1]
r_all = T.mR_own(sm2, T.thresholds_D(heavy0, rLQ))
r_none = T.mR_own(sm2, np.zeros(3))
print(f'T2 all heavy scalars at mu_R, vectors at tree masses: m_R = {r_all["MWR"]:.4e} (record i4 T2: 4.618e13); '
      f'no thresholds: {r_none["MWR"]:.6e} (record 4.517990e13)')
# T3
cg = sum(1.5 * G.G0[f1] ** 2 * G.G0[f2] ** 2 * Tm for (f1, f2), Tm in m.w.Tm.items())
cctrl = 1.0 * m.w.cN - 0.02 * cg
sp = T.spectrum(m, emb, cctrl, G.G0, 1.0)
bsum = sum(b for b, lm, e in sp['heavy'])
dims = sum(e['dim'] for b, lm, e in sp['heavy'])
print(f'T3 heavy real dimensions {dims} (expect 114 = 128 - 9 Goldstones - 1 radial - 4 light doublet); Goldstones {sp["nGold"]}')
print(f'   sum of b over heavy eigenspaces {np.round(bsum, 10)}; i4 K1 list {np.round(bsum_i4, 10)}; '
      f'max dev {np.abs(bsum - bsum_i4).max():.1e}')
print(f'   vector mass^2 / M_WR^2 with multiplicities: {sp["MV_counts"]}; r_LQ {sp["rLQ"]:.6f} (g4/gR = {G.G0["4"] / G.G0["R"]:.6f})')
print(f'   eigenspace dimensions: {sorted(e["dim"] for b, lm, e in sp["heavy"])}')
print(f'   up/down doublet portal masses^2 (control quartic, v = 1): {sp["m2_up"]:.6e} / {sp["m2_dn"]:.6e}; mixing {sp["mix_ud"]:.1e}')
# T4
rng = np.random.default_rng(3)
heavyR = [(b, float(rng.uniform(-1.1, 1.1)), None) for b, lm, e in sp['heavy']]
for sm, lab in ((sm1, 'one-loop SM running'), (sm2, 'two-loop SM running')):
    vals = [T.mR_own(sm, T.thresholds_D(heavyR, 1.05, ln_kappa=math.log(k)), ln_kappa=math.log(k))['MWR'] for k in (0.5, 1.0, 2.0)]
    print(f'T4 {lab}: M_WR(kappa = 1/2, 1, 2) = {vals[0]:.6e}, {vals[1]:.6e}, {vals[2]:.6e}; max rel. spread '
          f'{(max(vals) - min(vals)) / vals[1]:.2e}')
