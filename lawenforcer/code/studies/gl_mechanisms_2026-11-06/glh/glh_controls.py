"""GL-H machinery controls (pre-freeze; no decisive number). Usage: python glh_controls.py -> glh_controls_output.json
C1 boundary expansions; C2 GL-S X1 record reproduced (B1 point of the new boundary); C3 GL-W case 0 (0.03, 0.5) and
(0.1, 0.5) reproduced (no Sigma, tree two-field); C4 one-loop threshold extraction on a toy with an analytic answer;
C5 light-direction embedding (real Hessian along r = complex block form); C6 SM side (lambda(m_R) = -0.0086 -> M_h,
metastability margin); C7 timing of the threshold and multistart steps on one X1 record (numbers not decisive: the
self-consistent composition is not computed here)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glh_lib as L
gr = L.gr
out = {}; t0 = time.time()

# C1
H = L.GLH('sigma'); S = H.S
out['C1'] = dict(expansion_residual=H.exp_res, A2_2AP_P2_minus_cN=H.exp_vs_norm)
print('C1', out['C1'], flush=True)

# C2: GL-S X1 record (Lb 1.5e15, lN 1, (0.4, D), F(0.5))
rec = None
for l in open(HERE.parent / 'gls' / 'gls_run_X1.jsonl'):
    r = json.loads(l)
    if r['Lb'] == 1.5e15 and r['lambdaN'] == 1.0 and r['fmax'] == 0.4 and r['fit']['family'] == 'F' and r['fit']['sin2'] == 0.5:
        rec = r
F = gr.fit_F(0.5)
info, su, sd, G = H.run(1.5e15, 1.0, 1.0, 1.0, 0.4, 'D', F['y'], F['s'])
a = S.analyze(sd.sol(math.log(G['mustar'])))
out['C2'] = dict(MWR=G['MWR'], MWR_rec=rec['GW']['MWR'], mustar=G['mustar'], mustar_rec=rec['GW']['mustar'],
                 Delta_iv=a['Delta_iv'], Delta_iv_rec=rec['analysis']['mustar']['Delta_iv'],
                 Delta_ii=a['Delta_ii'], Delta_ii_rec=rec['analysis']['mustar']['Delta_ii'])
print('C2', out['C2'], flush=True)

# C5 (same run): real Hessian along r vs complex block form, for an arbitrary mixed h
cR = sd.sol(math.log(gr.MR))
bl = H.blocks(cR)
h = np.concatenate([0.8 * bl['u0'], 0.6 * bl['d0']])
r = H.real_dir(h)
Vpp = np.tensordot(cR, S.H_D5, axes=1)
lhs = float(r @ Vpp @ r)
Mbd = np.block([[bl['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bl['Md'].conj()]])
rhs = float(np.real(h.conj() @ Mbd @ h))
out['C5'] = dict(rVr=lhs, hMh=rhs, diff=lhs - rhs, cross_up_down=bl['cross'], imag=bl['imag'], wu=bl['wu'].tolist(), wd=bl['wd'].tolist(),
                 u0=[complex(x) for x in bl['u0']], d0=[complex(x) for x in bl['d0']])
print('C5', out['C5'], flush=True)

# C4: toy threshold
M2, kap, mu = 2.3, 0.7, 1.4
V1t = lambda p: L.K64 * (M2 + kap * p * p)**2 * (math.log((M2 + kap * p * p) / mu**2) - 1.5)
a4, sp = L.GLH.quartic_coef(V1t, 1.0)
out['C4'] = dict(extracted=a4, analytic=L.K64 * kap**2 * math.log(M2 / mu**2), spread=sp)
print('C4', out['C4'], flush=True)

# C6: SM side
Mh, lMt = L.Mh_of(-0.0086)
st = L.stability(lMt)
out['C6'] = dict(Mh_at_m0086=Mh, lam_Mt=lMt, stability=st, lam_crit_1e10=L.lam_crit(1e10))
print('C6', out['C6'], flush=True)

# C3: GL-W case 0 with this machinery (no Sigma)
H0 = L.GLH('rlp'); S0 = H0.S
r0 = np.zeros(H0.C.n); r0[H0.C.off['P']] = 1.0
c3 = []
for lP in (0.03, 0.1):
    info, su0, sd0, G0 = H0.run(1e16, 1.0, lP, 0.5, 0.5681, 'D', gr.YT, 0.0)
    (lD, K, Lh), _ = H0.plane(sd0.sol(math.log(gr.MR)), r0)
    lm = 4 * (Lh - K * K / (4 * G0['B']))
    c3.append(dict(lP=lP, MWR=G0['MWR'], lam_match=lm, Mh=L.Mh_of(lm)[0]))
out['C3'] = dict(rows=c3, glw=dict(Mh_003=133.9, Mh_01=143.65))
print('C3', out['C3'], flush=True)

# C7: timing of thresholds and multistart on the C2 run, with h = (0.8 u0, 0.6 d0) (not a decisive composition)
t1 = time.time()
g, fam = S.unpack(su.sol(math.log(gr.MR)))
lam_h = rhs
V1, hmin = H.V1_heavy_fn(cR, g, fam, G['v'], r, lam_h, gr.MR)
a4, sp = L.GLH.quartic_coef(V1, G['v'])
mf, mfmin, Jn = H.tree_multifield(cR, r, lam_h)
t2 = time.time()
ff, _ = gr.flat_first(S, G['cs'], nrand=6)
t3 = time.time()
out['C7'] = dict(threshold_sec=t2 - t1, multistart_sec=t3 - t2, dlam_th=4 * a4, spread=4 * sp, heavy_min=hmin,
                 dlam_tree_mf=mf, mf_heavy_min=mfmin, flat=dict(minV=ff['minV'], isD5=ff['isD5']))
print('C7', out['C7'], flush=True)
json.dump(L.clean(out), open(HERE / 'glh_controls_output.json', 'w'), indent=1)
print(f'done {time.time() - t0:.0f} s')
