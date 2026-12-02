"""GL-HE controls (pre-freeze machinery; no decisive quantity: nothing here runs a nonzero PQ-charged boundary
through the matching). Usage: python glhe_controls.py -> glhe_controls_output.json (+ printed run output)
K1  191 -> 83 reduction at zero PQ-charged couplings: Gm, Tm, Fm restricted to the neutral 83 vs gls/ exactly;
    selection rule: neutral outputs never linear in a charged coupling; gauge and Yukawa parts of charged entries zero;
    charge conservation of Gm by |PQ| class.
K2  analytic PQ-charged coefficient: for a holomorphic invariant Q (types PPPP, SSSS: PQ +4, harmonic),
    sum_k Gm[m, k, Q] cN_k = 24 delta_mQ (tr(V_N'' Q'') = (phi.phi) Lap Q + 2 phi.Q''.phi = 24 Q for N = (phi.phi)^2/4).
K3  E convention: M4_parts read on GL-HS's E_hess(E) returns E (random real E).
K4  GL-HR R6 (idx 134, |E| 0.029 declared) on the 191 model with zero charged couplings via GL-HR's own chain:
    M_h vs 126.50856635306452 (referee pass 2), and on the 83 model.
K5  GL-HR idx 134 L1 record: y-line B and M_WR (8 points) and the ORDER multistart, on the 191 model.
K6  D5 is not tilted by charged couplings: gradient of each charged invariant at n_D5; tree-level E pattern of each
    charged invariant at n_D5 (group theory).
K7  timing: one controlled evaluation (up + 191 down-run); flat_first on the 191 model at a c with charged entries
    (memory, time; random charged c of size 1e-2, not a physics point)."""
import sys, math, json, time, pathlib, pickle
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhe_lib as E
RL = E.RL; G = E.G; gr = E.gr; gm = E.gm
out = {}
t0 = time.time()
log = lambda *a: print(*a, flush=True)

# ---------------- K1, K2: structure constants
d1 = np.load(E.M191 / 'gls_fit_sigma.npz', allow_pickle=True); d0 = np.load(E.GLMF / 'gls' / 'gls_fit_sigma.npz', allow_pickle=True)
Gm1, Gm0 = d1['Gm'], d0['Gm']; n = E.NN
basis = pickle.load(open(E.HERE / 'basis_191.pkl', 'rb'))
pq = np.array([abs(gm.pq_charge(b[0])) for b in basis])
k1 = dict(Gm_neutral_maxdiff=float(np.abs(Gm1[:n, :n, :n] - Gm0).max()), Gm_scale=float(np.abs(Gm0).max()),
          Gm_neutral_from_neutral_x_charged=float(np.abs(Gm1[:n, :n, n:]).max()),
          Gm_charged_from_neutral_x_neutral=float(np.abs(Gm1[n:, :n, :n]).max()))
T1 = dict(zip(d1['Tkeys'], d1['Tvals'])); T0 = dict(zip(d0['Tkeys'], d0['Tvals']))
F1 = dict(zip(d1['Fkeys'], d1['Fvals'])); F0 = dict(zip(d0['Fkeys'], d0['Fvals']))
k1['T_neutral_maxdiff'] = float(max(np.abs(T1[k][:n] - T0[k]).max() for k in T0))
k1['T_charged_max'] = float(max(np.abs(T1[k][n:]).max() for k in T1))
k1['F_neutral_maxdiff'] = float(max(np.abs(F1[k][:n] - F0[k]).max() for k in F0))
k1['F_keys_equal'] = sorted(F1) == sorted(F0)
k1['F_charged_max'] = float(max(np.abs(F1[k][n:]).max() for k in F1))
k1['deg_equal'] = bool(np.array_equal(d1['deg'][:n], d0['deg']))
viol = 0.0
for qm in (2, 4):
    for qk in (0, 2, 4):
        for ql in (0, 2, 4):
            ok = (qm in (abs(qk - ql), qk + ql))
            if not ok:
                viol = max(viol, float(np.abs(Gm1[np.ix_(pq == qm, pq == qk, pq == ql)]).max()))
k1['Gm_charge_violation_max'] = viol
k1['counts'] = {int(q): int((pq == q).sum()) for q in (0, 2, 4)}
meta = json.load(open(E.M191 / 'gls_fit_sigma_meta.json'))
k1['fit_worst_residual'] = float(max(meta['res'].values()))
out['K1'] = k1; log('K1', k1)
cN = d1['cN']
hol = [i for i, b in enumerate(basis) if all(not cj for f, cj in b[0]) or all(cj for f, cj in b[0])]
k2 = {}
for i in hol:
    v = np.einsum('mk,k->m', Gm1[:, :, i], cN)
    e = np.zeros(E.KTOT); e[i] = 24.0
    k2[f'{i} {"".join(f + ("~" if cj else "") for f, cj in basis[i][0])} {basis[i][3]}'] = float(np.abs(v - e).max())
out['K2'] = dict(maxdev=max(k2.values()), per_invariant=k2, cN_charged_max=float(np.abs(cN[n:]).max())); log('K2', out['K2']['maxdev'], len(k2), 'holomorphic invariants')

# ---------------- models
R = E.make_HR('191'); log(f'191 model built {time.time() - t0:.0f} s; expansion residual {R.exp_res:.1e}')
S = R.S; hs = R.hs
# K3
rng = np.random.default_rng(4); worst = 0.0
for _ in range(3):
    E0 = rng.normal(size=(2, 2))
    Vpp = hs.E_hess(E0)
    xi, yi = S.xi, S.yi
    Vxx = Vpp[np.ix_(xi, xi)]; Vyy = Vpp[np.ix_(yi, yi)]; Vxy = Vpp[np.ix_(xi, yi)]; Vyx = Vpp[np.ix_(yi, xi)]
    Mhol = 0.5 * (Vxx - Vyy - 1j * (Vxy + Vyx)); Mh = 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy))
    worst = max(worst, float(np.abs(Mhol[np.ix_(E.IU, E.ID)] - E0).max()), float(np.abs(Mh).max()))
out['K3'] = dict(E_readback_maxdev=worst); log('K3', out['K3'])
# K4
k4 = {}
for tag, RR in (('191', R), ('83', None)):
    if RR is None:
        RR = E.make_HR('83')
    c0 = E.c0_L1(RR, E.P134)
    ch = RL.chain(RR, E.ST, E.LB, c0, 'k4' + tag, E.R6['sig'], E.R6['y'], E.R6['s'], 'G')
    m = ch.get('match') or {}
    k4[tag] = dict(Mh=m.get('Mh'), lam_mR=m.get('lam_mR'), Enorm=ch.get('Enorm'), ORDER=ch.get('ORDER'),
                   MWR=ch.get('MWR_over_mR'), S1_margin=ch.get('S1_margin'), dev_Mh=abs(m.get('Mh') - 126.50856635306452))
    log('K4', tag, k4[tag])
    if tag == '83':
        del RR
out['K4'] = k4
# K5
rec = None
for f in ('run_w0.jsonl', 'run_w1.jsonl'):
    for l in open(E.GLMF / 'glhr' / 'out' / f):
        dd = json.loads(l)
        if dd.get('idx') == 134:
            rec = dd
line = RL.yline(R, E.ST, E.LB, E.c0_L1(R, E.P134))
dev = 0.0
for a, b in zip(line['rows'], rec['line']):
    dev = max(dev, abs(a['B'] - b['B']) / b['B'], abs(a['MWR'] - b['MWR']) / b['MWR'])
r08 = R.at(E.ST, E.LB, E.c0_L1(R, E.P134), 0.8, RL.S_REF)
ff, _ = gr.flat_first(S, r08['gw']['c_e'], nrand=6)
out['K5'] = dict(line_maxreldev=dev, ORDER=dict(minV=ff['minV'], isD5=ff['isD5']), record_ORDER=rec['ORDER_multistart'])
log('K5', out['K5'])
# K6
gch = np.abs(S.gD5[n:]).max(axis=1) if S.gD5.ndim == 2 else None
pat = {}
for j in range(n, E.KTOT):
    e = np.zeros(E.KTOT); e[j] = 1.0
    Mu, Md, Ej, ex = E.M4_parts(R, e)
    if np.abs(Ej).max() > 1e-12 or np.abs(Mu).max() > 1e-12 or np.abs(Md).max() > 1e-12:
        pat[j] = dict(type=''.join(f + ('~' if cj else '') for f, cj in basis[j][0]), part=basis[j][3],
                      E=np.round(Ej, 10).tolist(), Mu=float(np.abs(Mu).max()), Md=float(np.abs(Md).max()), hol=ex)
out['K6'] = dict(grad_charged_at_D5=float(np.abs(S.gD5[n:]).max()), val_charged_at_D5=float(np.abs(S.vD5[n:]).max()),
                 n_E_feeding=len(pat), patterns=pat)
log('K6 grad', out['K6']['grad_charged_at_D5'], 'n E-feeding', len(pat))
for j, v in pat.items():
    log('   ', j, v['type'], v['part'], 'E', v['E'], 'Mu', v['Mu'], 'Md', v['Md'])
# K7
ta = time.time(); rr = E.evaluate(R, E.c0_L1(R, E.P134), E.R6['y'], E.R6['s'], want_gw=True)
k7 = dict(eval_sec=time.time() - ta)
cr = np.array(rr['c_m'], float).copy(); cr[n:] = 1e-2 * np.random.default_rng(3).normal(size=E.KTOT - n)
ta = time.time()
try:
    ff, _ = gr.flat_first(S, cr, nrand=6)
    k7.update(flat_sec=time.time() - ta, flat_minV=ff['minV'], flat_isD5=ff['isD5'])
except MemoryError as e:
    k7.update(flat_error='MemoryError')
out['K7'] = k7; log('K7', k7)
json.dump(E.clean(out), open(HERE / 'glhe_controls_output.json', 'w'), indent=1)
log(f'total {time.time() - t0:.0f} s')
