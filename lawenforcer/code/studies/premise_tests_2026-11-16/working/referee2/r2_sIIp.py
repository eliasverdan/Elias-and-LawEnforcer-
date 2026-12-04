"""Referee 2, check E: class (++-, sII = +1), record windows, NuFIT 6.0, normal ordering. Start: the coordinates of
the known chi2 5.93 point of class (++-, -1). Own fit, then the ENGINE's fit_one and summary on the result."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import r2_own as O
import pta2_models as A
import numpy as np
T = O.T
np.set_printoptions(linewidth=200, precision=5)
ph = [json.loads(l) for l in open(HERE.parent / 'pta2_posthoc.jsonl')]
vals, sig, d60 = O.data('NO')
v61, s61, _ = O.data('NO', (0.3088, 0.0067))
model = A.SignModel(premise='HA', form='V2', signs=(1, 1, -1), sII=+1.0, scales='programme')
p = O.from_engine(ph[0]['x'])

# (a) the engine alone, from the known coordinates, no perturbation
rec0 = T.fit_one(model, d60, np.asarray(ph[0]['x'], float), None, 3000)
print(f"(a) engine fit_one (3000) in (++-,+1) from the unperturbed coordinates of the 5.93 point: chi2 {rec0['chi2']:.5f}, "
      f"max pull {rec0['max_pull']:.2f}, viol {rec0['viol']:.1e}, status {rec0['status']}, nfev {rec0['nfev']}, admissible {T.admissible(rec0)}")

# (b) own fitter, perturbed starts
rng = np.random.default_rng(99)
ends = []
for k in range(25):
    q0 = p + (0.02 * rng.normal(size=16) if k else 0.0)
    q, c2, viol, mp = O.fit(q0, vals, sig, sII=+1.0, max_nfev=1500, jac='3-point')
    ends.append((c2, viol, mp, q))
cs = np.array([e[0] for e in ends])
print('(b) own fitter, 25 starts: sorted chi2', np.sort(cs).round(3).tolist())
c2, viol, mp, q = min(ends, key=lambda e: e[0])
rec = T.fit_one(model, d60, O.to_engine(q), None, 3000)
sm = T.summary(model, rec['x'], d60)
b = O.build(O.from_engine(rec['x']), sII=+1.0)
print(f"    best: own chi2 {c2:.5f}; engine polish -> chi2 {rec['chi2']:.5f}, max pull {rec['max_pull']:.2f}, viol {rec['viol']:.1e}, "
      f"Takagi {rec['takagi_res']:.1e}, admissible {T.admissible(rec)}, label {T.fit_label(rec['chi2'], rec['max_pull'])}")
print('    H', b['h'], 'F', b['f'], "G'", b['g'])
print(f"    r {b['r']:.5g} s {b['s']:.5g} t_u {b['tu']:.5g} t_e {b['te']:.5g} t_D {b['tD']:.5g}; v126 {b['v126']:.5g} window "
      f"{tuple(round(float(w), 4) for w in b['win'])}; v_t/lo {b['vt']/O.VT_BAND[0]:.8f}; cI {b['cI']:.4g} cII {b['cII']:.4g}")
print('    pulls:', ', '.join(f'{n} {v:+.2f}' for n, v in sorted(sm['pulls'].items(), key=lambda t: -abs(t[1]))[:8]))
print(f"    delta_PMNS {sm['delta_pmns_deg']:.2f} (mirror {360-sm['delta_pmns_deg']:.2f}); m_lightest {sm['m_lightest_low_eV']:.4e} eV; m_bb {sm['mbb_low_eV']:.3e} eV; "
      f"heavy {['%.2e' % m for m in sm['heavy_masses_GeV']]}; type-II share {sm['typeII_share']:.3f}; basis stability {sm['basis_stability']:.1e}")
Md, Me, Mu, MD = b['Md'], b['Me'], b['Mu'], b['MD']
r, s, v126 = b['r'], b['s'], b['v126']
Ad, Bd, Au, Bu = (3*Md+Me)/4, (Md-Me)/4, (3*Mu+MD)/4, (Mu-MD)/4
room = T.VH**2 - v126**2*(1+(r*s)**2)
s1 = lambda M: float(np.linalg.svd(M, compute_uv=False)[0])
kd = math.sqrt(room/(1+r*r)); rs = r*s
Y = (r*Au-Ad)/(kd*(r*r-1)); Yt = (r*Ad-Au)/(kd*(r*r-1))
S = (rs*Bu-Bd)/(v126*(rs*rs-1)); St = (rs*Bd-Bu)/(v126*(rs*rs-1))
print(f"    Yukawas: Y {s1(Y):.3f} Yt {s1(Yt):.3f} S {s1(S):.3f} St {s1(St):.3f} Majorana {s1(b['F'])/v126:.3f} (bound {T.YUK_PERT:.3f}); "
      f"Hermiticity {max(np.abs(M-M.conj().T).max() for M in (Md,Mu,Me,MD)):.1e}; theta_tree {np.angle(np.linalg.det(Mu)*np.linalg.det(Md)):.4f}")
J = T.jacobian(model, np.asarray(rec['x']), d60)[:18]
free = [i for i in range(J.shape[1]) if np.abs(J[:, i]).max() > 0]
sg = np.linalg.svd(J[:, free], compute_uv=False)
print(f"    engine Jacobian: {len(free)} active coordinates, smallest singular values {sg[-3:]}, largest {sg[0]:.3g}")
with open(HERE / 'r2_sIIp_point.jsonl', 'w') as fh:
    fh.write(json.dumps(dict(cls='(++-,+1)', ordering='NO', scales='programme', chi2=rec['chi2'], max_pull=rec['max_pull'],
                             x=np.asarray(rec['x']).tolist(), pulls=sm['pulls'])) + '\n')
# (c) the same point against the 6.1 theta12 datum, refitted (own fitter, then engine evaluation)
q1, c61, v1, m1 = O.fit(O.from_engine(rec['x']), v61, s61, sII=+1.0, max_nfev=3000, jac='3-point')
dd = dict(d60); dd['vals'], dd['sig'] = v61, s61
Re = T.residuals_batch(model, O.to_engine(q1)[None, :], dd)[0]
print(f"(c) with theta12 = 0.3088 +- 0.0067, refitted: own chi2 {c61:.4f}, engine {np.sum(Re[:18]**2):.4f}, max pull {m1:.2f}, label {T.fit_label(c61, m1)}")
# (d) free scales
mf = A.SignModel(premise='HA', form='V2', signs=(1, 1, -1), sII=+1.0, scales='free')
bb = O.build(O.from_engine(rec['x']), sII=+1.0)
y = np.asarray(rec['x'], float).copy()
lg = lambda u: math.log(u / (1 - u))
lo, hi = math.log(T.CI_FREE[0]), math.log(T.CI_FREE[1]); y[19] = lg((math.log(bb['cI']) - lo) / (hi - lo))
lo, hi = math.log(T.CII_FREE[0]), math.log(T.CII_FREE[1]); y[20] = lg((math.log(abs(bb['cII'])) - lo) / (hi - lo))
rf = T.fit_one(mf, d60, y, None, 3000)
print(f"(d) free scales, engine fit_one from it: chi2 {rf['chi2']:.4f}, max pull {rf['max_pull']:.2f}, label {T.fit_label(rf['chi2'], rf['max_pull'])}")
