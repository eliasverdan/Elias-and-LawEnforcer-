# Referee job Q6: the two Phi-only ends at K1's final boundary (+4.578e-3 from random starts; +4.671e-3 from the
# builder's special doublet starts): what Phi is there, the orbit dimension with a dust-proof threshold, the Hessian,
# and where the negative directions (if any) lead.
import importlib, math, time, json
import rf4_lib as F4
importlib.reload(F4)
import rg2_lib as RG2
gr = HE.gr
S = R.S; C = S.C; B = S.M.B
d4 = F4.load(F4.BOUT / 'S2_c1_it1.json'); fb = d4['final_boundary']
RG2.setting(d4['f_in'])
try:
    r = F4.ev(HE, R, fb['p'], fb['a'] * np.array(fb['bhat'], float), fb['y'], fb['s'], gw=True)
    gwo = RG2.gw_own(R, r)
finally:
    RG2.restore()
ce = np.asarray(gwo['M1']['c'], float)
fv = gr.FastVS(S, ce)
blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
u = lambda x: x / np.linalg.norm(x)
rng = np.random.default_rng(41120077)
def rnd(idx):
    x = np.zeros(C.n); k = rng.normal(size=len(idx)); x[idx] = k / np.linalg.norm(k); return x
starts = [(k, u(S.sp[k])) for k in ('Phi_diag', 'Phi_up', 'Phi_dn') if k in S.sp]
starts += [('random Phi a', rnd(blk['P'])), ('Phi_up + 0.05 random Phi', u(u(S.sp['Phi_up']) + 0.05 * rnd(blk['P']))),
           ('Phi_diag + 0.05 random Phi', u(u(S.sp['Phi_diag']) + 0.05 * rnd(blk['P']))),
           ('Phi_diag + 0.05 random all', u(u(S.sp['Phi_diag']) + 0.05 * u(rng.normal(size=C.n))))]
res = dict(job=JOBNAME, run=RUN, sp_keys=sorted(S.sp.keys()), rows=[])
oP = C.off['P']
for nm, x0 in starts:
    t1 = time.time()
    v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-12, ftol=1e-15)[0]
    x = x / np.linalg.norm(x)
    Phi = (x[oP:oP + 4] + 1j * x[oP + 4:oP + 8]).reshape(2, 2)
    svP = np.linalg.svd(Phi, compute_uv=False)
    other = float(np.linalg.norm(np.delete(x, blk['P'])))
    Vpp = np.tensordot(ce, np.array(B.hess(x)), axes=1); Vpp = 0.5 * (Vpp + Vpp.T)
    g = ce @ np.array(B.grad(x))
    Pr = np.eye(C.n) - np.outer(x, x)
    Hs = Pr @ (Vpp - (g @ x) * np.eye(C.n)) @ Pr
    w, U = np.linalg.eigh(0.5 * (Hs + Hs.T))
    Tx = np.array([t @ x for t in C.t]); svT = np.linalg.svd(Tx, compute_uv=False)
    rank6 = int((svT > 1e-6).sum())
    nzero = int((np.abs(w) < 1e-7).sum()); nneg = int((w < -1e-7).sum())
    pos = w[w > 1e-7]
    row = dict(name=nm, value=float(v), Phi_sv=svP.tolist(), norm_outside_Phi=other, grad_tan=float(np.linalg.norm(Pr @ g)),
               rankT_abs1e6=rank6, nzero_1e7=nzero, n_neg_1e7=nneg, lowest=[float(q) for q in w[:6]],
               lowest_positive=float(pos.min()), sec=round(time.time() - t1, 1))
    if nneg:
        row['negative_modes'] = [dict(eig=float(w[k]), **{b_: float(np.sum(U[ix, k] ** 2)) for b_, ix in blk.items()})
                                 for k in range(min(nneg, 4))]
        fol = []
        for sgn in (1.0, -1.0):
            v1, xe = gr.sphere_min_lbfgs(fv, np.array([u(x + sgn * 0.05 * U[:, 0])]), gtol=1e-10, ftol=1e-14)[0]
            inf = gr.orbit_info_S(S, xe)
            fol.append(dict(sign=sgn, value=float(v1), isD5=bool(gr.is_D5_S(inf)), normR=inf['normR'], normL=inf['normL'],
                            normP=inf['normP'], normS=inf['normS']))
        row['follow'] = fol
    res['rows'].append(row)
    log(f"{nm}: V {v:+.6e}; Phi singular values {svP.tolist()}; outside Phi {other:.1e}; grad {row['grad_tan']:.1e}; orbit "
        f"rank {rank6}; zero modes {nzero}; negative {nneg}; lowest positive {row['lowest_positive']:.3e}; "
        f"{row.get('negative_modes', '')} {row.get('follow', '')} [{row['sec']} s]")
F4.dump(OUT / f'd01_phionly_run{RUN}.json', res)
log('written')
