# Referee job Q5: ORDER at K1's final boundary with own starts and seed; the stationary points with both triplets.
import importlib, math, time, json
import rf3_lib as F3
importlib.reload(F3)
import gljn_eng as EN
gr = HE.gr
S = R.S; C = S.C; B = S.M.B
SEED = 60211117
d3 = F3.load(F3.J3 / 'gljn3' / 'out' / 'S2_c1_it1.json'); fb = d3['final_boundary']
A = EN.point_A(R); sig = A['sig']
bc = F3.complete(np.array(fb['bhat_src'], float), +1)
c0 = HE.c0_L1(R, fb['p'], fb['a'] * bc)
EN.restore_setting(); EN.set_majorana(d3['f_in'])
try:
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
finally:
    EN.restore_setting()
ce = np.asarray(r['gw']['c_e'], float)
log('GW point: mu_e', r['gw']['mu_e'], 'stored', d3['final']['base']['GW']['mu_e'], 'B', r['gw']['B'], 'v', r['gw']['v'])
t0 = time.time()
fv = gr.FastVS(S, ce)
log(f'evaluator built {time.time() - t0:.0f} s')
P = F3.own_parity_matrix(C)
n = S.nD5; nL = P @ n
log('mirror of D5 by my map vs the engine special point D5_L:', float(np.abs(nL - S.sp['D5_L']).max()))
val = lambda x: float(fv.val_grad(np.asarray(x)[None, :])[0][0])
vD5, vD5L = val(n), val(nL)
log(f'V(D5) {vD5:+.3e} V(mirror) {vD5L:+.3e}; slow check with the basis: {float(ce @ B.val(n)):+.3e} {float(ce @ B.val(nL)):+.3e}')


def sph_hess(x):
    x = np.asarray(x, float); x = x / np.linalg.norm(x)
    Vpp = np.tensordot(ce, np.array(B.hess(x)), axes=1); Vpp = 0.5 * (Vpp + Vpp.T)
    g = ce @ np.array(B.grad(x))
    Pr = np.eye(C.n) - np.outer(x, x)
    Hs = Pr @ (Vpp - (g @ x) * np.eye(C.n)) @ Pr
    w, U = np.linalg.eigh(0.5 * (Hs + Hs.T))
    Tx = np.array([t @ x for t in C.t])
    sv = np.linalg.svd(Tx, compute_uv=False)
    rankT = int((sv > 1e-9 * max(sv.max(), 1e-300)).sum())
    zero = np.abs(w) < 1e-9
    return dict(V=float(ce @ np.asarray(B.val(x))), grad_tan=float(np.linalg.norm(Pr @ g)), n_neg=int((w < -1e-9).sum()),
                nzero=int(zero.sum()), rankT=rankT, lowest=[float(q) for q in w[:6]],
                lowest_nonzero_pos=float(w[(~zero) & (w > 0)].min())), w, U


blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
D = np.array(list(R.H.DOUB))
PS = np.concatenate([blk['P'], blk['S']])
rng = np.random.default_rng(SEED)
def rnd(idx):
    x = np.zeros(C.n); k = rng.normal(size=len(idx)); x[idx] = k / np.linalg.norm(k); return x
u = lambda x: x / np.linalg.norm(x)
e = lambda i, a: np.eye(8)[2 * i + a]
def Lvec(i, a, j=None, b=None):
    j = i if j is None else j; b = a if b is None else b
    m = np.outer(e(i, a), e(j, b)); m = 0.5 * (m + m.T)
    return u(C.assemble({'L': m.reshape(4, 2, 4, 2).astype(complex)}))
starts = []
starts.append(('D5_R+D5_L (symmetric)', 'struct', n + nL))
starts.append(('D5_R+D5_L(colour 0, weak 1)', 'struct', n + Lvec(0, 1)))
for w in (0.2, 0.8, 1.25):
    starts.append((f'D5_R+{w} D5_L', 'struct', n + w * nL))
iL = np.zeros(C.n); oL = C.off['L']; ncL = C.nc['L']
iL[oL + ncL:oL + 2 * ncL] = nL[oL:oL + ncL]; iL[oL:oL + ncL] = -nL[oL + ncL:oL + 2 * ncL]      # i x D5_L
starts.append(('D5_R+i D5_L', 'struct', n + u(iL)))
for (i, a) in ((3, 1), (0, 0), (0, 1)):
    for w in (1.0, 0.5):
        starts.append((f'D5_R+{w} L(colour {i}, weak {a})', 'struct', n + w * Lvec(i, a)))
starts.append(('D5_R+L(colour 3, weak 0-1 mixed)', 'struct', n + Lvec(3, 0, 3, 1)))
starts.append(('D5_R+L(colour 0-3 mixed, weak 0)', 'struct', n + Lvec(0, 0, 3, 0)))
starts.append(('Sinv_R+P(Sinv_R)', 'struct', S.sp['Sinv_R'] + P @ S.sp['Sinv_R']))
starts.append(('S8_R+P(S8_R)', 'struct', S.sp['S8_R'] + P @ S.sp['S8_R']))
for w in (0.3, 0.6, 1.0, 1.5):
    for j in range(3):
        starts.append((f'random R + {w} random L #{j}', 'randRL', rnd(blk['R']) + w * rnd(blk['L'])))
for w in (0.3, 0.6, 1.0, 1.5):
    for j in range(3):
        starts.append((f'random R + {w} random L + 0.5 random doublet #{j}', 'randRL+dbl',
                       rnd(blk['R']) + w * rnd(blk['L']) + 0.5 * rnd(D)))
for w in (0.5, 1.0):
    for q in (0.3, 1.0):
        for j in range(2):
            starts.append((f'random R + {w} random L + {q} random Phi,Sigma #{j}', 'randRL+PS',
                           rnd(blk['R']) + w * rnd(blk['L']) + q * rnd(PS)))
for j in range(6):
    starts.append((f'random R #{j}', 'randR', rnd(blk['R'])))
for j in range(2):
    starts.append((f'random L #{j}', 'randL', rnd(blk['L'])))
for j in range(8):
    starts.append((f'random all #{j}', 'rand', rng.normal(size=C.n)))
for kk in (0.1, 0.3):
    for j in range(3):
        starts.append((f'D5_R + {kk} (random L + random doublet + random R) #{j}', 'bigkick',
                       n + kk * u(rnd(blk['L']) + rnd(D) + rnd(blk['R']))))
    starts.append((f'mirror + {kk} (random R + random doublet + random L)', 'bigkick',
                   nL + kk * u(rnd(blk['R']) + rnd(D) + rnd(blk['L']))))
npair = len(starts)
for i in (19, 23, 31, 36, 43):                         # parity images of five random starts: equal end values expected
    nm, grp, x = starts[i]
    starts.append((f'P({nm})', 'pair', P @ x))
starts = [(nm, grp, u(x)) for nm, grp, x in starts]
log(f'{len(starts)} starts; seed {SEED}')
rows = []; ends = []
fh = open(OUT / f'b01_order_rows_run{RUN}.jsonl', 'w', encoding='utf-8', newline='\n', buffering=1)
for i, (nm, grp, x0) in enumerate(starts):
    t1 = time.time()
    v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=1e-14)[0]
    info = gr.orbit_info_S(S, x)
    both = bool(info['normR'] > 1e-4 and info['normL'] > 1e-4)
    row = dict(i=i, name=nm, group=grp, value=float(v), v_start=val(x0), isD5=bool(gr.is_D5_S(info)),
               side=('R' if info['normR'] >= info['normL'] else 'L'), normR=info['normR'], normL=info['normL'],
               normP=info['normP'], normS=info['normS'], rankR=info['rankR'], rankL=info['rankL'], stab=info['stab'],
               both_triplets=both, sec=round(time.time() - t1, 1))
    rows.append(row); ends.append(x); fh.write(json.dumps(row) + '\n')
    log(f"[{i:2d}] {grp:10s} {nm}: V {v:+.6e} (start {row['v_start']:+.3e}) D5 {row['isD5']} ({row['side']}) |R| "
        f"{info['normR']:.4f} |L| {info['normL']:.4f} |P| {info['normP']:.4f} |S| {info['normS']:.4f} stab {info['stab']} "
        f"[{row['sec']:.0f} s]")
fh.close()
res = dict(job=JOBNAME, run=RUN, seed=SEED, mu_e=r['gw']['mu_e'], V_D5=vD5, V_mirror=vD5L, rows=rows,
           lowest=min(q['value'] for q in rows), n_D5=sum(1 for q in rows if q['isD5'] and q['side'] == 'R'),
           n_mirror=sum(1 for q in rows if q['isD5'] and q['side'] == 'L'),
           lowest_not_D5=min([q['value'] for q in rows if not q['isD5']] or [None]),
           below=[q['i'] for q in rows if q['value'] < -1e-9])
log(f"lowest {res['lowest']:+.3e}; D5 {res['n_D5']}, mirror {res['n_mirror']}, elsewhere "
    f"{len(rows) - res['n_D5'] - res['n_mirror']} with lowest {res['lowest_not_D5']}; below -1e-9: {res['below']}")
# distinct end values
dist = []
for q, x in zip(rows, ends):
    for dd in dist:
        if abs(dd['value'] - q['value']) < 2e-7 and dd['both'] == q['both_triplets']:
            dd['count'] += 1; break
    else:
        dist.append(dict(value=q['value'], both=q['both_triplets'], count=1, i=q['i'], normR=q['normR'], normL=q['normL'],
                         normP=q['normP'], normS=q['normS'], isD5=q['isD5']))
dist.sort(key=lambda z: z['value'])
res['distinct_ends'] = dist
for dd in dist:
    log('  end', dd)
# Hessians: D5, mirror, every distinct end with both triplets, and the lowest two ends that are not D5
todo = [('D5', n), ('mirror', nL)]
for dd in dist:
    if dd['both'] and len([1 for t_ in todo if t_[0].startswith('both')]) < 4:
        todo.append((f"both[{dd['i']}] V {dd['value']:+.4e}", ends[dd['i']]))
nd = [dd for dd in dist if not dd['isD5'] and not dd['both']][:2]
for dd in nd:
    todo.append((f"notD5[{dd['i']}] V {dd['value']:+.4e}", ends[dd['i']]))
res['hessians'] = {}
for nm, x in todo:
    t1 = time.time()
    h, w, U = sph_hess(x)
    log(f"Hessian at {nm}: V {h['V']:+.6e} |grad_tan| {h['grad_tan']:.1e}; negative {h['n_neg']}, zero {h['nzero']} "
        f"(rank T x {h['rankT']} + 1), lowest {h['lowest'][:4]}, lowest positive {h['lowest_nonzero_pos']:.6f} "
        f"[{time.time() - t1:.0f} s]")
    if h['n_neg'] > 0:
        desc = []
        for k in range(min(h['n_neg'], 4)):
            uu = U[:, k]
            desc.append(dict(eig=float(w[k]), **{b_: float(np.sum(uu[ix] ** 2)) for b_, ix in blk.items()}))
        h['negative_modes'] = desc
        fol = []
        for sgn in (1.0, -1.0):
            x1 = u(u(x) + sgn * 0.05 * U[:, 0])
            v1, xe = gr.sphere_min_lbfgs(fv, np.array([x1]), gtol=1e-10, ftol=1e-14)[0]
            inf = gr.orbit_info_S(S, xe)
            fol.append(dict(sign=sgn, value=float(v1), isD5=bool(gr.is_D5_S(inf)), normR=inf['normR'], normL=inf['normL'],
                            normP=inf['normP'], normS=inf['normS']))
        h['follow_most_negative'] = fol
        log(f'   negative modes {desc}; following the most negative one: {fol}')
    res['hessians'][nm] = h
F3.dump(OUT / f'b01_order_run{RUN}.json', res)
log('written')
