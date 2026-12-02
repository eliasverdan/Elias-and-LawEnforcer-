# Referee job Q6: ORDER at K1's final boundary (iteration 1) with own starts and seed; Hessians at every distinct end
# that is not D5 or its mirror; the left-triplet directions. The minimiser and the orbit classifier are the engine's
# (GL-S: gr.FastVS, gr.sphere_min_lbfgs, gr.orbit_info_S, gr.is_D5_S); the starts, the seed, the Hessians (from the
# basis, B.hess) and the bookkeeping are mine (after the GL-JN3 referee's job, which was not the builder's).
import importlib, math, time, json
import rf4_lib as F4
importlib.reload(F4)
import rf3_lib as F3
import rg2_lib as RG2
gr = HE.gr
S = R.S; C = S.C; B = S.M.B
SEED = 73110419
PREFIX = CTX.get('order_prefix', 'b02_order')
src = CTX.get('order_source')
if src is None:
    d4 = F4.load(F4.BOUT / 'S2_c1_it1.json'); fb = d4['final_boundary']
    src = dict(p=fb['p'], b108=(fb['a'] * np.array(fb['bhat'], float)).tolist(), y=fb['y'], s=fb['s'], f=d4['f_in'],
               sign=1.0, tag='K1 it1 (builder boundary as stored)')
sig = 1
log('source:', src['tag'], 'sign', src['sign'])
RG2.setting(src['f'])
try:
    r = F4.ev(HE, R, src['p'], np.array(src['b108']), src['y'], src['s'], gw=True)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    gwo = RG2.gw_own(R, r)
finally:
    RG2.restore()
ce = np.asarray(gwo['M1']['c'], float)
log('own GW point: mu', gwo['M1']['mu'], 'engine mu_e', r['gw']['mu_e'], 'B', gwo['M1']['B'], 'max |c_own - c_e|',
    float(np.abs(ce - np.asarray(r['gw']['c_e'])).max()))
rl = R.H.real_dir(lf['h'].astype(complex)); rl = rl / np.linalg.norm(rl)
t0 = time.time()
fv = gr.FastVS(S, ce)
log(f'evaluator built {time.time() - t0:.0f} s')
P = F3.own_parity_matrix(C)
if src['sign'] < 0:
    P = P @ F3.pq_matrix(C, math.pi / 2)          # the parity of the opposite-sign completion
n = S.nD5; nL = P @ n
val = lambda x: float(fv.val_grad(np.asarray(x)[None, :])[0][0])
vD5, vD5L = val(n), val(nL)
log(f'V(D5) {vD5:+.3e} V(mirror) {vD5L:+.3e}; with the basis: {float(ce @ B.val(n)):+.3e} {float(ce @ B.val(nL)):+.3e}')
blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
D = np.array(list(R.H.DOUB))
PS = np.concatenate([blk['P'], blk['S']])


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
    pos = w[(~zero) & (w > 0)]
    return dict(V=float(ce @ np.asarray(B.val(x))), grad_tan=float(np.linalg.norm(Pr @ g)), n_neg=int((w < -1e-9).sum()),
                nzero=int(zero.sum()), rankT=rankT, lowest=[float(q) for q in w[:6]],
                lowest_nonzero_pos=float(pos.min()) if len(pos) else None), w, U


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
for w in (0.15, 0.4, 0.6, 0.9, 1.1, 1.6, 2.5, 6.0):
    starts.append((f'D5_R+{w} mirror', 'unequal', n + w * nL))
for w in (0.3, 0.7, 1.4, 3.0):
    for q in (0.3, 1.0):
        starts.append((f'D5_R+{w} mirror+{q} random doublet', 'unequal+dbl', n + w * nL + q * rnd(D)))
for w in (0.5, 2.0):
    starts.append((f'D5_R+{w} mirror+0.5 light doublet', 'unequal+dbl', n + w * nL + 0.5 * rl))
    starts.append((f'D5_R+{w} mirror+0.5 P(light doublet)', 'unequal+dbl', n + w * nL + 0.5 * (P @ rl)))
iL = np.zeros(C.n); oL = C.off['L']; ncL = C.nc['L']
iL[oL + ncL:oL + 2 * ncL] = nL[oL:oL + ncL]; iL[oL:oL + ncL] = -nL[oL + ncL:oL + 2 * ncL]      # i x D5_L
starts.append(('D5_R+i mirror', 'struct', n + u(iL)))
starts.append(('D5_R+0.5 i mirror', 'unequal', n + 0.5 * u(iL)))
for (i, a) in ((3, 1), (0, 0), (0, 1), (3, 0)):
    for w in (1.0, 0.45):
        starts.append((f'D5_R+{w} L(colour {i}, weak {a})', 'struct', n + w * Lvec(i, a)))
starts.append(('D5_R+L(colour 3, weak 0-1 mixed)', 'struct', n + Lvec(3, 0, 3, 1)))
starts.append(('D5_R+L(colour 0-3 mixed, weak 0)', 'struct', n + Lvec(0, 0, 3, 0)))
for w in (0.3, 0.6, 1.0, 1.5):
    for j in range(3):
        starts.append((f'random R + {w} random L #{j}', 'randRL', rnd(blk['R']) + w * rnd(blk['L'])))
for w in (0.3, 0.6, 1.5):
    for j in range(3):
        starts.append((f'random R + {w} random L + 0.5 random doublet #{j}', 'randRL+dbl',
                       rnd(blk['R']) + w * rnd(blk['L']) + 0.5 * rnd(D)))
for w in (0.5, 1.4):
    for q in (0.3, 1.0):
        for j in range(2):
            starts.append((f'random R + {w} random L + {q} random Phi,Sigma #{j}', 'randRL+PS',
                           rnd(blk['R']) + w * rnd(blk['L']) + q * rnd(PS)))
for j in range(4):
    starts.append((f'random R #{j}', 'randR', rnd(blk['R'])))
for j in range(2):
    starts.append((f'random L #{j}', 'randL', rnd(blk['L'])))
for j in range(8):
    starts.append((f'random all #{j}', 'rand', rng.normal(size=C.n)))
for j in range(4):
    starts.append((f'random Phi #{j}', 'randP', rnd(blk['P'])))
for j in range(2):
    starts.append((f'random Sigma #{j}', 'randS', rnd(blk['S'])))
for kk in (0.1, 0.3):
    for j in range(3):
        starts.append((f'D5_R + {kk} (random L + random doublet + random R) #{j}', 'bigkick',
                       n + kk * u(rnd(blk['L']) + rnd(D) + rnd(blk['R']))))
    starts.append((f'mirror + {kk} (random R + random doublet + random L)', 'bigkick',
                   nL + kk * u(rnd(blk['R']) + rnd(D) + rnd(blk['L']))))
for i in (30, 34, 42, 47, 55):                         # parity images of five random starts: equal end values expected
    nm, grp, x = starts[i]
    starts.append((f'P({nm})', 'pair', P @ x))
if CTX.get('order_reduced'):
    keep = [i for i, q in enumerate(starts) if q[1] in ('struct', 'unequal', 'unequal+dbl', 'bigkick') or i % 3 == 0]
    starts = [starts[i] for i in keep]
starts = [(nm, grp, u(x)) for nm, grp, x in starts]
log(f'{len(starts)} starts; seed {SEED}')
rows = []; ends = []
fh = open(OUT / f'{PREFIX}_rows_run{RUN}.jsonl', 'w', encoding='utf-8', newline='\n', buffering=1)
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
    log(f"[{i:2d}] {grp:11s} {nm}: V {v:+.6e} (start {row['v_start']:+.3e}) D5 {row['isD5']} ({row['side']}) |R| "
        f"{info['normR']:.4f} |L| {info['normL']:.4f} |P| {info['normP']:.4f} |S| {info['normS']:.4f} stab {info['stab']} "
        f"[{row['sec']:.0f} s]")
fh.close()
res = dict(job=JOBNAME, run=RUN, seed=SEED, source=src['tag'], mu_e=gwo['M1']['mu'], V_D5=vD5, V_mirror=vD5L, rows=rows,
           lowest=min(q['value'] for q in rows), n_D5=sum(1 for q in rows if q['isD5'] and q['side'] == 'R'),
           n_mirror=sum(1 for q in rows if q['isD5'] and q['side'] == 'L'),
           lowest_not_D5=min([q['value'] for q in rows if not q['isD5']] or [None]),
           lowest_with_L_not_D5=min([q['value'] for q in rows if not q['isD5'] and q['normL'] > 1e-4] or [None]),
           below=[q['i'] for q in rows if q['value'] < -1e-9])
log(f"lowest {res['lowest']:+.3e}; D5 {res['n_D5']}, mirror {res['n_mirror']}, elsewhere "
    f"{len(rows) - res['n_D5'] - res['n_mirror']} with lowest {res['lowest_not_D5']}; lowest end with a left triplet "
    f"that is not the mirror {res['lowest_with_L_not_D5']}; below -1e-9: {res['below']}")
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
F4.dump(OUT / f'{PREFIX}_part_run{RUN}.json', res)
# Hessians: D5, mirror, every distinct end that is not D5 (up to 10)
todo = [('D5', n), ('mirror', nL)]
for dd in [q for q in dist if not q['isD5']][:10]:
    todo.append((f"end[{dd['i']}] V {dd['value']:+.4e} both {dd['both']}", ends[dd['i']]))
res['hessians'] = {}
for nm, x in todo:
    t1 = time.time()
    h, w, U = sph_hess(x)
    log(f"Hessian at {nm}: V {h['V']:+.6e} |grad_tan| {h['grad_tan']:.1e}; negative {h['n_neg']}, zero {h['nzero']} "
        f"(rank T x {h['rankT']} + 1), lowest {h['lowest'][:4]}, lowest positive {h['lowest_nonzero_pos']} "
        f"[{time.time() - t1:.0f} s]")
    if nm in ('D5', 'mirror'):
        # the lowest modes with weight in the left (right) triplet block
        zz = np.abs(w) > 1e-9
        lowL = [(float(w[k]), float(np.sum(U[blk['L'], k] ** 2)), float(np.sum(U[blk['R'], k] ** 2)),
                 float(np.sum(U[D, k] ** 2))) for k in np.where(zz)[0][:60]]
        h['lowest_with_L'] = [q for q in lowL if q[1] > 0.5][:3]
        h['lowest_with_R'] = [q for q in lowL if q[2] > 0.5][:3]
        h['lowest_doublet'] = [q for q in lowL if q[3] > 0.5][:3]
        log(f"   lowest modes mostly in L (eig, L, R, doublet weight) {h['lowest_with_L']}; mostly in R "
            f"{h['lowest_with_R']}; mostly doublet {h['lowest_doublet']}")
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
    else:
        zz = np.abs(w) > 1e-9; k0 = int(np.where(zz)[0][0])
        h['softest_mode'] = dict(eig=float(w[k0]), **{b_: float(np.sum(U[ix, k0] ** 2)) for b_, ix in blk.items()})
        log(f"   no negative mode: a local minimum modulo its orbit; softest mode {h['softest_mode']}")
    res['hessians'][nm] = h
# the path from D5 to its mirror and to a left-triplet direction: is there anything deep on the way
ts = np.linspace(0, math.pi / 2, 31)
res['path_mirror'] = [val(u(math.cos(t) * n + math.sin(t) * nL)) for t in ts]
res['path_L01'] = [val(u(math.cos(t) * n + math.sin(t) * Lvec(0, 1))) for t in ts]
log('V on the great circle D5 -> mirror (31 points):', [round(q, 6) for q in res['path_mirror']])
log('V on the great circle D5 -> L(colour 0, weak 1):', [round(q, 6) for q in res['path_L01']])
F4.dump(OUT / f'{PREFIX}_run{RUN}.json', res)
log('written')
