# Referee job Q2: the rule with an own implementation. GL-HE's setting. The four parity relations on the invariants;
# the 8 x 8 transfer of the charged entries Lambda_b -> m_R; the tied and opposite-sign responses at several steps,
# forward and central; the least squares; the "one third" against Lambda_b.
import importlib, math, time, json
import rf4_lib as F4
importlib.reload(F4)
import rf3_lib as F3
import rg2_lib as RG2
S = R.S; C = S.C; B = S.M.B
res = dict(job=JOBNAME, run=RUN)
RG2.restore()
st = HE.ST
assert abs(st.fm - 0.4) < 1e-15 and st.pat == 'D' and HE.LB == 1.5e15
p = dict(HE.P134); y6, s6, sig = float(HE.R6['y']), float(HE.R6['s']), int(HE.R6['sig'])
res['setting'] = dict(p=p, y=y6, s=s6, sig=sig, fm=st.fm, pat=st.pat, Lb=HE.LB)

# ---- 1. the parity relations on the invariants themselves (GL-JN3 referee's map written from the definition)
P = F3.own_parity_matrix(C)
pts = F3.sphere_points(C.n, 40, 7741193)
V0 = np.array([np.asarray(B.val(x)) for x in pts]); VP = np.array([np.asarray(B.val(P @ x)) for x in pts])
rel = dict(r84=float(np.abs(VP[:, 84] - 0.5 * VP[:, 125] * 0 - 0.5 * V0[:, 125]).max()),
           r85=float(np.abs(VP[:, 85] - (V0[:, 127] - V0[:, 128])).max()),
           r86=float(np.abs(VP[:, 86] - V0[:, 127]).max()),
           r93=float(np.abs(VP[:, 93] - V0[:, 136]).max()),
           scale=float(np.abs(V0[:, list(F4.SRC + F4.PART)]).max()))
res['parity_relations'] = rel
log('parity relations I_84 o P = 0.5 I_125, I_85 o P = I_127 - I_128, I_86 o P = I_127, I_93 o P = I_136:', rel)
# invariance of the tied vectors, and non-invariance of the opposite ones, as functions on the sphere
for sgn in (1.0, -1.0):
    for i in range(4):
        u = F4.col(i, sgn)
        d = float(np.abs((VP[:, F4.NN:] - V0[:, F4.NN:]) @ u).max())
        res.setdefault('u_invariance', {})[f'{sgn:+.0f}_{F4.SRC[i]}'] = d
log('max |u_j(P phi) - u_j(phi)| (tied should vanish, opposite not):', res['u_invariance'])

# ---- 2. the target
t0 = time.time()
ER6, r0 = F4.target_r6(HE, R, p, y6, s6, sig)
stored = F4.load(F4.BOUT / 'RULE_tied.json'); stopp = F4.load(F4.BOUT / 'RULE_opp.json')
res['E_R6'] = ER6.tolist(); res['E_R6_minus_builder'] = (ER6 - np.array(stored['E_R6'])).tolist()
res['E0'] = F4.vecE(r0['E']).tolist()
log('E_R6', ER6.reshape(-1).tolist(), 'minus builder', (ER6 - np.array(stored['E_R6'])).reshape(-1).tolist())
log('E at zero charged couplings (the base of the response):', res['E0'], f'[{time.time() - t0:.0f} s]')

# ---- 3. the untied 8 x 8 transfer (forward, 1e-3) and the E response of the eight unit vectors
ent = list(F4.SRC + F4.PART)
J8, D8, _ = F4.response(HE, R, p, y6, s6, [F4.unit(j) for j in ent], 1e-3, r0=r0)
T8 = D8[ent, :]
res['J8'] = J8.tolist(); res['T8'] = T8.tolist(); res['entries'] = ent
log('untied E response, columns', ent)
for row in J8:
    log('   ', ' '.join(f'{x:+.6e}' for x in row))
log('transfer d c_k(m_R) / d b_j(Lambda_b), rows and columns', ent)
for row in T8:
    log('   ', ' '.join(f'{x:+.6e}' for x in row))
# E as a function of the charged c(m_R): is E_00 a multiple of c_84 alone, etc.
res['E_over_c'] = dict(E00_per_c84=float(J8[0, 0] / T8[0, 0]), E01_per_c86=float(J8[1, 2] / T8[2, 2]),
                       E10_per_c85=float(J8[2, 1] / T8[1, 1]), E11_per_c93=float(J8[3, 3] / T8[3, 3]))
log('E per c at m_R:', res['E_over_c'])
log('ratios: T[84,125]/T[84,84]', T8[0, 4] / T8[0, 0], ' T[93,136]/T[93,93]', T8[3, 7] / T8[3, 3],
    ' E00(e125)/E00(e84)', J8[0, 4] / J8[0, 0], ' E11(e136)/E11(e93)', J8[3, 7] / J8[3, 3])

# ---- 4. the tied and the opposite responses at several steps
bA = np.array(F4.load(F4.GLMF / 'glhe' / 'out' / 'A.json')['b_R6'], float)
b_A = np.array([bA[j - F4.NN] for j in F4.SRC])
res['b_A'] = b_A.tolist(); res['rule'] = {}
for sgn, bld in ((1.0, stored), (-1.0, stopp)):
    cols = [F4.col(i, sgn) for i in range(4)]
    for eps, central in ((1e-3, False), (5e-4, False), (2e-3, False), (1e-3, True), (2.5e-4, True)):
        if sgn < 0 and (eps, central) not in ((1e-3, False), (1e-3, True)):
            continue
        t1 = time.time()
        J, D, _ = F4.response(HE, R, p, y6, s6, cols, eps, central=central, r0=r0)
        b, sv, rr = F4.lsq(J, ER6)
        key = f"{'tied' if sgn > 0 else 'opp'}_{'central' if central else 'forward'}_{eps:g}"
        res['rule'][key] = dict(J=J.tolist(), sv=sv.tolist(), cond=float(sv[0] / sv[-1]), residual=rr, b=b.tolist(),
                                ratio_to_A=(b / b_A).tolist(), b_minus_builder_rel=(b / np.array(bld['b']) - 1).tolist(),
                                J_minus_builder=float(np.abs(J - np.array(bld['J'])).max()),
                                D_charged={str(F4.SRC[i]): {str(k): float(D[k, i]) for k in ent} for i in range(4)})
        log(f"{key}: sv {sv.tolist()} cond {sv[0] / sv[-1]:.4f} residual {rr:.1e}")
        log(f"    b' {b.tolist()}")
        log(f"    b'/b_A {(b / b_A).tolist()}")
        log(f"    b'/b'(builder) - 1 {(b / np.array(bld['b']) - 1).tolist()}; max |J - J_builder| "
            f"{np.abs(J - np.array(bld['J'])).max():.2e} [{time.time() - t1:.0f} s]")
    # the tied response from the untied one by linearity
    Jl = np.zeros((4, 4))
    for i in range(4):
        u = cols[i]
        Jl[:, i] = sum(u[j - F4.NN] * J8[:, ent.index(j)] for j in ent)
    key = 'tied' if sgn > 0 else 'opp'
    res['rule'][key + '_from_untied'] = dict(J=Jl.tolist(), b=F4.lsq(Jl, ER6)[0].tolist())
    log(f"{key} from the eight untied columns by linearity: b' {F4.lsq(Jl, ER6)[0].tolist()}")
F4.dump(OUT / f'a01_rule_part_run{RUN}.json', res)

# ---- 5. is the one third exact? the same two ratios at other Lambda_b, other L1 numbers and other Majorana settings
res['third'] = []
def third(tag, pp, Lb, fset=None):
    old = HE.LB
    try:
        HE.LB = Lb
        if fset is not None:
            RG2.setting(fset)
        rb = F4.ev(HE, R, pp, None, y6, s6)
        if not rb['adm']:
            log(f'{tag}: not admissible'); return
        Jx, Dx, _ = F4.response(HE, R, pp, y6, s6, [F4.unit(j) for j in (84, 125, 93, 136)], 1e-3, r0=rb)
        row = dict(tag=tag, p=pp, Lb=Lb, f=fset, E00_e84=float(Jx[0, 0]), E00_e125=float(Jx[0, 1]), E11_e93=float(Jx[3, 2]),
                   E11_e136=float(Jx[3, 3]), tied_over_untied_84=float(1 + 0.5 * Jx[0, 1] / Jx[0, 0]),
                   tied_over_untied_93=float(1 + Jx[3, 3] / Jx[3, 2]),
                   opp_over_tied_84=float((1 - 0.5 * Jx[0, 1] / Jx[0, 0]) / (1 + 0.5 * Jx[0, 1] / Jx[0, 0])),
                   opp_over_tied_93=float((1 - Jx[3, 3] / Jx[3, 2]) / (1 + Jx[3, 3] / Jx[3, 2])))
        res['third'].append(row)
        log(f"{tag}: tied/untied response of E_00 to 84: {row['tied_over_untied_84']:.6f}; of E_11 to 93: "
            f"{row['tied_over_untied_93']:.6f}; opposite/tied {row['opp_over_tied_84']:.6f}, {row['opp_over_tied_93']:.6f}")
    except Exception as e_:
        log(f'{tag}: failed {e_!r}')
    finally:
        HE.LB = old; RG2.restore()
third('GL-HE setting', p, 1.5e15)
third('Lambda_b 1.0e15', p, 1.0e15)
third('Lambda_b 2.25e15', p, 2.25e15)
third('Lambda_b 5e14', p, 5e14)
p2 = dict(p); p2['sAF'] = 0.9
third('sAF 0.9', p2, 1.5e15)
p3 = dict(p); p3['pF'] = 0.33
third('pF 0.33', p3, 1.5e15)
k1 = F4.load(F4.BOUT / 'S2_c1_it1.json')
third('K1 Majorana couplings', p, 1.5e15, fset=k1['f_in'])
third('Majorana 0.2 x (1,1,1)', p, 1.5e15, fset=[0.2, 0.2, 0.2])
F4.dump(OUT / f'a01_rule_run{RUN}.json', res)
log('written')
