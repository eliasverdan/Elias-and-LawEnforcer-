# Referee job: (1) K2's final record by the own route (Q5, beyond what the brief asks); (2) which entries of the
# direction the Higgs mass at K1 responds to: the rule's direction with b85, or b93, or both put back to A's ratio
# to b86 (post hoc, indicative; Q3).
import importlib, math, time, json
import rf4_lib as F4
importlib.reload(F4)
import rf3_lib as F3
import rg2_lib as RG2
p = dict(HE.P134); sig = 1
res = dict(job=JOBNAME, run=RUN)
bA = np.array(F4.load(F4.GLMF / 'glhe' / 'out' / 'A.json')['b_R6'], float)
b_A = np.array([bA[j - F4.NN] for j in F4.SRC])
d42 = F4.load(F4.BOUT / 'S2_c2_it1.json'); fb2 = d42['final_boundary']; fin2 = d42['final']
b4 = np.array([fb2['bhat'][j - F4.NN] for j in F4.SRC])
RG2.setting(d42['f_in'])
try:
    x, ok, hist = F3.newton_own(HE, R, p, F4.tied(b4, 1.0), sig, (0.93, 0.530, 0.00600))
    rec = F4.record(HE, R, RG2, p, x[0] * F4.tied(b4, 1.0), float(x[1]), float(x[2]), sig, log=log)
    res['K2'] = dict(ok=ok, x=[float(q) for q in x], rec=rec, builder=dict(a=fb2['a'], y=fb2['y'], s=fb2['s'], Mh=fin2['Mh'],
                                                                           Mh_dK1=fin2['Mh_dK1'], k=fin2['MWR_over_mR']))
    log(f"K2 own Newton from (0.93, 0.530, 0.0060): ok {ok} a {x[0]:.10f} (builder {fb2['a']:.10f}); M_h {rec['Mh']:.6f} / "
        f"{rec['Mh_dK1']:.6f} (builder {fin2['Mh']:.6f} / {fin2['Mh_dK1']:.6f}); k {rec['k']:.10f} ({fin2['MWR_over_mR']:.10f})")
finally:
    RG2.restore()
F4.dump(OUT / f'a04_k2_run{RUN}.json', res)
d41 = F4.load(F4.BOUT / 'S2_c1_it1.json'); fb = d41['final_boundary']
b1 = np.array([fb['bhat'][j - F4.NN] for j in F4.SRC])
res['entries'] = []
RG2.setting(d41['f_in'])
try:
    for tag, mod in (('rule direction', {}), ('b85 at A ratio to b86', {1: b_A[1] / b_A[2]}),
                     ('b93 at A ratio to b86', {3: b_A[3] / b_A[2]}), ('b85 and b93 at A ratio', {1: b_A[1] / b_A[2], 3: b_A[3] / b_A[2]}),
                     ('b85 = 0', {1: 0.0}), ('b93 = 0', {3: 0.0})):
        b = b1.copy()
        for i, rat in mod.items():
            b[i] = rat * b[2]
        t1 = time.time()
        x, ok, hist = F3.newton_own(HE, R, p, F4.tied(b, 1.0), sig, (fb['a'], fb['y'], fb['s']))
        ent = dict(tag=tag, b=b.tolist(), ok=ok, x=[float(q) for q in x])
        if ok:
            rec = F4.record(HE, R, RG2, p, x[0] * F4.tied(b, 1.0), float(x[1]), float(x[2]), sig)
            ent['rec'] = rec
            log(f"{tag}: a {x[0]:.8f} tan beta {rec['tb']:.6f} k {rec['k']:.8f} M_h {rec['Mh']:.6f} / {rec['Mh_dK1']:.6f} E "
                f"{np.array(rec['E']).reshape(-1).tolist()} [{time.time() - t1:.0f} s]")
        else:
            log(f'{tag}: Newton failed')
        res['entries'].append(ent)
finally:
    RG2.restore()
F4.dump(OUT / f'a04_k2_and_entries_run{RUN}.json', res)
log('written')
