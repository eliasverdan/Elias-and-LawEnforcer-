"""GL-EB reading (after E-2; not a frozen rule, cannot change a verdict): why the controlled amplitude is not 1.
At each E-2 record's target (y_t, s_t), with b = a b^ for a in {0, 0.5, 1} (b^ the record's 4 x 4 direction):
the blocks M_u, M_d and E at m_R, the neutral back-reaction max |c_m(a)[:83] - c_m(0)[:83]|, and the controlled light
fit at fixed (y_t, s_t) with (i) the blocks at b = 0 and E(a = 1) [A1 d: should give back the declared target, R_G ~ 0]
and (ii) the blocks at a = 1 [the actual controlled state at a = 1].
Usage: python gleb_diag_backreaction.py -> gleb_diag_backreaction.json (+ printed output)."""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gleb_lib as EB
CT = EB.Controlled()
n = EB.NN
out = []
for k, P in enumerate(('P1', 'P2')):
    name, lab, st, Lb, sig = EB.corner_points()[k]
    f = HERE / 'out' / f'E2_{P}.jsonl'
    if not f.exists():
        continue
    for l in open(f):
        r = json.loads(l)
        yt, s_t = r['y_target'], r['s_target']
        bh = np.zeros(EB.KTOT - n)
        for j, v in zip(CT.SUB, r['bhat']):
            bh[j - n] = v
        res = dict(point=P, kind=r['kind'], tb_target=r['tb_target'], a_ctrl=(r['rec'] or {}).get('a'))
        ev = {}
        for a in (0.0, 0.5, 1.0):
            q = CT.evaluate(st, Lb, CT.c0(EB.LN, a * bh), yt, s_t, want_gw=False)
            ev[a] = dict(Mu=np.real(q['Mu']), Md=np.real(q['Md']), E=np.asarray(q['E']), cm=np.asarray(q['c_m']))
        Et = np.array(r['E_target'])
        res['E1_vs_target'] = float(np.linalg.norm(np.real(ev[1.0]['E']) - Et) / np.linalg.norm(Et))
        res['dMu_a1'] = (ev[1.0]['Mu'] - ev[0.0]['Mu']).tolist(); res['dMd_a1'] = (ev[1.0]['Md'] - ev[0.0]['Md']).tolist()
        res['dMu_a05'] = (ev[0.5]['Mu'] - ev[0.0]['Mu']).tolist(); res['dMd_a05'] = (ev[0.5]['Md'] - ev[0.0]['Md']).tolist()
        res['neutral_backreaction_a1'] = float(np.abs(ev[1.0]['cm'][:n] - ev[0.0]['cm'][:n]).max())
        res['neutral_backreaction_a05'] = float(np.abs(ev[0.5]['cm'][:n] - ev[0.0]['cm'][:n]).max())
        res['charged_mR_max_a1'] = float(np.abs(ev[1.0]['cm'][n:]).max())
        f0 = EB.light_fit(ev[0.0]['Mu'], ev[0.0]['Md'], ev[1.0]['E'], sig, st.yt, st.yb, st.ytau)
        f1 = EB.light_fit(ev[1.0]['Mu'], ev[1.0]['Md'], ev[1.0]['E'], sig, st.yt, st.yb, st.ytau)
        for tag, ff in (('blocks_b0_E_a1', f0), ('blocks_a1_E_a1', f1)):
            res[tag] = dict(y=ff['y'], s=ff['s'], RG=ff['RG'], tb=ff['tb'], lam_h=ff['lam_h'], dy=ff['y'] - yt, ds=ff['s'] - s_t)
        out.append(res)
        EB.log(P, r['kind'], r['tb_target'], {k_: res[k_] for k_ in ('E1_vs_target', 'neutral_backreaction_a1',
                                                                    'neutral_backreaction_a05', 'charged_mR_max_a1')},
               'b0-blocks fit', {k_: round(v, 7) for k_, v in res['blocks_b0_E_a1'].items()},
               'a1-blocks fit', {k_: round(v, 7) for k_, v in res['blocks_a1_E_a1'].items()},
               'dMu', np.round(np.array(res['dMu_a1']), 7).tolist(), 'dMd', np.round(np.array(res['dMd_a1']), 7).tolist())
json.dump(EB.clean(out), open(HERE / 'gleb_diag_backreaction.json', 'w'), indent=1)
