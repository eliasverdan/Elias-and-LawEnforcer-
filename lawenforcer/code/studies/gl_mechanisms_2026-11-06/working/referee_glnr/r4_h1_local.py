"""r4_h1_local.py -- referee item 1/4: is H1's admission only at the window's tree-level cap?  A local exploration
around the best-fit points of GL-NR search jobs 23 (k = 1.70) and 22 (k = 1.40-1.55), in H1, absolute band, the record's
Lambda_beta band, the primary tail rule, with the referee's frame.  Points are moved in the card chart (u) at fixed k:
(a) a 1-D scan of u_vt below the existence edge; (b) a 1-D scan of log m_1; (c) 48 random perturbations of all chart
coordinates (seeded).  Every point: exact evaluation (record evaluator) + P_F record; admitted?, M_3 / m3max(k).
Output: r4_h1_local_run1_output.txt, r4_h1_local_run1.json."""
import sys
import json
import time
sys.dont_write_bytecode = True
import rlib as L

B, S, np = L.B, L.S, L.np
sys.stdout = L.Tee(L.HERE / 'r4_h1_local_run1_output.txt')
print('referee r4_h1_local run 1, start %s' % L.utc())
rows = []


def ev(card, u, cls, k, tag):
    u = np.array(u, float)
    u[0] = min(max(u[0], 0.0), 1 - 1e-12)
    u[-1] = min(max(u[-1], 0.0), 1 - 1e-12)
    e = B.exact_eval(card, u, cls)
    if not (e.get('exists') and e.get('accepted')):
        return None
    Gd, V, vtu, p = S.exact_G(card, u, cls)
    e['pf'] = S.pf_record(vtu, Gd, V, card.D)
    e['vt_real'] = float(np.real(complex(e['vt'])))
    c = L.conditions(e, k)
    rows.append(dict(tag=tag, k=k, hist=card.history, u=u.tolist(), M=e['M'], ratio=c['ratio'], R_lo=e['R_lo'],
                     R_core_lo=e['R_core_lo'], strict=c['strict'], pf=c['pf_ok'], admitted=c['admitted'],
                     margin=c['pf_margin_hi'], DL2_max=e['DL2_max'], hier=e['hierarchical'], ml=e['ml']))
    return c, e


def show(tag, c, e):
    print('  %-22s m_1 %.4f meV M_3 %.4e ratio %.4f | R_lo %.4f core %.4f DL2 %.2f hier %s strict %s | P_F %s margin %.3f'
          ' | ADMITTED %s %s' % (tag, 1e3 * e['ml'], e['M'][2], c['ratio'], e['R_lo'], e['R_core_lo'], e['DL2_max'],
                                 e['hierarchical'], c['strict'], c['pf_ok'], c['pf_margin_hi'], c['admitted'],
                                 '<-- below 0.975 cap' if (c['admitted'] and c['ratio'] <= 0.975) else ''))


for idx, ks in ((23, (1.70,)), (22, (1.40, 1.55))):
    jb = L.load_job(idx)
    e0 = [L.num(e) for e in jb['res']['exact'] if e.get('accepted') and L.strict(L.num(e))][0]
    kj = jb['job']['k']
    for k in ks:
        print('\n=== job %d point, H1, k %.2f (chart scaled from k_job %.2f by the frame)' % (idx, k, kj))
        with L.Frame(k, 'abs', 'mov'):
            card = B.Card('T0-P(real)', 'R', history='H1', free_osc=False)
            cls = [c for c in card.classes if c[0] == int(e0['cls'])][0]
            t0 = time.time()
            r = ev(card, e0['u'], cls, k, 'centre')
            if r:
                show('centre', *r)
            print(' (a) u_vt scan:')
            for duv in (1e-4, 1e-3, 3e-3, 1e-2, 2e-2, 4e-2):
                u = list(e0['u'])
                u[-1] = u[-1] - duv
                r = ev(card, u, cls, k, 'uvt-%g' % duv)
                if r:
                    show('u_vt - %g' % duv, *r)
            print(' (b) log m_1 scan:')
            for dm in (-0.02, -0.01, -0.005, 0.005, 0.01, 0.02):
                u = list(e0['u'])
                u[0] = u[0] + dm
                r = ev(card, u, cls, k, 'lm%+g' % dm)
                if r:
                    show('log_m1 %+g' % dm, *r)
            print(' (c) random perturbations (seed 20261108 + idx), all chart coordinates, scale 0.01 (u_vt only down):')
            rng = np.random.default_rng(20261108 + idx + int(100 * k))
            nadm = nbelow = 0
            for t in range(48 if idx == 23 else 24):
                u = np.array(e0['u'], float) + 0.01 * rng.standard_normal(len(e0['u']))
                u[-1] = min(u[-1], e0['u'][-1])
                for q in (1, 2, 3, 4):
                    u[q] = u[q] % 1.0
                r = ev(card, u, cls, k, 'rnd%d' % t)
                if r:
                    c, e = r
                    nadm += c['admitted']
                    nbelow += bool(c['admitted'] and c['ratio'] <= 0.975)
                    if c['admitted']:
                        show('rnd %d' % t, c, e)
            print('   random: %d admitted, %d admitted with M_3 <= 0.975 m3max(k) ; %.0f s' % (nadm, nbelow,
                                                                                        time.time() - t0))
assert L.is_record()
(L.HERE / 'r4_h1_local_run1.json').write_text(json.dumps(B._jsonable(rows), indent=0), encoding='utf-8')
print('done %s' % L.utc())
