"""ref_h3_all.py -- referee check 3: the best admitted row of every H3-admitted fit (116 fits) re-evaluated with the
referee's own engine (ref_lib / ref_h3.h3_row); readings at those rows: the R^2 benchmark (m_phi = 3e13 GeV), the
largest m_phi with BR <= 1, the coupling at and above threshold (Lambda_5, and the shift of the Majorana coupling during
inflation, delta f = lambda_eff phi/v_R), the type-I cancellation, f_need against GL-W's computed k ranges."""
import sys
import json
import math
import time
sys.dont_write_bytecode = True
import ref_lib as L          # noqa: E402
import ref_h3 as H           # noqa: E402

np = L.np
lines = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    lines.append(s)


def window_kmin(f, pattern_rows=None):
    """Lowest k of GL-W's computed window over the cases with Majorana coupling f (grid value)."""
    ks = [r['k'][0] for r in L.WROWS if abs(r['case'][0] - f) < 1e-12]
    return min(ks), max(ks)


GRID_F = sorted({r['case'][0] for r in L.WROWS})
say('ref_h3_all.py', time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
say('GL-W window lower edge in k by grid f: ' + '; '.join('f %g: %.4f-%.4f' % ((f,) + window_kmin(f)) for f in GRID_F))
t0 = time.time()
out = []
gstar = 106.75
for j in range(12):
    d = json.loads((L.GLNT / 'h3_out' / ('h3_job_%02d_run1.json' % j)).read_text(encoding='utf-8'))
    k = d['frame']['k']
    ang = d['job']['ang']
    for ci, c in enumerate(d['candidates']):
        adm = [r for r in c['h3']['rows'] if r['admitted']]
        if not adm:
            continue
        rg = min(adm, key=lambda r: r['BR_adm'])
        e = c['k0']
        R = H.prep(e, k)
        mine = H.h3_row(R, rg['p'], rg['T_RH'], rg['m_phi'])
        # R^2 benchmark at this producer and T_RH: m_phi = 3e13 (BR linear in 1/N1 ~ m_phi)
        br_r2 = mine['BR_req'] * 3e13 / mine['m_phi'] if mine['m_phi'] <= 3e13 else math.inf
        mphi_br1 = mine['m_phi'] / mine['BR_req']
        # coupling: Gamma(phi -> N N) = lam^2 m beta^3/(16 pi) = BR H(T_RH)
        H_RH = math.sqrt(math.pi ** 2 * gstar / 90.0) * rg['T_RH'] ** 2 / 2.435e18
        beta = math.sqrt(1 - 4 * R['M'][rg['p']] ** 2 / mine['m_phi'] ** 2)
        lam_th = math.sqrt(16 * math.pi * mine['BR_req'] * H_RH / (mine['m_phi'] * beta ** 3))
        lam_far = math.sqrt(16 * math.pi * mine['BR_req'] * H_RH / mine['m_phi'])     # m_phi >> 2 M_p: BR ~ m_phi
        vR = R['w'] / math.sqrt(2)
        L5_th = vR / lam_th
        phi_max_th = 0.95 * vR / lam_th        # delta f = lam phi/v_R < 0.95 (GL-Z's D5 limit)
        phi_max_far = 0.95 * vR / lam_far
        Mv = R['M']
        h = R['h']
        mnu = sum(L.V_EW ** 2 * np.outer(h[:, i], h[:, i]) / Mv[i] for i in range(3))
        tune = max(np.linalg.norm(L.V_EW ** 2 * np.outer(h[:, i], h[:, i]) / Mv[i]) for i in range(3)) / \
            np.linalg.norm(mnu)
        f_need = L.GR_W1 * Mv[2] / R['mwr']
        # window coverage: lowest k of the computed window at the grid f values bracketing f_need
        lower = max([f for f in GRID_F if f <= f_need], default=GRID_F[0])
        upper = min([f for f in GRID_F if f >= f_need], default=GRID_F[-1])
        kmin_lo = window_kmin(lower)[1]
        kmin_up = window_kmin(upper)[1]
        inside_all = k >= max(kmin_lo, kmin_up) - 1e-12
        rec = dict(job=j, k=k, ang=ang, cand=ci, BR_glnt=rg['BR_adm'], BR_mine=mine['BR_req'],
                   rel=mine['BR_req'] / rg['BR_adm'] - 1, R_lo0=rg['at0']['R_lo'], p=rg['p'], z_p=rg['z_p'],
                   M=Mv.tolist(), DL2=mine['DL2'], mbar=mine['mbar'], hier=mine['hier'], prompt=mine['prompt'],
                   cons=mine['cons_ok'], BR_r2=br_r2, mphi_br1=mphi_br1, lam_th=lam_th, lam_far=lam_far,
                   L5_over_mphi_th=L5_th / mine['m_phi'], L5_over_mphi_glnt=rg['Lambda5_over_mphi'],
                   phi_max_th=phi_max_th, phi_max_far=phi_max_far, tune=float(tune), f_need=f_need,
                   inside_all_patterns=bool(inside_all), f_bracket=(lower, upper), kmin=(kmin_lo, kmin_up))
        out.append(rec)
say('evaluated %d fits in %.0f s' % (len(out), time.time() - t0))
rel = [abs(r['rel']) for r in out]
say('BR (best admitted row per fit), mine vs GL-NT: max |rel| %.2e (thermal part neglected in mine; GL-NT R_lo(0) '
    'max %.2e)' % (max(rel), max(abs(r['R_lo0']) for r in out)))
say('all my rows admissible (constraints, HIER, PROMPT >= 1, DL2 <= 1, BR <= 1): %s'
    % all(r['cons'] and r['hier'] and r['prompt'] >= 1 and r['DL2'] <= 1 and r['BR_mine'] <= 1 for r in out))
for ang in ('BF', 'FREE'):
    rows = [r for r in out if r['ang'] == ang]
    ins = [r for r in rows if r['inside_all_patterns']]
    b = min(rows, key=lambda r: r['BR_mine'])
    bi = min(ins, key=lambda r: r['BR_mine']) if ins else None
    r2 = min(rows, key=lambda r: r['BR_r2'])
    r2i = min(ins, key=lambda r: r['BR_r2']) if ins else None
    say('%s: %d admitted fits, %d with k inside every computed window case at their f bracket; smallest BR %.4e '
        '(k %.4f, f_need %.3f, inside %s); smallest inside %s' % (ang, len(rows), len(ins), b['BR_mine'], b['k'],
                                                                b['f_need'], b['inside_all_patterns'],
                                                                ('%.4e (k %.4f, f_need %.3f)' % (bi['BR_mine'], bi['k'],
                                                                                                  bi['f_need'])) if bi
                                                                else '-'))
    say('    R^2 benchmark (m_phi 3e13): smallest BR %.4f (k %.4f, M_p %.3e, f_need %.3f, inside %s); smallest inside '
        '%s' % (r2['BR_r2'], r2['k'], r2['M'][r2['p']], r2['f_need'], r2['inside_all_patterns'],
                ('%.4f (k %.4f, M_p %.3e, f_need %.3f)' % (r2i['BR_r2'], r2i['k'], r2i['M'][r2i['p']], r2i['f_need']))
                if r2i else '-'))
say('largest m_phi with BR <= 1 (m_phi,th/BR at the best row of each fit): %.3e-%.3e GeV'
    % (min(r['mphi_br1'] for r in out), max(r['mphi_br1'] for r in out)))
say('coupling at threshold lambda_eff %.2e-%.2e; for m_phi >> 2 M_p %.2e-%.2e (ratio beta^-3/2 = %.0f)'
    % (min(r['lam_th'] for r in out), max(r['lam_th'] for r in out), min(r['lam_far'] for r in out),
       max(r['lam_far'] for r in out), out[0]['lam_th'] / out[0]['lam_far']))
say('Lambda_5/m_phi at threshold (y = 1): mine %.2e-%.2e ; GL-NT %.2e-%.2e'
    % (min(r['L5_over_mphi_th'] for r in out), max(r['L5_over_mphi_th'] for r in out),
       min(r['L5_over_mphi_glnt'] for r in out), max(r['L5_over_mphi_glnt'] for r in out)))
say('inflaton field value during inflation at which delta f = lambda_eff phi/v_R reaches 0.95 (GL-Z D5 limit): '
    'threshold coupling %.2e-%.2e GeV; m_phi >> 2 M_p %.2e-%.2e GeV (Mbar_Pl = 2.435e18)'
    % (min(r['phi_max_th'] for r in out), max(r['phi_max_th'] for r in out), min(r['phi_max_far'] for r in out),
       max(r['phi_max_far'] for r in out)))
say('type-I cancellation max_i ||m_nu^(i)||/||m_nu|| at the admitted fits: %.1f-%.1f (median %.1f); mbar (heavier '
    'than the producer) %.2f-%.2f eV; DL2 %.3f-%.3f' % (min(r['tune'] for r in out), max(r['tune'] for r in out),
                                                        float(np.median([r['tune'] for r in out])),
                                                        min(r['mbar'] for r in out), max(r['mbar'] for r in out),
                                                        min(r['DL2'] for r in out), max(r['DL2'] for r in out)))
n_out = [r for r in out if not r['inside_all_patterns']]
say('fits with k below the computed window edge of some case at their f bracket: %d (k values %s)'
    % (len(n_out), sorted({r['k'] for r in n_out})))
L.write_json(L.HERE / 'ref_h3_all_results.json', out)
(L.HERE / 'ref_h3_all_output.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
