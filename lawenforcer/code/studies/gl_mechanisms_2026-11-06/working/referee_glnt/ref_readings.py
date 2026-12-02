"""ref_readings.py -- referee check 5 (readings, ESTIMATE level):
(a) the R^2 benchmark: the scalaron mass from A_s; GL-W's own inflation criterion (GL-I: the GW well is the global
    minimum during inflation iff 6 xi H^2 < e^-1/2 B v^2, i.e. H < 0.779 sqrt(B) v at xi = 1/6) evaluated at every
    GL-W window point against H = M/2 of an R^2 plateau; the scalaron's own (gravitational) branching ratio into
    N_2 N_2 at the benchmark rows, with a minimally coupled Higgs doublet and with conformally coupled scalars;
(b) the PT reading (M_Delta = FLOOR M_WR at both edges) at the f_need >= 0.3 admissions;
(c) the four f_need >= 0.4 admissions: one corner or four?"""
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


say('ref_readings.py', time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
MBAR = 2.435e18
As = 2.1e-9
for N in (50, 55, 60):
    M = math.sqrt(24 * math.pi ** 2 * As) * MBAR / N
    say('(a) R^2 scalaron mass at N = %d e-folds: M = sqrt(24 pi^2 A_s) Mbar/N = %.3e GeV ; plateau H = M/2 = %.3e GeV'
        % (N, M, M / 2))
Mr2 = 3.0e13
Hr2 = Mr2 / 2
pts = []
for r in L._GLW['rows']:
    w = r['window']
    for name in ('pt_LO', 'pt_Lc', 'pt_HI'):
        q = w.get(name)
        if q and q.get('B') and q.get('v'):
            pts.append((q['MWR'] / L.MR0, q['B'], q['v']))
hmax = [(k, 0.779 * math.sqrt(B) * v) for k, B, v in pts]
say('    GL-I criterion at xi = 1/6 over %d GL-W window points: H_max = 0.779 sqrt(B) v = %.3e-%.3e GeV; R^2 plateau H = '
    '%.2e GeV exceeds H_max at %d of %d points' % (len(hmax), min(h for _, h in hmax), max(h for _, h in hmax), Hr2,
                                                   sum(1 for _, h in hmax if Hr2 > h), len(hmax)))
for kk in (1.1312, 1.25, 1.40, 1.70):
    near = [h for k, h in hmax if abs(k - kk) < 0.03]
    if near:
        say('      near k = %.4f: H_max %.3e-%.3e GeV' % (kk, min(near), max(near)))
# scalaron gravitational branching into N_2 N_2 at the R^2 benchmark rows (best row per fit, producer N_2)
allr = json.loads((L.HERE / 'ref_h3_all_results.json').read_text(encoding='utf-8'))
best = sorted(allr, key=lambda r: r['BR_r2'])[:6]
for r in best:
    Mv = r['M']
    Mp = Mv[r['p']]
    b3 = (1 - 4 * Mp ** 2 / Mr2 ** 2) ** 1.5
    # minimal Higgs doublet (4 real scalars): Gamma_h = 4 M^3/(192 pi Mbar^2); Majorana N: M m^2 beta^3/(96 pi Mbar^2)
    gam_h = 4 * Mr2 ** 3 / 192.0
    gam_N = [Mi ** 2 * Mr2 * (1 - 4 * Mi ** 2 / Mr2 ** 2) ** 1.5 / 96.0 if 2 * Mi < Mr2 else 0.0 for Mi in Mv]
    br_min = gam_N[r['p']] / (gam_h + sum(gam_N))
    br_conf = gam_N[r['p']] / sum(gam_N)
    say('    R^2 row job %02d k %.4f %s: BR needed %.4f (N_p %.3e, f_need %.3f, inside window %s) ; scalaron own BR(N_p N_p): '
        'minimal Higgs %.2e, conformal scalars (N channels only) %.2e' % (r['job'], r['k'], r['ang'], r['BR_r2'], Mp,
                                                                         r['f_need'], r['inside_all_patterns'],
                                                                         br_min, br_conf))

# (b) PT reading at the f_need >= 0.3 admissions
say('(b) PT reading at the f_need >= 0.3 admissions (best row per fit):')
for r in allr:
    if r['f_need'] < 0.3:
        continue
    d = json.loads((L.GLNT / 'h3_out' / ('h3_job_%02d_run1.json' % r['job'])).read_text(encoding='utf-8'))
    e = d['candidates'][r['cand']]['k0']
    R0 = H.prep(e, r['k'])
    m0 = H.k0_margins(R0, r['k'])
    Rpt, mpt = H.move_to_pt(e, r['k'])
    row = H.h3_row(Rpt, r['p'], Rpt['M'][r['p']] / r['z_p'])
    say('    job %02d cand %2d k %.2f f_need %.3f: stored vt %.3e implied M_Delta >= %.3f M_WR (top %.3f); PT vt %.3e fit_pt %s '
        'f_cap %.3f ; BR_req stored %.5e, PT %.5e' % (r['job'], r['cand'], r['k'], r['f_need'], e['vt'], m0['md_need'],
                                                     m0['md_top'], Rpt['vt'], mpt['fit_pt'], mpt['f_cap'], r['BR_mine'],
                                                     row['BR_req']))
# (c) the f_need >= 0.4 admissions: distinct corners?
sel = [r for r in allr if r['f_need'] >= 0.3]
say('(c) the f_need >= 0.3 admissions: producer masses %s ; M_3 %s ; BR %s ; physical parameters:'
    % (['%.4e' % r['M'][r['p']] for r in sel], ['%.3e' % r['M'][2] for r in sel], ['%.5e' % r['BR_mine'] for r in sel]))
for r in sel:
    d = json.loads((L.GLNT / 'h3_out' / ('h3_job_%02d_run1.json' % r['job'])).read_text(encoding='utf-8'))
    e = d['candidates'][r['cand']]['k0']
    say('    job %02d cand %2d: m1 %.5e rho %.4f sigma %.4f rhoL %.4f sigmaL %.4f vt %.3e' %
        (r['job'], r['cand'], e['ml'], e['rho'], e['sigma'], e['rhoL'], e['sigmaL'], e['vt']))
(L.HERE / 'ref_readings_output.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
