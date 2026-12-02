"""ref_k0.py -- referee check 1: every exact K0 point of GL-NT (k0_out/, 960 points, 288 fits) re-evaluated with the
referee's own reconstruction and P_F window (ref_lib), in three readings of the triplet band:
  X2B  GL-NT's frozen reading: P_F window from M_Delta in [FLOOR, 3] M_WR (floor sets the upper edge, 3 M_WR the lower);
  PT   the brief's literal phrase "M_Delta at the window's floor": M_Delta = FLOOR M_WR at both edges;
  MOV  the record's moving band [1/3, 3] M_WR (GL-NR's P_F class, before X2), for reference.
Also: light data reproduced (mhat from G), M_1 > 0, vt inside the shifted chart [k 1e-14, k 5e-10], the implied
M_Delta interval, the type-I tuning ||v^2 h_i h_i^T/M_i|| / ||m_nu|| (not a record criterion; reading only)."""
import sys
import json
import math
import time
sys.dont_write_bytecode = True
import ref_lib as L          # noqa: E402

np = L.np
lines = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    lines.append(s)


say('ref_k0.py', time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
allrec = []
t0 = time.time()
for j in range(12):
    d = json.loads((L.GLNT / 'k0_out' / ('k0_job_%02d_run1.json' % j)).read_text(encoding='utf-8'))
    k = d['frame']['k']
    ang = d['job']['ang']
    w = k * L.W0
    mwr = k * L.MR0
    lb0, lb1, nrow = L.lb_band(k)
    cap = L.m3max(k)
    vtlo, vthi = k * 1e-14, k * 5e-10
    nfit_mine = nfit_pt = nfit_mov = 0
    agree = 0
    maxdF = 0.0
    recs = []
    for e in d['exact']:
        if not e.get('exists') or e.get('vt') is None or e['vt'] <= 0:
            continue
        mh, U, m, V = L.light_inputs(e['ml'], e['rho'], e['sigma'], e['s23'], e['delta'], e['rhoL'], e['sigmaL'])
        R = L.reconstruct(mh, V, e['vt'], w, tuple(e['bits']))
        if not R['exists']:
            continue
        pq = L.pf_quantities(R, w)
        vt = e['vt']
        wlo, whi, lo, hi = L.pf_window(pq['Tb'], pq['Ls'], w, lb0, lb1, L.FLOOR * mwr, 3 * mwr)
        wlo_pt, whi_pt, _, _ = L.pf_window(pq['Tb'], pq['Ls'], w, lb0, lb1, L.FLOOR * mwr, L.FLOOR * mwr)
        wlo_mv, whi_mv, _, _ = L.pf_window(pq['Tb'], pq['Ls'], w, lb0, lb1, mwr / 3, 3 * mwr)
        M = R['M']
        f_hi, f_lo, f_cap = math.log(whi / vt), (math.log(vt / wlo) if wlo > 0 else math.inf), math.log(cap / M[2])
        F = min(f_hi, f_lo, f_cap, math.log(10.0))
        base_ok = hi > 0 and M[0] > 0 and pq['Tb'] > 0
        fit = bool(base_ok and F >= 0)
        fit_pt = bool(base_ok and wlo_pt <= vt <= whi_pt and M[2] <= cap)
        fit_mv = bool(base_ok and wlo_mv <= vt <= whi_mv and M[2] <= cap)
        md_a = math.sqrt(4 * max(lo, 0) * w * pq['Tb'] / vt) / mwr
        md_b = math.sqrt(4 * hi * w * pq['Tb'] / vt) / mwr
        mnu = R['mD'] @ np.linalg.inv(w * R['G']) @ R['mD'].T + vt * np.conj(R['G'])
        tune = max(np.linalg.norm(L.V_EW ** 2 * np.outer(R['h'][:, i], R['h'][:, i]) / M[i]) for i in range(3)) / \
            np.linalg.norm(mnu)
        nfit_mine += fit
        nfit_pt += fit_pt
        nfit_mov += fit_mv
        agree += (fit == bool(e['fit']))
        if math.isfinite(e['F']):
            maxdF = max(maxdF, abs(F - e['F']))
        rec = dict(job=j, k=k, ang=ang, cls=e['cls'], fit_glnt=bool(e['fit']), fit=fit, fit_pt=fit_pt, fit_mov=fit_mv,
                   F=F, F_glnt=e['F'], f_hi=f_hi, f_lo=f_lo, f_cap=f_cap, f_lo_pt=math.log(vt / wlo_pt),
                   f_hi_pt=math.log(whi_pt / vt), vt=vt, vt_in_chart=bool(vtlo * (1 - 1e-12) <= vt <= vthi * (1 + 1e-12)),
                   vt_at_floor=bool(abs(vt / vtlo - 1) < 1e-9), M=M.tolist(), mhat_dev=R['mhat_dev'],
                   md_implied=(md_a, md_b), hi_over_lo=hi / lo if lo > 0 else math.inf, Tb=pq['Tb'], Ls=pq['Ls'],
                   tune_typeI=float(tune), f_need=L.GR_W1 * M[2] / mwr, ml=e['ml'], u=e['u'], bits=e['bits'],
                   delta=e['delta'], s23=e['s23'], rho=e['rho'], sigma=e['sigma'], rhoL=e['rhoL'],
                   sigmaL=e['sigmaL'], whi=whi, wlo=wlo, wlo_pt=wlo_pt)
        recs.append(rec)
        allrec.append(rec)
    fits = [r for r in recs if r['fit']]
    say('job %02d k %.4f %-4s: points %d, fits mine %d (GL-NT %d), flag agreement %d/%d, max |dF| %.2e ; fits under '
        'PT %d, under MOV %d ; mhat dev max %.1e ; fits: md_implied lower edge %.3f-%.3f M_WR (need >= FLOOR %.4f), '
        'f_lo_pt %.2f to %.2f, type-I tuning %.1f-%.1f, vt %.2e-%.2e (chart floor %.3e), at floor %d'
        % (j, k, ang, len(recs), nfit_mine, d['n_fits'], agree, len(recs), maxdF, nfit_pt, nfit_mov,
           max(r['mhat_dev'] for r in recs), min(r['md_implied'][0] for r in fits), max(r['md_implied'][0] for r in fits),
           L.FLOOR, min(r['f_lo_pt'] for r in fits), max(r['f_lo_pt'] for r in fits),
           min(r['tune_typeI'] for r in fits), max(r['tune_typeI'] for r in fits), min(r['vt'] for r in fits),
           max(r['vt'] for r in fits), vtlo, sum(r['vt_at_floor'] for r in fits)))
fits = [r for r in allrec if r['fit']]
say('\nALL: %d points, %d fits (GL-NT 288); all in chart: %s; classes of fits %s' %
    (len(allrec), len(fits), all(r['vt_in_chart'] for r in allrec), sorted({r['cls'] for r in fits})))
say('ranges over fits: M1 %.2e-%.2e, M2 %.2e-%.2e, M3 %.2e-%.2e; M3/m3max %.3f-%.3f; vt %.2e-%.2e; m1 %.2e-%.2e eV; '
    'f_need %.3f-%.3f' % (min(r['M'][0] for r in fits), max(r['M'][0] for r in fits), min(r['M'][1] for r in fits),
                          max(r['M'][1] for r in fits), min(r['M'][2] for r in fits), max(r['M'][2] for r in fits),
                          min(r['M'][2] / L.m3max(r['k']) for r in fits), max(r['M'][2] / L.m3max(r['k']) for r in fits),
                          min(r['vt'] for r in fits), max(r['vt'] for r in fits), min(r['ml'] for r in fits),
                          max(r['ml'] for r in fits), min(r['f_need'] for r in fits), max(r['f_need'] for r in fits)))
say('PT reading (M_Delta = FLOOR M_WR at both edges): %d of %d fits survive as they stand; the P_F window then spans a '
    'factor hi/lo = %.2f-%.2f in vt' % (sum(r['fit_pt'] for r in fits), len(fits), min(r['hi_over_lo'] for r in fits),
                                         max(r['hi_over_lo'] for r in fits)))
say('MOV reading (record band [1/3, 3] M_WR): %d of %d fits survive' % (sum(r['fit_mov'] for r in fits), len(fits)))
say('type-I tuning max_i ||v^2 h_i h_i^T/M_i|| / ||m_nu||: %.1f-%.1f (median %.1f)' %
    (min(r['tune_typeI'] for r in fits), max(r['tune_typeI'] for r in fits),
     float(np.median([r['tune_typeI'] for r in fits]))))
# which term binds the near misses of the other classes
non8 = [r for r in allrec if r['cls'] != 8]
bind = {}
for r in non8:
    t = min((('f_hi', r['f_hi']), ('f_lo', r['f_lo']), ('f_cap', r['f_cap'])), key=lambda x: x[1])[0]
    bind[t] = bind.get(t, 0) + 1
say('other classes (9-15): %d points, best F %.3f; binding term counts %s' %
    (len(non8), max(r['F'] for r in non8), bind))
L.write_json(L.HERE / 'ref_k0_records.json', allrec)
say('time %.0f s' % (time.time() - t0))
(L.HERE / 'ref_k0_output.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
