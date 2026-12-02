"""ref_h3.py -- referee check 2: H3 re-evaluated with the referee's own code (ref_lib: own reconstruction, own CP
asymmetries, own unit non-thermal Boltzmann solution, own density-matrix scheme for the producer and the other staged
states' washouts, own bracket over regimes, M_Delta, phantom and flavour coupling, own DL2 factor, own normalisation).

Rows re-evaluated (from GL-NT's h3_out/):
  A. the best admitted row (smallest BR_adm) of every one of the 12 jobs, at GL-NT's (producer, T_RH);
  B. for each of those fits: the referee's own scan of BR_req over producers N_1, N_2, N_3 and GL-NT's z grid;
  C. the four f_need >= 0.4 admissions (best fit, k = 1.14, BR 0.0216);
  D. the PT reading: vt moved to the geometric centre of the P_F window with M_Delta = FLOOR M_WR at both edges, the fit
     re-checked, BR_req recomputed (same producer, every z of the grid).
The thermal (zero-start) part is not recomputed here: GL-NT gives R_lo(BR = 0) <= 2.6e-5 at these rows, and the
referee's ref_thermal_bound.py bounds it independently.  BR_req below uses the non-thermal part only:
  BR_req = R_thr exp(I) / [(CONV/eta_obs) N1 min_config V_lo].
"""
import sys
import json
import math
import time
sys.dont_write_bytecode = True
import ref_lib as L          # noqa: E402

np = L.np
lines = []
Z_GRID = (3.0, 3.25, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 30.5, 40.0, 60.0, 100.0,
          300.0, 1e3, 1e4)


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    lines.append(s)


def prep(e, k, vt=None):
    w = k * L.W0
    mwr = k * L.MR0
    mh, U, m, V = L.light_inputs(e['ml'], e['rho'], e['sigma'], e['s23'], e['delta'], e['rhoL'], e['sigmaL'])
    vt = e['vt'] if vt is None else vt
    R = L.reconstruct(mh, V, vt, w, tuple(e['bits']))
    if not R['exists']:
        return None
    mds = (L.FLOOR * mwr, math.sqrt(3 * L.FLOOR) * mwr, 3 * mwr)
    mII = vt * np.conj(R['G'])
    R['eps_by'] = {md: L.eps_flav(R['h'], R['M'], mII, md)[2] for md in mds}
    R['mds'] = mds
    R['k'] = k
    R['w'] = w
    R['mwr'] = mwr
    return R


def k0_margins(R, k):
    w, mwr = R['w'], R['mwr']
    lb0, lb1, _ = L.lb_band(k)
    pq = L.pf_quantities(R, w)
    vt = R['vt']
    wlo, whi, lo, hi = L.pf_window(pq['Tb'], pq['Ls'], w, lb0, lb1, L.FLOOR * mwr, 3 * mwr)
    wlo_pt, whi_pt, _, _ = L.pf_window(pq['Tb'], pq['Ls'], w, lb0, lb1, L.FLOOR * mwr, L.FLOOR * mwr)
    cap = L.m3max(k)
    return dict(f_hi=math.log(whi / vt), f_lo=math.log(vt / wlo), f_cap=math.log(cap / R['M'][2]),
                fit=bool(wlo <= vt <= whi and R['M'][2] <= cap and R['M'][0] > 0 and hi > 0),
                fit_pt=bool(wlo_pt <= vt <= whi_pt and R['M'][2] <= cap and R['M'][0] > 0 and hi > 0),
                wlo_pt=wlo_pt, whi_pt=whi_pt, md_need=math.sqrt(4 * lo * w * pq['Tb'] / vt) / mwr,
                md_top=math.sqrt(4 * hi * w * pq['Tb'] / vt) / mwr)


def h3_row(R, p, T_RH, m_phi=None):
    """Own H3 evaluation of one (producer, T_RH); returns BR_req (non-thermal part, DL2 factor), the pieces and the
    validity flags (HIERARCHICAL for the producer, PROMPT, constraints)."""
    M, K = R['M'], R['K']
    if m_phi is None:
        m_phi = 1.001 * 2 * M[p]
    N1, Y1 = L.n1_engine(T_RH, m_phi)
    nb = L.h3_nt_bracket(R, p, T_RH, R['mds'], R['eps_by'])
    vlo = min(v[0] for v in nb['br'].values())
    vhi = max(v[1] for v in nb['br'].values())
    I, mbar = L.dl2_integral(R, p, T_RH, R['vt'])
    fac = math.exp(-I)
    r_unit_lo = L.CONV / L.ETA_OBS * N1 * vlo * fac           # R_lo per unit BR (thermal part dropped)
    br_req = L.R_THR / r_unit_lo if r_unit_lo > 0 else math.inf
    zp = M[p] / T_RH
    staged = nb['staged']
    hier = all(max(M[p], M[j]) / min(M[p], M[j]) >= (max(L.HIER, L.HIER_HEAVY) if (M[j] > M[p] and j in staged)
                                                      else L.HIER) for j in range(3) if j != p)
    cons = dict(z_ge_3=zp >= 3 - 1e-12, T_le_Tg=T_RH <= R['mwr'] / 13 * (1 + 1e-12), T_lt_mR=T_RH < L.MR0,
                kin=m_phi > 2 * M[p], mphi_le_1e14=m_phi <= 1e14 * (1 + 1e-12), T_ge_1e3=T_RH >= 1e3 * (1 - 1e-12))
    prompt = float(K[p].sum()) * zp ** 2
    # min config
    kmin = min(nb['br'], key=lambda kk: nb['br'][kk][0])
    return dict(p=p, T_RH=T_RH, z_p=zp, m_phi=m_phi, N1=N1, Y1=Y1, V_lo=vlo, V_hi=vhi, V_c=nb['Vc'],
                min_config=(kmin[0] / R['mwr'], kmin[1], kmin[2]), DL2=I, mbar=mbar, BR_req=br_req,
                R_hi_unit=L.CONV / L.ETA_OBS * N1 * vhi, R_c_unit=L.CONV / L.ETA_OBS * N1 * nb['Vc'],
                hier=hier, prompt=prompt, cons=cons, cons_ok=all(cons.values()), r_opts=nb['r_opts'],
                K_p=float(K[p].sum()), staged=staged, admissible=bool(all(cons.values()) and hier and prompt >= 1
                                                                    and I <= 1 and br_req <= 1))


def z_scan(R, producers=(0, 1, 2)):
    best = None
    rows = []
    for p in producers:
        for z in Z_GRID:
            T = R['M'][p] / z
            if T > R['mwr'] / 13 * (1 + 1e-12) or T < 1e3:
                continue
            r = h3_row(R, p, T)
            rows.append(r)
            if r['admissible'] and (best is None or r['BR_req'] < best['BR_req']):
                best = r
        Tg = R['mwr'] / 13
        if Tg < R['M'][p] / 3:
            r = h3_row(R, p, Tg)
            rows.append(r)
            if r['admissible'] and (best is None or r['BR_req'] < best['BR_req']):
                best = r
    return best, rows


def move_to_pt(e, k, iters=4):
    """vt at the geometric centre of the PT window (M_Delta = FLOOR M_WR at both edges), iterated."""
    vt = e['vt']
    R = None
    for _ in range(iters):
        R = prep(e, k, vt)
        if R is None:
            return None, None
        m = k0_margins(R, k)
        vt_new = math.sqrt(m['wlo_pt'] * m['whi_pt'])
        if abs(vt_new / vt - 1) < 1e-10:
            break
        vt = vt_new
    R = prep(e, k, vt)
    return R, k0_margins(R, k)


def main(jobs, tag):
  say('ref_h3.py', time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'jobs', jobs)
  results = []
  t0 = time.time()
  for j in jobs:
      d = json.loads((L.GLNT / 'h3_out' / ('h3_job_%02d_run1.json' % j)).read_text(encoding='utf-8'))
      k = d['frame']['k']
      ang = d['job']['ang']
      best = None
      for ci, c in enumerate(d['candidates']):
          for r in c['h3']['rows']:
              if r['admitted'] and (best is None or r['BR_adm'] < best[0]):
                  best = (r['BR_adm'], ci, r)
      br_g, ci, rg = best
      e = d['candidates'][ci]['k0']
      R = prep(e, k)
      m0 = k0_margins(R, k)
      mine = h3_row(R, rg['p'], rg['T_RH'], rg['m_phi'])
      bz, rows = z_scan(R)
      Rpt, mpt = move_to_pt(e, k)
      if Rpt is not None:
          bpt, rows_pt = z_scan(Rpt, producers=(rg['p'],))
          same_z = h3_row(Rpt, rg['p'], Rpt['M'][rg['p']] / rg['z_p'])
      else:
          bpt, same_z = None, None
      rec = dict(job=j, k=k, ang=ang, cand=ci, src=d['candidates'][ci]['src'], glnt=dict(BR_adm=br_g, p=rg['p'],
                 T_RH=rg['T_RH'], z_p=rg['z_p'], K_p=rg['K_p'], Vc=rg['Vc'], R_lo1=rg['at1']['R_lo'],
                 R_hi1=rg['at1']['R_hi'], DL2=rg['at1']['DL2_max'], R_lo0=rg['at0']['R_lo'],
                 L5=rg['Lambda5_over_mphi']), vt=e['vt'], M=R['M'].tolist(), k0=m0, mine=mine,
                 scan_best=bz, pt=dict(vt=(Rpt['vt'] if Rpt else None), margins=mpt, M=(Rpt['M'].tolist() if Rpt else None),
                                       best=bpt, same_z=same_z))
      results.append(rec)
      say('job %02d k %.4f %-4s cand %2d (%s): vt %.3e, M (%.3e, %.3e, %.3e); K0 margins f_lo %.3f f_hi %.3f f_cap %.3f '
          'fit %s; implied M_Delta >= %.3f M_WR (top %.3f)' % (j, k, ang, ci, rec['src'], e['vt'], *R['M'], m0['f_lo'],
                                                               m0['f_hi'], m0['f_cap'], m0['fit'], m0['md_need'],
                                                               m0['md_top']))
      say('   GL-NT : p %d z_p %.4g T_RH %.4e K_p %.1f  BR_adm %.6e  R_lo(1) %.6e R_hi(1) %.6e DL2 %.4f R_lo(0) %.2e'
          % (rg['p'], rg['z_p'], rg['T_RH'], rg['K_p'], br_g, rg['at1']['R_lo'], rg['at1']['R_hi'],
             rg['at1']['DL2_max'], rg['at0']['R_lo']))
      say('   mine  : p %d z_p %.4g N1 %.5f K_p %.1f  BR_req %.6e  R_lo(1) %.6e R_hi(1) %.6e DL2 %.4f (mbar %.3f eV) '
          'V_lo/V_c %.4f min-config (M_D/M_WR %.4f, ph %s, co %s) r_opts %s hier %s prompt %.2e cons %s'
          % (mine['p'], mine['z_p'], mine['N1'], mine['K_p'], mine['BR_req'], L.R_THR / mine['BR_req'],
             mine['R_hi_unit'], mine['DL2'], mine['mbar'], mine['V_lo'] / mine['V_c'], *mine['min_config'],
             mine['r_opts'], mine['hier'], mine['prompt'], mine['cons_ok']))
      if bz:
          say('   own z-scan best: p %d z_p %.4g T_RH %.3e BR_req %.4e' % (bz['p'], bz['z_p'], bz['T_RH'], bz['BR_req']))
      if Rpt is not None:
          say('   PT reading: vt -> %.3e (x %.2f); K0 under PT fit %s (f_cap %.3f); M (%.3e, %.3e, %.3e); same z_p: BR_req '
              '%.4e; best over z (producer %d): %s' % (Rpt['vt'], Rpt['vt'] / e['vt'], mpt['fit_pt'], mpt['f_cap'],
                                                      *Rpt['M'], same_z['BR_req'], rg['p'],
                                                      ('z_p %.4g BR_req %.4e' % (bpt['z_p'], bpt['BR_req'])) if bpt
                                                      else 'none admissible'))
      say('   (%.0f s)' % (time.time() - t0))

  L.write_json(L.HERE / ('ref_h3_results_%s.json' % tag), results)
  (L.HERE / ('ref_h3_output_%s.txt' % tag)).write_text('\n'.join(lines) + '\n', encoding='utf-8')


if __name__ == '__main__':
    js = [int(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else list(range(12))
    main(js, sys.argv[2] if len(sys.argv) > 2 else 'all')
