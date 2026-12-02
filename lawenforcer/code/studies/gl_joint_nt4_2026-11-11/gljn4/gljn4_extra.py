"""Test GL-JN4: the reported read-outs (protocol s.4; none of them enters the verdict word).
- fine84_job: how finely the direction must be set (the b84 component with its partner times 0.9, 0.95, 1.05, 1.1,
  the fit re-solved; the interval of the factor that keeps the window, by interpolation: ESTIMATE);
- compare_job: the low-energy point against GL-JN2's stored record and GL-JN3's final record (E(m_R) entry by
  entry, the charged coefficients at m_R, tan beta, k, the second doublet, M_h), and two more Newton starts;
- other_job: THE OTHER SIGN (K1, iteration 0 only): the rule with opposite-sign partners, the S2a record, the Hessian,
  (iv), the mirror image, the parity control under the GL-JN3 referee's P_(pi/2); compared with the tied S2a point.
Each job has a dry form for the pre-freeze controls (stored or known boundaries only)."""
import sys, math, time
sys.dont_write_bytecode = True
import numpy as np
import gljn4_common as C4
import gljn4_eng as E4
import gljn4_rule as RU

HE = E4.HE; EN = E4.EN
NN = HE.NN
PINS = E4.PINS + ('gljn4/gljn4_extra.py',)
OUT = C4.OUT


def _cross(pts, target):
    """the factor f at which M_h (with dK1) crosses target. Bracketed by two neighbouring points: the root of the
    quadratic through the three points nearest the linear crossing (ESTIMATE, interpolated). Not bracketed: the root
    of the quadratic through all points nearest the computed range, flagged extrapolated."""
    srt = sorted(pts, key=lambda q: q['f'])
    for u, w in zip(srt[:-1], srt[1:]):
        if (u['Mh_dK1'] - target) * (w['Mh_dK1'] - target) <= 0:
            xl = u['f'] + (target - u['Mh_dK1']) * (w['f'] - u['f']) / (w['Mh_dK1'] - u['Mh_dK1'])
            near = sorted(srt, key=lambda q: abs(q['f'] - xl))[:3]
            co = np.polyfit([q['f'] for q in near], [q['Mh_dK1'] for q in near], min(2, len(near) - 1))
            rts = [float(z.real) for z in np.roots(np.polysub(co, [target])) if abs(z.imag) < 1e-12]
            rts = [z for z in rts if u['f'] - 1e-12 <= z <= w['f'] + 1e-12]
            return dict(f=(rts[0] if rts else float(xl)), linear=float(xl), between=(u['f'], w['f']),
                        extrapolated=False)
    if len(srt) >= 3:
        co = np.polyfit([q['f'] for q in srt], [q['Mh_dK1'] for q in srt], 2)
        rts = [float(z.real) for z in np.roots(np.polysub(co, [target])) if abs(z.imag) < 1e-12]
        if rts:
            mid = 0.5 * (srt[0]['f'] + srt[-1]['f'])
            return dict(f=min(rts, key=lambda z: abs(z - mid)), linear=None, between=None, extrapolated=True)
    return None


def fine84_job(R, CTX, log, run, cand, it, dry_src=None):
    """reported: how finely the direction must be set at the final boundary of out/S2_c<cand>_it<it>.json: extra
    solves with the b84 component (partner tied) times C4.FINE_T, the fit re-solved at each (GL-JN's quick record).
    Output out/F_c<cand>_it<it>.json. dry_src (controls only): at the final boundary of out/<dry_src>."""
    dry = dry_src is not None
    h = 'DRY-NOT-A-RESULT' if dry else C4.assert_frozen(PINS, C4.ENGINE_SOURCES)
    name = (f'dry_F_c{cand}_it{it}_run{run}') if dry else f'F_c{cand}_it{it}'
    if (OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    src = dry_src if dry else f'S2_c{cand}_it{it}.json'
    d = C4.load(OUT / src); fb = E4._base_of(d['final_boundary']); fin = d['final']
    A = EN.point_A(R); sig = A['sig']
    EN.restore_setting(); EN.set_majorana(d['f_in']); t0 = time.time()
    tb = float(fb['t84'])
    base = dict(f=1.0, t84=tb, a=fb['a'], y=fb['y'], s=fb['s'], Mh=fin.get('Mh'), Mh_dK1=fin.get('Mh_dK1'),
                N1=fin.get('N1'), S3=fin.get('N3_selfcons'), long_lived=fin.get('N3_longlived'),
                k=fin.get('MWR_over_mR'), tb=(fin.get('yuk') or {}).get('tb'), base=True)
    out = dict(cand=cand, it=it, utc=C4.utc(), frozen_prefix_sha256=h, code=C4.code_hashes(), s2=src, f_in=d['f_in'],
               base=base, trials=[], factors=list(C4.FINE_T))
    pts = [base]
    try:
        for f in sorted(C4.FINE_T, key=lambda x: abs(x - 1.0)):
            near = min(pts, key=lambda q: abs(q['f'] - f))
            t = E4.t84_trial(R, fb, sig, f * tb, near, log, tag='fine: ')
            t['f'] = float(f)
            out['trials'].append(E4._pub(t))
            if 'fail' not in t and t.get('Mh_dK1') is not None:
                pts.append(t)
        srt = sorted(pts, key=lambda q: q['f'])
        lo, hi = C4.MH_WINDOW
        out['edge_low_Mh'] = _cross(pts, lo); out['edge_high_Mh'] = _cross(pts, hi)
        pm = {round(q['f'], 6): q for q in srt}
        if 0.95 in pm and 1.05 in pm:
            out['slope_central'] = (pm[1.05]['Mh_dK1'] - pm[0.95]['Mh_dK1']) / 0.1
        el, eh = out['edge_low_Mh'], out['edge_high_Mh']
        if el and eh:
            a_, b_ = sorted((el['f'], eh['f']))
            out['interval'] = dict(f_min=a_, f_max=b_, width=b_ - a_, below=1.0 - a_, above=b_ - 1.0,
                                   extrapolated=bool(el['extrapolated'] or eh['extrapolated']))
        out['points'] = [E4._pub(q) for q in srt]
        out['all_ok_in_window'] = bool(all(q.get('N1') and q.get('S3') and q.get('long_lived') for q in srt
                                           if C4.in_window(q.get('Mh_dK1'))))
        log(f"fine c{cand} it{it}: t84 {tb:.8f}, M_h(dK1) {base['Mh_dK1']}; points (factor, a, M_h with dK1) "
            f"{[(q['f'], q['a'], q['Mh_dK1']) for q in srt]}; slope (central, +-0.05) {out.get('slope_central')} GeV "
            f"per unit of the factor; edges 122.2 at {el}, 128.2 at {eh}; interval {out.get('interval')}; N1, S3 and "
            f"long-lived at every point inside the window: {out['all_ok_in_window']}")
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C4.dump(OUT / f'{name}.json', out)
    return out


def _stored_row(R, path, sig, completed, key_b):
    """the low-energy read-out at the final boundary of a stored chain file of an earlier test (its own Majorana
    couplings), with its stored numbers."""
    d = C4.load(path); pb = d['final_boundary']; fin = d['final']
    fb = dict(p=dict(pb['p']), bhat_src=[float(x) for x in pb[key_b]], t84=1.0, sign=1.0, a=float(pb['a']),
              y=float(pb['y']), s=float(pb['s']), completed=completed)
    EN.restore_setting(); EN.set_majorana(d['f_in'])
    r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=False)
    row = dict(E4.low_energy(r, sig), file=str(path.relative_to(C4.NOTES)).replace('\\', '/'),
               sha256=C4.sha256_file(path), sAF=fb['p']['sAF'], a=fb['a'], y=fb['y'], s=fb['s'], f_in=d['f_in'],
               k=fin.get('MWR_over_mR'), Mh=fin.get('Mh'), Mh_dK1=fin.get('Mh_dK1'),
               b_nonzero=E4.nonzero(fb['a'] * E4.bvec(fb)), iv=(fin.get('iv_full') or {}).get('CW'),
               hess_lowest=(fin.get('hess') or {}).get('lowest_nonzero'),
               margin_min=((fin.get('dk1') or {}).get('stability') or {}).get('margin_min'))
    return row


def compare_job(R, CTX, log, run, cand, it, dry_src=None):
    """reported: the low-energy point at the final boundary of out/S2_c<cand>_it<it>.json against GL-JN2's stored
    record of the same candidate (stored, untied boundary) and GL-JN3's final record; and the Newton solve from two
    more starts (0.6 and 1.5 times the amplitude). Output out/CMP_c<cand>_it<it>.json."""
    dry = dry_src is not None
    h = 'DRY-NOT-A-RESULT' if dry else C4.assert_frozen(PINS, C4.ENGINE_SOURCES)
    name = (f'dry_CMP_c{cand}_it{it}_run{run}') if dry else f'CMP_c{cand}_it{it}'
    if (OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    src = dry_src if dry else f'S2_c{cand}_it{it}.json'
    d = C4.load(OUT / src); fb = E4._base_of(d['final_boundary']); fin = d['final']
    A = EN.point_A(R); sig = A['sig']; t0 = time.time()
    out = dict(cand=cand, it=it, utc=C4.utc(), frozen_prefix_sha256=h, code=C4.code_hashes(), s2=src)
    try:
        EN.restore_setting(); EN.set_majorana(d['f_in'])
        r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=False)
        rows = dict(GLJN4=dict(E4.low_energy(r, sig), file=src, sAF=fb['p']['sAF'], t84=fb['t84'], a=fb['a'], y=fb['y'],
                               s=fb['s'], f_in=d['f_in'], k=fin.get('MWR_over_mR'), Mh=fin.get('Mh'),
                               Mh_dK1=fin.get('Mh_dK1'), b_nonzero=E4.nonzero(fb['a'] * E4.bvec(fb)),
                               iv=(fin.get('iv_full') or {}).get('CW'),
                               hess_lowest=(fin.get('hess') or {}).get('lowest_nonzero'),
                               margin_min=((fin.get('dk1') or {}).get('stability') or {}).get('margin_min')))
        starts = []
        for xs in (0.6, 1.5):
            sol = E4.solve3(R, fb['p'], E4.bvec(fb), sig, (xs * fb['a'], fb['y'], fb['s']), alt=False)
            e = {k: v for k, v in sol.items() if k != 'c0'}
            e['start_factor'] = xs
            e['dev'] = None if 'fail' in sol else [sol['a'] / fb['a'] - 1, sol['y'] / fb['y'] - 1, sol['s'] / fb['s'] - 1]
            starts.append(e)
            log(f"compare c{cand} it{it}: Newton from {xs} a: {'no solution ' + str(sol.get('fail')) if 'fail' in sol else e['dev']}")
        out['other_starts'] = starts
        rows['GLJN2'] = _stored_row(R, C4.J2OUT / f'S2_c{cand}_it1.json', sig, False, 'bhat')
        rows['GLJN3'] = _stored_row(R, C4.J3OUT / f'S2_c{cand}_it1.json', sig, True, 'bhat_src')
        out['rows'] = rows
        diff = {}
        for ref in ('GLJN2', 'GLJN3'):
            a_, b_ = rows['GLJN4'], rows[ref]
            diff[ref] = dict(
                a=a_['a'] / b_['a'] - 1, tb=a_['tb'] / b_['tb'] - 1, k=a_['k'] / b_['k'] - 1,
                Mh=a_['Mh'] - b_['Mh'], Mh_dK1=a_['Mh_dK1'] - b_['Mh_dK1'], gap=a_['gap'] / b_['gap'] - 1,
                E_rel=(np.array(a_['E']) / np.array(b_['E']) - 1).tolist(),
                E_abs=(np.array(a_['E']) - np.array(b_['E'])).tolist(),
                c_mR={k: (a_['c_mR'][k] - b_['c_mR'][k], (a_['c_mR'][k] / b_['c_mR'][k] - 1) if b_['c_mR'][k] else None)
                      for k in a_['c_mR']})
        out['GLJN4_minus'] = diff
        for nm, q in rows.items():
            log(f"  {nm}: a {q['a']:.10f} tan beta {q['tb']:.6f} k {q['k']} M_h {q['Mh']} / {q['Mh_dK1']} second doublet "
                f"{q['gap']:.6f} |E| {q['Enorm']:.6f} E {q['E']} c(m_R) {q['c_mR']}")
        log(f"  GL-JN4 minus GL-JN2 (stored K{cand}): {diff['GLJN2']}")
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C4.dump(OUT / f'{name}.json', out)
    return out


def other_job(R, CTX, log, run, dry=None):
    """reported, NOT part of the word: the opposite-sign real completion at K1, iteration 0. The rule with the
    partner terms negated (out/RULE_opp.json; computed here if missing), the S2a solve and record with the parity
    control under P_(pi/2), the Hessian, (iv), the mirror image; then the comparison with the tied S2a point of
    out/S2_c1_it0.json. Output out/OTHER_c1_it0.json.
    dry (controls only) = dict(bhat_src, f_in, start, tag): the same code at a given source direction (point A's:
    the GL-JN3 referee's opposite-sign point), output out/dry_OTHER_<tag>_run<run>.json; no comparison."""
    isdry = dry is not None
    h = 'DRY-NOT-A-RESULT' if isdry else C4.assert_frozen(PINS, C4.ENGINE_SOURCES)
    name = (f"dry_OTHER_{dry['tag']}_run{run}") if isdry else 'OTHER_c1_it0'
    if (OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    c = C4.candidates()[1]
    A = EN.point_A(R); sig = A['sig']; t0 = time.time()
    out = dict(cand=1, it=0, utc=C4.utc(), frozen_prefix_sha256=h, code=C4.code_hashes(), dry=isdry)
    if isdry:
        bsrc = [float(x) for x in dry['bhat_src']]; f_in = [float(x) for x in dry['f_in']]
        start = tuple(float(x) for x in dry['start']); direction = 'given (dry)'
    else:
        if not (OUT / 'RULE_opp.json').exists():
            RU.rule_job(R, CTX, log, run, -1.0)
        bsrc, direction, info = E4.rule_direction(-1.0)
        out['rule'] = info
        f_in = [float(x) for x in c['f']]
        start = (float(A['a']), float(A['y']), float(A['s']))
    base = dict(p=dict(A['p']), bhat_src=bsrc, t84=1.0, sign=-1.0, a=start[0], y=start[1], s=start[2], retuned=[],
                completed=True, direction=direction + ' (opposite-sign partners)')
    EN.restore_setting(); EN.set_majorana(f_in)
    out['f_in'] = f_in
    try:
        log(f'{name}: opposite-sign completion, direction {direction}; Majorana couplings {f_in}; start {start}')
        sol = E4.solve3(R, base['p'], E4.bvec(base), sig, start, log=log)
        out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
        if 'fail' in sol:
            log(f'  no solution of the fit: {out["solve"]}')
            out['boundary'] = E4._fb_out(base, [])
        else:
            fb = dict(base); fb.update(a=sol['a'], y=sol['y'], s=sol['s'])
            rec = E4.record3(R, CTX, fb, sig, log=log)
            log('  ' + E4.brief(rec, fb))
            out['record'] = rec
            out['boundary'] = E4._fb_out(fb, ['a'])
            out['flags'] = {k: rec.get(k) for k in ('N1', 'N2_hess', 'N3', 'N4', 'parity_ok')}
            if not isdry:
                d = C4.load(OUT / 'S2_c1_it0.json')
                tb_ = d['solved_boundary']; trec = d.get('solved') or d.get('strict_record')
                bo = np.array(out['boundary']['bhat']) * out['boundary']['a']
                bt = np.array(tb_['bhat']) * tb_['a']
                src = [j - NN for j in C4.SRC]; par = [j - NN for j in C4.PART]
                lo, lt = rec.get('lowE') or {}, trec.get('lowE') or {}
                cmp_ = dict(
                    tied_file='S2_c1_it0.json', tied_t84=tb_.get('t84'),
                    a=(out['boundary']['a'], tb_['a']), y=(fb['y'], tb_['y']), s=(fb['s'], tb_['s']),
                    b_sources_opp=bo[src].tolist(), b_sources_tied=bt[src].tolist(),
                    b_partners_opp=bo[par].tolist(), b_partners_tied=bt[par].tolist(),
                    dist_sources=float(np.linalg.norm(bo[src] - bt[src]) / np.linalg.norm(bt[src])),
                    dist_all=float(np.linalg.norm(bo - bt) / np.linalg.norm(bt)),
                    dist_partners_abs=float(np.linalg.norm(bo[par] + bt[par]) / np.linalg.norm(bt[par])),
                    Mh=(rec.get('Mh'), trec.get('Mh')), Mh_dK1=(rec.get('Mh_dK1'), trec.get('Mh_dK1')),
                    k=(rec.get('MWR_over_mR'), trec.get('MWR_over_mR')),
                    tb=(lo.get('tb'), lt.get('tb')), gap=(lo.get('gap'), lt.get('gap')),
                    E=(lo.get('E'), lt.get('E')), c_mR=(lo.get('c_mR'), lt.get('c_mR')),
                    iv=((rec.get('iv_full') or {}).get('CW'), (trec.get('iv_full') or {}).get('CW')),
                    hess_lowest=((rec.get('hess') or {}).get('lowest_nonzero'),
                                 (trec.get('hess') or {}).get('lowest_nonzero')),
                    V_mirror=((rec.get('hess_mirror') or {}).get('V'), (trec.get('hess_mirror') or {}).get('V')))
                if rec.get('Mh_dK1') is not None and trec.get('Mh_dK1') is not None:
                    cmp_['d_Mh_dK1'] = rec['Mh_dK1'] - trec['Mh_dK1']
                    cmp_['d_tb_rel'] = lo['tb'] / lt['tb'] - 1
                    cmp_['d_k_rel'] = rec['MWR_over_mR'] / trec['MWR_over_mR'] - 1
                    cmp_['d_E_rel'] = (np.array(lo['E']) / np.array(lt['E']) - 1).tolist()
                out['against_tied'] = cmp_
                log(f'  against the tied S2a point (opposite, tied): {cmp_}')
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C4.dump(OUT / f'{name}.json', out)
    return out
