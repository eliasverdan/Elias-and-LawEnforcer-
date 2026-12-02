"""Test GL-JN2: the verdict rule of protocol s.5, applied mechanically to the stored outputs (out/S1_candidates_run*,
S2_c*_it*, S3_c*_it*, O_c*_it*, M_c*_it*). Reads and prints; computes no physics and decides nothing that the
protocol does not fix. Standard library only (either python).
Usage: python gljn2_summary.py RUN"""
import sys, json, pathlib
sys.dont_write_bytecode = True
import gljn2_common as C2

ORDER = ('N1', 'N2', 'N3', 'N4', 'N5', 'N6')
WORD = {0: 'GLJN2-NOWINDOW', 1: 'GLJN2-ORDER', 2: 'GLJN2-HIGGS', 3: 'GLJN2-HIGGS', 4: 'GLJN2-NEUTRINO',
        5: 'GLJN2-NEUTRINO'}


def opt(name):
    p = C2.OUT / name
    return C2.load(p) if p.exists() else None


def cand_row(c):
    cid = c['id']
    row = dict(id=cid, role=c['role'], origin=c['origin'], ang=c['ang'], M_S1=c['M'], f3_S1=c['f'][2], dist=c['dist'],
               BR_S1=c['BR'])
    its = [i for i in (0, 1, 2) if (C2.OUT / f'S2_c{cid}_it{i}.json').exists()]
    if not its:
        row.update(run=False, it=None, reach=-1, outcome='NOT RUN', incomplete=True, N3R=False, retuned=[])
        return row
    it = max(its)
    s2 = opt(f'S2_c{cid}_it{it}.json'); fin = s2['final']
    s3 = opt(f'S3_c{cid}_it{it}.json'); o = opt(f'O_c{cid}_it{it}.json'); m = opt(f'M_c{cid}_it{it}.json')
    fl = dict(N1=bool(fin.get('N1')), N2=None if o is None else bool(o.get('N2')), N3=bool(fin.get('N3')),
              N4=bool(fin.get('N4')), N5=None if s3 is None else s3.get('N5'), N6=None if s3 is None else s3.get('N6'))
    reach = 0; incomplete = False
    for k in ORDER:
        if fl[k] is True:
            reach += 1
            continue
        incomplete = fl[k] is None
        break
    s2b = s2.get('S2b') or {}
    if s2b.get('exhausted') and not s2b.get('success'):
        incomplete = True
    closed = it >= 1
    joint = bool(reach == 6 and closed)
    if reach == 6 and not closed:
        incomplete = True
    outcome = 'JOINT' if joint else ('all six at iteration 0 only (not closed)' if reach == 6 else
                                     'stopped at %s%s' % (ORDER[reach], ' (not evaluated)' if incomplete else ''))
    V = (m or {}).get('V') or {}
    d = fin.get('dk1') or {}; gw = (fin.get('base') or {}).get('GW') or {}
    row.update(run=True, it=it, flags=fl, reach=reach, joint=joint, outcome=outcome, incomplete=incomplete,
               retuned=s2.get('retuned', []), N3R=bool(m and m.get('N3R')),
               N3R_inner=None if m is None else m.get('N3R_inner'), N3R_outer=None if m is None else m.get('N3R_outer'),
               Mh={k: V[k].get('Mh') for k in ('V0', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'V7') if k in V},
               long_lived={k: V[k].get('long_lived') for k in V if k != 'V0_own'},
               Mh_dK1=fin.get('Mh_dK1'), Mh_noK1=fin.get('Mh'), conv=fin.get('conv'), k=fin.get('MWR_over_mR'),
               v=gw.get('v'), MWR=gw.get('MWR'), a=s2['final_boundary']['a'], y=s2['final_boundary']['y'],
               s=s2['final_boundary']['s'], f_in=s2.get('f_in'), iv=(fin.get('iv_full') or {}).get('CW'),
               long_lived_V0=d.get('long_lived'), S2b=bool(s2b),
               hess=None if o is None else dict(nzero=o['hess']['nzero'], rankT=o['hess']['rankT'],
                                                lowest=o['hess']['lowest_nonzero'], n_neg=o['hess']['n_neg']),
               order=None if o is None or 'order' not in o else dict(
                   nstarts=o['order']['nstarts'], minV=o['order']['minV'], isD5=o['order']['isD5'],
                   kick_min=o['order']['kick_min'], V_D5=o['order']['V_D5']),
               scale=None if m is None else m.get('scale'), doublet=None if m is None else m.get('doublet_point'))
    if s3 is not None and s3.get('M_fit'):
        b = s3.get('best') or {}
        row.update(M_fit=s3['M_fit'], f_need=s3['f_need'], f_used=s3['f_used'], rel=s3['rel'], vt_used=s3.get('vt_used'),
                   moved=s3.get('moved_vt') is not None, BR=b.get('BR_adm'), T_RH=b.get('T_RH'), m_phi=b.get('m_phi'),
                   z_p=b.get('z_p'), producer=b.get('p'), readouts=s3.get('readouts'))
    return row


def verdict(rows, n_in_range):
    ran = [r for r in rows if r['run']]
    if n_in_range == 0:
        return 'GLJN2-NEUTRINO', None, 'the pool has no fit with f_3 in [0.20, 0.5682]'
    if not ran:
        return None, None, 'no candidate was run'
    joint = [r for r in ran if r['joint']]
    key = lambda r: (len(r['retuned']), r['dist'])
    room = [r for r in joint if r['N3R']]
    if room:
        d = min(room, key=key)
        return 'GLJN2-JOINT-ROOM', d, 'a candidate has N1-N6 at its last iteration and N3R'
    if joint:
        d = min(joint, key=key)
        return 'GLJN2-JOINT-EDGE', d, 'a candidate has N1-N6 at its last iteration; none has N3R'
    d = max(ran, key=lambda r: (r['reach'], r['N3R'], -len(r['retuned']), -r['dist']))
    if d['reach'] >= 6:
        return 'GLJN2-NEUTRINO', d, 'the best candidate has N1-N6 at iteration 0 only: the closure was not reached'
    return WORD[d['reach']], d, 'the best candidate is stopped at %s' % ORDER[d['reach']]


def main(run):
    outp = C2.OUT / f'summary_run{run}.json'
    if outp.exists():
        raise SystemExit('ABORT: %s exists' % outp)
    h, n = C2.prefix_hash()
    fs = sorted(C2.OUT.glob('S1_candidates_run*.json'), key=lambda p: int(p.stem.rsplit('run', 1)[1]))
    cs = C2.load(fs[-1])
    rows = [cand_row(c) for c in cs['candidates']]
    word, d, why = verdict(rows, cs['n_in_range'])
    lines = ['GL-JN2 summary run %d %s ; prefix %s ; candidates file %s' % (run, C2.utc(), h, fs[-1].name)]
    for r in rows:
        lines.append('')
        lines.append('%s (id %d, %s, %s): S1 f_3 %.6f, |f_3 - T| %.6f, M (%.4e, %.4e, %.4e), BR %.4e'
                     % (r['role'], r['id'], r['origin'], r['ang'], r['f3_S1'], r['dist'], *r['M_S1'], r['BR_S1']))
        if not r['run']:
            lines.append('  NOT RUN'); continue
        lines.append('  last iteration %d ; outcome: %s ; flags %s ; re-tuned %s ; incomplete %s'
                     % (r['it'], r['outcome'], r['flags'], r['retuned'], r['incomplete']))
        lines.append('  conv %s k %s v %s M_WR %s a %s ; M_h %s, with dK1 %s ; (iv) %s ; f_in %s'
                     % (r['conv'], r['k'], r['v'], r['MWR'], r['a'], r['Mh_noK1'], r['Mh_dK1'], r['iv'], r['f_in']))
        lines.append('  N3R %s (V0-V3 in [123.2, 127.2]: %s ; V4-V7 in [122.2, 128.2]: %s) ; M_h: %s'
                     % (r['N3R'], r['N3R_inner'], r['N3R_outer'],
                        ' '.join('%s %.4f' % (k, x) if x is not None else '%s None' % k for k, x in r['Mh'].items())))
        lines.append('  long-lived or stable: %s' % r['long_lived'])
        lines.append('  ORDER %s ; Hessian %s' % (r['order'], r['hess']))
        if r.get('scale'):
            lines.append('  scale x: ' + ' '.join('%.2f' % q['x'] for q in r['scale']))
            lines.append('  B held : ' + ' '.join('%.3f' % q['Mh_B_held'] for q in r['scale']))
            lines.append('  B(mu\') : ' + ' '.join('%.3f' % q['Mh_B_mu'] if q['Mh_B_mu'] is not None else 'None'
                                                  for q in r['scale']))
        if r.get('doublet'):
            lines.append('  deeper doublet point (ESTIMATE): %s' % r['doublet'])
        if 'M_fit' in r:
            lines.append('  S3: M_fit %s ; f_need %s ; f_used %s ; rel %s' % (r['M_fit'], r['f_need'], r['f_used'],
                                                                             r['rel']))
            lines.append('      vt used %s (moved %s) ; BR %s ; T_RH %s ; m_phi %s ; producer %s at z_p %s'
                         % (r['vt_used'], r['moved'], r['BR'], r['T_RH'], r['m_phi'], r['producer'], r['z_p']))
            ro = r.get('readouts') or {}
            if ro.get('N6_residual_by_vt'):
                lines.append('      N6 residual of f_3 by vt: %s' % {
                    k: (None if (q is None or 'rel' not in q) else round(q['rel'][2], 5))
                    for k, q in ro['N6_residual_by_vt'].items()})
            if ro.get('typeII'):
                t = ro['typeII']
                lines.append('      type II: engine coefficient %s (ratio to the frame\'s c_eff %s; band %s); at its vt: '
                             'fit %s admitted %s BR %s' % (t['c_eng'], t['ratio_to_c_eff'], t['c_band'], t['fit'],
                                                           t['admitted'], t['BR']))
            if ro.get('tuning'):
                lines.append('      cancellation factor %.2f ; K_i %s' % (ro['tuning']['factor'], ro['tuning']['K']))
    lines.append('')
    if word is None:
        lines.append('VERDICT: none (%s)' % why)
    else:
        sub = '' if d is None else ' (re-tuned %d)' % len(d['retuned'])
        inc = '' if d is None or not d['incomplete'] else ' INCOMPLETE'
        lines.append('VERDICT: %s%s%s' % (word, sub, inc))
        lines.append('  why: %s ; deciding candidate: %s' % (why, None if d is None else '%s (id %d)' % (d['role'],
                                                                                                        d['id'])))
        notrun = [r['role'] for r in rows if not r['run']]
        if notrun:
            lines.append('  candidates not run: %s' % notrun)
    txt = '\n'.join(lines) + '\n'
    print(txt)
    (C2.OUT / f'summary_run{run}_output.txt').write_text(txt, encoding='utf-8', newline='\n')
    C2.dump(outp, dict(prefix=h, candidates_file=fs[-1].name, rows=rows, verdict=word, why=why,
                       deciding=None if d is None else d['id']))


if __name__ == '__main__':
    main(int(sys.argv[1]))
