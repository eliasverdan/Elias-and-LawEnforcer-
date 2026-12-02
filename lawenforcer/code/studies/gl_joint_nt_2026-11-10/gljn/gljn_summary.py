"""Test GL-JN: post-hoc read-out (written after the freeze, before any S2 or S3 output existed; it decides nothing:
it reads out/S1_candidates_run1.json, out/S2_c*_*.json and out/S3_c*_*.json, prints the tables of the report and
applies the frozen rule of protocol s.4 mechanically). Standard library only.
Usage: python gljn_summary.py [RUN]  ->  out/summary_run<RUN>_output.txt, out/summary_run<RUN>.json"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
import gljn_common as CM

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
OUT = CM.OUT
lines = []


def say(s=''):
    print(s); lines.append(s)


def load(name):
    p = OUT / name
    return json.loads(p.read_text(encoding='utf-8')) if p.exists() else None


def g(d, *ks, default=None):
    for k in ks:
        if d is None:
            return default
        d = d.get(k) if isinstance(d, dict) else None
    return default if d is None else d


def fmt(x, f='%.6g'):
    if x is None:
        return 'None'
    if isinstance(x, (list, tuple)):
        return '(' + ', '.join(fmt(v, f) for v in x) + ')'
    if isinstance(x, bool):
        return str(x)
    try:
        return f % x
    except Exception:
        return str(x)


def describe(tag, eng, s3):
    """one (candidate, tag) block; returns the flag dict."""
    fin = eng.get('final', {})
    o = fin.get('order') or {}; d = fin.get('dk1') or {}; ivf = fin.get('iv_full') or {}; m = fin.get('majorana') or {}
    lv = fin.get('L_levels') or {}; yk = fin.get('yuk') or {}; t2 = g(fin, 'typeII', 'at_mR') or {}
    st = eng.get('strict', {})
    say('  [%s] couplings at m_R %s ; Lambda_b %s ; re-tuned %s' % (tag, fmt(eng.get('f_in'), '%.6g'),
                                                                fmt(fin.get('Lb'), '%.6e'), eng.get('retuned')))
    say('     strict (nothing touched): adm %s, GW %s, k %s, band %s, S3 %s, RG %s, dy %s, ds %s, M_h %s (dK1 %s)'
        % (st.get('adm'), st.get('conv'), fmt(st.get('MWR_over_mR'), '%.6f'), st.get('N1'), st.get('N3_selfcons'),
           fmt(g(st, 'yuk', 'RG'), '%+.3e'), fmt(g(st, 'yuk', 'dy'), '%+.3e'), fmt(g(st, 'yuk', 'ds'), '%+.3e'),
           fmt(st.get('Mh'), '%.3f'), fmt(st.get('Mh_dK1'), '%.3f')))
    if 'solve' in eng:
        say('     amplitude solve: %s' % json.dumps(eng['solve']))
    if 'S2b' in eng:
        sb = eng['S2b']
        say('     S2b: success %s, exhausted %s, sAF trials %s' % (sb.get('success'), sb.get('exhausted'),
            [(round(t['sAF'], 5), None if t.get('Mh_dK1') is None else round(t['Mh_dK1'], 2), t.get('fail'))
             for t in sb.get('sAF_trials', [])]))
        for e in sb.get('b84', []):
            say('          b84 x %s: trials %s' % (e['t84'], [(round(t['sAF'], 5), None if t.get('Mh_dK1') is None
                                                            else round(t['Mh_dK1'], 2), t.get('fail'))
                                                           for t in e['sAF_trials']]))
    if not fin.get('adm'):
        say('     final: INADMISSIBLE (up-run or runaway)')
    else:
        say('     final: GW %s, k = M_WR/m_R %s, v %s, B %s' % (fin.get('conv'), fmt(fin.get('MWR_over_mR'), '%.6f'),
            fmt(g(fin, 'base', 'GW', 'v'), '%.6e'), fmt(g(fin, 'base', 'GW', 'B'), '%.5e')))
        say('       N1 %s | N2 %s: ORDER isD5 %s minV %s (starts %s), Lh_min %s; local minimum %s (kick min %s, all D5 %s, '
            'spherical Hessian min %s)' % (fin.get('N1'), fin.get('N2'), o.get('isD5'), fmt(o.get('minV'), '%+.3e'),
                                           o.get('nstarts'), fmt(g(fin, 'base', 'Lh_min'), '%.5f'), o.get('local_min'),
                                           fmt(o.get('kick_min'), '%+.3e'), o.get('kick_all_D5'),
                                           fmt(o.get('sph_hess_min'), '%+.5f')))
        if o and not o.get('isD5'):
            say('         lowest direction found: %s' % json.dumps(o.get('info')))
        say('       N3 %s: S3 %s (RG %s), M_h %s, with dK1 %s (dK1/K %s), lambda(m_R) %s -> %s, long-lived %s | y %s s %s '
            'tan b %s |E| %s a %s' % (fin.get('N3'), fin.get('N3_selfcons'), fmt(yk.get('RG'), '%+.2e'),
                                      fmt(fin.get('Mh'), '%.3f'), fmt(fin.get('Mh_dK1'), '%.3f'),
                                      fmt(d.get('dK1_over_K'), '%+.4f'), fmt(g(fin, 'base', 'match', 'lam_mR'), '%+.6f'),
                                      fmt(d.get('lam_dK1'), '%+.6f'), d.get('long_lived'), fmt(fin.get('y'), '%.6f'),
                                      fmt(fin.get('s'), '%.6f'), fmt(yk.get('tb'), '%.4f'), fmt(yk.get('Enorm'), '%.5f'),
                                      fmt(g(eng, 'final_boundary', 'a'), '%.6f')))
        say('       N4 %s: (iv) CW with the coloured holomorphic block %s (GL-HS\'s %s)'
            % (fin.get('N4'), fmt(ivf.get('CW'), '%+.5f'), fmt(g(fin, 'base', 'iv', 'Delta_iv_CW'), '%+.5f')))
        say('       heavy masses (engine) %s GeV, f(mu_e) %s ; Delta_L levels M/M_WR %s ; type-II coefficient / leading '
            'log %s ; light state\'s nu Dirac coupling %s (top %s)'
            % (fmt(m.get('M'), '%.4e'), fmt(m.get('f_mu_e'), '%.6g'),
               [(round(a, 4), n) for a, n in lv.get('M_over_MWR', [])], fmt(t2.get('ratio'), '%.3f'),
               fmt(yk.get('ynu_light'), '%.5f'), fmt(yk.get('yt_light'), '%.5f')))
    fl = dict(N1=bool(fin.get('N1')), N2=bool(fin.get('N2')), N3=bool(fin.get('N3')), N4=bool(fin.get('N4')), N5=None,
              N6=None, exhausted=bool(g(eng, 'S2b', 'exhausted', default=False)))
    if s3 is None:
        say('     S3: not run')
    elif s3.get('frame') is None:
        say('     S3: %s' % s3.get('note'))
        fl.update(N5=False, N6=False)
    else:
        r1 = s3.get('fixed_vt') or {}; mv = s3.get('moved_vt'); b = s3.get('best') or {}
        say('     S3 in the candidate\'s frame (M_Delta %s M_WR): fixed vt: fit %s, admitted %s%s' % (
            fmt(g(s3, 'frame_engine', 'md_over_MWR'), '%.4f'), r1.get('fit'), r1.get('admitted'),
            '' if mv is None else ' ; vt moved to %s: fit %s, admitted %s' % (fmt(mv.get('vt'), '%.3e'), mv.get('fit'),
                                                                               mv.get('admitted'))))
        say('       N5 %s: BR %s, producer N_%s, z_p %s, T_RH %s, m_phi %s, K_p %s ; fit masses %s'
            % (s3.get('N5'), fmt(b.get('BR_adm'), '%.4e'), '?' if b.get('p') is None else b['p'] + 1,
               fmt(b.get('z_p'), '%g'), fmt(b.get('T_RH'), '%.3e'), fmt(b.get('m_phi'), '%.3e'), fmt(b.get('K_p'), '%.3g'),
               fmt(s3.get('M_fit'), '%.4e')))
        say('       N6 %s: f_need %s, f_used %s, relative %s, each %s'
            % (s3.get('N6'), fmt(s3.get('f_need'), '%.6g'), fmt(s3.get('f_used'), '%.6g'), fmt(s3.get('rel'), '%+.4f'),
               s3.get('N6_each')))
        used = mv if mv is not None else r1
        say('       |f| in the Dirac basis (ESTIMATE of the misalignment): 33 entry %s against f_3 %s'
            % (fmt(used.get('f33_dirac_basis'), '%.6f'), fmt((s3.get('f_need') or [None] * 3)[2], '%.6f')))
        fl.update(N5=bool(s3.get('N5')), N6=bool(s3.get('N6')))
    return fl


def outcome(fl):
    for k in ('N1', 'N2', 'N3', 'N4', 'N5', 'N6'):
        if not fl.get(k):
            return k
    return 'JOINT'


cs = load('S1_candidates_run1.json')
res = dict(candidates=[])
if cs is None:
    say('no S1 candidates file')
else:
    say('GL-JN summary run %d %s (frozen prefix %s)' % (run, CM.utc(), CM.prefix_hash()[0]))
    say('S1: K0 fits %s ; H3 candidates %s ; admitted fits %d ; distinct points %d ; candidates %d'
        % (cs['n_k0_fits'], cs['n_h3_candidates'], len(cs['admitted']), len(cs['distinct']), len(cs['candidates'])))
    order = {'N1': 0, 'N2': 1, 'N3': 2, 'N4': 3, 'N5': 4, 'N6': 5, 'JOINT': 6}
    for c in cs['candidates']:
        say('')
        say('C%d [%s] %s: M (%.4e, %.4e, %.4e) GeV ; f at v_A (%.3e, %.6f, %.6f) ; BR %.4e ; T_RH %.3e ; m_phi %.3e ; '
            'm_1 %.3e eV' % (c['id'], '; '.join(c['why']), c['ang'], *c['M'], *c['f'], c['BR'], c['T_RH'], c['m_phi'],
                             c['ml']))
        last = None; fl = None; ret = []
        for tag in ('it0', 'it1', 'it2'):
            eng = load('S2_c%d_%s.json' % (c['id'], tag))
            if eng is None:
                break
            s3 = load('S3_c%d_%s.json' % (c['id'], tag))
            fl = describe(tag, eng, s3); last = tag; ret = eng.get('retuned', [])
        e1 = load('S2_c%d_e1.json' % c['id'])
        fe = None
        if e1 is not None:
            say('  READING E1 (Lambda_b re-tuned as well; not a verdict): rounds %s' % json.dumps(e1.get('rounds')))
            fe = describe('e1', e1, load('S3_c%d_e1.json' % c['id']))
            say('  E1 outcome for C%d: %s (re-tuned %s)' % (c['id'], outcome(fe), e1.get('retuned')))
        if fl is None:
            say('  no S2 output')
            continue
        oc = outcome(fl)
        say('  => C%d at %s: %s ; first failure / outcome: %s ; re-tuned set %s (n = %d; %d without the amplitude)%s'
            % (c['id'], last, {k: fl[k] for k in ('N1', 'N2', 'N3', 'N4', 'N5', 'N6')}, oc, ret, len(ret),
               len([x for x in ret if x != 'a']), ' ; S2b budget EXHAUSTED' if fl['exhausted'] else ''))
        res['candidates'].append(dict(id=c['id'], last=last, flags=fl, outcome=oc, retuned=ret, BR=c['BR'],
                                      e1=None if fe is None else dict(flags=fe, outcome=outcome(fe),
                                                                      retuned=e1.get('retuned'))))
    if not cs['candidates']:
        word = 'GL-JN-NEUTRINO (S1 has no admitted fit in A\'s frame)'
    elif not res['candidates']:
        word = None
    else:
        best = max(res['candidates'], key=lambda q: (order[q['outcome']], -len(q['retuned']), -q['BR']))
        oc = best['outcome']
        word = {'N1': 'GL-JN-NOWINDOW', 'N2': 'GL-JN-ORDER', 'N3': 'GL-JN-HIGGS', 'N4': 'GL-JN-HIGGS ((iv) sign)',
                'N5': 'GL-JN-NEUTRINO', 'N6': 'GL-JN-NEUTRINO', 'JOINT': 'GL-JN-JOINT'}[oc]
        if oc == 'JOINT':
            word += ' (as is)' if not best['retuned'] else ' (re-tuned %d)' % len(best['retuned'])
        if best['flags']['exhausted']:
            word += ' INCOMPLETE'
        res['best'] = best['id']
        say('')
        say('RULE OF s.4: the best candidate is C%d (stopped at %s) -> %s' % (best['id'], oc, word))
        say('  outcomes: %s' % {('C%d' % q['id']): q['outcome'] for q in res['candidates']})
    res['word'] = word
(OUT / ('summary_run%d_output.txt' % run)).write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
(OUT / ('summary_run%d.json' % run)).write_text(json.dumps(CM.clean(res), indent=1), encoding='utf-8', newline='\n')
