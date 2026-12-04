# E6 check: distribution of the lightest neutrino mass over the stored points of the leptogenesis/neutrino packages
# (Tests BAU, BAU-E, BAU-S, BAU-D, BAU-L, S-nu, S-nu-T).  Read-only on results/.  Run: py -3.11 e6_bau_family.py
import json, os, sys, statistics as st, collections

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.normpath(os.path.join(HERE, '..', '..', '..', 'results'))
R_THR = 6.0e-10 / 6.12e-10 if False else 0.980392          # bau_common.R_THR = ETA_FLOOR/ETA_OBS (record: 0.980392)
TUNE = 10.0                                                 # bau_common.TUNE


def passes(e):
    try:
        p = bool(e.get('accepted')) and e['R_lo'] >= R_THR and e['R_core_lo'] >= R_THR / 2 and not e['DL2']
        s = bool(e.get('hierarchical')) and e['Delta'] <= TUNE
        return p, p and s
    except (KeyError, TypeError):
        return None, None


def points(o, out):
    if isinstance(o, dict):
        if 'ml' in o and 'R_lo' in o and 'accepted' in o:
            out.append(o)
        for v in o.values():
            points(v, out)
    elif isinstance(o, list):
        for v in o:
            points(v, out)


def groups_of(fname):
    """yield (label, object) for each job of a stored file"""
    path = os.path.join(RES, fname)
    if fname.endswith('.jsonl'):
        with open(path) as fh:
            for line in fh:
                o = json.loads(line)
                lab = '|'.join(str(o.get(k)) for k in ('phase', 'stage', 'k', 'j', 'card', 'history') if k in o)
                yield lab, o
    else:
        d = json.load(open(path))
        for key in ('cards', 'jobs', 'e1', 'e2', 'v3', 'points', 'known'):
            c = d.get(key)
            if isinstance(c, dict):
                for k, v in c.items():
                    yield key + ':' + k, v
            elif c is not None:
                yield key, c


def stats(v):
    v = sorted(v)
    n = len(v)
    if n == 0:
        return '   n 0'
    f = lambda lo, hi: sum(1 for x in v if lo <= x <= hi) / n
    return ('   n %4d  min %9.4g  q25 %7.3g  med %7.3g  q75 %7.3g  max %6.3g meV | in 1.5-3.5: %5.1f %%  in 1.12-4.48: '
            '%5.1f %%  < 0.1: %5.1f %%  < 1: %5.1f %%' % (n, v[0], v[n // 4], st.median(v), v[(3 * n) // 4], v[-1],
                                                         100 * f(1.5, 3.5), 100 * f(1.12, 4.48), 100 * f(0, 0.1),
                                                         100 * f(0, 1.0)))


FILES = [('Test BAU (29 Sep)', 'bau_run.json'), ('Test BAU-E (29 Sep)', 'bau_edge_run.json'),
         ('Test BAU-S (30 Sep)', 'bau_sign_run.json'), ('Test BAU-D (30 Sep/11 Nov)', 'bau_delta_run.json'),
         ('Test BAU-L (30 Sep)', 'baul_run.json'), ('Test S-nu (13 Oct)', 'tsn_run_run1_checkpoint.jsonl'),
         ('Test S-nu-T (14 Oct)', 'tst_run_run1_checkpoint.jsonl')]

allNO = collections.defaultdict(list)
for name, fname in FILES:
    if not os.path.exists(os.path.join(RES, fname)):
        print('MISSING', fname)
        continue
    print('=' * 118)
    print(name, ' file results/' + fname)
    agg = collections.defaultdict(lambda: dict(p={}, s={}))
    per = collections.OrderedDict()
    for lab, obj in groups_of(fname):
        pts = []
        points(obj, pts)
        io = ('V4' in lab) or ('IO' in lab)
        hist = 'H1' if 'H1' in lab else ('H2' if 'H2' in lab else '--')
        typ = 'T0-I' if 'T0-I' in lab else 'T0-P/other'
        haar = 'Haar' in lab
        key = ('IO' if io else 'NO', hist, typ, 'Haar V_L' if haar else 'declared V_L')
        for e in pts:
            p, s = passes(e)
            if p is None:
                continue
            ident = (round(e['ml'], 12), round(e['R_lo'], 9), round(e.get('Delta', 0), 6))
            if p:
                agg[key]['p'][ident] = e
            if s:
                agg[key]['s'][ident] = e
                per.setdefault(lab, {})[ident] = e
    for key in sorted(agg):
        a = agg[key]
        if not a['p']:
            continue
        print(' %s %s %s %s' % key)
        print('  passing (accepted, eta_B reached)   ', stats([1e3 * e['ml'] for e in a['p'].values()]))
        print('  strict (also hierarchical, Delta<=10)', stats([1e3 * e['ml'] for e in a['s'].values()]))
        if a['s']:
            S = [1e3 * e['Sigma'] for e in a['s'].values()]
            B = [1e3 * e['mbb'] for e in a['s'].values()]
            D = [e['delta'] * 57.29577951 for e in a['s'].values()]
            print('      strict: Sigma %.1f-%.1f meV, m_bb %.2f-%.2f meV, delta %.0f-%.0f deg' %
                  (min(S), max(S), min(B), max(B), min(D), max(D)))
            lo = min(a['s'].values(), key=lambda e: e['ml'])
            print('      lowest strict: ml %.3f meV, Sigma %.2f meV, delta %.0f deg, s23^2 %.3f, Delta %.2f, R_lo %.2f' %
                  (1e3 * lo['ml'], 1e3 * lo['Sigma'], lo['delta'] * 57.29577951, lo['s23'], lo['Delta'], lo['R_lo']))
        if key[0] == 'NO' and key[2] != 'T0-I' and key[3] == 'declared V_L':
            allNO[name] += [1e3 * e['ml'] for e in a['s'].values()]
print('=' * 118)
print('NO, declared V_L, T0-P type cards, strict passes pooled over histories, by package:')
tot = []
for name, v in allNO.items():
    print(' %-28s' % name, stats(v))
    tot += v
print(' %-28s' % 'ALL (not independent)', stats(tot))
