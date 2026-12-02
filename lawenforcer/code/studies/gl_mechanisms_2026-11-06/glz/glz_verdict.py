"""GL-Z verdicts: the frozen rules of working/GLZ_PROTOCOL.txt s.4 applied to glz_run_{REF,LAD,RD}_w*.jsonl and
glz_flat_w*.jsonl. Prints the tables and writes glz_verdict_output.json."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glz_lib as Z
H = Z.assert_frozen()
ORDER = {'MEETS': 4, 'MARGINAL': 3, 'MISS-BELOW': 2, 'MISS-ABOVE': 2, 'NO-WINDOW': 0}


def load(pattern):
    out = []
    for f in sorted(HERE.glob(pattern)):
        for l in open(f, encoding='utf-8'):
            r = json.loads(l)
            assert r['protocol_sha256'] == H, f
            out.append(r)
    return out


REF = load('glz_run_REF_w*.jsonl'); LAD = load('glz_run_LAD_w*.jsonl') + load('glz_run_L20_w*.jsonl')   # D3b
RD = load('glz_run_RD_w*.jsonl')
FLAT = load('glz_flat_w*.jsonl')
print(f'protocol {H}\nrecords: REF {len(REF)}, LAD {len(LAD)}, RD {len(RD)}, flat {len(FLAT)}\n')


def sid(r):
    return (r['variant'], r['pattern'], r['fit'], tuple(round(x, 12) for x in r['ratios']))


def best(words):
    return max(words, key=lambda w: ORDER.get(w, 0)) if words else 'NO-WINDOW'


def fmt_w(ws):
    return '[' + ', '.join(f"{w['L_lo']:.4e}-{w['L_hi']:.4e} ({w['lo_by']}/{w['hi_by']})" for w in ws) + ']' if ws else 'none'


def status_ranges(r):
    """contiguous Lambda_b ranges of each grid status."""
    out = []; cur = None
    for g, s in zip(r['grid'], r['status']):
        if cur and cur[0] == s:
            cur[2] = g['Lb']
        else:
            if cur:
                out.append(tuple(cur))
            cur = [s, g['Lb'], g['Lb']]
    if cur:
        out.append(tuple(cur))
    return out


def near(r, Lb):
    return min(r['grid'], key=lambda g: abs(math.log(g['Lb'] / Lb)))


def z1(r):
    if r['variant'] != 'ZA':
        return 'n/a', None
    notraj = [g['Lb'] for g in r['grid'] if not g['traj_ok']]        # BLOWS-UP-FIRST at that Lambda_b (M-1)
    if r['windows']['W1']:
        pts = r['window_points']
        bad = [p['Lb'] for p in pts if not (p.get('traj_ok') and p.get('consistent'))]
    else:                                                             # s.4: every grid point with a trajectory
        bad = [g['Lb'] for g in r['grid'] if g['traj_ok'] and not g.get('consistent')]
    info = dict(bad=(min(bad), max(bad), len(bad)) if bad else None,
                no_trajectory=(min(notraj), max(notraj), len(notraj)) if notraj else None)
    return ('CONSISTENT' if not bad else 'BLOWS-UP-FIRST'), info


def z3(r):
    if not r['windows']['W1']:
        return 'NOT-EVALUATED', []
    fl = [x for x in FLAT if x['key'] == r['key']]
    if not fl:
        return 'NOT-CHECKED', []
    v = [bool(x.get('flat_first')) for x in fl]
    return ('D5-FIRST' if all(v) else ('LOST' if not any(v) else 'MIXED')), fl


def z5(r):
    if r['variant'] != 'ZF':
        return None, None
    if r['window_points']:
        v = [bool(p['top']['exact']) for p in r['window_points'] if p.get('traj_ok')]
        suffix = ''
    else:
        v = []
        for g in r['grid']:
            if g['traj_ok'] and g['Lb'] >= 1e15:
                v.append(bool(Z.top_reach(g['y3_mR'], g['s3_mR'])['exact']))
        suffix = '-ON-GRID'
    if not v:
        return 'NO-POINTS', None
    w = 'TOP-ALLOWED' if all(v) else ('TOP-EXCLUDED' if not any(v) else 'TOP-MIXED')
    return w + suffix, (sum(v), len(v))


def words_of(r):
    return dict(W1_exists=bool(r['windows']['W1']), ext_exists=bool(r['windows']['ext']), W1_best=best(r['words']['W1']))


def edges(r):
    return [(w['L_lo'], w['L_hi']) for c in ('W1', 'ext') for w in r['windows'][c]]


def same_edges(a, b, tol):
    ea, eb = edges(a), edges(b)
    if len(ea) != len(eb):
        return False
    return all(abs(x[0] / y[0] - 1) <= tol and abs(x[1] / y[1] - 1) <= tol for x, y in zip(ea, eb))


# ------------------------------------------------------------------ per start at the reference
res = dict(protocol_sha256=H, starts={}, ladders={}, readings={})
print('=' * 118 + '\nREFERENCE (lambda_N 1e4, F_UV 100)\n' + '=' * 118)
for r in sorted(REF, key=lambda r: (r['variant'], r['pattern'], str(r['fit']))):
    k = f"{r['variant']} {r['pattern']} {r['fit']}"
    c1, c1info = z1(r); c3, fl = z3(r); c5, c5info = z5(r)
    sr = status_ranges(r)
    fm = [(g['Lb'], g['f_mR'][2]) for g in r['grid'] if g['traj_ok']]
    sel = {f'{L:.1e}': near(r, L) for L in (1e15, 2e15, 5e15, 1e16, 1e17, 2.4e18)}
    print(f"\n{k}: Z-1 {c1} {c1info if c1info else ''}")
    print(f"   status ranges: " + '; '.join(f'{s} {a:.3e}-{b:.3e}' for s, a, b in sr))
    print(f"   W1 windows {fmt_w(r['windows']['W1'])} -> {r['words']['W1']}; ext {fmt_w(r['windows']['ext'])} -> "
          f"{r['words']['ext']}; 2 mu* {fmt_w(r['windows']['mu2'])}")
    print(f"   Z-3 {c3}; Z-5 {c5} {c5info if c5info else ''}")
    for L, g in sel.items():
        gw = g.get('gw', {})
        extra = ''
        if gw.get('runaway') or not gw.get('down_ok', True):
            extra = f"stop at {gw.get('mu_stop', float('nan')) / g['Lb']:.4f} Lambda_b (by {gw.get('runaway_by')}), " \
                    f"elements {gw.get('stop_elements')}"
        elif gw.get('w1'):
            extra = f"mu* {gw['mustar']:.3e}, B {gw['B']:.4e}, M_WR/m_R {gw['MWR'] / Z.MR:.4f}"
        elif gw.get('MWR_ext') is not None:
            extra = f"ext M_WR/m_R {gw['MWR_ext'] / Z.MR:.4f}, B(m_R) {gw.get('B_mR'):.4e}"
        elif 'B_mR' in gw:
            extra = f"no value: lam_D5(m_R) {gw.get('lam_end'):.4e}, B(m_R) {gw.get('B_mR'):.4e}"
        fp = gw.get('first_neg_probe')
        print(f"   Lb {g['Lb']:.3e}: f(m_R) {[round(x, 4) for x in g['f_mR']] if g['traj_ok'] else None}, "
              f"y3 {g.get('y3_mR', float('nan')):.4f}, s3 {g.get('s3_mR', float('nan')):.4f}; {extra}; first neg probe "
              f"{(fp['probes'][:3], round(fp['mu'] / g['Lb'], 4)) if fp else None}")
    res['starts'][k] = dict(Z1=c1, Z1_info=c1info, Z2=dict(W1=r['windows']['W1'], ext=r['windows']['ext'],
                                                          mu2=r['windows']['mu2']),
                            Z3=c3, Z3_points=[{kk: x.get(kk) for kk in ('where', 'Lb', 'flat_first', 'method', 'minV')}
                                              for x in fl],
                            Z4=best(r['words']['W1']), Z4_words=r['words'], Z5=c5, Z5_info=c5info, status_ranges=sr,
                            f3_mR_grid=fm, window_points=r['window_points'])

# ------------------------------------------------------------------ ladders (Z-6)
print('\n' + '=' * 118 + '\nZ-6 LADDERS (primary cases)\n' + '=' * 118)
allrec = REF + LAD
conv_words = {}
for prim in [('ZA', 'D', 'F:0.5'), ('ZA', 'S', 'F:0.5'), ('ZF', 'S', None)]:
    rs = [r for r in allrec if (r['variant'], r['pattern'], r['fit']) == prim]
    tab = {(r['lN'], r['F_UV']): r for r in rs}
    print(f'\n{prim}:')
    for (lN, F), r in sorted(tab.items(), key=lambda x: (x[0][0], x[0][1])):
        st = r['status']; summ = {s: st.count(s) for s in sorted(set(st))}
        print(f"   lambda_N {lN:8.0e} F_UV {F:8.4g}: {summ}; W1 {fmt_w(r['windows']['W1'])} {r['words']['W1']}; "
              f"ext {fmt_w(r['windows']['ext'])}")
    need_F = [(1e4, 40.0), (1e4, 100.0), (1e4, 400.0)]
    need_L = [(1e4, 100.0), (1e5, 100.0), (1e6, 100.0), (1e7, 100.0)]
    have = all(x in tab for x in need_F + need_L)
    if not have:
        conv_words[prim] = 'INCOMPLETE'
        print('   Z-6: INCOMPLETE (missing ladder points)')
        continue
    seq = [tab[x] for x in need_F] + [tab[x] for x in need_L]
    w0 = words_of(seq[0])
    wsame = all(words_of(x) == w0 for x in seq)
    ssame = all(x['status'] == seq[0]['status'] for x in seq)
    esame = all(same_edges(seq[0], x, 0.02) for x in seq)
    word = 'UNSTABLE' if not wsame else ('CONVERGED' if (ssame and esame) else 'SLOW')
    a, b = tab.get((1e7, 100.0)), tab.get((1e4, 1000.0))
    comm = None
    if a and b:
        comm = 'COMMUTE' if (words_of(a) == words_of(b) and same_edges(a, b, 0.05)) else 'ORDER-DEPENDENT'
    small = {F: words_of(tab[(1e4, F)]) for (lN, F) in sorted(tab) if lN == 1e4 and F < 40.0}
    conv_words[prim] = word
    print(f"   Z-6: {word} (words same {wsame}, statuses same {ssame}, edges within 2 % {esame}); order of limits {comm}")
    print(f"   small-F_UV readings: {small}")
    res['ladders'][str(prim)] = dict(word=word, words_same=wsame, status_same=ssame, edges_same=esame, order=comm,
                                     small=small, table={f'{lN:g}|{F:.6g}': dict(status=r['status'],
                                                                                  windows=r['windows'],
                                                                                  words=r['words'])
                                                         for (lN, F), r in tab.items()})

# ------------------------------------------------------------------ readings (RD)
print('\n' + '=' * 118 + '\nREADINGS (RD)\n' + '=' * 118)
for r in RD:
    st = r['status']; summ = {s: st.count(s) for s in sorted(set(st))}
    c5, c5i = z5(r)
    print(f"{r['name']} F_UV {r['F_UV']:.4g} ratios {r['ratios']}: {summ}; W1 {fmt_w(r['windows']['W1'])} {r['words']['W1']}; "
          f"ext {fmt_w(r['windows']['ext'])}; Z-5 {c5} {c5i}")
    res['readings'][r['key']] = dict(status=st, windows=r['windows'], words=r['words'], Z5=c5)
    g = near(r, 1e16)
    if g['traj_ok']:
        print(f"   at {g['Lb']:.3e}: f3 {g['f_mR'][2]:.4f}, y3 {g['y3_mR']:.4f}, s3 {g['s3_mR']:.4f}")

# ------------------------------------------------------------------ overall
print('\n' + '=' * 118 + '\nOVERALL (frozen rules s.4)\n' + '=' * 118)
prim_of = {}
for k, v in res['starts'].items():
    var, pat, fit = k.split(' ', 2)
    prim_of[k] = (var, pat, 'F:0.5' if var == 'ZA' else None)
wins = []
for k, v in res['starts'].items():
    cw = conv_words.get(prim_of[k], 'INCOMPLETE')
    ok = cw in ('CONVERGED', 'SLOW') and v['Z4'] == 'MEETS' and v['Z3'] == 'D5-FIRST'
    if k.startswith('ZA'):
        ok = ok and v['Z1'] == 'CONSISTENT'
    else:
        ok = ok and str(v['Z5']).startswith('TOP-ALLOWED') and not str(v['Z5']).endswith('-ON-GRID')
    if ok:
        wins.append(k)
overall = 'COINCIDENCE-WITHOUT-TUNING' if wins else 'NO-COINCIDENCE'
first_fail = {}
for k, v in res['starts'].items():
    if prim_of[k] != (k.split(' ')[0], k.split(' ')[1], 'F:0.5' if k.startswith('ZA') else None):
        continue
    if k.startswith('ZA') and k.split(' ', 2)[2] != 'F:0.5':
        continue
    cw = conv_words.get(prim_of[k], 'INCOMPLETE')
    if k.startswith('ZA') and v['Z1'] != 'CONSISTENT':
        ff = '(1) trajectory / CONSISTENT'
    elif cw not in ('CONVERGED', 'SLOW'):
        ff = f'(2) the start converges (Z-6 {cw})'
    elif not v['Z2']['W1']:
        ff = '(3) a W1 window at the reference'
    elif v['Z3'] != 'D5-FIRST':
        ff = f"(4) D5-FIRST ({v['Z3']})"
    elif v['Z4'] != 'MEETS':
        ff = f"(5) MEETS R ({v['Z4']})"
    elif k.startswith('ZF') and not str(v['Z5']).startswith('TOP-ALLOWED'):
        ff = f"(6) TOP-ALLOWED ({v['Z5']})"
    else:
        ff = 'none'
    first_fail[k] = ff
meets_mu = [k for k, v in res['starts'].items() if v['Z4'] == 'MEETS' and conv_words.get(prim_of[k]) in ('CONVERGED', 'SLOW')]
meets_both = [k for k in meets_mu if 'MEETS' in res['starts'][k]['Z4_words']['mu2']]
meets_ladder = [r['key'] for r in LAD + RD if 'MEETS' in r['words']['W1']]
glm_word = 'COINCIDENCE-HOLDS' if meets_both else ('PARTIAL' if (meets_mu or meets_ladder) else 'COINCIDENCE-FAILS')
print(f'Overall: {overall}' + (f' ({wins})' if wins else ''))
for k, ff in first_fail.items():
    print(f'   {k}: first condition that fails: {ff}')
print(f"GL-M's word at P_A: {glm_word}; MEETS at mu* (converged starts) {meets_mu}; MEETS in ladder/readings {meets_ladder}")
res.update(overall=overall, wins=wins, first_fail=first_fail, glm_word=glm_word, convergence=conv_words,
           meets_ladder=meets_ladder)
json.dump(Z.jclean(res), open(HERE / 'glz_verdict_output.json', 'w', encoding='utf-8'), indent=1)
print('\nwritten glz_verdict_output.json')
