"""Test WR: table, ASCII maps and the PNG from out/WR_*.json (descriptive; no label is decided here: labels are the
driver's). Usage: py -3.11 -B wr_summary.py [png] -> stdout (table + maps) and working/wr_table.txt, wr_map.png."""
import json, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
pts = {}
for f in sorted(OUT.glob('WR_*.json')):
    d = json.loads(f.read_text(encoding='utf-8'))
    pts[(round(d['pF'], 4), round(d['pS'], 4))] = d
c1 = OUT / 'CTRL_C1.json'
if c1.exists():
    d = json.loads(c1.read_text(encoding='utf-8'))
    st = d['margin']['standing']; o = d['order']
    pts[(0.3, 0.9)] = dict(name='H_b', pF=0.3, pS=0.9, label='WORKS-STANDING', Mh_dK1=d['record']['Mh_dK1'],
                           k=1.1442055449879422, dMh_vs_Hb=0.0, standing=st, tags=['control'],
                           order=dict(lowest_nonD5=o['lowest_nonD5'], n_run=o['n_run']), flags={})
full = {}
for f in OUT.glob('WRFULL_*.json'):
    d = json.loads(f.read_text(encoding='utf-8')); full[d['name']] = d
SYM = {'WORKS-STANDING': '#', 'WORKS-FLAGS': '+', 'FAILS-OR': 'o', 'NO-FIT': 'x', 'ERROR': 'E'}


def sym(d):
    lb = d.get('label', '?')
    if lb in SYM:
        return SYM[lb]
    if lb.startswith('FAILS-'):
        r = lb[6:].split('+')
        if 'N3' in r:
            return 'h' if (d.get('Mh_dK1') or 0) > 125 else 'l'
        if 'N1' in r:
            return 'k'
        return 'f'
    return '?'


def extra(d):
    """descriptive: the row's own margin, the V-margin over the usable variants, N3R over the usable variants."""
    m = d.get('margin') or {}
    if not m or 'scale' not in m:
        return ''
    row = [q['Mh_B_mu'] for q in m['scale']]
    rm = min(min(x - 122.2, 128.2 - x) for x in row)
    V = m['V']; vm = []
    for nm_ in ('V0', 'V1', 'V2', 'V3'):
        e = V.get(nm_) or {}
        if e.get('Mh') is not None and e.get('usable'):
            vm.append(min(e['Mh'] - 123.2, 127.2 - e['Mh']))
    for nm_ in ('V4', 'V5', 'V6', 'V7'):
        e = V.get(nm_) or {}
        if e.get('Mh') is not None:
            vm.append(min(e['Mh'] - 122.2, 128.2 - e['Mh']))
    uo = m.get('N3R_usable_only') or {}
    unus = [k for k in ('V2', 'V3') if not (V.get(k) or {}).get('usable')]
    return (f" row {min(row):.2f}-{max(row):.2f} (margin {rm:+.3f}); V-usable margin {min(vm):+.3f}; N3R usable-only "
            f"{bool(uo.get('inner') and uo.get('outer'))}" + (f"; unusable {','.join(unus)}" if unus else ''))


lines = []
hdr = (f"{'point':13s} {'pF':>6s} {'pS':>6s} {'label':26s} {'M_h(dK1)':>9s} {'dM_h':>6s} {'MWR/mR':>7s} {'t84':>7s} "
       f"{'margin':>7s} {'at':>10s} {'ORDER gap':>9s} {'(iv)':>8s} tags")
lines.append(hdr)
for key in sorted(pts):
    d = pts[key]; st = d.get('standing') or {}; o = d.get('order') or {}; ln = (o.get('lowest_nonD5') or {})
    t84 = (d.get('boundary') or {}).get('t84')
    lines.append(f"{d['name']:13s} {key[0]:6.3f} {key[1]:6.3f} {d.get('label', '?'):26s} "
                 f"{(d.get('Mh_dK1') or float('nan')):9.3f} {(d.get('dMh_vs_Hb') if d.get('dMh_vs_Hb') is not None else float('nan')):+6.2f} "
                 f"{(d.get('k') or float('nan')):7.4f} {(t84 if t84 is not None else float('nan')):7.4f} "
                 f"{(st.get('margin') if st.get('margin') is not None else float('nan')):+7.3f} {str(st.get('margin_at', ''))[:10]:>10s} "
                 f"{(ln.get('gap') if ln.get('gap') is not None else float('nan')):9.2e} "
                 f"{(d.get('iv') if d.get('iv') is not None else float('nan')):+8.4f} "
                 f"{' '.join(str(t) for t in d.get('tags', []) if t not in ('phase1', 'phase2', 'phase3'))}"
                 + (f" [full ORDER {full[d['name']]['n_rows']}: OR {full[d['name']]['OR_full']}]" if d['name'] in full else ''))
    ex = extra(d)
    if ex:
        lines.append('    ' + ex)
pFs = sorted({k[0] for k in pts}); pSs = sorted({k[1] for k in pts})
lines.append('')
lines.append('MAP (rows pS, columns pF). # WORKS-STANDING, + WORKS-FLAGS, o FAILS-OR, h/l N3 fails (M_h high/low), k N1 fails,')
lines.append('    f another flag fails, x NO-FIT, E error, . not run')
lines.append('pS \\ pF ' + ' '.join((f'{x:.3f}'[1:] if x < 1 else f'{x:.2f}') for x in pFs))
for pS in reversed(pSs):
    lines.append(f'{pS:6.3f}   ' + ' '.join(f'  {sym(pts[(pF, pS)]) if (pF, pS) in pts else "."} ' for pF in pFs))
txt = '\n'.join(lines)
print(txt)
(HERE / 'wr_table.txt').write_text(txt + '\n', encoding='utf-8', newline='\n')

if len(sys.argv) > 1 and sys.argv[1] == 'png':
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    col = {'#': '#1b7837', '+': '#a6dba0', 'o': '#762a83', 'h': '#d6604d', 'l': '#4393c3', 'k': '#f4a582',
           'f': '#999999', 'x': '#000000', 'E': '#ff00ff', '?': '#ff00ff'}
    lab = {'#': 'works (flags + standing)', '+': 'works (flags only)', 'o': 'ORDER fails', 'h': 'M_h above window',
           'l': 'M_h below window', 'k': 'M_WR out of band', 'f': 'other flag fails', 'x': 'no fit', 'E': 'error'}
    fig, ax = plt.subplots(figsize=(7.5, 6))
    used = set()
    for (pF, pS), d in pts.items():
        s = sym(d)
        ax.scatter(pF, pS, s=70 if s in '#+' else 40, c=col.get(s, '#ff00ff'), marker='s' if s in '#+' else 'o',
                   edgecolors='k', linewidths=0.4, label=lab.get(s) if s not in used else None, zorder=3)
        used.add(s)
        if 'named' in d.get('tags', []) or d.get('name') == 'H_b':
            ax.annotate(d['name'] if d.get('name') == 'H_b' else '', (pF, pS), fontsize=7)
            ax.scatter(pF, pS, s=160, facecolors='none', edgecolors='k', linewidths=1.0, zorder=4)
    ax.add_patch(plt.Rectangle((0.2, 0.7), 0.22, 0.7, fill=False, ls='--', ec='0.4', lw=1, zorder=2))
    ax.text(0.2, 1.41, "one-at-a-time flag band (K1)", fontsize=7, color='0.3')
    ax.set_xlabel('pF / lambda_N'); ax.set_ylabel('pS / lambda_N')
    ax.set_title('Test WR: the benchmark H_b over (pF, pS), mixing held (Rule S)', fontsize=9)
    ax.legend(fontsize=7, loc='upper right'); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(HERE / 'wr_map.png', dpi=130)
    print('wr_map.png written')
