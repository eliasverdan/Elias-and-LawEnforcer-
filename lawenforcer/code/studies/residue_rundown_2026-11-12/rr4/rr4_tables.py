"""rr4_tables.py - tables from the scan outputs of rr4_scan.py. Usage: python -B rr4_tables.py <jsonl> [<jsonl> ...]"""
import sys, json
import numpy as np

ABB = {'D5': 'D5', 'CB': 'CB', 'KB': 'KB', 'KB-real': 'KBr', 'rank-2': 'r2', 'rank-2-real': 'r2r', 'LK': 'LK'}


def robust(r):
    """the frozen rule (protocol s.4): the pool's best non-D5 direction crosses later than D5 by more than 10 % of
    t_c, or not at all. (The scan's own flag robust_10pct is the weaker local-minimum test of deviation D5.)"""
    if not r['first']['isD5']:
        return False
    tn = r['t_nonD5_pool']
    if not r['crossing']:
        return bool(r.get('robust_10pct'))
    return tn is None or (r['t_c'] > 0 and (tn - r['t_c']) / r['t_c'] > 0.10)


def broke(r):
    """the flow ended (a coupling beyond 30) before any crossing and before L: no first direction is defined."""
    return (not r['crossing']) and r['t_end'] < r['L'] - 1e-9


def nearpole(r):
    """the crossing sits within 15 % (in t) of the point where the flow ends: it is driven by the runaway."""
    return r['crossing'] and r['t_end'] < r['L'] - 1e-9 and r['t_c'] > 0 and (r['t_end'] - r['t_c']) < 0.15 * r['t_c']


def label(r):
    return label0(r) + ('!' if nearpole(r) else '')


def label0(r):
    fr = r['first']
    if broke(r):
        return 'brk'
    if fr['isD5']:
        return 'D5*' if robust(r) else 'D5'
    if fr['nearest_dist'] < 1e-3:
        return ABB[fr['nearest_named']]
    return 'o%d' % fr['stab'] if fr['VD'] > 1e-6 else 'z%d' % fr['stab']


def load(path):
    rows = [json.loads(l) for l in open(path).read().splitlines()]
    return rows[0], rows[1:]


def key(p):
    return (p['fg'], p['nf'], p['Y'], p['w20'], p['g2'], p.get('Ms', 5e17), p.get('sign', 1))


for path in sys.argv[1:]:
    head, rows = load(path)
    print('=' * 110)
    print(f"{path}: grid {head['grid']}, {len(rows)} of {head['npoints']} points; fit residuals (worst) "
          + ', '.join(f"{k} {max(v.values()):.1e}" for k, v in head['setup_residuals'].items()))
    err = [r for r in rows if 'error' in r]
    print(f'errors: {len(err)}' + ''.join('\n   ' + json.dumps(r['p']) + ' ' + r['error'] for r in err))
    rows = [r for r in rows if 'error' not in r]
    print('legend: entry = first direction and t_c (t = ln(M_s^2/mu^2)); D5* = D5 first with margin > 10 %, D5 = D5 first'
          ' with\n  margin <= 10 %; KBr = KB-real, r2 = rank-2, r2r = rank-2-real, LK, CB, KB: named orbits (f-vector'
          ' match 1e-3);\n  zN = another zero-moment-map direction (V_D = 0), oN = another orbit (V_D > 0), N = stabiliser'
          ' dimension;\n  brk = the flow ended (a coupling beyond 30) before any crossing: no first direction is defined;\n'
          '  "!" = the crossing lies within 15 % (in t) of the end of the flow: driven by the runaway, not reliable;\n'
          '  "-" after t_c: no crossing before the end. The margin deciding D5* here is the SEEDED pool\'s (see\n'
          '  rr4_margin.py for the margins by class of competitor).')
    groups = {}
    for r in rows:
        groups.setdefault(key(r['p']), []).append(r)
    for k, rs in groups.items():
        fg, nf, Y, w20, g2, Ms, sign = k
        xs = sorted({r['p']['x'] for r in rs}, reverse=True); ys = sorted({r['p']['yg'] for r in rs})
        L = rs[0]['L']
        print(f"\nf/g {fg}, n_f {nf}, singlet variant Y{Y}, w20 {w20}, g^2 {g2}, M_s {Ms:.0e}, sign(dm^2) {sign:+d}; "
              f"L = {L:.2f}")
        print('   x  |B|/dm2  t_H  |' + ''.join(f"  |y|/g {y:<8}" for y in ys))
        for x in xs:
            line = f" {x:4.2f}  {0.5 * np.sqrt(1 / x - 1):5.2f} "
            cells = []
            tH = None
            for y in ys:
                m = [r for r in rs if r['p']['x'] == x and r['p']['yg'] == y]
                if not m:
                    cells.append(f"{'':15s}"); continue
                r = m[0]; tH = r['tH']
                cells.append(f" {label(r):>5s} {r['t_c']:6.3f}{' ' if r['crossing'] else '-'} ")
            print(line + f"{tH:5.2f} |" + ''.join(cells))
    d5 = [r for r in rows if r['first']['isD5'] and not broke(r)]
    print(f"\nD5 first at {len(d5)} of {len(rows)} points ({sum(1 for r in d5 if nearpole(r))} of them marked '!'); "
          f"with margin > 10 % against the seeded pool: {sum(1 for r in d5 if robust(r))}; "
          f"with no negative non-D5 local minimum at 1.1 t_c (weaker test): {sum(1 for r in d5 if r.get('robust_10pct'))}")
    if d5:
        print('  f/g nf Y w20   x   |y|/g  g2   t_H    t_c    mu_c (GeV)  t_c<L  next non-D5 (pool) t  margin   named next'
              '          at 1.1 t_c: lam(D5), best non-D5 local min (V_D, stab)')
        for r in d5:
            p = r['p']; tn = r['t_nonD5_pool']
            nm = {n: t for n, t in r['named_cross'].items() if n != 'D5' and t is not None}
            nb = min(nm, key=nm.get) if nm else None
            mc = r['margin_check']; w = mc['best_nonD5_local_min']
            extra = ''.join(f" {a}={p[a]}" for a in ('Ms', 'sign') if a in p)
            print(f"  {p['fg']:<5} {p['nf']} {p['Y']} {p['w20']:.0f}  {p['x']:5.2f} {p['yg']:5.2f}  {p['g2']}  {r['tH']:5.2f} "
                  f"{r['t_c']:6.3f}  {r['mu_c_GeV']:.2e}   {'yes' if r['crossing'] else 'no '}   "
                  f"{('%.3f' % tn) if tn is not None else 'none':>8s}        "
                  f"{('%.1f %%' % (100 * (tn - r['t_c']) / r['t_c'])) if (tn is not None and r['t_c'] > 0) else 'n/a':>7s}  "
                  f"{(nb + ' %.3f' % nm[nb]) if nb else 'none':>12s}   {mc['lam_D5']:+.5f}, "
                  + (f"{w[0]:+.5f} ({w[2]:.3f}, {w[3]})" if w else 'none') + extra)
    # pairs Ya / Yb
    if any(r['p']['Y'] == 'b' for r in rows):
        ia = {tuple(sorted((k, v) for k, v in r['p'].items() if k != 'Y')): r for r in rows if r['p']['Y'] == 'a'}
        ib = {tuple(sorted((k, v) for k, v in r['p'].items() if k != 'Y')): r for r in rows if r['p']['Y'] == 'b'}
        both = [k for k in ia if k in ib]
        isd = lambda r: r['first']['isD5'] and not broke(r)
        na = sum(1 for k in both if isd(ia[k])); nb_ = sum(1 for k in both if isd(ib[k]))
        nab = sum(1 for k in both if isd(ia[k]) and isd(ib[k]))
        nrob = sum(1 for k in both if robust(ia[k]) and robust(ib[k]))
        print(f"\npairs (same point, Ya and Yb): {len(both)}; D5 first in Ya {na}, in Yb {nb_}, in both {nab}; "
              f"in both with margin > 10 %: {nrob}")
    # the singlet's own quartic
    yy = [r for r in rows if r['p']['yg'] > 0 and r['Y4_first_negative_t'] is not None]
    y0 = [r for r in rows if r['p']['yg'] > 0 and r['tH'] > 0 and r['p']['Y'] != 'c']
    if y0:
        print(f"|Y|^4 coupling: negative during the run at {len(yy)} of {len(y0)} points with y != 0 and a stage 1; "
              f"first negative at t <= {max(r['Y4_first_negative_t'] for r in yy):.3f}" if yy else 'never negative')
    # not-D5 summary
    cnt = {}
    for r in rows:
        cnt[label(r)] = cnt.get(label(r), 0) + 1
    print('first-direction counts: ' + ', '.join(f"{k} {v}" for k, v in sorted(cnt.items(), key=lambda kv: -kv[1])))
    tc0 = sum(1 for r in rows if r['crossing'] and r['t_c'] == 0.0)
    nocross = sum(1 for r in rows if not r['crossing'])
    print(f"t_c = 0 (tree-flat direction in the light mode): {tc0}; no crossing before the end of the flow: {nocross}; "
          f"flow ended early (blow-up after the crossing) at {sum(1 for r in rows if r['flags'])} points")
    early = [r for r in rows if r['flags'] and (not r['crossing'])]
    print(f"flow ended early WITHOUT a crossing before it: {len(early)}"
          + ''.join('\n   ' + json.dumps(r['p']) + ' ' + str(r['flags']) for r in early))
    print(f"compute time: {sum(r['seconds'] for r in rows):.0f} s for {len(rows)} points; pool size at the end "
          f"{rows[-1]['pool_size'] if rows else 0}")
