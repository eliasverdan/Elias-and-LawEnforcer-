"""GL-T analysis: every verdict from out/*.jsonl by the frozen rules (protocol s.2.10, s.3), plus the reported readings.
Written after the freeze; implements s.3 with glt_lib's branch functions and nothing else. Output: glt_analysis.json and
stdout (glt_analyze_run<N>_output.txt)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, pathlib, collections
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glt_lib as T
FROZEN = T.assert_frozen()
W0, W1 = T.SM_WINDOW
MR = T.MR

raw = T.load_records(sorted((HERE / 'out').glob('SCAN_w*.jsonl')) + sorted((HERE / 'out').glob('REFINE_w*.jsonl')))
seen = set(); recs = []
for r in raw:
    if r.get('kind') == 'solution':
        k = (r['key'], round(r['Lb'], 0), r['sig'], r['model'], r.get('tb_grid'), round(r['y'], 10), round(r['s'], 10))
        if k in seen:
            continue
        seen.add(k)
    recs.append(r)
sols = [r for r in recs if r.get('kind') == 'solution']
keys = sorted(set(r['key'] for r in sols) | set(r['key'] for r in recs if r.get('kind') == 'grid'))
OUT = dict(frozen=FROZEN, n_records=len(recs), n_solutions=len(sols), keys=keys)


def fmt(x, f='.4g'):
    return 'None' if x is None else (format(x, f) if isinstance(x, (int, float)) and math.isfinite(x) else str(x))


def adm(r, var=None):
    """admissible under the primary matching (var None) or a reading: 'tc' (tree cubic), 'MWR_0.6', 'MWR_1.7'."""
    if not r.get('self_consistent'):
        return False
    o = r.get('ORDER') or {}
    if not (o.get('ok_mu_m_and_r') and (r.get('vac') or {}).get('ok') and 'match' in r):
        return False
    m = r['match']
    if var is None:
        return bool(r.get('admissible'))
    if o.get('higher_ok') is False:
        return False
    if var == 'tc':
        stb = m.get('stability_treecubic')
        return bool(m.get('Mh_treecubic') is not None and stb and (stb['stable'] or stb['long_lived']))
    v = (m.get('variants') or {}).get(var)
    return bool(v and v.get('Mh') is not None and v.get('long_lived'))


def mh(r, var=None):
    m = r.get('match') or {}
    if var is None:
        return m.get('Mh')
    if var == 'tc':
        return m.get('Mh_treecubic')
    v = (m.get('variants') or {}).get(var)
    return v.get('Mh') if v else None


def window_intervals(br, amax=T.A0_MAX, var=None):
    """s.2.10: window intervals of a branch (sorted by decreasing Lambda_b): maximal runs of admissible points with M_h
    in the window, extended to each edge by linear interpolation of M_h in ln Lambda_b to the neighbour (if the
    neighbour has a finite M_h outside the window); the controlled part where a0 <= amax (a0 linear in ln Lambda_b)."""
    pts = [(math.log(r['Lb']), mh(r, var), adm(r, var), r.get('a0')) for r in br]
    out = []
    i = 0
    while i < len(pts):
        if not (pts[i][2] and pts[i][1] is not None and W0 <= pts[i][1] <= W1):
            i += 1; continue
        j = i
        while j + 1 < len(pts) and pts[j + 1][2] and pts[j + 1][1] is not None and W0 <= pts[j + 1][1] <= W1:
            j += 1
        hi, lo = pts[i][0], pts[j][0]

        def ext(a, b):
            if b[1] is None or not math.isfinite(b[1]):
                return a[0]
            E = W0 if b[1] < W0 else W1
            if b[1] == a[1]:
                return a[0]
            return a[0] + (E - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
        if i > 0:
            hi = ext(pts[i], pts[i - 1])
        if j + 1 < len(pts):
            lo = ext(pts[j], pts[j + 1])
        # controlled part: a0 interpolated linearly in ln Lambda_b over the run's points (and the extensions)
        seg = [p for p in pts[max(0, i - 1):j + 2]]

        def a0_at(l):
            for p, q in zip(seg, seg[1:]):
                if q[0] <= l <= p[0] and p[3] is not None and q[3] is not None:
                    return p[3] + (l - p[0]) / (q[0] - p[0]) * (q[3] - p[3]) if q[0] != p[0] else p[3]
            near = min(seg, key=lambda p: abs(p[0] - l))
            return near[3]
        # scan the interval finely for the controlled part
        n = 400
        ls = [hi - (hi - lo) * t / n for t in range(n + 1)]
        ctl = [l for l in ls if a0_at(l) is not None and abs(a0_at(l)) <= amax]
        out.append(dict(Lb_hi=math.exp(hi), Lb_lo=math.exp(lo), width=hi - lo, n_points=j - i + 1,
                        Mh=[pts[k][1] for k in range(i, j + 1)], a0=[pts[k][3] for k in range(i, j + 1)],
                        width_controlled=(max(ctl) - min(ctl)) if ctl else 0.0,
                        controlled_point=any(pts[k][3] is not None and abs(pts[k][3]) <= amax for k in range(i, j + 1))))
        i = j + 1
    return out


def verdict(amax=T.A0_MAX, var=None):
    A = [r for r in sols if adm(r, var)]
    Wn = [r for r in A if mh(r, var) is not None and W0 <= mh(r, var) <= W1]
    Wc = [r for r in Wn if r.get('a0') is not None and abs(r['a0']) <= amax]
    res = dict(n_admissible=len(A), n_window=len(Wn), n_window_controlled=len(Wc),
               n_admissible_controlled=sum(1 for r in A if r.get('a0') is not None and abs(r['a0']) <= amax))
    widths = []
    for key in keys:
        for br in T.branches(recs, key):
            for iv in window_intervals(br, amax, var):
                iv.update(key=key, model=br[0]['model'], sig=br[0]['sig'], tb=br[0].get('tb_grid'))
                widths.append(iv)
    res['window_intervals'] = widths
    if Wc:
        wc = [iv['width_controlled'] for iv in widths if iv['controlled_point']]
        res['max_width_controlled'] = max(wc) if wc else 0.0
        res['word'] = 'WORKS' if res['max_width_controlled'] >= 1e-2 else 'WORKS-TUNED'
    elif Wn:
        res['word'] = 'UNCONTROLLED'
    elif A:
        res['word'] = 'VACUUM-ONLY'
        res['Mh_range'] = [min(mh(r, var) for r in A), max(mh(r, var) for r in A)]
        res['any_admissible_controlled'] = res['n_admissible_controlled'] > 0
    else:
        res['word'] = 'FAILS'
        sc = [r for r in sols if r.get('self_consistent')]
        if not sc:
            cnt = collections.Counter(r.get('fail') for r in sols)
            res['binding'] = f"no self-consistent solution: {cnt.most_common(1)[0][0] if cnt else 'no refined root'}"
            res['fail_counts'] = dict(cnt)
        else:
            so = [r for r in sc if T.sc_order(r)]
            if not so:
                res['binding'] = 'ORDER'
            else:
                ew = [r for r in so if mh(r, var) is not None]
                if not ew:
                    res['binding'] = 'the exchange (no electroweak vacuum)'
                else:
                    res['binding'] = 'the SM side (metastability)' if not any(
                        ((r['match'].get('stability') or {}).get('stable') or (r['match'].get('stability') or {}).get('long_lived'))
                        for r in ew) else 'ORDER (d)'
            res['fail_counts_sc'] = dict(collections.Counter(r.get('fail') for r in sc))
    if Wn:
        res['window_solutions'] = [dict(key=r['key'], Lb=r['Lb'], Lb_over_mR=r['Lb'] / MR, model=r['model'], sig=r['sig'],
                                        tb=r.get('tb_grid'), y=r['y'], s=r['s'], Mh=mh(r, var), lam=r['match']['lam'],
                                        a0=r.get('a0'), controlled=bool(r.get('a0') is not None and abs(r['a0']) <= amax))
                                   for r in Wn]
        res['Lb_over_mR_set'] = [min(r['Lb'] / MR for r in Wn), max(r['Lb'] / MR for r in Wn)]
    return res


def iv_word(rs):
    v = [r['iv']['Delta_iv_CW'] for r in rs if 'iv' in r]
    if not v:
        return 'NOT-SELF-CONSISTENT', None
    if all(x > 0 for x in v):
        return 'RIGHT', [min(v), max(v)]
    if all(x < 0 for x in v):
        return 'WRONG', [min(v), max(v)]
    return 'MIXED', [min(v), max(v)]


# ---------------------------------------------------------------------------------------------------- per setting
per = {}
for key in keys:
    rs = [r for r in sols if r['key'] == key]
    Ls = sorted(set(round(r['Lb'], 0) for r in rs), reverse=True)
    rows = []
    for L in Ls:
        here = [r for r in rs if round(r['Lb'], 0) == L]
        sc = [r for r in here if r.get('self_consistent')]
        so = [r for r in sc if T.sc_order(r)]
        A = [r for r in so if r.get('admissible')]
        lam = [r['match']['lam'] for r in so]
        Mh = [r['match']['Mh'] for r in so if r['match'].get('Mh') is not None]
        srch = [x for x in recs if x.get('kind') == 'search' and x.get('key') == key and round(x['Lb'], 0) == L]
        o = srch[-1].get('ORDER') if srch else None
        rows.append(dict(Lb=L, Lb_over_mR=L / MR, n_refined=len(here), n_SC=len(sc), n_SC_order=len(so), n_adm=len(A),
                         n_win=sum(1 for r in A if W0 <= r['match']['Mh'] <= W1),
                         lamD5=[min(r['lam_D5'] for r in sc), max(r['lam_D5'] for r in sc)] if sc else None,
                         a0=[min(r['a0'] for r in sc), max(r['a0'] for r in sc)] if sc else None,
                         lam=[min(lam), max(lam)] if lam else None, Mh=[min(Mh), max(Mh)] if Mh else None,
                         B_rad=[min(r['match']['B_rad'] for r in so), max(r['match']['B_rad'] for r in so)] if so else None,
                         ORDER=o, fails=dict(collections.Counter(r.get('fail') for r in here)),
                         interp_errors=(srch[-1].get('interp_errors') if srch else None),
                         domain_edge=(srch[-1].get('domain_edge_admissible') if srch else None)))
    per[key] = rows
OUT['per_setting'] = per
OUT['verdict'] = verdict()
OUT['readings'] = dict(lenient_a0_le_1=verdict(amax=1.0), tree_cubic=verdict(var='tc'), MWR_0p6=verdict(var='MWR_0.6'),
                       MWR_1p7=verdict(var='MWR_1.7'))
so_all = [r for r in sols if T.sc_order(r)]
OUT['iv'] = dict(primary=iv_word(so_all), controlled=iv_word([r for r in so_all if r.get('a0') is not None and abs(r['a0']) <= T.A0_MAX]),
                 window=iv_word([r for r in sols if r.get('window')]))
# controls and diagnostics
dv = [abs(r['vac']['dV_at_v']) for r in so_all]
OUT['diagnostics'] = dict(
    max_ray_dV_residual=max(dv) if dv else None,
    max_goldstone_check=max((r['vac']['hG_minus_4lam'] for r in so_all), default=None),
    max_dl1_spread=max((r['match']['dl_1loop_spread'] for r in so_all), default=None),
    max_dK1_spread=max((r['match']['dK1_spread'] for r in so_all), default=None),
    one_loop_share_B=[min(((r['match']['B_rad'] - r['lam_D5']) / r['match']['B_rad']) for r in so_all),
                      max(((r['match']['B_rad'] - r['lam_D5']) / r['match']['B_rad']) for r in so_all)] if so_all else None,
    dK1_over_K=[min(r['match']['dK1'] / r['match']['K'] for r in so_all), max(r['match']['dK1'] / r['match']['K'] for r in so_all)]
    if so_all else None,
    dl_cubic=[min(r['match']['dl_cubic'] for r in so_all), max(r['match']['dl_cubic'] for r in so_all)] if so_all else None,
    dl_1loop=[min(r['match']['dl_1loop'] for r in so_all), max(r['match']['dl_1loop'] for r in so_all)] if so_all else None,
    dl_mf=[min(r['match']['dl_mf'] for r in so_all), max(r['match']['dl_mf'] for r in so_all)] if so_all else None,
    max_interp_error=max((x['interp_errors']['entry'] for x in recs if x.get('kind') == 'search'), default=None),
    domain_edge_any=any((x.get('domain_edge_admissible') or {}).get('y_edge') or (x.get('domain_edge_admissible') or {}).get('s_edge')
                        for x in recs if x.get('kind') == 'search'))
OUT['references'] = [dict(key=r['key'], fit=r['fit'], tag=r.get('tag'), Lb=r['Lb'], lam_D5=r.get('lam_D5'), a0=r.get('a0'))
                     for r in recs if r.get('kind') == 'reference' and r.get('lam_D5') is not None]
json.dump(T.G.clean(OUT), open(HERE / 'glt_analysis.json', 'w'), indent=1)

# ---------------------------------------------------------------------------------------------------- print
print(f'GL-T analysis; frozen {FROZEN[:16]}; {len(recs)} records, {len(sols)} solution records')
for key in keys:
    print(f'\n{key}')
    for row in per[key]:
        print(f"  Lb {row['Lb']:.4e} ({row['Lb_over_mR']:.2f} m_R): refined {row['n_refined']}, SC {row['n_SC']}, SC+ORDER "
              f"{row['n_SC_order']}, adm {row['n_adm']}, win {row['n_win']} | lamD5 {row['lamD5']} a0 {row['a0']} | lam {row['lam']} "
              f"Mh {row['Mh']} B_rad {row['B_rad']} | ORDER {None if not row['ORDER'] else (row['ORDER'].get('isD5'), fmt(row['ORDER'].get('minV')))}"
              f" | fails {row['fails']}")
v = OUT['verdict']
print(f"\nMAIN VERDICT (frozen rules s.3.2): {v['word']}")
print({k: v[k] for k in v if k not in ('window_intervals', 'window_solutions')})
for nm, rv in OUT['readings'].items():
    print(f"reading {nm}: {rv['word']} (admissible {rv['n_admissible']}, window {rv['n_window']}, controlled window {rv['n_window_controlled']})")
print(f"(iv): primary {OUT['iv']['primary']}; controlled {OUT['iv']['controlled']}; window {OUT['iv']['window']}")
print('diagnostics:', OUT['diagnostics'])
