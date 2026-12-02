"""bnl_table.py -- build the sec. 5 table from bnl_run_<arena>_<tag>.json (no new physics; read-out only).
Applies DEVIATIONS D1-D3 of REPORT_A literally and prints the per-case items, plus secondary readings."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
arena = sys.argv[1] if len(sys.argv) > 1 else 'F'
tag = sys.argv[2] if len(sys.argv) > 2 else 'run1'
R = json.loads((HERE / ('bnl_run_%s_%s.json' % (arena, tag))).read_text(encoding='utf-8'))
YT = 0.4539
out = {}
SN = ["MS mu=m/2", "MS mu=m", "MS mu=2m", "DR mu=m", "P1 cutoff", "P3a cutoff", "P4 cutoff"]
MI = SN[:4]
lines = []
for key, r in R.items():
    if key.startswith('_'):
        continue
    rd = r['readings']['-4.0']
    ref = rd['MS mu=m']
    low = ref['lowest']
    top_low = ref['a_top_lowest']
    da = {nm: rd[nm]['margin_next_minus_lowest'] for nm in SN}
    dt = {nm: rd[nm]['top_minus_lowest_nontop'] for nm in SN}
    def spread(d, names):
        v = [d[n] for n in names if d[n] is not None]
        return max(v) - min(v) if v else None
    sp_a, sp_t = spread(da, SN), spread(dt, SN)
    sp_a_mi, sp_t_mi = spread(da, MI), spread(dt, MI)
    if top_low:
        a_status = 'HOLDS' if (da['MS mu=m'] is not None and da['MS mu=m'] > sp_a) else 'WITHIN-SPREAD'
        a_mi = 'HOLDS' if (da['MS mu=m'] is not None and da['MS mu=m'] > sp_a_mi) else 'WITHIN-SPREAD'
    else:
        if dt['MS mu=m'] is None:
            a_status = a_mi = 'FAILS (no top-coupled doublet in N0)'
        else:
            a_status = 'FAILS-BEYOND' if dt['MS mu=m'] > sp_t else 'WITHIN-SPREAD'
            a_mi = 'FAILS-BEYOND' if dt['MS mu=m'] > sp_t_mi else 'WITHIN-SPREAD'
    a_sign_all = [rd[nm]['a_top_lowest'] for nm in SN]
    L4 = rd['L only']
    # (b)
    bm = {nm: rd[nm]['b_margin'] for nm in SN}
    sp_b = spread(bm, SN)
    b_status = 'HOLDS' if (top_low and bm['MS mu=m'] > sp_b) else ('n/a ((a) fails)' if not top_low else 'FAILS')
    # coloured vs top doublet in the reference
    tops = [x for x in ref['N0_singlet'] if x['ytt'] >= 0.5 * YT]
    col_min = min(ref['octet_min'], ref['lq76_min'])
    col_vs_top = (col_min - tops[0]['level']) if tops else None
    # (c)
    c_ok = ref['c_ok']
    pc = r['perturbative_control_max_shift_over_smax_tR-4']
    pc_fail = max(pc.values()) > 0.3
    win = r['iv_window_tR-4']
    dec = r.get('split_decomposition_ref', {})
    out[key] = dict(texture=r['texture'], F=r['F'], N0dim=r['N0_singlet_real_dim'],
                    tree_lowest=r['tree']['lowest'], tree_N0=r['tree']['N0_singlet'],
                    ref_lowest=low, ref_N0=ref['N0_singlet'], L4_lowest=L4['lowest'], L4_top_lowest=L4['a_top_lowest'],
                    L2_top_lowest=r['readings']['-2.0']['L only']['a_top_lowest'], L6_top_lowest=r['readings']['-6.0']['L only']['a_top_lowest'],
                    a_status=a_status, a_status_mass_indep=a_mi, a_sign_all_schemes=a_sign_all,
                    Delta_a_ref=da['MS mu=m'], spread_a=sp_a, Delta_t_ref=dt['MS mu=m'], spread_t=sp_t,
                    spread_t_mass_indep=sp_t_mi, Delta_t_L4=L4['top_minus_lowest_nontop'],
                    Delta_t_all={nm: dt[nm] for nm in SN},
                    b_status=b_status, b_margin_ref=bm['MS mu=m'], spread_b=sp_b, col_minus_top_ref=col_vs_top,
                    octet_ref=ref['octet_min'], lq76_ref=ref['lq76_min'],
                    c_ok=c_ok, c_ratios=ref['c_ratios'], pc=pc, pc_fail=pc_fail,
                    window_robust=win['robust (all S: a and colour-above, ref margin > spread)'],
                    window_ref=win['reference MS mu=m only (a and colour-above)'],
                    dec=dec)
    lines.append('%-26s a=%-14s a(mass-indep)=%-14s signs=%s Dt_ref=%.4g sp_t=%.4g sp_t(MI)=%.4g  L4top=%s  b=%s col-top=%s c=%s pc=%s win=%s' % (
        key, a_status, a_mi, ''.join('T' if s else '-' for s in a_sign_all), dt['MS mu=m'] if dt['MS mu=m'] is not None else float('nan'),
        sp_t if sp_t is not None else float('nan'), sp_t_mi if sp_t_mi is not None else float('nan'), L4['a_top_lowest'], b_status,
        ('%.3g' % col_vs_top) if col_vs_top is not None else None, c_ok, {k: round(v, 3) for k, v in pc.items()}, win['robust (all S: a and colour-above, ref margin > spread)']))
(HERE / ('bnl_table_%s_%s.json' % (arena, tag))).write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
print('\n'.join(lines))
