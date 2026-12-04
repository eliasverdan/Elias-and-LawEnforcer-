"""Post-run tables for REPORT_LGV (reads lgv_output.json or the part files; computes nothing new except pooled numbers)."""
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
names = ['x1_0.36', 'x1_0.38', 'x1_0.42', 'x1_0.4515', 'x2_0.40', 'x2_0.48']
W = {}
for n in names + ['ctl']:
    f = HERE / f'lgv_run2_part_{n}.json'
    W[n] = json.loads(f.read_text(encoding='utf-8')) if f.exists() else None


def g(v, fmt):
    return '-' if v is None or isinstance(v, str) else format(v, fmt)


print('STATICS')
for n in names:
    d = W[n]
    if not d:
        print(n, 'missing'); continue
    st = d['statics']; c = st['controls']; q = st.get('Q2', {}); L = q.get('langer') or {}
    print(f"{n}: s {c['s']:.8f} mt2 {c['mt2']:+.10f} m2_d0 {c['m2_d0']:+.5f} m2_odd0 {c['m2_odd0']:+.4e} H_on {c['H_on']:.5f} "
          f"depth {c['depth']:.6f}; planar dV {st['planar']['dV_hop']:.5f}; dV18 {q.get('dV18', float('nan')):.5f} "
          f"|d|_s {q.get('saddle_d', float('nan')):.1e} B18 {q.get('B18', float('nan')):.1f} B_eff {g(L.get('B_eff'), '.1f')} "
          f"lnpref {g(L.get('ln_prefactor_time'), '.2f')} ln(hops horizon) {g(L.get('ln_hops_in_horizon_last60'), '.1f')} "
          f"min doublet m2 on path {st['planar'].get('min_doublet_m2_along_path_at_H', float('nan')):+.4f}")
    print('   census: ' + '; '.join(f"{m['cls']} dV {m['dV']:+.5f} |d| {m['d']:.3f} A {m['A']:+.2f} x{m['count']}" for m in st['census']))
print()
print('LANGEVIN')
hdr = 'cell        sub      reach   med    p90    p99    max   D5sh  dep flip exc  dpre_med dpre_max dpost_max  end-classes            tau   S_ext(238)  N_tot(1e-2) N_tot(1e-3)'
print(hdr)
for n in names:
    d = W[n]
    if not d or 'sub' not in d:
        continue
    for k, s in d['sub'].items():
        t = s['tail']; pn = t.get('plateau_needed') or {}
        print(f"{n:10s} {k:8s} {s['frac_reached']*s['n']:3.0f}/{s['n']:<3d} {g(s['N_median'], '6.1f')} {g(s['N_p90'], '6.1f')} "
              f"{g(s['N_p99'], '6.1f')} {g(s['N_max'], '6.1f')} {g(s['D5_share'], '5.2f')} {s['n_departed']:3d} {s['flips']:3d} "
              f"{s['n_doublet_excursion']:3d} {s['dmax_pre_median']:8.3f} {s['dmax_pre_max']:8.3f} {g(s['dmax_post_max'], '8.3f')}  "
              f"{json.dumps(s['end_classes']):22s} {g(t.get('tau'), '6.1f')} {g(t.get('S_ext_at_NTOT_minus_NC'), '10.2e')} "
              f"{g(pn.get('0.01'), '8.0f')} {g(pn.get('0.001'), '8.0f')}")
print()
c = W['ctl']
if c:
    print('CTL C0', c.get('C0_max_rel_diff'))
    for k in ('TRIP_0.36', 'TRIP_0.42', 'DT05_ALL_O_0.42'):
        s = c.get(k)
        if s:
            sv = dict(zip(s['survival_grid'], s['survival']))
            print(f"{k}: reach {s['frac_reached']*s['n']:.0f}/{s['n']} median {g(s['N_median'], '.1f')} p90 {g(s['N_p90'], '.1f')} "
                  f"p99 {g(s['N_p99'], '.1f')} max {g(s['N_max'], '.1f')} D5 share {g(s['D5_share'], '.2f')} S(150) {sv.get(150)} "
                  f"S(50) {sv.get(50)} S(100) {sv.get(100)}")
# pooled per cell: D5 share and survival at grid points
print()
print('POOLED')
for n in names:
    d = W[n]
    if not d or 'sub' not in d:
        continue
    tot = 0; d5 = 0; nre = 0
    for k, s in d['sub'].items():
        P = [p for p in s['passage'] if not isinstance(p, str) and p == p]
        nre += len(P); d5 += round((s['D5_share'] or 0) * len(P)); tot += s['n']
    surv = {k: dict(zip(s['survival_grid'], s['survival'])) for k, s in d['sub'].items()}
    print(f"{n}: reached {nre}/{tot}, D5 share {d5 / max(nre, 1):.3f}; S at 50/100/160/238/300: " +
          '; '.join(f"{k} " + '/'.join(f"{surv[k].get(N, float('nan')):.3f}" for N in (50, 100, 160, 240, 300)) for k in surv))
