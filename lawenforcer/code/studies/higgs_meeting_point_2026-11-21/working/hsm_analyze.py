"""Test HSM: analysis of out/*_mpsc_t*.jsonl (protocol ../PROTOCOL_HSM.txt). Written before any run record was read.

What it does
 - Per setting: the search summary (roots, refined, self-consistent, admissible), and every self-consistent solution
   with sig, model, tan b, (y, s), the sigma share of the up state, S1-S4, the GW convention, M_WR/m_R, band, ORDER,
   the two-field part 4 [Lam_h - K^2/4B], lambda(m_R), M_h, stability, Delta_iv (CW) and admissibility.
 - Verdicts per start coupling (t = 0: lambda_N = 1e4; t = 1: t0*), by GL-HS's rules:
   - window over the three cases (EMPTY / WINDOW-PREDICTS / WINDOW-ACCOMMODATES / WINDOW-EXCLUDES);
   - (iv) over the self-consistent solutions that pass ORDER, the GW vacuum and the band.
 - Then H4 (which cases have self-consistent solutions), H5 (two-field ranges per start, and the change from t = 0 to
   t = 1 per case) and H6 (admissible M_h below 122 GeV).

EXPECTED OUTCOME (written before any record was read; the protocol's predictions):
 - EMPTY at both start couplings;
 - self-consistent solutions at case H only;
 - two-field parts all negative, -0.25 to -0.10 at t = 0, less negative at t = 1 by 0.01-0.05;
 - no admissible solution, so H6 is vacuous.
"""
import glob
import json
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
MR = 4.518e13
WIN = (122.2, 128.2)


def window(Ms):
    if not Ms:
        return 'EMPTY', None
    lo, hi = min(Ms), max(Ms)
    if hi >= WIN[0] and lo <= WIN[1]:
        return ('WINDOW-PREDICTS' if hi - lo <= 10.0 else 'WINDOW-ACCOMMODATES'), [lo, hi]
    return 'WINDOW-EXCLUDES', [lo, hi]


recs = {}
for fn in sorted(glob.glob(str(HERE / 'out' / '*_mpsc_t*.jsonl'))):
    name = pathlib.Path(fn).stem
    recs[name] = [json.loads(line) for line in open(fn, encoding='utf-8')]

out = {}
for t in (0, 1):
    adm_M = []; iv_vals = []; tf = {}
    print(f'===== start coupling t = {t} ({"lambda_N = 1e4" if t == 0 else "t0*"}) =====')
    for name, rr in recs.items():
        if not name.endswith(f'_t{t}'):
            continue
        case = name.split('_')[0]
        sett = [r for r in rr if r.get('kind') == 'setting']
        summ = [r for r in rr if r.get('kind') == 'search']
        other = [r['kind'] for r in rr if r.get('kind') in ('runaway', 'band_precheck') and (r['kind'] == 'runaway' or r.get('band_excluded'))]
        sols = [r for r in rr if r.get('kind') == 'solution']
        sc = [r for r in sols if r.get('self_consistent')]
        st = sett[0] if sett else {}
        sm = summ[-1] if summ else {}
        print(f"{name}: Lambda_b {st.get('Lb', float('nan')):.4e} lambda_0 {st.get('lN')} | roots {sm.get('nroots')} refined "
              f"{sm.get('nrefined')} SC {sm.get('nSC')} admissible {sm.get('nadm')} | adm fraction {sm.get('adm_fraction')} "
              f"| edge {sm.get('domain_edge_admissible')} | M_WR range {sm.get('MWR_range')} | flags {other}")
        tf[case] = []
        for r in sc:
            m = r.get('match', {}); gw = r.get('GW', {}); stb = m.get('stability') or {}
            o = r.get('ORDER') or {}
            tf[case].append(m.get('two_field'))
            if r.get('admissible'):
                adm_M.append(m['Mh'])
            if o.get('ok') and r.get('band') and gw.get('B', 0) > 0 and gw.get('MWR') is not None and r.get('iv'):
                iv_vals.append(r['iv']['Delta_iv_CW'])
            mwr = gw.get('MWR')
            print(f"   SC sig {r['sig']:+d} {r['model']} tb {r.get('tanb'):.4g} y {r['y']:.4f} s {r['s']:.4f} sigma_u "
                  f"{r.get('sigma_u', float('nan')):.3f} |E| {r.get('Enorm', float('nan')):.2e} | GW {gw.get('conv')} "
                  f"M_WR/m_R {(mwr / MR) if mwr else None} band {r.get('band')} ORDER {o.get('ok')} | two_field "
                  f"{m.get('two_field')} lam_mR {m.get('lam_mR')} M_h {m.get('Mh')} stable {stb.get('stable')} long-lived "
                  f"{stb.get('long_lived')} | iv_CW {(r.get('iv') or {}).get('Delta_iv_CW')} | admissible {r.get('admissible')}")
        nsc_fail = {}
        for r in sols:
            if not r.get('self_consistent'):
                nsc_fail[r.get('fail')] = nsc_fail.get(r.get('fail'), 0) + 1
        print(f'   not self-consistent, by first failing condition: {nsc_fail}')
    w, rng = window(adm_M)
    ivw = ('NOT-SELF-CONSISTENT' if not iv_vals else 'RIGHT' if all(x > 0 for x in iv_vals)
           else 'WRONG' if all(x < 0 for x in iv_vals) else 'MIXED')
    print(f'VERDICT t = {t}: Higgs window {w} {rng}; admissible M_h {adm_M}; (iv) {ivw} over {len(iv_vals)} solutions')
    out[t] = dict(window=w, range=rng, adm_M=adm_M, iv=ivw, two_field=tf)

print('===== predictions =====')
cases_sc = {t: sorted(c for c, v in out[t]['two_field'].items() if v) for t in (0, 1)}
print(f'H4: cases with self-consistent solutions: t=0 {cases_sc[0]}; t=1 {cases_sc[1]}')
allv = {t: [x for v in out[t]['two_field'].values() for x in v if x is not None] for t in (0, 1)}
for t in (0, 1):
    if allv[t]:
        print(f'H5: t={t}: two-field parts {min(allv[t]):+.4f} to {max(allv[t]):+.4f} over {len(allv[t])} solutions; '
              f'all negative {all(x < 0 for x in allv[t])}')
for c in sorted(set(out[0]['two_field']) | set(out[1]['two_field'])):
    a = [x for x in out[0]['two_field'].get(c, []) if x is not None]
    b = [x for x in out[1]['two_field'].get(c, []) if x is not None]
    if a and b:
        print(f'H5: case {c}: mean two-field t=0 {sum(a) / len(a):+.4f}, t=1 {sum(b) / len(b):+.4f}, change '
              f'{sum(b) / len(b) - sum(a) / len(a):+.4f}')
print(f"H6: admissible M_h: t=0 {out[0]['adm_M']}, t=1 {out[1]['adm_M']}")
(HERE / 'hsm_verdicts.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8', newline='\n')
