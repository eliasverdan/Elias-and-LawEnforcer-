"""Referee r2 scratch checks (30 Sep 2026).  Hand-made records and the SYNTHETIC dry-run-4 records only: no T0 input,
no asymmetry at T0 inputs, no card F-L.

A  the union rules of baul_common on hand-made records: a strict pass found only by the sub-scan L-II-Y makes RV-YT1
   PASS but leaves L-II's primary (union) label below PASS
B  nested domains in the synthetic dry run 4: the L-II union against V3-L, V-capG and V6-L (whose domains contain it)
C  the TUNED edge in the synthetic dry run 4: Delta of the accepted points of L-II-U and of the union's strict passes
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
import json

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import baul_common as L      # noqa: E402  (no run, no write: startup() is not called)
import baul_controls as KC   # noqa: E402  (the C5 (b) helpers _fake and _fake_job)

out = []


def P_(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    out.append(s)


# ------------------------------------------------------------------------------------------------------------ A
P_('=== A. union rules on hand-made records ===')
_fake, _fake_job = KC._fake, KC._fake_job
Tc = {h: L.B.HISTORIES[h]['T_c'] for h in ('H1', 'H2')}
lii = _fake_job('FINE-TUNED-ONLY', [_fake(5, 9, 0.95, Delta=30.0)])         # L-II: a TUNED pass at the ceiling
liu = _fake_job('FAIL', [_fake(0.01, 0.02, 0.4, Delta=4.0)])               # L-II-U: nothing
liy = _fake_job('PASS', [_fake(3, 6, 0.7, Delta=6.0)])                     # L-II-Y: a strict pass at y_t^PS < 1
parts = {'H1': [lii, liu], 'H2': [lii, liu]}
un = L.union_verdict(parts, Tc)
un.update(L.rv_yt1_union(parts, {'H1': liy, 'H2': liy}))
P_('  L-II union (L-II + L-II-U) primary label:', un['label']['primary'])
P_('  RV-YT1 union (L-II-Y + y_t <= 1 points) label:', un['label_RV_YT1']['primary'])
P_('  doublet content with L-II+ THEORY-LIMITED:',
   L.doublet_content(un, dict(label=dict(primary='THEORY-LIMITED'))))
P_('  -> the stricter rule variant PASSes while the primary label does not: L-II-Y lies inside L-II\'s card domain but '
   'is pooled only into RV-YT1')

# ------------------------------------------------------------------------------------------------------------ B
P_('')
P_('=== B. nested domains in the synthetic dry run 4 (NOT T0 results) ===')
d = json.load(open(str(_REPO / "code/studies/test_bau_l_2026-09-30/dry/baul_run_run4.json"), encoding='utf-8'))
V = d['verdict']
for k in ('L-II union', 'L-II', 'L-II-U', 'L-II-Y', 'V3-L', 'V-capG', 'V6-L', 'L-II+'):
    P_('  %-10s %s' % (k, V[k]['label']))
P_('  V3-L (delta, s23 free), V-capG (cap doubled) and V6-L (complex vt, arg pi included) contain L-II\'s domain, so their '
   'labels cannot be physically worse than the L-II union\'s; here they are FINE-TUNED-ONLY against PASS')

# ------------------------------------------------------------------------------------------------------------ C
P_('')
P_('=== C. the TUNED edge (synthetic dry run 4) ===')
for h in ('H1', 'H2'):
    ex = [e for e in d['jobs']['L-II-U|%s' % h]['exact'] if e.get('accepted')]
    deltas = sorted(float(e['Delta']) for e in ex)
    n99 = sum(1 for x in deltas if x > 9.9)
    P_('  L-II-U %s: %d accepted exact points, %d with Delta > 9.9, max Delta %.10f' % (h, len(ex), n99, deltas[-1]))
    st = V['L-II union']['strict'][h]
    P_('  L-II union %s: %d strict passes, Delta range %s' % (h, st.get('n_strict', 0), st.get('Delta')))

open(__file__.replace('.py', '_output.txt'), 'w', encoding='utf-8').write('\n'.join(out) + '\n')
