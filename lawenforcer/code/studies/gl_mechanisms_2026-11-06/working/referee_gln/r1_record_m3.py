"""Referee GL-N, item 2c: the record's passing M_3 ranges, strict against superset, split by the sign of vt.

Read-only on SR/results/*.json. The strict predicate is Test BAU's (SR/scripts/bau_common.passes), retyped here:
  passing: accepted and R_lo >= R_THR and R_core_lo >= R_THR/2 and not DL2
  strict : passing and hierarchical and Delta <= 10
The superset filter is the one of N/outside_dynamics_2026-09-30/S2_scratch/s2_bau_M3_readout.py:
  R_lo >= R_THR and hierarchical and Delta < 10.
Nothing is imported from the record; nothing is written outside this folder.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
RES = pathlib.Path(str(_REPO / "code/results"))
R_THR = 6.00 / 6.12
TUNE = 10.0
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def num(v):
    if isinstance(v, str) and v in ('inf', '-inf', 'nan'):
        return float(v)
    return v


def strict_pass(e):
    if not e.get('accepted'):
        return False, False
    p = (num(e['R_lo']) >= R_THR and num(e['R_core_lo']) >= R_THR / 2 and not e['DL2'])
    g = bool(e.get('hierarchical')) and num(e['Delta']) <= TUNE
    return p, (p and g)


def superset(e):
    return num(e['R_lo']) >= 0.980392 and e.get('hierarchical') and num(e.get('Delta', 99)) < 10


def vt_of(e):
    if 'sgn' in e and 'avt' in e:
        return e['sgn'] * num(e['avt'])
    return num(e.get('vt'))


def report(label, exact, nstrict_frozen=None):
    st = [e for e in exact if strict_pass(e)[1]]
    sup = [e for e in exact if superset(e)]
    def rng(lst):
        if not lst:
            return '-'
        m3 = sorted(max(e['M']) for e in lst)
        return '[%.4g, %.4g] GeV (n=%d)' % (m3[0], m3[-1], len(lst))
    pos = [e for e in st if vt_of(e) > 0]
    neg = [e for e in st if vt_of(e) < 0]
    say('%-38s strict %s%s | superset %s' % (label, rng(st),
        '' if nstrict_frozen is None else ' [frozen count %s]' % nstrict_frozen, rng(sup)))
    say('%-38s   strict vt>0 %s ; strict vt<0 %s' % ('', rng(pos), rng(neg)))
    if st:
        lo = min(st, key=lambda e: max(e['M']))
        say('%-38s   lightest strict: M = (%s) GeV, vt = %.3g GeV, cls %s, Delta %.3g, R_lo %.3g, dominant M %.3g'
            % ('', ', '.join('%.3g' % m for m in lo['M']), vt_of(lo), lo.get('cls'), num(lo['Delta']),
               num(lo['R_lo']), lo['M'][lo['dominant']] if lo.get('dominant') is not None else float('nan')))
        if pos:
            lp = min(pos, key=lambda e: max(e['M']))
            say('%-38s   lightest strict vt>0: M = (%s) GeV, vt = %.3g GeV, cls %s, R_lo %.3g'
                % ('', ', '.join('%.3g' % m for m in lp['M']), vt_of(lp), lp.get('cls'), num(lp['R_lo'])))
        # M_3/M_2 and M_2/M_1 at the strict passes (relevant to W1's patterns D, H, S)
        r32 = [sorted(e['M'])[2] / sorted(e['M'])[1] for e in st]
        r21 = [sorted(e['M'])[1] / sorted(e['M'])[0] for e in st]
        say('%-38s   strict M_3/M_2 in [%.3g, %.3g]; M_2/M_1 in [%.3g, %.3g]' % ('', min(r32), max(r32), min(r21), max(r21)))
        avt = [abs(vt_of(e)) for e in pos] if pos else []
        if avt:
            say('%-38s   strict vt>0: |vt| in [%.3g, %.3g] GeV' % ('', min(avt), max(avt)))
    return st


say('Referee GL-N r1_record_m3: record passing M_3 ranges (strict vs superset; by sign of vt)')
d = json.loads((RES / 'bau_run_run1.json').read_text(encoding='utf-8'))
allst = {}
for key in ('T0-P(real)|H1', 'T0-P(real)|H2'):
    card = d['cards'][key]
    allst['BAU1 ' + key] = report('Test BAU run 1 ' + key, card['exact'], card['summary']['n_passing_strict'])

d2 = json.loads((RES / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
grp = {}
for key, j in d2['jobs'].items():
    base = key.split('|')[0]
    fam = 'S+profile' if (key.startswith('S|') or key.startswith('S-profile')) else base
    grp.setdefault(fam, []).extend(j.get('exact', []))
    grp.setdefault(fam + ' ' + key.split('|')[1], []).extend(j.get('exact', []))
for fam in ('S+profile', 'S+profile H1', 'S+profile H2', 'S-sign', 'V3-S', 'V4-S'):
    if fam in grp:
        allst['BAUS ' + fam] = report('Test BAU-S run 1 ' + fam, grp[fam])

# Test BAU-E (edge follow-up), if the record has strict passes there
try:
    de = json.loads((RES / 'bau_edge_run_run1.json').read_text(encoding='utf-8'))
    say('bau_edge_run_run1.json top keys:', list(de.keys())[:20])
    for k in sorted(de.get('e1', {}).keys()):
        allst['BAUE ' + k] = report('Test BAU-E e1 ' + k, de['e1'][k]['exact'])
except Exception as ex:  # noqa: BLE001
    say('BAU-E: not read (%r)' % (ex,))

(pathlib.Path(__file__).with_name('r1_record_m3_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')

# addendum (referee, same session): fraction of the strict BAU-S S+profile passes below 1e14 GeV, and the count of
# admitted (vt > 0) strict passes of every triplet-content P_F set below the in-band maximum 8.07e13 GeV
st = [e for k, j in d2['jobs'].items() if (k.startswith('S|') or k.startswith('S-profile')) for e in j.get('exact', []) if strict_pass(e)[1]]
say('addendum: BAU-S S+profile strict n = %d, fraction with M_3 < 1e14 = %.3f, M_3 < 8.07e13: %d'
    % (len(st), sum(1 for e in st if max(e['M']) < 1e14) / len(st), sum(1 for e in st if max(e['M']) < 8.07e13)))
(pathlib.Path(__file__).with_name('r1_record_m3_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')
