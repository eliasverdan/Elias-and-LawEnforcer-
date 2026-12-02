# Referee scratch, round 2: run Test S's set-(a) loader (tss_common.load_set_a, sha 988cb5cb...) on a record written by
# the FROZEN Test BAU-L code in its own dry mode (SR/notes/test_bau_l_2026-09-30/dry/baul_run_run5.json: synthetic texture,
# not physics).  The copy's top-level flags are patched (dry_run/synthetic False, a test prefix, run 1, card F-L's
# synthetic flag and 'strict' count) so that the structural checks run on Test BAU-L's real field layout.  No real Test
# BAU-L output is read; nothing is written outside NOTES/referee_scratch/.
import sys, json, copy, pathlib, shutil
HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[2]
sys.path.insert(0, str(SR / 'scripts'))
import tss_common as T   # noqa: E402

src = SR / 'studies/test_bau_l_2026-09-30/dry/baul_run_run5.json'
d0 = json.loads(src.read_text(encoding='utf-8'))
TEST_PREFIX = 'R' * 64
work = HERE / 'baul_fmt'
if work.exists():
    shutil.rmtree(work)
work.mkdir()


def patched(d):
    d = copy.deepcopy(d)
    d.update(run=1, frozen_prefix_sha256=TEST_PREFIX, dry_run=False, synthetic=False)
    d['card_FL']['synthetic'] = False
    d['card_FL']['counts']['strict'] = sum(1 for x in d['card_FL']['rows']
                                           if x.get('evaluated') and x.get('reproduced') and x.get('strict_L'))
    return d


def trial(name, d, expect_ok):
    p = work / 'baul_run_run1.json'
    p.write_text(json.dumps(d), encoding='utf-8')
    try:
        res = T.load_set_a(run_n=1, root=work, expected_prefix=TEST_PREFIX, log=lambda *a: None)
        ok = True
        info = 'set (a) %d (P %d, PZ %d, both %d), (a\') %d, dup %d, records %s, labels dc=%s L-II=%s L-II+=%s' % (
            len(res['a']), res['n_parity']['P'], res['n_parity']['PZ'], res['n_both'], len(res['a_prime']), res['n_dup'],
            res['n_records'], res['labels']['doublet_content']['label'], res['labels']['L_II']['primary'],
            res['labels']['L_II_plus']['primary'])
    except RuntimeError as e:
        ok, info, res = False, str(e)[:160], None
    print('%-44s expected %-7s got %-7s %s' % (name, 'accept' if expect_ok else 'refuse', 'accept' if ok else 'refuse', info))
    return res


base = patched(d0)
res = trial('dry v4 record, patched flags', base, True)
if res:
    for e in res['a']:
        print('   entry', e['source'], e['card'], 'parities', e['parities'], 'vt sign', '+' if e['vt'] > 0 else '-',
              'cls', e['cls'])
# independent recount of the strict passes per cone job on the JSON (float conversion of strings)
for k in T.BAUL_CARD_KEYS:
    ex = base['jobs'][k]['exact']
    n = sum(1 for e in ex if T.strict_pass(e))
    print('   job %-12s strict (Test S predicate on JSON) %d ; n_passing_strict %s' % (k, n, base['jobs'][k]['summary']['n_passing_strict']))

# break tests on the real layout
b = copy.deepcopy(base); b['verdict']['L-II union']['strict_records']['H2'] = b['verdict']['L-II union']['strict_records']['H2'][:-1]
trial('union record dropped (H2)', b, False)
b = copy.deepcopy(base); r = b['verdict']['L-II union']['strict_records']['H1'][0]; r['sgn'] = 1
trial('union record with vt > 0', b, False)
b = copy.deepcopy(base); r = b['verdict']['L-II union']['strict_records']['H1'][0]; r['card'] = 'V4-L'
trial('union record of V4-L', b, False)
b = copy.deepcopy(base); b['jobs']['L-II-U|H1']['summary']['n_passing_strict'] = 3
trial('n_passing_strict mismatch L-II-U|H1', b, False)
b = copy.deepcopy(base); del b['verdict']['doublet content']
trial('doublet content missing', b, False)
b = copy.deepcopy(base); b['card_FL_status'] = 'FAILED: x'
trial('card F-L failed', b, False)
b = copy.deepcopy(base); b['verdict']['L-II union']['strict_records']['H1'][0]['M'][2] *= 1.000001
trial('record spectrum differs at 1e-6', b, False)
b = copy.deepcopy(base); b['verdict']['L-II union']['strict_records']['H1'][0]['M'][2] *= (1 + 1e-11)
trial('record spectrum differs at 1e-11 (below the key)', b, True)
# an exact point of a cone job written with a string 'inf' R_lo
b = copy.deepcopy(base)
for e in b['jobs']['L-II-U|H1']['exact']:
    if T.strict_pass(e):
        e['R_lo'] = 'inf'
        break
trial("strict point with R_lo 'inf' (JSON form)", b, True)
# the unrecorded verdict item 'L-II+' strict_records missing entirely
b = copy.deepcopy(base); del b['verdict']['L-II+']['strict_records']
trial("L-II+ without 'strict_records' (0 strict)", b, True)
