"""Dev unit test (not a DIP run) of dip_run.py.  BLINDNESS: every numerical piece runs on a FAKE U set (the 'primary'
point is M_t = 174.0 GeV, the other points are shifted from it), so no frozen setting of sec. 1.6 / 5.1 is evaluated;
T0 uses a 40-point m_lightest grid, 16 x 16 phases and 1 polish; the Haar seed is not the frozen one; the structure
labels are synthetic (the protocol's expected outcomes, then deliberate alternatives).  RESULTS / SCRATCH are
redirected to fake_results_run/ (nothing is written to SR/results).
Parts: (1) load_structure failure modes; (2) main() on the fake configuration (plumbing, JSON); (3) label logic of
sec. 8.3 under synthetic scenarios, reusing the fake B-results."""
import sys, pathlib, json, shutil, time, copy
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_run as R  # noqa: E402
C = R.C
import numpy as np  # noqa: E402

t00 = time.time()
orig = sys.stdout, sys.stderr
FAKE = HERE / 'fake_results_run'
if FAKE.exists():
    shutil.rmtree(FAKE)
FAKE.mkdir()
C.RESULTS, C.SCRATCH = FAKE, FAKE / 'dip_scratch'
# ---------------------------------------------------------------- fake U set (NOT the frozen one)
FAKE_U = (('primary', dict(Mt=174.0)), ('SM loops 1', dict(Mt=174.0, loops=1)),
          ('alpha_s +1 sigma', dict(Mt=174.0, alphas=0.1195)), ('V7', dict(Mt=174.0, v7=True)))
C.SM_U_POINTS = FAKE_U
R.U_LABELS = [l for l, _ in FAKE_U]
R.SM_KW = {l: k for l, k in FAKE_U}
C.T0_GRID = np.logspace(-6, -1, 40)
C.T0_NM = dict(xatol=1e-4, fatol=1e-2, maxiter=200)      # test only: a cheaper polish
C.SEED_T0_HAAR = 424242
_build = R.T0Builder.build


def fast_build(self, label, order='NO', P=None, ngrid=90, npol=5, **over):
    return _build(self, label, order, P, 16, 1, **over)


R.T0Builder.build = fast_build
EXPECTED = dict(S1='HOLDS', S1i_PQ_P='PQ-OPEN', S1i_PQ_noP='PQ-OPEN', S2_A4p='CONTRAST', S2_A4n='CONTRAST',
                S2_noP_A4p='CONTRAST', S2_noP_A4n='CONTRAST', S3c='STRUCTURE-CERTIFIED', S3d_C0='NOT-RUN',
                S3d_VPQ='FAILS', S4='PASS', S5='SR-PS-GENERIC', S6='PASS', S7='NO-RELATION',
                S8='Z2-STRINGS(M2) / NONE(M3)', S9='NATIVE', S10='VERIFIED')


def write(name, obj):
    (FAKE / name).write_text(json.dumps(obj), encoding='utf-8')


ctrl = {'run': 9, 'all_pass': True, 'controls': {k: {'pass': True} for k in C.CONTROL_NAMES}}
write('dip_controls.json', ctrl)
write('dip_controls_run9.json', ctrl)

# ---------------------------------------------------------------- (1) load_structure failure modes
print('(1) load_structure failure modes')
for lab, rec in (('missing file', None), ('wrong run', dict(run=8, labels=EXPECTED)),
                 ('missing key', dict(run=9, labels={k: v for k, v in EXPECTED.items() if k != 'S5'})),
                 ('bad value', dict(run=9, labels=dict(EXPECTED, S1='MAYBE')))):
    (FAKE / 'dip_structure.json').unlink(missing_ok=True)
    if rec is not None:
        write('dip_structure.json', rec)
    try:
        R.load_structure(9)
        print('  %-12s ERROR: no abort' % lab)
    except SystemExit as ex:
        sys.stdout, sys.stderr = orig
        print('  %-12s aborts (code %s)' % (lab, ex.code))
write('dip_structure.json', dict(run=9, labels=EXPECTED, summary={'note': 'synthetic'}))
write('dip_structure_run9.json', dict(run=9, labels=EXPECTED))
S, _ = R.load_structure(9)
print('  valid record loaded: %d labels' % len(S))
# dip_structure.py's own schema (its main(): rec['labels'])
DS_LABELS = {'S1': 'HOLDS', 'S1(i) PQ record (P) [C0]': 'PQ-OPEN', 'S1(i) PQ record (noP) [V-noP]': 'PQ-OPEN',
             'S1(i) internal controls passed': True,
             'S2': {v: ['CONTRAST', 'CONTRAST'] for v in ('C0', 'V-noP', 'V-K', 'V-MIN', 'V-mu', 'V-GF', 'V-FL')}
             | {'V-M3': ['CONTRAST', 'NO-CONTRAST'], 'V-M1': ['CONTRAST', 'NO-CONTRAST']},
             'S2 control S_L S_R^dag': True, 'S3(a)': 'HOLDS', 'S3(b)': 'HOLDS', 'S3(c)': 'STRUCTURE-CERTIFIED',
             'S3(d) C0': 'NOT RUN', 'S3(d) V-PQ': 'FAILS', 'A10 FORCED in C0 (OD5)': 'no', 'S4': 'RECORDED',
             'S5': 'SR-PS-GENERIC', 'S6': 'RECORDED', 'S7': 'NO-RELATION', 'S8': 'Z2-STRINGS(M2) / NONE(M3)',
             'S9': 'NATIVE', 'S10': 'VERIFIED'}
write('dip_structure.json', dict(run=9, labels=DS_LABELS))
write('dip_structure_run9.json', dict(run=9, labels=DS_LABELS))
S_ds, _ = R.load_structure(9)
sys.stdout, sys.stderr = orig
print('  dip_structure-schema record loaded: flat keys %s ; S2_by_variant V-M1 = %s' % (
    {k: S_ds[k] for k in ('S1i_PQ_P', 'S1i_PQ_noP', 'S2_A4p', 'S2_A4n', 'S2_noP_A4p', 'S3c', 'S3d_C0', 'S3d_VPQ')},
    S_ds['S2_by_variant']['V-M1']))
bad = dict(DS_LABELS, S2={k: v for k, v in DS_LABELS['S2'].items() if k != 'V-mu'})
write('dip_structure.json', dict(run=9, labels=bad))
(FAKE / 'dip_structure_run9.json').unlink()
try:
    R.load_structure(9)
    print('  ERROR: incomplete per-variant S2 did not abort')
except SystemExit as ex:
    sys.stdout, sys.stderr = orig
    print('  per-variant S2 missing V-mu aborts (code %s)' % ex.code)
write('dip_structure.json', dict(run=9, labels=EXPECTED, summary={'note': 'synthetic'}))
write('dip_structure_run9.json', dict(run=9, labels=EXPECTED))

# ---------------------------------------------------------------- (2) main() on the fake configuration
print('(2) main() on the fake configuration')
t0 = time.time()
line = R.main(['--run', '9'])
sys.stdout, sys.stderr = orig
rec = json.loads((FAKE / 'dip_run_run9.json').read_text(encoding='utf-8'))
print('  main finished in %.0f s ; JSON keys %s' % (time.time() - t0, sorted(rec)))
print('  verdict line (FAKE inputs):', line)
print('  T0 settings: U_NO %d, U_IO %d, C %d, haar %d ; IO re-run %s' % (len(rec['T0']['U_NO']), len(rec['T0']['U_IO']),
      len(rec['T0']['C']), len(rec['T0']['haar']), rec['T0']['IO_rerun']))
print('  overall:', {k: v['label'] for k, v in rec['overall'].items()}, '; RV-100 N:', rec['RV100']['overall_N']['label'])
print('  implementation choices recorded: %d' % len(rec['implementation_choices']))

# ---------------------------------------------------------------- (3) label logic under synthetic scenarios
print('(3) label logic (fake B-results, synthetic structure labels)')
sys.stdout = open(HERE / 'scratch' / 'test_run_pieces_quiet.txt', 'w', encoding='utf-8')
pts = R.sm_points()
B1 = R.b1_all(pts)
B2, ps_menu, ps_m3 = R.b2_all(pts)
B3 = R.b3_all(pts, ps_menu, ps_m3)
B9 = R.b9_all(pts, B1, EXPECTED)
B6 = R.b6_all(pts, B3)
sys.stdout.close()
sys.stdout = orig[0]
p = pts['primary']
T0s = dict(label='T0-ALLOWED', flags=['D2-TENSION'], variant_labels={'carrier M3 (c_f = 4)': 'T0-ALLOWED',
           'V-mu x3': 'T0-ALLOWED', 'V-mu /3': 'T0-ALLOWED', 'eta = 1': 'T0-ALLOWED'}, fragile_from=[])
X = dict(mR0=p['mR'], Lambda0=B2['MENU-LR']['rows']['primary']['Lambda'], w0=B3['primary']['w'],
         Lambda_MIN=B2['MIN-LR']['rows']['primary']['Lambda'], strings_M2=B9['strings_M2'],
         B1={k: B1[k] for k in ('C0', 'V-mu x3', 'V-mu /3')}, B2={k: B2[k] for k in ('MENU-LR', 'MIN-LR')}, B6=B6,
         T0=T0s, B9=B9, ratio_Zp_WR={'M2': 2.30, 'M3': 1.63}, f_max=B3['primary']['f_max'],
         f_max_cf4=B3['primary']['f_max_cf4'])


def run_scenario(name, over=None, factor=10.0, broken=(), T0=None, B6x=None):
    S = dict(EXPECTED)
    S.update(over or {})
    Xs = dict(X)
    if T0 is not None:
        Xs['T0'] = T0
    if B6x is not None:
        Xs['B6'] = B6x
    ev = R.Evaluator(S, Xs)
    out = {}
    for rd in ('N', 'G', 'PQ'):
        items, var = ev.table(rd, factor)
        out[rd] = R.overall_label(items, rd, S, list(broken))
    print('  %-44s N: %-16s %-18s | G: %-14s | PQ: %-16s %s' % (
        name, out['N']['label'], out['N']['qualifying'] + ([out['N']['sub']] if out['N']['sub'] else []),
        out['G']['label'], out['PQ']['label'], out['PQ']['qualifying']))
    return out, ev


o, ev = run_scenario('expected structure outcome')
print('    reading-N A4p tuple:', {k: ev.table('N')[0]['A4p'][k] for k in R.TUPLE_KEYS}, 'why:',
      ev.table('N')[0]['A4p']['why'][:160])
print('    reading-G reasons:', o['G']['reasons'])
items, var = ev.table('N')
print('    FRAGILE items (reading N):', {i: t['fragile_from'] for i, t in items.items() if t['FRAGILE']})
run_scenario('S1 UNDECIDED', dict(S1='UNDECIDED'))
run_scenario('S1 FAILS', dict(S1='FAILS'))
o, _ = run_scenario('S2 A4p NO-CONTRAST', dict(S2_A4p='NO-CONTRAST'))
print('    reasons N:', o['N']['reasons'])
run_scenario('S2 A4p UNDECIDED', dict(S2_A4p='UNDECIDED'))
o, ev = run_scenario('PQ-CLOSED and S3(d) C0 HOLDS', dict(S1i_PQ_P='PQ-CLOSED', S3d_C0='HOLDS', S3d_VPQ='HOLDS'))
t = ev.table('N')[0]['A10']
print('    A10 (N):', {k: t[k] for k in R.TUPLE_KEYS}, t['flags'])
o, ev = run_scenario('PQ-OPEN, S3(d) V-PQ HOLDS', dict(S3d_VPQ='HOLDS'))
t = ev.table('PQ')[0]['A10']
print('    A10 (PQ):', {k: t[k] for k in R.TUPLE_KEYS}, t['why'])
o, ev = run_scenario('S5 SR-NCG', dict(S5='SR-NCG'))
t = ev.table('N')[0]['A6']
print('    A6 (N):', {k: t[k] for k in R.TUPLE_KEYS}, 'FRAGILE from', t['fragile_from'])
o, ev = run_scenario('RV-100 (factor 100)', factor=100.0)
t = ev.table('N', 100.0)[0]['A4p']
print('    A4p RV-100 FRAGILE from', t['fragile_from'])
run_scenario('B6(a) failure', broken=['B6(a) failure'])
run_scenario('T0 variant flips', T0=dict(T0s, variant_labels=dict(T0s['variant_labels'], **{'eta = 1': 'T0-EXCLUDED'}),
                                          fragile_from=['eta = 1'], flags=['D2-TENSION', 'FRAGILE']))
b6x = copy.deepcopy(B6)
b6x['c_label'] = 'EXCLUDED'
run_scenario('B6(c) EXCLUDED (A2 forced)', B6x=b6x)
x2 = dict(X)
run_scenario('S2 noP A4p NO-CONTRAST (V-noP)', dict(S2_noP_A4p='NO-CONTRAST'))
ev = R.Evaluator(EXPECTED, X)
items, var = ev.table('N')
print('    V-noP A4p tuple:', {k: var[('V-noP', 'A4p')]['tuple'][k] for k in R.TUPLE_KEYS})
print('    V-M3 A4n diff:', var[('V-M3', 'A4n')]['diff'], '; V-noP A9 diff:', var[('V-noP', 'A9')]['diff'],
      '; V-FL A7 diff:', var[('V-FL', 'A7')]['diff'], '; V-K B2:', var[('V-K', 'B2')])
print('    disc C0 A4p:', ev.disc('C0', 'A4p', 'CONSTRUCTION-SPECIFIC', 10.0)['why'])
print('    disc V-mu x3 A4p:', ev.disc('V-mu x3', 'A4p', 'CONSTRUCTION-SPECIFIC', 10.0)['why'])
print('    disc V-K A4p:', ev.disc('V-K', 'A4p', 'CONSTRUCTION-SPECIFIC', 10.0)['why'])
print('    disc C0 A4n:', ev.disc('C0', 'A4n', 'CONSTRUCTION-SPECIFIC', 10.0)['why'])
print('    disc A3 (R-SS):', ev.disc('C0', 'A3', 'PS-GENERIC', 10.0)['why'])
ev = R.Evaluator(S_ds, X)
items, var = ev.table('N')
print('    dip_structure schema: A4n FRAGILE from', items['A4n']['fragile_from'], '; overall N:',
      R.overall_label(items, 'N', S_ds, [])['label'])
# main() once more on the dip_structure schema (T0 with 2 Haar draws; the record must go through end to end)
write('dip_structure.json', dict(run=9, labels=DS_LABELS))
write('dip_structure_run9.json', dict(run=9, labels=DS_LABELS))
(FAKE / 'dip_run_run9_output.txt').rename(FAKE / 'dip_run_run9_output_first.txt')
_t0all = R.t0_all
R.t0_all = lambda ctx, pts, b3: _t0all(ctx, pts, b3, n_haar=2)
line2 = R.main(['--run', '9'])
sys.stdout, sys.stderr = orig
print('  main() on the dip_structure schema: verdict (FAKE inputs):', line2[:200])
shutil.rmtree(FAKE, ignore_errors=True)
print('done in %.0f s' % (time.time() - t00))
