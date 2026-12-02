"""Test MP-SC: applies the frozen rules of ../PROTOCOL_MPSC.txt literally to the records of mpsc_run.py, and scores the
hand predictions Z1-Z6 as written. Written before any point record was read.
Usage: py -3.11 mpsc_analyze.py > mpsc_analyze_run1_output.txt ; writes mpsc_verdicts.json."""
import sys, math, json, glob, pathlib, hashlib
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
LN125 = math.log(1.25)
proto = (HERE.parent / 'PROTOCOL_MPSC.txt').read_bytes()
MARK = b'----- marker: everything above this line is frozen -----'
PH = hashlib.sha256(proto[:proto.index(MARK)]).hexdigest()
assert PH in (HERE / 'FREEZE_WITNESS_MPSC.txt').read_text(encoding='utf-8')
print('protocol prefix sha256', PH)


def word_of(r):
    if r.get('Lstar') is None:
        return 'SC-NO-FIXED-POINT'
    if not r['K_ok']:
        return 'SC-CHECK-FAIL'
    a = abs(math.log(r['rho_re']))
    if a <= r['u']:
        return 'SC-CONSISTENT'
    if a <= LN125:
        return 'SC-WITHIN-HO'
    return 'SC-OUTSIDE'


P = []
for fn in sorted(glob.glob(str(HERE / 'mpsc_points_w*.jsonl'))):
    for l in open(fn, encoding='utf-8'):
        P.append(json.loads(l))
keys = {(tuple(r['case']), r['fit'], r['which']) for r in P}
print(f'point records {len(P)}, distinct {len(keys)} (expected 24)')
assert all(r['protocol_sha256'] == PH for r in P)
for r in P:
    w = word_of(r)
    assert w == r['word'], (r['case'], r['fit'], r['which'], w, r['word'])

CLASSES = ['SC-CONSISTENT', 'SC-WITHIN-HO', 'SC-OUTSIDE', 'SC-CHECK-FAIL', 'SC-NO-FIXED-POINT']
out = dict(protocol_sha256=PH, n=len(P), counts={})
for lab, sel in (('all', P), ('1L', [r for r in P if r['which'] == '1L']), ('2L', [r for r in P if r['which'] == '2L'])):
    out['counts'][lab] = {c: sum(1 for r in sel if r['word'] == c) for c in CLASSES}
if out['counts']['all']['SC-CONSISTENT'] > 0:
    overall = 'MP-SC-HOLDS'
elif out['counts']['all']['SC-WITHIN-HO'] > 0:
    overall = 'MP-SC-UNDECIDED'
else:
    overall = 'MP-SC-FAILS'
out['overall'] = overall
print('\nOVERALL (frozen rule):', overall)
for lab in ('all', '1L', '2L'):
    print(f'  counts {lab}: ' + ', '.join(f'{c} {out["counts"][lab][c]}' for c in CLASSES))

print('\nPER POINT')
print('case            fit      k   Lambda*      /MP     /Lsc    mR(own)/mR  MWR\'/mR  rho\'    ln rho\'   u       '
      'steps  B\'>0 hess D5   word')
fp = [r for r in P if r.get('Lstar') is not None]
for r in sorted(P, key=lambda r: (r['case'][1], -r['case'][0], r['fit'], r['which'])):
    if r.get('Lstar') is None:
        print(f"{str(r['case']):15s} {r['fit']:7s} {r['which']}  no fixed point ({r.get('fp_method')})  -> {r['word']}")
        continue
    K = r['K']
    print(f"{str(r['case']):15s} {r['fit']:7s} {r['which']}  {r['Lstar']:.4e}  {r['Lstar_over_MP']:.4f}  "
          f"{(r['Lstar_over_Lsc'] or float('nan')):.4f}  {r['mR_own_ratio']:.4f}      {r['MWR_re_over_mR']:.4f}   "
          f"{r['rho_re']:.4f}  {r['ln_rho_re']:+.4f}  {r['u']:.4f}  {r['fp_steps']:3d}    {int(K['B_pos'])}    "
          f"{int(K['hess_ok'])}    {int(K['D5_first'])}   {r['word']}")


def rng(vals):
    vals = [v for v in vals if v is not None]
    return [min(vals), max(vals)] if vals else None


for lab, sel in (('all', fp), ('1L', [r for r in fp if r['which'] == '1L']), ('2L', [r for r in fp if r['which'] == '2L'])):
    out[f'ranges_{lab}'] = dict(rho_re=rng([r['rho_re'] for r in sel]), ln_rho_re=rng([r['ln_rho_re'] for r in sel]),
                                Lstar=rng([r['Lstar'] for r in sel]), Lstar_over_MP=rng([r['Lstar_over_MP'] for r in sel]),
                                Lstar_over_Lsc=rng([r['Lstar_over_Lsc'] for r in sel]),
                                MWR_re_over_mR=rng([r['MWR_re_over_mR'] for r in sel]),
                                mR_own_ratio=rng([r['mR_own_ratio'] for r in sel]), u=rng([r['u'] for r in sel]),
                                fp_steps=rng([r['fp_steps'] for r in sel]),
                                iter_change=rng([r.get('iter_change') for r in sel]),
                                sph_min=rng([r['sph_min'] for r in sel]), B_re=rng([r['B_re'] for r in sel]))
    print(f'\nRANGES {lab}: ' + json.dumps(out[f'ranges_{lab}']))

# alpha_s reading
A = []
for fn in sorted(glob.glob(str(HERE / 'mpsc_alphas_w*.jsonl'))):
    for l in open(fn, encoding='utf-8'):
        A.append(json.loads(l))
print(f'\nALPHA_S READING ({len(A)} of 3 cases)')
for a in A:
    print(f"  {a['case']} {a['fit']}: alpha_s^SC {a.get('alphas_SC')}, pull {a.get('pull')}, ln rho' at central "
          f"{a.get('ln_rho_central')}, slope {a.get('slope')}, HO width {a.get('width_HO')}"
          + (f", error {a['error']}" if 'error' in a else '') + (f", note {a['note']}" if 'note' in a else ''))
out['alphas'] = [{k: a.get(k) for k in ('case', 'fit', 'alphas_SC', 'pull', 'ln_rho_central', 'slope', 'width_HO',
                                        'ln_rho_lo', 'ln_rho_hi', 'error', 'note')} for a in A]

# predictions as written
Z = {}
Z['Z1'] = bool(fp and len(fp) == 24 and all(r['fp_steps'] <= 6 and r['fp_method'] == 'iteration' for r in fp))
lnm = [math.log(r['Lstar_over_MP']) for r in fp]
Z['Z2_size'] = bool(lnm and all(abs(x) <= 0.25 for x in lnm))
Z['Z2_up_count'] = f"{sum(1 for x in lnm if x > 0)} of {len(lnm)} up"
Z['Z3'] = bool(out['counts']['all']['SC-CONSISTENT'] == 0 and fp and all(0.70 <= r['rho_re'] <= 0.95 for r in fp))
Z['Z3_no_consistent'] = bool(out['counts']['all']['SC-CONSISTENT'] == 0)
Z['Z4_predicted_word'] = 'MP-SC-UNDECIDED'; Z['Z4'] = bool(overall == 'MP-SC-UNDECIDED')
Z['Z5'] = bool(fp and all(r['K']['D5_first'] for r in fp) and len(fp) == 24)
sc = [a.get('alphas_SC') for a in A]
Z['Z6'] = bool(len(A) == 3 and all(x is not None and 0.120 <= x <= 0.126 for x in sc))
out['predictions'] = Z
print('\nPREDICTIONS (as written): ' + json.dumps(Z))
json.dump(out, open(HERE / 'mpsc_verdicts.json', 'w', encoding='utf-8'), indent=1)
print('\nwrote mpsc_verdicts.json')
