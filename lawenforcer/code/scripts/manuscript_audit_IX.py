"""Read-only scientific evidence audit; writes only this revision's audit outputs."""
from pathlib import Path
from decimal import Decimal, InvalidOperation, localcontext
import json, re, hashlib, collections

ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'../archive/papers/reading_A'
RESULT=ROOT/'results'
baseline=json.loads((RESULT/'manuscript_IX_baseline.json').read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
# The baseline accidentally included its own still-open redirected log.
# It is an IX artefact, not historical research. Keep the baseline intact
# and report this single explicit scope correction.
excluded={'results/manuscript_snapshot_IX_output.txt'}
history={p:h for p,h in baseline['historical_files'].items() if p not in excluded}
changed=[p for p,h in history.items() if not (ROOT/p).exists() or sha(ROOT/p)!=h]
assert not changed, changed
print('BASELINE_SCOPE_CORRECTION_ONE_CURRENT_LOG',sorted(excluded))
print('HISTORICAL_FILES_UNCHANGED',len(history))
for p,d in baseline['manuscript_originals'].items():
    assert sha(ROOT/d['snapshot'])==d['sha256'], p
print('ORIGINAL_SNAPSHOTS_BYTE_EQUAL',len(baseline['manuscript_originals']))

sources={p.name:p.read_text(encoding='utf-8') for p in P.glob('*.tex')}
alltext='\n'.join(sources.values())
assert not re.search(r'[\x00-\x08\x0b\x0c\x0e-\x1f]',alltext),'Control character in TeX'
assert not re.search(r'(?<![\\a-zA-Z])(widetilde|mathcal|mathrm|operatorname)',alltext),'Bare TeX command name'
labels=re.findall(r'\\label\{([^}]+)\}',alltext)
refs=re.findall(r'\\(?:eqref|ref|pageref)\{([^}]+)\}',alltext)
cites=[k.strip() for x in re.findall(r'\\cite\{([^}]+)\}',alltext) for k in x.split(',')]
bib=re.findall(r'\\bibitem\{([^}]+)\}',alltext)
assert len(labels)==len(set(labels)),collections.Counter(labels)
assert not set(refs)-set(labels),set(refs)-set(labels)
assert not set(cites)-set(bib),set(cites)-set(bib)
includes=re.findall(r'\\input\{([^}]+)\}',sources['main.tex'])
assert all((P/(x+'.tex')).exists() for x in includes)
for n in ['main.tex','sec1_intro.tex','sec3_triple.tex','sec8_status.tex']:
    assert '\\InputInventory\n' in sources[n] and '\\InputConventions\n' in sources[n]
print('SOURCES',len(sources),'LABELS',len(labels),'CITATIONS',len(set(cites)),'UNRESOLVED',0)
paths=re.findall(r'\\path\{([^}]+)\}',sources['appB_dynamics.tex'])
missing=[]
for x in paths:
    if '*' in x or x.endswith('/'):continue
    if not any((base/x).exists() for base in [ROOT,ROOT/'scripts',RESULT]):missing.append(x)
assert not missing,missing
print('EVIDENCE_FILE_REFERENCES_RESOLVE',len(paths))

# Explicit claim-level checks in their named records.
def data(name):return json.loads((RESULT/name).read_text(encoding='utf-8'))
fl=data('matching_VIII_flavour_summary.json')
assert (fl['total_saved_cases'],fl['old_meson_accepted'],len(fl['all_saved_cases_passing_stated_screens']))==(77,11,0)
ops=data('repair_V_operators.json')
assert ops['full_singlets_degrees0to4']==[1,0,7,0,46]
assert ops['mixed_basis_exact_rank']==13 and ops['all_infinitesimal_mixed_tests']==273
assert ops['mixed_basis_13by13_determinant']=='2362557015088580788913401275'
phase=data('repair_V_phase_selection.json')
assert phase['full_neutral_singlets_degrees0to4']==[1,0,5,0,26]
neutral=data('matching_VIII_finite_w_neutral.json')
assert neutral['even_inertia']==[3,0,0] and neutral['odd_inertia']==[1,2,0]
assert Decimal(neutral['h2_mass2_minus_A_mass2_GeV2'])<0
match=data('matching_VIII_certificates.json')
assert set(match['fierz_raw_tensor_residuals'].values())=={'0'}
assert match['operator_fierz_coefficients']=={'LL':1,'RR':1,'LR':-2,'RL':-2}
print('STRUCTURED_CLAIM_CHECKS PASS')

# Decimal-value provenance: all long reported decimals/scientific values
# in the new sections are compared with saved machine-readable values.
# This audits transcription and rounding, not the underlying physics.
pool=[]
def add(v,where):
    try:
        d=Decimal(str(v))
        # Log hashes can resemble enormous scientific-notation numbers.
        # All recorded physical quantities/residuals are within this bound.
        if d.is_finite() and abs(d.adjusted())<400:
            pool.append((d.copy_abs(),where,str(v)))
    except InvalidOperation:pass
def walk(obj,where):
    if isinstance(obj,dict):
        for k,v in obj.items():walk(v,where+'/'+k)
    elif isinstance(obj,list):
        for k,v in enumerate(obj):walk(v,where+'/'+str(k))
    elif not isinstance(obj,bool):add(obj,where)
for p in RESULT.glob('*.json'):
    if re.search(r'(III|IV|_V_|VI|VII|VIII|quanta_shear|shear_)',p.name) and 'baseline' not in p.name and 'manifest' not in p.name:
        walk(json.loads(p.read_text(encoding='utf-8')),p.name)
for p in RESULT.glob('*output.txt'):
    if re.search(r'(III|IV|_V_|VI|VII|VIII|quanta_shear|shear_)',p.name):
        log=p.read_text(encoding='utf-8',errors='replace')
        for m in re.finditer(r'(?<![\w.])[+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?',log):
            add(m.group(),p.name+':'+str(log[:m.start()].count('\n')+1))
# Two displayed unit conversions, stated explicitly rather than adding
# arbitrary transformed values to the pool.
nu=data('neutrinos_VI_results.json')
add(nu['cutoff_GeV']/1000,'neutrinos_VI_results.json/cutoff_GeV divided by 1000 (TeV)')
add(max(nu['relative_light_mass_deviations'])*100,'neutrinos_VI_results.json/max relative_light_mass_deviations times 100 (percent)')
probe=data('matching_VIII_leading_log_probe.json')
add(probe['records'][0]['relative_to_tree']*100,'matching_VIII_leading_log_probe.json/records/0/relative_to_tree times 100 (percent)')
pattern=re.compile(r'(?<![\w.])(?P<num>\d+\.\d+)(?:\\times10\^(?:\{(?P<ex>[+-]?\d+)\}|(?P<exshort>\d)))?')
records=[];unmatched=[]
for name in ['sec9_dynamics.tex','sec10_flavour.tex','sec11_quantum.tex','appB_dynamics.tex']:
    tex=sources[name]
    for m in pattern.finditer(tex):
        exponent=m['ex'] or m['exshort']
        raw=m['num']+('e'+exponent if exponent else '')
        value=Decimal(raw)
        # Short exact inputs (e.g. 0.1 or 172.5), equation-source numbers
        # and integer counts are reviewed in the printed input lists and
        # explicit structural assertions, not treated as fitted decimals.
        if len(m['num'].replace('.','').lstrip('0'))<5 and not exponent:continue
        tolerance=Decimal('0.6')*(Decimal(10)**value.as_tuple().exponent)
        best=min(pool,key=lambda v:abs(v[0]-value))
        item={'source_tex':name,'line':tex[:m.start()].count('\n')+1,'printed':raw,'matched_record':best[1],'record_value':best[2],'absolute_error':str(abs(best[0]-value)),'rounding_tolerance':str(tolerance)}
        if abs(best[0]-value)>tolerance:unmatched.append(item)
        records.append(item)
(RESULT/'manuscript_IX_number_audit.json').write_text(json.dumps({'scope':'Decimal transcription/provenance only; absolute values, signs checked separately in structured claims and equation review. Short declared inputs and integer counts excluded from decimal matching.','checks':records,'unmatched':unmatched},indent=2),encoding='utf-8')
print('DECIMAL_TRANSCRIPTION_CHECKS',len(records),'UNMATCHED',len(unmatched))
for r in unmatched:print('UNMATCHED',r)
assert not unmatched,'Inspect and correct transcription or provenance; do not alter historical values.'
print('MANUSCRIPT_SOURCE_AUDIT_PASS')
