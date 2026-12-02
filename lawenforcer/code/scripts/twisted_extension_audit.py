"""Administrative integrity audit; no new physical computation."""
from pathlib import Path
import hashlib,json,re
root=Path('..');out=root/'results'
note=(root/'RESULTS_2026-09-21_twisted_extension.md').read_bytes()
marker=b'(Results follow below; nothing above this line was edited after the run.)'
ends=[m.end() for m in re.finditer(re.escape(marker),note)]
expected=['f174d3d1443f93a2fec0d68ade6c12cd26fc3bbf59d83ce726566a311c766982',
          '84116a84c9a4dd63b354ded9d07da957fa3e75ca5794834c7361dbf80211f5c7']
actual=[hashlib.sha256(note[:n]).hexdigest() for n in ends]
assert actual==expected,(actual,expected)
print('Frozen prefixes unchanged:',actual)
main=json.loads((out/'twisted_extension.json').read_text(encoding='utf-8'))
scope=json.loads((out/'twisted_extension_scope.json').read_text(encoding='utf-8'))
assert len(main['checks'])==26 and all(main['checks'].values())
assert len(scope['checks'])==7 and all(scope['checks'].values())
assert main['physical_status']=={
    'P1_positive_physical_kinetic':'FAIL',
    'P2_stable_SM_high_scale_selfadjoint_vacuum':'FAIL',
    'P3_Higgs_matching_and_quantum_tests':'NOT REACHED'}
assert hashlib.sha256(Path('twisted_extension.py').read_bytes()).hexdigest()==main['source_sha256']
assert 'ALL 26 EXACT MATHEMATICAL CHECKS PASS' in (out/'twisted_extension_run1_output.txt').read_text(encoding='utf-8')
assert 'ALL 7 SCOPE CHECKS PASS' in (out/'twisted_extension_scope_run2_output.txt').read_text(encoding='utf-8')
files=['RESULTS_2026-09-21_twisted_extension.md','TWISTED_EXTENSION_2026-09-21.md',
       'scripts/twisted_extension.py','scripts/twisted_extension_scope.py','scripts/twisted_extension_audit.py',
       'results/twisted_extension_run1_output.txt','results/twisted_extension.json',
       'results/twisted_extension_run1_source.py.txt',
       'results/twisted_extension_scope_run1_output.txt','results/twisted_extension_scope_run1_source.py.txt',
       'results/twisted_extension_scope_run1_failed.json',
       'results/twisted_extension_scope_run2_output.txt','results/twisted_extension_scope_run2_source.py.txt',
       'results/twisted_extension_scope.json']
hashes={p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files}
manifest={'frozen_prefix_sha256':actual,'mathematical_checks':33,
          'physical_status':main['physical_status'],'sha256':hashes}
(out/'twisted_extension_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print('Successful exact mathematical checks: 33')
print('Physical P1 FAIL; P2 FAIL; P3 NOT REACHED')
print('Retained failed scope run: structural equality defect, corrected in run 2')
print('Hashed artifact count:',len(hashes))
print('Integrity audit PASS')
