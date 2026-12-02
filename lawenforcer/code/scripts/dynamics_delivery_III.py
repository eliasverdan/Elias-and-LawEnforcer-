"""D6: UTF-8 document polish, unchanged-manuscript audit and delivery manifest."""
from pathlib import Path
import json,hashlib
R=Path('..');O=R/'results'
p=R/'DYNAMICAL_MODEL_2026-09-18.md';t=p.read_text(encoding='utf-8-sig')
needle='These are equalities at the matching scale in this model, not equalities of measured low-energy masses.'
assert needle in t
t=t.replace(needle,'Here M_nu denotes the neutrino Dirac matrix, not the observed light-neutrino Majorana matrix. No numerical seesaw fit is performed. '+needle)
p.write_text(t,encoding='utf-8')
p=R/'SUMMARY_2026-09-18_dynamics_III.md';t=p.read_text(encoding='utf-8-sig')
for a,b in [('full80','full 80'),('All21','All 21'),('has56','has 56'),('its1-positive/15-zero/56-negative','its 1-positive/15-zero/56-negative'),('has68','has 68'),('and12','and 12')]:t=t.replace(a,b)
p.write_text(t,encoding='utf-8')
prev=json.loads((O/'core_proofs_II_source_hashes.json').read_text(encoding='utf-8-sig'))
hashfile=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert all(hashfile(R/'../archive/papers/reading_A'/name)==value for name,value in prev.items())
old=json.loads((O/'core_proofs_II_delivery_manifest.json').read_text(encoding='utf-8-sig'))
assert hashfile(R/'finite_geometry_reading_A_draft.pdf')==old['pdf_sha256']
v=json.loads((O/'dynamics_III_vacuum.json').read_text(encoding='utf-8-sig'));c=json.loads((O/'dynamics_III_covariance.json').read_text(encoding='utf-8-sig'))
assert v['joint_inertia']==[68,12,0] and v['strict_H_inertia']==[1,15,56]
assert c['scalar_real_dimensions']==[8,60,12] and c['generators']==21 and c['gauge_mass_rank']==12
for f in ['dynamics_vacuum_III_output.txt','dynamics_covariance_III_output.txt']:
 out=(O/f).read_text(encoding='utf-8-sig');assert 'Traceback' not in out and 'PASS' in out
note=R/'RESULTS_2026-09-18_dynamics_III.md'
with note.open('a',encoding='utf-8') as f:
 f.write('\n\n### Delivery audit and helper correction\n\nA document-polish helper initially failed because it used the Windows default cp1252 decoder on the UTF-8 model note (UnicodeDecodeError). No mathematical result or model file was changed by that failed read. `dynamics_delivery_III.py` reran the edit with explicit UTF-8 and clarified that M_nu in the flavour map is the neutrino Dirac matrix. This is a helper defect, not a mathematical failure.\n\nThe delivery audit confirms all12 previously hashed manuscript source files and the existing PDF are byte-for-byte unchanged. The two mathematical output logs contain successful completion with no traceback; saved invariants match the declared80-field content, the spectral1/15/56 failure and the new68/12/0 result. D6 PASS. The new standalone notes, scripts and exact results are indexed and hashed in dynamics_III_delivery_manifest.json.\n')
files=[R/'DYNAMICAL_MODEL_2026-09-18.md',R/'RESULTS_2026-09-18_dynamics_III.md',R/'SUMMARY_2026-09-18_dynamics_III.md']+list(Path('.').glob('dynamics_*_III.py'))+list(O.glob('dynamics_III_*.json'))+[O/'dynamics_III_mass_spectrum.npz',O/'dynamics_vacuum_III_output.txt',O/'dynamics_covariance_III_output.txt']
files=[p for p in files if p.name!='dynamics_III_delivery_manifest.json']
manifest=dict(manuscript_sources_unchanged=len(prev),existing_pdf_unchanged=True,mathematical_runs_completed=True,scalar_dimensions=c['scalar_real_dimensions'],strict_H_inertia=v['strict_H_inertia'],new_joint_inertia=v['joint_inertia'],files={str(p):hashfile(p) for p in files})
(O/'dynamics_III_delivery_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print('D6 PASS: all',len(prev),'manuscript source hashes and existing PDF unchanged;',len(files),'new files indexed. Strict spectral failure and new effective-model success both retained.')
