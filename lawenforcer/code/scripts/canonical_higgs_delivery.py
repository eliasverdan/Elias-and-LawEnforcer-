"""Delivery checks, contact sheets and hashes for the completed Higgs investigation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'_plotdeps'))
from PIL import Image,ImageOps,ImageDraw
import json,re,hashlib,subprocess
R=Path('..');O=R/'results';P=R/'../archive/papers/reading_A'
log=(P/'main.log').read_text(encoding='utf-8',errors='replace')
bad=[line for line in log.splitlines() if line.startswith('!') or 'undefined' in line.lower() or 'Overfull' in line or 'LaTeX Warning:' in line or 'Package hyperref Warning:' in line]
print('FINAL_LATEX_PROBLEMS',bad,flush=True)
assert not bad
pages=sorted(O.glob('canonical_higgs_page-*.png'))
assert len(pages)==47
for start in range(0,len(pages),12):
    contact=Image.new('RGB',(1000,1110),'#dddddd');draw=ImageDraw.Draw(contact)
    for j,p in enumerate(pages[start:start+12]):
        im=Image.open(p).convert('RGB');im.thumbnail((238,338))
        x=(j%4)*250+(250-im.width)//2;y=(j//4)*370+23
        contact.paste(im,(x,y));draw.text(((j%4)*250+10,(j//4)*370+5),f'Page {start+j+1}',fill='black')
    out=O/f'canonical_higgs_contact_{start//12+1}.png';contact.save(out);print('CONTACT',out,flush=True)
# All exact/numerical control flags must pass. Diagnostic failures stay failures.
geo=json.loads((O/'canonical_higgs_geometry.json').read_text(encoding='utf-8'))
cc=json.loads((O/'canonical_higgs_running.json').read_text(encoding='utf-8'))
maj=json.loads((O/'canonical_higgs_majorana.json').read_text(encoding='utf-8'))
assert all(geo['checks'].values())
assert all(v for k,v in cc['checks'].items() if k.endswith('PASS'))
assert all(v for k,v in maj['checks'].items() if k.endswith('PASS'))
assert maj['joint_fit']['both_targets_fitted'] and not maj['joint_fit']['necessary_stability_diagnostics_pass']
assert all(x['mixing_angle_leading'] is None for x in cc['thresholds'] if 'local_matching_mixed_vacuum_positive' in x and not x['local_matching_mixed_vacuum_positive'])
print('SYMBOLIC_CHECK_COUNT',len(geo['checks']),flush=True)
print('CONTROL_AND_REPORTING_CHECKS_PASS; JOINT_FIT_STABILITY_DIAGNOSTIC_FAILS_AS_REPORTED',flush=True)
# A bibliography/label check supplements the TeX log.
tex='\n'.join(x.read_text(encoding='utf-8-sig') for x in P.glob('*.tex'))
labels=re.findall(r'\\label\{([^}]+)\}',tex)
assert len(labels)==len(set(labels))
assert 'structurally half of what is needed' not in tex
assert 'that\nis excluded' not in (P/'sec1_intro.tex').read_text(encoding='utf-8')
files=[R/'finite_geometry_reading_A_draft.pdf',R/'RESULTS_2026-09-21_canonical_higgs.md',R/'CANONICAL_HIGGS_TABLES_2026-09-21.md']
files += [P/x for x in ['main.tex','sec1_intro.tex','sec7_spectral.tex','sec8_status.tex','appA_numerics.tex']]
files += [p for p in (R/'scripts').glob('canonical_higgs_*.py')]
files += [p for p in O.glob('canonical_higgs_*.json') if 'delivery' not in p.name]
files += [O/x for x in ['canonical_higgs_route.png','canonical_higgs_geometry_run2_output.txt','canonical_higgs_running_run4_output.txt','canonical_higgs_majorana_output.txt','canonical_higgs_followup_run2_output.txt','canonical_higgs_latex_run9.txt']]
manifest={'pages':47,'exact_checks':len(geo['checks']),'latex_problems':bad,'visual_QA':'Contact sheets and changed pages to be inspected by agent; see results note for completed review.','files':[{'path':str(p.resolve()),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size} for p in files]}
(O/'canonical_higgs_delivery_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print('PDF_SHA256',manifest['files'][0]['sha256'],flush=True)
print('FILE_COUNT',len(files),flush=True)

