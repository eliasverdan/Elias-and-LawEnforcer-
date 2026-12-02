"""Read-only research checks, PDF contacts and delivery manifest."""
from pathlib import Path
import sys,json,re,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parent/'_plotdeps'))
from PIL import Image,ImageDraw
from pypdf import PdfReader
R=Path('..');P=R/'../archive/papers/reading_A';O=R/'results'
log=(P/'main.log').read_text(errors='replace')
bad=[l for l in log.splitlines() if l.startswith('!') or 'undefined' in l.lower() or 'Overfull' in l or 'LaTeX Warning:' in l or 'Package hyperref Warning:' in l]
print('LATEX_PROBLEMS',bad,flush=True);assert not bad
prefix=json.loads((O/'correlated_frozen_sha256.json').read_text())
frozen=(R/'RESULTS_2026-09-21_correlated_fluctuations.md').read_text(encoding='utf-8')[:prefix['prefix_length']]
assert hashlib.sha256(frozen.encode('utf-8')).hexdigest()==prefix['prefix_sha256'];print('FROZEN_PREFIX_UNCHANGED',True,flush=True)
total=0
for name in ('exact','vacuum','quantum'):
 data=json.loads((O/f'correlated_{name}.json').read_text(encoding='utf-8'));checks=data['checks'];assert all(checks.values());total+=len(checks)
 print('CHECKS',name,len(checks),'all_pass',flush=True)
assert total==65
tex='\n'.join(p.read_text(encoding='utf-8') for p in P.glob('*.tex'))
labels=re.findall(r'\\label\{([^}]+)\}',tex);assert len(labels)==len(set(labels))
refs=re.findall(r'\\(?:ref|eqref|pageref)\{([^}]+)\}',tex);assert not set(refs)-set(labels)
reader=PdfReader(P/'main.pdf');n=len(reader.pages);pages=sorted(O.glob('correlated_page-*.png'))
print('PDF_PAGES',n,'RENDERED_PAGES',len(pages),flush=True);assert len(pages)==n
focus=[]
for i,p in enumerate(reader.pages):
 txt=p.extract_text() or ''
 if any(t in txt for t in ('The correlated fluctuation image','Actual image for the stated seed','Pullback kinetic','Vacuum obstruction on the actual','Quantum diagnostics on the corrected','A.22:')):focus.append(i+1)
print('FOCUS_PAGES',focus,flush=True)
for start in range(0,n,12):
 contact=Image.new('RGB',(1000,1110),'#dddddd');draw=ImageDraw.Draw(contact)
 for j,p in enumerate(pages[start:start+12]):
  im=Image.open(p).convert('RGB');im.thumbnail((238,338));x=j%4*250+(250-im.width)//2;y=j//4*370+23;contact.paste(im,(x,y));draw.text((j%4*250+10,j//4*370+5),f'Page {start+j+1}',fill='black')
 contact.save(O/f'correlated_contact_{start//12+1}.png')
files=[R/'CORRELATED_FLUCTUATIONS_2026-09-21.md',R/'RESULTS_2026-09-21_correlated_fluctuations.md',P/'main.pdf',R/'finite_geometry_reading_A_draft.pdf']+list((R/'scripts').glob('correlated_*.py'))+list(P.glob('*.tex'))+[O/f'correlated_{x}.json' for x in ('exact','vacuum','quantum')]
manifest=dict(pages=n,focus_pages=focus,checks=total,latex_problems=bad,frozen_prefix_unchanged=True,visual_QA='Pending image inspection',files=[dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files])
assert (P/'main.pdf').read_bytes()==(R/'finite_geometry_reading_A_draft.pdf').read_bytes()
(O/'correlated_delivery_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print('DELIVERY_CHECKS_PASS',flush=True)
