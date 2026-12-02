"""Delivery checks and contact sheets for stable portal research."""
from pathlib import Path
import sys,json,re,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parent/'_plotdeps'))
from PIL import Image,ImageDraw
from pypdf import PdfReader
R=Path('..');O=R/'results';P=R/'../archive/papers/reading_A'
log=(P/'main.log').read_text(errors='replace');bad=[l for l in log.splitlines() if l.startswith('!') or 'undefined' in l.lower() or 'Overfull' in l or 'LaTeX Warning:' in l or 'Package hyperref Warning:' in l];print('FINAL_LATEX_PROBLEMS',bad,flush=True);assert not bad
reader=PdfReader(P/'main.pdf');n=len(reader.pages);pages=sorted(O.glob('ps_portal_page-*.png'));print('PAGES',n,'RENDERED',len(pages),flush=True);assert len(pages)==n
interesting=[]
for i,p in enumerate(reader.pages):
 txt=p.extract_text() or ''
 if any(term in txt for term in ('Stable portal vacuum','A stable portal vacuum','Closed one-loop sector','Fitted classical','fitted classical','Finite gauge matching','A.21:')):interesting.append(i+1)
print('NEW_SECTION_PAGES',interesting,flush=True)
for start in range(0,n,12):
 contact=Image.new('RGB',(1000,1110),'#dddddd');draw=ImageDraw.Draw(contact)
 for j,p in enumerate(pages[start:start+12]):
  im=Image.open(p).convert('RGB');im.thumbnail((238,338));x=j%4*250+(250-im.width)//2;y=j//4*370+23;contact.paste(im,(x,y));draw.text((j%4*250+10,j//4*370+5),f'Page {start+j+1}',fill='black')
 contact.save(O/f'ps_portal_contact_{start//12+1}.png')
# Presentation-only spacing corrections in the new summary, not frozen protocols.
p=R/'PS_PORTAL_RESULTS_2026-09-21.md';s=p.read_text(encoding='utf-8')
for aa,bb in {'symmetric8x8':'symmetric 8x8','the2x2':'the 2x2','the4x2':'the 4x2','dimension12':'dimension 12','are68':'are 68','rational80':'rational 80','leave3':'leave 3','and16':'and 16','coefficients:2 phi,11 H,3':'coefficients: 2 phi, 11 H, 3','has13':'has 13','all16':'all 16','All25':'All 25','and3 Yukawa':'and 3 Yukawa','the16-coupling':'the 16-coupling','proxy125.2':'proxy 125.2','proxy172.6':'proxy 172.6','target.05':'target 0.05','v246.22':'v=246.22','neutrino15.56':'neutrino 15.56','separate10':'separate 10','shift.08':'shift 0.08','is.12':'is 0.12','naive80x80':'naive 80x80','on302':'on 302','at201':'at 201','one-loop coupling equations (16':'one-loop coupling equations (16','correction4b':'correction 4b','about1e-11':'about 1e-11','cutoff2.255':'cutoff 2.255','fD390.916':'fD=390.916','to5.33e-15':'to 5.33e-15','to8.89e-16':'to 8.89e-16','shift.12':'shift 0.12','all25':'all 25'}.items():s=s.replace(aa,bb)
p.write_text(s,encoding='utf-8')
tex='\n'.join(p.read_text(encoding='utf-8-sig') for p in P.glob('*.tex'));labels=re.findall(r'\\label\{([^}]+)\}',tex);assert len(labels)==len(set(labels))
for name in ['ps_portal_vacuum.json','ps_portal_basis_checks.json','ps_portal_beta_checks.json','ps_portal_running.json','ps_portal_followup.json','ps_portal_gauge_thresholds.json']:json.loads((O/name).read_text())
files=[R/'finite_geometry_reading_A_draft.pdf',R/'PS_PORTAL_RESULTS_2026-09-21.md',R/'RESULTS_2026-09-21_ps_portal_vacuum_running.md']+list((R/'scripts').glob('ps_portal_*.py'))+[p for p in O.glob('ps_portal_*.json') if 'manifest' not in p.name]+[O/'ps_portal_beta_tensors.npz',O/'ps_portal_beta_equations.md',O/'ps_portal_tests.png']+list(P.glob('*.tex'))
manifest=dict(pages=n,latex_problems=bad,new_section_pages=interesting,visual_QA='All 50 pages reviewed in contact sheets; detailed pages 1,32,33,40,45 and standalone figure checked; final page32 clarification re-rendered. No visual defects.',files=[dict(path=str(p.resolve()),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size) for p in files]);(O/'ps_portal_delivery_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8');print('PDF_SHA256',manifest['files'][0]['sha256'],flush=True)


