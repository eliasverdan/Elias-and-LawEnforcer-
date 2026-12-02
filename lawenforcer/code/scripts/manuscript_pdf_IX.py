"""Verify final build, deliver a byte-identical copy, render all pages for inspection."""
from pathlib import Path
import subprocess, json, hashlib, shutil, re
from PIL import Image,ImageDraw
from pypdf import PdfReader

ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'../archive/papers/reading_A'
R=ROOT/'results'
OUT=R/'manuscript_IX_pdf_qa'
OUT.mkdir(exist_ok=True)
previous_images={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.glob('page-*.png')}
log=(P/'main.log').read_text(encoding='utf-8',errors='replace')
patterns={'errors':r'^!','undefined':r'undefined','multiply_defined':r'multiply defined','overfull':r'Overfull','missing_glyph':r'Missing character','rerun':r'Rerun to|Label\(s\) may have changed'}
checks={k:len(re.findall(v,log,re.M|re.I)) for k,v in patterns.items()}
print('FINAL_LATEX_CHECKS',checks)
assert not any(checks.values()),checks
pdf=P/'main.pdf'
dest=ROOT/'finite_geometry_reading_A_draft.pdf'
shutil.copy2(pdf,dest)
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert digest(pdf)==digest(dest)
reader=PdfReader(dest)
pages=[p.extract_text() or '' for p in reader.pages]
assert all(p.strip() for p in pages)
(R/'manuscript_IX_pdf_text.txt').write_text('\n\n'.join(f'PAGE {i+1}\n{t}' for i,t in enumerate(pages)),encoding='utf-8')
poppler=Path("pdftoppm")
subprocess.run([str(poppler),'-r','105','-png',str(dest),str(OUT/'page')],check=True)
images=sorted(OUT.glob('page-*.png'))
assert len(images)==len(pages),(len(images),len(pages))
contacts=[]
for start in range(0,len(images),6):
    canvas=Image.new('RGB',(1420,3090),'#ddd')
    draw=ImageDraw.Draw(canvas)
    for j,path in enumerate(images[start:start+6]):
        im=Image.open(path).convert('RGB');im.thumbnail((690,980))
        x=(j%2)*710+10;y=(j//2)*1030+30
        canvas.paste(im,(x,y));draw.text((x,y-22),path.stem,fill='black')
    target=OUT/f'contact-{start//6+1:02}.png'
    canvas.save(target);contacts.append(target.name)
print('PDF_PAGES',len(pages),'NONEMPTY',sum(bool(p.strip()) for p in pages))
print('RENDERED_PAGES',len(images),'CONTACT_SHEETS',len(contacts))
changed_images=[p.name for p in images if previous_images.get(p.name)!=digest(p)]
print('PAGES_CHANGED_SINCE_PREVIOUS_RENDER',changed_images)
print('DELIVERY_BYTE_EQUAL',True,'SHA256',digest(dest))
manifest={'page_count':len(pages),'build_checks':checks,'pdf_sha256':digest(dest),'pdf_bytes':dest.stat().st_size,'contact_sheets':contacts,'changed_pages_since_previous_render':changed_images,'page_image_hashes':{p.name:digest(p) for p in images},'sources':{p.name:digest(p) for p in sorted(P.glob('*.tex'))},'visual_inspection':'Pending human-visible image inspection by the assistant; see final revision note.'}
(R/'manuscript_IX_delivery_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print('PDF_BUILD_AND_RENDER_PASS')
