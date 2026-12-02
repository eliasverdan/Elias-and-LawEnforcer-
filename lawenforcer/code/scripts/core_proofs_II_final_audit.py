from pathlib import Path
import re,json,hashlib
from pypdf import PdfReader
P=Path('../../archive/papers/reading_A');O=Path('../results');names=['main.tex']+re.findall(r'\\input\{([^}]+)\}',(P/'main.tex').read_text())
names=[n if n.endswith('.tex') else n+'.tex' for n in names]
text='\n'.join((P/n).read_text(encoding='utf-8') for n in names)
labels=re.findall(r'\\label\{([^}]+)\}',text);refs=re.findall(r'\\(?:eqref|ref)\{([^}]+)\}',text)
cites=[c.strip() for blob in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}',text) for c in blob.split(',')]
bib=re.findall(r'\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}',text)
missing=sorted(set(refs)-set(labels));mc=sorted(set(cites)-set(bib));duplicates=sorted({l for l in labels if labels.count(l)>1})
forms=re.findall(r'\\begin\{(?:proposition|theorem|corollary)\}',text)
log=(P/'main.log').read_text(errors='replace');errors=re.findall(r'^!.*',log,re.M);undefined=[l for l in log.splitlines() if 'undefined' in l.lower()];overfull=[l for l in log.splitlines() if 'Overfull' in l]
qa=O/'core_proofs_II_pdf_qa';pdf=Path('../finite_geometry_reading_A_draft.pdf');pages=len(PdfReader(pdf).pages)
hashf=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
macro=re.search(r'\\newcommand\{\\InputInventory\}\{(.*?)spacetime\.\}',(P/'main.tex').read_text(),re.S)
# Inventory is unchanged by this follow-up; compare the exact macro to preserved sources.
original=(O/'core_proofs_II_original_sources'/'main.tex').read_text(encoding='utf-8-sig')
oldmacro=re.search(r'\\newcommand\{\\InputInventory\}\{(.*?)spacetime\.\}',original,re.S)
assert macro and oldmacro
inventory_unchanged=macro.group(0)==oldmacro.group(0)
res=dict(source_files=len(names),formal_statements=len(forms),unresolved_refs=missing,unresolved_cites=mc,duplicate_labels=duplicates,tex_errors=errors,undefined=undefined,overfull=overfull,inventory_unchanged=inventory_unchanged,pdf_equal=hashf(pdf)==hashf(P/'main.pdf'),pages=pages,rendered_pages=len(list(qa.glob('page-*.png'))),contact_sheets=len(list(qa.glob('contact-*.png'))))
assert not missing and not mc and not duplicates and not errors and not undefined and not overfull
assert res['pdf_equal'] and inventory_unchanged and res['formal_statements']==26 and res['rendered_pages']==pages
O.joinpath('core_proofs_II_final_audit.json').write_text(json.dumps(res,indent=2));O.joinpath('core_proofs_II_source_hashes.json').write_text(json.dumps({n:hashf(P/n) for n in names},indent=2))
print(json.dumps(res,indent=2));print('P1 mechanical checks PASS; visual review recorded separately.')

