from pathlib import Path
from PIL import Image,ImageOps,ImageDraw
from pypdf import PdfReader
P=Path("../results/core_proofs_II_pdf_qa")
files=sorted(P.glob("page-*.png"))
for group in range(0,len(files),6):
    batch=files[group:group+6]
    canvas=Image.new("RGB",(1420,3*1030),"#d0d0d0")
    for j,p in enumerate(batch):
        im=Image.open(p).convert("RGB")
        im.thumbnail((690,980))
        left=(j%2)*710+10; top=(j//2)*1030+30
        canvas.paste(im,(left,top)); ImageDraw.Draw(canvas).text((left,top-20),p.stem,fill="black")
    canvas.save(P/f"contact-{group//6+1}.png")
print("Rendered pages",len(files),"contact sheets",(len(files)+5)//6)
r=PdfReader("../finite_geometry_reading_A_draft.pdf")
texts=[p.extract_text() or "" for p in r.pages]
Path("../results/core_proofs_II_pdf_extracted_text.txt").write_text("\n\n".join(f"PAGE {i+1}\n{s}" for i,s in enumerate(texts)),encoding="utf-8")
print("PDF pages",len(r.pages),"empty text pages",sum(not t.strip() for t in texts))


