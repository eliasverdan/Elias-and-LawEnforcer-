import re,sys
s=open(sys.argv[1],encoding='utf-8').read()
B=chr(92)
bib=set(re.findall(re.escape(B+'bibitem{')+r'([^}]*)\}',s))
cit=set(k.strip() for m in re.findall(re.escape(B+'cite{')+r'([^}]*)\}',s) for k in m.split(','))
lab=re.findall(re.escape(B+'label{')+r'([^}]*)\}',s)
ref=set(re.findall(re.escape(B+'ref{')+r'([^}]*)\}',s))
print(len(bib),'bibitems; cited not in bib:',cit-bib,'; bib not cited:',bib-cit)
print(len(lab),'labels; duplicated:',[l for l in set(lab) if lab.count(l)>1],'; ref without label:',ref-set(lab))
