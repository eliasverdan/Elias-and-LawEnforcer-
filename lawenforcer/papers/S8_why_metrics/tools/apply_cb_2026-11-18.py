# 18 Nov 2026. Applies blocks CB1-CB8 of
#   spectral_route_2026-09/notes/curved_backgrounds_2026-11-18/working/REFEREE_CB.txt
# to S8_src.tex (new subsection "Beyond a flat point": Theorem B on a curved background, with the homogeneity premise;
# the scope sentences in the abstract, introduction, Remark wn:rem:status, Section 8 and the conclusion) and adds the
# five bibliography entries of that report to assemble.py.
import io, os, re, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
root = os.path.abspath(os.path.join(here, '..', '..', '..'))
rp = os.path.join(root, "code/studies/curved_backgrounds_2026-11-18/working/REFEREE_CB.txt")
t = io.open(rp, encoding='utf-8', newline='').read().replace('\r\n', '\n')
src = os.path.join(here, 'S8_src.tex')
pre = os.path.join(here, 'S8_src_pre_cb_2026-11-18.tex')
if not os.path.exists(pre):
    shutil.copyfile(src, pre)
s = io.open(src, encoding='utf-8', newline='').read()
nl = '\r\n' if '\r\n' in s else '\n'
s = s.replace('\r\n', '\n')
done = []
for m in re.finditer(r'<<<BLOCK (\S+) \| (INSERT AFTER|REPLACE)>>>\n<<<ANCHOR>>>\n(.*?)\n<<<NEW TEXT>>>\n(.*?)\n<<<END BLOCK \1>>>', t, re.S):
    id_, mode, anchor, new = m.group(1), m.group(2), m.group(3), m.group(4)
    if s.count(anchor) != 1:
        print('anchor count', s.count(anchor), id_); sys.exit(1)
    s = s.replace(anchor, (anchor + '\n' + new) if mode == 'INSERT AFTER' else new, 1)
    done.append(id_)
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))
asm = os.path.join(here, 'assemble.py')
a = io.open(asm, encoding='utf-8', newline='').read()
keys = ['AragoneDeser1980', 'DeserHenneaux2007', 'DeserNepomechie1984', 'Lichnerowicz1961', 'ChristensenDuff']
lines = []
for k in keys:
    tag = "'" + k + "': r\""
    if tag in a:
        continue
    ls = [l.strip() for l in t.split('\n') if l.strip().startswith(tag)]
    assert ls, k
    lines.append(ls[0])
anchor = " 'Witten1988':"
if lines:
    assert anchor in a
    add = ''.join(' ' + l + ('\r\n' if '\r\n' in a else '\n') for l in lines)
    io.open(asm, 'w', encoding='utf-8', newline='').write(a.replace(anchor, add + anchor, 1))
print('applied', len(done), ':', ' '.join(done), '; bibliography entries added:', len(lines))
