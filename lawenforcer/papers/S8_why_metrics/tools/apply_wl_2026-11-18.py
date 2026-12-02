# 18 Nov 2026. Applies block WL1 of
#   spectral_route_2026-09/notes/worldline_fermions_2026-11-18/working/referee_wl/S8_block_WL1.txt
# (a remark at the end of the fermion-bundle subsection: the first-quantised form of (A2) and what it does not explain)
# to S8_src.tex, and adds its seven references to assemble.py.
import io, os, re, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
root = os.path.abspath(os.path.join(here, '..', '..', '..'))
bp = os.path.join(root, "code/studies/worldline_fermions_2026-11-18/working/referee_wl/S8_block_WL1.txt")
t = io.open(bp, encoding='utf-8', newline='').read().replace('\r\n', '\n')
src = os.path.join(here, 'S8_src.tex')
pre = os.path.join(here, 'S8_src_pre_wl_2026-11-18.tex')
if not os.path.exists(pre):
    shutil.copyfile(src, pre)
s = io.open(src, encoding='utf-8', newline='').read()
nl = '\r\n' if '\r\n' in s else '\n'
s = s.replace('\r\n', '\n')
m = re.search(r'<<<BLOCK (\S+) \| (INSERT AFTER|REPLACE)>>>\n<<<ANCHOR>>>\n(.*?)\n<<<NEW TEXT>>>\n(.*?)\n<<<END BLOCK \1>>>', t, re.S)
assert m
anchor, new = m.group(3), m.group(4)
old = "The computations are in the record"
if old in new:
    new = new.replace(old + '.', "The computations, and an independent reading, are in the record~\\cite{Record}.") if (old + '.') in new else new
if s.count(anchor) != 1:
    print('anchor count', s.count(anchor)); sys.exit(1)
s = s.replace(anchor, (anchor + '\n' + new) if m.group(2) == 'INSERT AFTER' else new, 1)
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))
asm = os.path.join(here, 'assemble.py')
a = io.open(asm, encoding='utf-8', newline='').read()
lines = [l.strip() for l in t.split('\n') if re.match(r"\s*'[A-Za-z0-9]+': r\"", l)]
lines = [l for l in lines if ("'" + l.split("'")[1] + "': r\"") not in a]
anc = " 'Witten1988':"
if lines:
    assert anc in a
    io.open(asm, 'w', encoding='utf-8', newline='').write(a.replace(anc, ''.join(' ' + l + ('\r\n' if '\r\n' in a else '\n') for l in lines) + anc, 1))
print('applied WL1; bibliography entries added:', len(lines))
