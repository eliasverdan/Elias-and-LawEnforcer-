# 18 Nov 2026. Applies the paste-ready blocks U1-U11 of
#   spectral_route_2026-09/notes/ultralocal_extension_2026-11-18/working/REFEREE_UE.txt
# (a third form of the selection: the on-shell sources determine the form, equivalently the triple (T, B, P_k) is
# indecomposable) and block B1 of
#   spectral_route_2026-09/notes/referee_suggestions_2026-11-18/working/REFEREE_BRST.txt
# (the Clifford remark: refereed status and the BRST result) to S8_src.tex. Same parsing as the referee's test build.
import io, os, re, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
root = os.path.abspath(os.path.join(here, '..', '..', '..'))
notes = os.path.join(root, "code/studies")
reports = [os.path.join(notes, 'ultralocal_extension_2026-11-18', 'working', 'REFEREE_UE.txt'),
           os.path.join(notes, 'referee_suggestions_2026-11-18', 'working', 'REFEREE_BRST.txt')]
src = os.path.join(here, 'S8_src.tex')
pre = os.path.join(here, 'S8_src_pre_ue_2026-11-18.tex')
if not os.path.exists(pre):
    shutil.copyfile(src, pre)
s = io.open(src, encoding='utf-8', newline='').read()
nl = '\r\n' if '\r\n' in s else '\n'
s = s.replace('\r\n', '\n')
done = []
for rp in reports:
    t = io.open(rp, encoding='utf-8', newline='').read().replace('\r\n', '\n')
    for m in re.finditer(r'<<<BLOCK (\S+) \| (INSERT AFTER|REPLACE)>>>\n<<<ANCHOR>>>\n(.*?)\n<<<NEW TEXT>>>\n(.*?)\n<<<END BLOCK \1>>>', t, re.S):
        id_, mode, anchor, new = m.group(1), m.group(2), m.group(3), m.group(4)
        if s.count(anchor) != 1:
            print('anchor count', s.count(anchor), id_); sys.exit(1)
        s = s.replace(anchor, (anchor + '\n' + new) if mode == 'INSERT AFTER' else new, 1)
        done.append(id_)
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))
print('applied', len(done), ':', ' '.join(done))
