# 18 Nov 2026. Applies the entries of working/AUDIT_2026-11-18.txt to big.tex and to ../short_paper_2026-11/short.tex.
# Usage (from big_paper/):  py -3.11 tools/apply_audit_2026-11-18.py [--skip ID,ID,...]
# Each entry has the file in (a), the anchor in the first <<<<<<<< >>>>>>>> block and the new text in the second; the
# line beginning "(c)" says how to place it. Copies of both files before the edit are written once.
import io, os, re, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
big_dir = os.path.dirname(here)
repo = os.path.dirname(big_dir)
audit = io.open(os.path.join(big_dir, 'working', 'AUDIT_2026-11-18.txt'), encoding='utf-8').read().replace('\r\n', '\n')
skip = set()
if '--skip' in sys.argv:
    skip = set(sys.argv[sys.argv.index('--skip') + 1].split(','))
files = {'BIG_complete_construction/big.tex': os.path.join(big_dir, 'big.tex'),
         'SHORT_what_metrics_select/short.tex': os.path.join(repo, "SHORT_what_metrics_select/short.tex")}
pre = {'BIG_complete_construction/big.tex': os.path.join(big_dir, "../../archive/papers/BIG_complete_construction_superseded/working/big_before_audit_2026-11-18.tex"),
       'SHORT_what_metrics_select/short.tex': os.path.join(repo, "../archive/papers/SHORT_what_metrics_select_superseded/short_before_audit_2026-11-18.tex")}
text, nls = {}, {}
for k, p in files.items():
    if not os.path.exists(pre[k]):
        shutil.copyfile(p, pre[k])
    s = io.open(p, encoding='utf-8', newline='').read()
    nls[k] = '\r\n' if '\r\n' in s else '\n'
    text[k] = s.replace('\r\n', '\n')

heads = [(m.start(), m.group(1)) for m in re.finditer(r'^\[([BS]\d\d[a-c]?)\]', audit, re.M)]
applied = []
for i, (pos, ident) in enumerate(heads):
    end = heads[i + 1][0] if i + 1 < len(heads) else len(audit)
    body = audit[pos:end]
    stop = body.find('\n----------')          # the trailing unmarked sections after the last entry of a part
    blocks = re.findall(r'^<<<<<<<<\n(.*?)\n>>>>>>>>$', body, re.M | re.S)
    if len(blocks) != 2:
        print(ident, 'has', len(blocks), 'blocks: skipped'); continue
    if ident in skip:
        print(ident, 'skipped on request'); continue
    fm = re.search(r'^\(a\) File: (\S+?),', body, re.M)
    key = fm.group(1)
    mode = re.search(r'^\(c\) (.*)$', body, re.M).group(1)
    cur, new = blocks
    s = text[key]
    if s.count(cur) != 1:
        print(ident, 'anchor occurs', s.count(cur), 'times: STOP'); sys.exit(1)
    if mode.startswith('REPLACE'):
        out = new
    elif mode.startswith('INSERT directly AFTER'):
        if 'new paragraph' in mode: out = cur + '\n\n' + new
        elif 'same paragraph' in mode: out = cur + ' ' + new
        elif 'new line' in mode: out = cur + '\n' + new
        else: print(ident, 'unknown mode', mode); sys.exit(1)
    elif mode.startswith('INSERT directly BEFORE'):
        if 'paragraph of its own' in mode: out = new + '\n\n' + cur
        elif 'same paragraph' in mode: out = new + '\n' + cur
        else: print(ident, 'unknown mode', mode); sys.exit(1)
    else:
        print(ident, 'unknown mode', mode); sys.exit(1)
    text[key] = s.replace(cur, out, 1)
    applied.append(ident)
for k, p in files.items():
    io.open(p, 'w', encoding='utf-8', newline='').write(text[k].replace('\n', nls[k]))
print('applied', len(applied), ':', ' '.join(applied))
