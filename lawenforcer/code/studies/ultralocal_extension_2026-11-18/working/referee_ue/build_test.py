# Referee of Test UE and of the BRST note: applies the paste-ready blocks of the two reports to a COPY of S8.tex and
# compiles it three times.  Nothing outside this folder is written.
#   py -3.11 build_test.py
# The blocks are parsed from the report files themselves, so what is compiled is what the reports print.
# Block format in the reports:
#   <<<BLOCK id | INSERT AFTER or REPLACE>>>
#   <<<ANCHOR>>>
#   ... anchor text, verbatim ...
#   <<<NEW TEXT>>>
#   ... new text, verbatim ...
#   <<<END BLOCK id>>>
# INSERT AFTER: the new text follows the anchor, starting on a new line.  REPLACE: the new text replaces the anchor.
import io, os, re, shutil, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
root = os.path.abspath(os.path.join(here, '..', '..', '..', '..', '..'))
s8dir = os.path.join(root, "papers/S8_why_metrics")
reports = [os.path.join(here, '..', 'REFEREE_UE.txt'),
           os.path.join(root, "code/studies/referee_suggestions_2026-11-18/working/REFEREE_BRST.txt")]
src = io.open(os.path.join(s8dir, 'tools', 'S8_src.tex'), encoding='utf-8', newline='').read().replace('\r\n', '\n')
tex = io.open(os.path.join(s8dir, 'S8.tex'), encoding='utf-8', newline='').read().replace('\r\n', '\n')
blocks = []
for rp in reports:
    if not os.path.exists(rp):
        print('report missing:', rp); continue
    t = io.open(rp, encoding='utf-8', newline='').read().replace('\r\n', '\n')
    for m in re.finditer(r'<<<BLOCK (\S+) \| (INSERT AFTER|REPLACE)>>>\n<<<ANCHOR>>>\n(.*?)\n<<<NEW TEXT>>>\n(.*?)\n<<<END BLOCK \1>>>', t, re.S):
        blocks.append((m.group(1), m.group(2), m.group(3), m.group(4)))
print('blocks found:', [b[0] for b in blocks])
ok = True
out = tex
for id_, mode, anchor, new in blocks:
    c1, c2 = src.count(anchor), tex.count(anchor)
    nonascii = [ch for ch in new if ord(ch) > 127]
    print('  %-4s %-12s anchor occurs %d time(s) in tools/S8_src.tex, %d in S8.tex; anchor %d chars, new text %d chars%s'
          % (id_, mode, c1, c2, len(anchor), len(new), '; NON-ASCII in new text' if nonascii else ''))
    if c1 != 1 or c2 != 1 or out.count(anchor) != 1:
        ok = False; print('     ANCHOR PROBLEM (count in working copy: %d)' % out.count(anchor)); continue
    out = out.replace(anchor, (anchor + '\n' + new) if mode == 'INSERT AFTER' else new, 1)
if not ok:
    print('anchor check FAILED'); sys.exit(1)
bd = os.path.join(here, 'build')
os.makedirs(bd, exist_ok=True)
io.open(os.path.join(bd, 'S8_ue_test.tex'), 'w', encoding='utf-8', newline='\n').write(out)
for i in range(3):
    r = subprocess.run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error', 'S8_ue_test.tex'], cwd=bd, capture_output=True, text=True, errors='replace')
    print('pdflatex run %d: exit code %d' % (i + 1, r.returncode))
    if r.returncode != 0:
        print(r.stdout[-3000:]); break
log = io.open(os.path.join(bd, 'S8_ue_test.log'), encoding='latin-1').read()
print('errors (lines starting with !):', len(re.findall(r'^!', log, re.M)))
print('undefined references:', len(re.findall(r'Reference .* undefined', log)), '; undefined citations:', len(re.findall(r'Citation .* undefined', log)))
print('multiply defined labels:', len(re.findall(r'multiply defined', log)))
over = re.findall(r'^Overfull \\[hv]box.*$', log, re.M)
print('overfull boxes:', len(over))
for o in over: print('   ', o)
under = re.findall(r'^Underfull \\[hv]box.*$', log, re.M)
print('underfull boxes:', len(under))
m = re.search(r'Output written on .*?\((\d+) pages', log)
print('pages:', m.group(1) if m else '?')
old = io.open(os.path.join(s8dir, 'S8.log'), encoding='latin-1').read()
print('for comparison, the current S8.log: overfull %d, underfull %d' % (len(re.findall(r'^Overfull', old, re.M)), len(re.findall(r'^Underfull', old, re.M))))
