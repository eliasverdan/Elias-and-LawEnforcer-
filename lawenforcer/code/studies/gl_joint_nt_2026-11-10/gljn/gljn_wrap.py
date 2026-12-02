"""Test GL-JN housekeeping (no physics): re-wrap lines longer than 118 characters in a text file, only BELOW the
protocol's marker line if the file has one (the frozen prefix is never touched; its hash is re-checked). A long line is
broken at the last space before column 118 and the rest continues on a new line with the same indentation.
Usage: python gljn_wrap.py <file>"""
import sys, pathlib
sys.dont_write_bytecode = True
import gljn_common as CM

p = pathlib.Path(sys.argv[1])
data = p.read_bytes()
i = data.index(CM.MARKER) + len(CM.MARKER) if CM.MARKER in data else 0
pre, post = data[:i], data[i:].decode('utf-8')
out = []
for ln in post.split('\n'):
    while len(ln) > 118:
        ind = ln[:len(ln) - len(ln.lstrip(' '))]
        k = ln.rfind(' ', len(ind) + 1, 118)
        if k <= len(ind):
            break
        out.append(ln[:k].rstrip())
        ln = ind + ln[k + 1:]
    out.append(ln)
p.write_bytes(pre + '\n'.join(out).encode('utf-8'))
txt = p.read_text(encoding='utf-8')
print('max line', max(len(l) for l in txt.split('\n')), '; prefix hash', CM.prefix_hash(p)[0] if i else None)
