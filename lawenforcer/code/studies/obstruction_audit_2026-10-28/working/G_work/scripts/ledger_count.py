import sys, re, collections
path = sys.argv[1]
rows = []
with open(path, encoding='utf-8') as f:
    for line in f:
        if not line.startswith('|'):
            continue
        cells = [c.strip() for c in line.strip().strip('|').split('|')]
        if len(cells) < 8 or cells[0] in ('ID', '---') or set(cells[0]) <= set('-'):
            continue
        if not re.match(r'^(I\d|O\d)', cells[0]):
            continue
        rows.append(cells)
print('rows', len(rows))
first = collections.Counter()
verd = collections.Counter()
for c in rows:
    ff = c[5]
    m = re.match(r"(C\d+[′″]?)", ff)
    key = m.group(1) if m else ff[:10]
    first[key] += 1
    v = c[7]
    vk = v.split('(')[0].strip()
    verd[vk] += 1
    print(c[0], '| first FAIL:', key, '| also:', c[6][:40], '| verdict:', v[:60])
print('first FAIL counts', dict(first))
print('verdict counts', dict(verd))
