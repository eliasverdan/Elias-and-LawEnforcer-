"""Survey the cross-paper references and certificate references of the split (read-only)."""
from split_common import *


def main():
    home = {}
    for p in PAPERS:
        for name, n, s in part_lines(p):
            for lab in LABEL_RE.findall(s):
                assert lab not in home, lab
                home[lab] = p
    home['app:num'] = 'all'
    pre, desc_open, blocks = parse_appendix()
    print('== certificate headers')
    for key in CERT_ORDER['fg'] + CERT_ORDER['lock'] + CERT_ORDER['record']:
        kind, ls = blocks[key]
        p, new = CERT_MAP[key]
        print(f'  A.{key!s:<4} -> {p:<6} A.{new:<3} {kind:<5} {ls[0][:90]}')
    # labels referenced inside certificates
    for key, (kind, ls) in blocks.items():
        p, new = CERT_MAP[key]
        for s in ls:
            for _, lab in REF_RE.findall(s):
                if home.get(lab) not in (p, 'all'):
                    print(f'  cert A.{key} ({p}) refs {lab} -> {home.get(lab)}')
    for p in PAPERS:
        print(f'\n== {p}: cross-paper \\ref')
        for name, n, s in part_lines(p):
            for m in REF_RE.finditer(s):
                lab = m.group(2)
                h = home.get(lab)
                if h not in (p, 'all'):
                    print(f'  {name}:{n} {m.group(1)}{{{lab}}} -> {h} | {s.strip()[:150]}')
        print(f'\n== {p}: certificate references')
        for name, n, s in part_lines(p):
            for m in CERT_RE.finditer(s):
                a = int(m.group(1))
                b = int(m.group(2)) if m.group(2) else None
                homes = sorted({cert_home(k)[0] for k in range(a, (b or a) + 1)})
                flag = '' if homes == [p] else '  <-- CROSS ' + ','.join(homes)
                print(f'  {name}:{n} {m.group(0)}{flag} | {s.strip()[:130]}')
    print('\n== certificate references inside certificates')
    for key, (kind, ls) in blocks.items():
        p, new = CERT_MAP[key]
        for s in ls:
            for m in CERT_RE.finditer(s):
                a = int(m.group(1))
                b = int(m.group(2)) if m.group(2) else None
                homes = sorted({cert_home(k)[0] for k in range(a, (b or a) + 1)})
                flag = '' if homes == [p] else '  <-- CROSS ' + ','.join(homes)
                print(f'  A.{key}({p}) {m.group(0)}{flag} | {s.strip()[:120]}')
    print('\n== appendix preamble')
    for s in pre:
        for m in CERT_RE.finditer(s):
            print('  ', m.group(0), '|', s.strip()[:120])


if __name__ == '__main__':
    main()
