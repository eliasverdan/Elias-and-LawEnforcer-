"""Label numbers from .aux files: Reading A (committed build) against the three split documents."""
import re
from split_common import RA, SPLIT, PAPERS

NEWLABEL = re.compile(r'^\\newlabel\{([^}]+)\}\{\{([^}]*)\}')


def aux_labels(path):
    out = {}
    for s in path.read_text(encoding='latin-1').splitlines():
        m = NEWLABEL.match(s)
        if m and not m.group(1).endswith('@cref'):
            out[m.group(1)] = m.group(2)
    return out


def load():
    ra = aux_labels(RA / 'main.aux')
    new = {p: aux_labels(SPLIT / p / 'main.aux') for p in PAPERS}
    return ra, new


def main():
    ra, new = load()
    where = {}
    for p in PAPERS:
        for lab, num in new[p].items():
            where.setdefault(lab, []).append((p, num))
    rows = []
    for lab, num in sorted(ra.items(), key=lambda kv: kv[0]):
        if lab.startswith(('eq:', 'tab:')) or lab.startswith('Item'):
            continue
        hits = where.get(lab, [])
        if not hits:
            rows.append(f'{lab:28s} {num:8s} -> MISSING')
            continue
        for p, n in hits:
            flag = '' if n == num else '   (renumbered)'
            rows.append(f'{lab:28s} {num:8s} -> {p:6s} {n}{flag}')
    print('\n'.join(rows))
    extra = sorted(set(where) - set(ra))
    print('\nnew labels:', ', '.join(f'{l}={where[l]}' for l in extra if not l.startswith('Item')))


if __name__ == '__main__':
    main()
