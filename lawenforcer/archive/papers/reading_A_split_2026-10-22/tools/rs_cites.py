"""List every citation of Reading A in the restatement draft, with its line and context (read-only)."""
import re
from split_common import SPLIT

RS = SPLIT.parents[1] / "papers/restatement_paper/submission_draft_2026-10-22/restatement.tex"
CITE = re.compile(r'\\cite(?:\[([^\]]*)\])?\{([^}]*)\}')


def citations():
    text = RS.read_bytes().decode('utf-8').replace('\r\n', '\n')
    out = []
    for m in CITE.finditer(text):
        keys = [k.strip() for k in m.group(2).split(',')]
        if 'ReadingA' not in keys:
            continue
        line = text.count('\n', 0, m.start()) + 1
        a = max(0, m.start() - 160)
        b = min(len(text), m.end() + 100)
        ctx = re.sub(r'\s+', ' ', text[a:b])
        out.append({'line': line, 'pin': m.group(1), 'keys': keys, 'cite': m.group(0), 'ctx': ctx})
    return text, out


def main():
    _, cs = citations()
    for i, c in enumerate(cs, 1):
        print(f"#{i:02d} l.{c['line']} {c['cite']}\n     ...{c['ctx']}...\n")
    print(len(cs), 'citations;', sum(1 for c in cs if c['pin']), 'pinned')


if __name__ == '__main__':
    main()
