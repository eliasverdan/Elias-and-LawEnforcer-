"""Apply the 28-29 Nov write-up edits (B1-B12, then T1-T8) to big.tex.

Source: spectral_route_2026-09/notes/writeup_2026-11-28/BIG_EDITS_PROPOSED_2026-11-28.md (refereed; DISPOSITIONS_WU.txt).
Each edit is a '### B<n>.' or '### T<n>.' section with an 'Anchor' fenced block and a 'Replace with:' fenced block.
Every anchor must occur exactly once in the text at the moment its edit is applied; otherwise nothing is written.

Usage: py -3.11 apply_writeup_2026-11-28.py [--dry] [--base-only]
Writes a copy of the original to big_paper/working/big_before_writeup_2026-11-28.tex before changing big.tex.
"""
import pathlib, re, sys, shutil

HERE = pathlib.Path(__file__).resolve().parent
BIG = HERE.parent / 'big.tex'
BACKUP = HERE.parent / "../../archive/papers/BIG_complete_construction_superseded/working/big_before_writeup_2026-11-28.tex"
MD = (HERE.parents[1] / "../code/studies/writeup_2026-11-28/BIG_EDITS_PROPOSED_2026-11-28.md")


def parse(md_text):
    edits = []
    parts = re.split(r'^### ', md_text, flags=re.M)
    for p in parts[1:]:
        m = re.match(r'([BT])(\d+)\.', p)
        if not m:
            continue
        name = m.group(1) + m.group(2)
        fences = re.findall(r'^```[a-z]*\n(.*?)\n```', p, flags=re.M | re.S)
        a_pos = p.find('Anchor')
        r_pos = p.find('Replace with:')
        if len(fences) < 2 or a_pos < 0 or r_pos < 0 or r_pos < a_pos:
            raise SystemExit(f'{name}: could not parse (fences {len(fences)})')
        edits.append((name, fences[0], fences[1]))
    return edits


def main():
    dry = '--dry' in sys.argv
    base_only = '--base-only' in sys.argv
    text = BIG.read_text(encoding='utf-8')
    crlf = '\r\n' in text
    if crlf:
        text = text.replace('\r\n', '\n')
    edits = parse(MD.read_text(encoding='utf-8'))
    order = [e for e in edits if e[0].startswith('B')] + ([] if base_only else [e for e in edits if e[0].startswith('T')])
    print('edits found:', [e[0] for e in edits])
    for name, anchor, repl in order:
        n = text.count(anchor)
        if n != 1:
            raise SystemExit(f'{name}: anchor occurs {n} times; nothing written')
        text = text.replace(anchor, repl, 1)
        print(f'{name}: applied (+{repl.count(chr(10)) - anchor.count(chr(10))} lines)')
    if dry:
        print('dry run: nothing written')
        return
    if not BACKUP.exists():
        shutil.copy2(BIG, BACKUP)
    out = text.replace('\n', '\r\n') if crlf else text
    BIG.write_bytes(out.encode('utf-8'))
    print('written', BIG, 'lines', text.count('\n'))


if __name__ == '__main__':
    main()
