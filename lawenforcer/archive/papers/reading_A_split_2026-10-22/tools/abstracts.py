"""Write the arXiv plain-text abstracts of the three documents and report their lengths (limit 1,920)."""
import re
from split_common import SPLIT

SUBS = [
    (r'\(\Jm,\gF\)', '(J_-, gamma_F)'), (r'\(6,4\)', '(6,4)'), (r'\((3,2)\)', '(3,2)'), (r'\((6,4)\)', '(6,4)'),
    (r'\(\C\oplus\HH\oplus M_3(\C)\)', 'C + H + M_3(C)'), (r'\(\C\)', 'C'), (r'\(a_4\)', 'a_4'),
    (r'\(77\)', '77'), (r'\(g_L=g_R\)', 'g_L = g_R'),
]


def plain(tex):
    s = re.sub(r'\s+', ' ', tex).strip()
    for a, b in SUBS:
        s = s.replace(a, b)
    s = s.replace('--', '-').replace('~', ' ')
    assert '\\' not in s and '$' not in s, s[:200]
    return s


def main():
    for p in ('fg', 'lock', 'record'):
        tex = (SPLIT / 'new_text' / f'{p}_front.tex').read_text(encoding='utf-8')
        body = tex.split(r'\begin{abstract}')[1].split(r'\end{abstract}')[0]
        s = plain(body)
        (SPLIT / p / 'ABSTRACT_arxiv.txt').write_bytes((s + '\n').encode('utf-8'))
        print(f'{p}: {len(s)} characters{"  OVER 1920" if len(s) > 1920 else ""}')


if __name__ == '__main__':
    main()
