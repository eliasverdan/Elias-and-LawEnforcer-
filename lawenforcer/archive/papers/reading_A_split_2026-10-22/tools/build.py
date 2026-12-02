"""Build fg/, lock/ and record/ with pdflatex, in rounds, so the cross-paper references (xr-hyper) resolve.

    python build.py [rounds]      default 3 rounds; prints a log summary per paper
"""
import re
import subprocess
import sys
from split_common import SPLIT, PAPERS


def run(paper):
    d = SPLIT / paper
    r = subprocess.run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error', 'main.tex'],
                       cwd=d, capture_output=True, text=True, encoding='latin-1')
    return r.returncode


def summary(paper):
    log = (SPLIT / paper / 'main.log').read_text(encoding='latin-1')
    pages = re.search(r'Output written on main\.pdf \((\d+) pages', log)
    undef_ref = sorted(set(re.findall(r"Reference `([^']+)' on page", log)))
    undef_cit = sorted(set(re.findall(r"Citation `([^']+)' on page", log)))
    overfull = re.findall(r'Overfull \\hbox \(([\d.]+)pt too wide\) (?:in paragraph|detected) at lines? (\d+)', log)
    underfull = len(re.findall(r'Underfull \\hbox', log))
    rerun = 'Rerun to get' in log or 'Label(s) may have changed' in log
    multiply = sorted(set(re.findall(r"Label `([^']+)' multiply defined", log)))
    return {
        'pages': pages.group(1) if pages else '?',
        'undefined refs': undef_ref,
        'undefined cites': undef_cit,
        'overfull': overfull,
        'underfull': underfull,
        'rerun': rerun,
        'multiply defined': multiply,
    }


def main():
    rounds = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    for k in range(rounds):
        for p in PAPERS:
            rc = run(p)
            if rc:
                print(f'round {k + 1}: {p} failed (exit {rc}); see {p}/main.log')
                sys.exit(1)
    for p in PAPERS:
        s = summary(p)
        print(p, s)


if __name__ == '__main__':
    main()
