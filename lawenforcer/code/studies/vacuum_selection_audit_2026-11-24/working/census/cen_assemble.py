"""cen_assemble.py -- build census_report.txt from the hand-written parts, the tables and the per-case logs."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cen_run import LISTS
from cen_table import fname, main as table_main

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'cen_results')


def read(name):
    return open(os.path.join(HERE, name), encoding='utf-8').read().rstrip('\n') + '\n'


def appendix_a():
    hess = json.load(open(os.path.join(OUT, 'hessian.json')))
    keep = ('===', '   s-channel', '   k_R', '   Casimir criterion', '   hw :', '   max:', '   STATUS', '   -- real', '   LP/max',
            '   Re hw:', '   max  :', '   BETTER')
    lines = []
    seen = set()
    for nm in ('A', 'A2', 'B', 'B2', 'X', 'X2'):
        for typ, n, lam, label in LISTS.get(nm, []):
            fn = fname(label)
            if label in seen or not os.path.exists(fn):
                continue
            seen.add(label)
            r = json.load(open(fn))
            for ln in r['log']:
                if ln.startswith(keep):
                    lines.append(ln[:400])
            h = hess.get(label)
            if h:
                lines.append(f'   Hessian Q at hw: max eigenvalue {h["hess_max"]:+.4f}; {h["npos"]} positive, {h["nzero"]} zero '
                             f'(tangent space N_+ = {h["Nplus"]}, extra flat {h["flat_extra"]}), {h["nneg"]} negative')
            d = r.get('deep')
            if d:
                lines.append(f'   structured-seed search: {d["nstarts"]} starts, best/F(hw) = {d["best_ratio"]:.8f}'
                             + (f'; BETTER vector: unbroken {d["unbroken"]} [{d["subgroup"]}], masses {d["spectrum"]}' if d.get('found_better') else ''))
            lines.append('')
    return '\n'.join(lines)


if __name__ == '__main__':
    table_main()
    parts = [read('cen_report_part1.txt'), read('cen_report_part2.txt'),
             '\n' + '=' * 116 + '\n3. THE TABLE                                                        [cen_run.py, cen_case.py, cen_table.py]\n' + '=' * 116 + '\n',
             read('cen_report_part3.txt'), read('cen_table.txt'), read('cen_report_part4.txt'), read('cen_report_part7.txt'),
             '\n' + '=' * 116 + '\nAPPENDIX A.  PER-CASE DATA (s-channel eigenvalues w_R, k_R, mass spectra, stabilisers, Hessian)\n' + '=' * 116 + '\n',
             appendix_a(),
             '\n' + '=' * 116 + '\nAPPENDIX B.  EXACT CERTIFICATES F <= L (complex field; L is attained)\n' + '=' * 116 + '\n',
             read('cen_certificates.txt')]
    target = os.path.join(os.path.dirname(HERE), 'census_report.txt')
    with open(target, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\n'.join(parts))
    print('written', target, sum(len(p) for p in parts), 'characters')
