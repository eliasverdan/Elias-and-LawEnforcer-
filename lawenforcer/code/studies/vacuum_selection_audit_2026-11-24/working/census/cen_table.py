"""cen_table.py -- collect cen_results/*.json into plain-text tables (cen_table.txt)."""
import glob, json, os, sys
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cen_run import LISTS

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cen_results')
GN = {'A': lambda n: f'SU({n + 1})', 'B': lambda n: f'SO({2 * n + 1})', 'C': lambda n: f'Sp({2 * n})', 'D': lambda n: f'SO({2 * n})',
      'E': lambda n: f'E{n}', 'F': lambda n: 'F4', 'G': lambda n: 'G2'}


def fname(label):
    return os.path.join(OUT, label.replace(' ', '_').replace('/', '-').replace('^', '').replace('(', '').replace(')', '').replace(',', '') + '.json')


def main():
    hess = {}
    hf = os.path.join(OUT, 'hessian.json')
    if os.path.exists(hf):
        hess = json.load(open(hf))
    order = []
    for nm in ('A', 'A2', 'B', 'B2', 'X', 'X2'):
        for typ, n, lam, label in LISTS.get(nm, []):
            if label not in [o[3] for o in order]:
                order.append((typ, n, lam, label))
    lines, rlines, details = [], [], []
    counts = {}
    hdr = (f'{"case":13s} {"group":7s} {"Dynkin":18s} {"dim":>4s} {"type":5s} {"ns":>3s} {"Casimir":8s} {"LP/Fhw":>8s} {"max/Fhw":>9s} '
           f'{"hw:unbr":>7s} {"max:unbr":>8s} {"subgroup at max":24s} {"|mu|2/|l|2":>10s} {"Hess(+,flat)":>12s} status')
    lines.append(hdr)
    lines.append('-' * len(hdr))
    rh = (f'{"case":13s} {"dim":>4s} {"ns":>3s} {"rank":>4s} {"LP/max":>8s} {"max/F(Re hw)":>12s} {"max/Fhw(cx)":>11s} {"Re hw:unbr":>10s} '
          f'{"max:unbr":>8s} {"subgroup at max":26s} status')
    rlines.append(rh)
    rlines.append('-' * len(rh))
    for typ, n, lam, label in order:
        fn = fname(label)
        if not os.path.exists(fn):
            continue
        r = json.load(open(fn))
        c = r['complex']
        Fh = c['F_ref']
        h = hess.get(label)
        hs = f'{h["npos"]},{h["flat_extra"]}' if h else '-'
        st = c['status']
        if st == 'PROVED-CASIMIR':
            k = c['k']; top = c['top']
            ties = sum(1 for i, x in enumerate(k) if i != top and abs(x - k[top]) < 1e-9 * max(1, abs(k[top])))
            if ties == len(k) - 1 and len(k) > 1:
                st += ' (F constant on the sphere)'
            elif ties:
                st += ' (tie: not unique)'
            elif len(k) == 1:
                st += ' (single orbit)'
        if st == 'REFUTED' and c.get('max_proved_lp'):
            st += ' (max proved by LP)'
        if st == 'PROVED-LP':
            ec = c.get('exact_cert', {})
            st += ' (exact cert.)' if ec.get('ok') else ' (float cert.)'
        ratio = c['ms_max'] / Fh
        mx_unbr, mx_sub, mx_mu = c['max']['unbroken'], c['max']['subgroup'], c['max']['mu2'] / float(Fraction(r['lam2']))
        base = c['status']
        dp = r.get('deep')
        if st == 'NUMERICAL' and 'real' in r and r['real']['ms_max'] > Fh * (1 + 1e-7) and r['real']['ms_max'] >= (dp or {}).get('best_ratio', 0) * Fh * (1 - 1e-9):
            q = r['real']
            st = 'REFUTED (by the real-field maximiser; missed by the random complex multistart)'
            base = 'REFUTED'
            ratio, mx_unbr, mx_sub, mx_mu = q['ms_max'] / Fh, q['max']['unbroken'], q['max']['subgroup'], 0.0
        elif st == 'NUMERICAL' and dp and dp.get('found_better'):
            st = 'REFUTED (structured-seed search)'
            base = 'REFUTED'
            ratio, mx_unbr, mx_sub, mx_mu = dp['best_ratio'], dp['unbroken'], dp['subgroup'], dp['mu2_ratio']
        elif st == 'NUMERICAL':
            if mx_mu < 0.999:
                st += ' (tie: degenerate non-hw maximiser)'
            if dp:
                st += f' [+{dp["nstarts"]} structured starts]'
        counts[base] = counts.get(base, 0) + 1
        lp = c.get('lp')
        lines.append(f'{label:13s} {GN[typ](n):7s} {str(tuple(lam)).replace(" ", ""):18s} {r["dim"]:4d} {r["reality"][:5]:5s} {c["ns"]:3d} '
                     f'{"holds" if c["casimir"] else "fails":8s} {(lp / Fh if lp else float("nan")):8.4f} {ratio:9.6f} '
                     f'{c["ref"]["unbroken"]:7d} {mx_unbr:8d} {mx_sub[:24]:24s} '
                     f'{mx_mu:10.4f} {hs:>12s} {st}')
        details.append('\n'.join(r['log']))
        if 'real' in r:
            q = r['real']
            counts['real:' + q['status']] = counts.get('real:' + q['status'], 0) + 1
            rlines.append(f'{label:13s} {r["dim"]:4d} {q["ns"]:3d} {q.get("span_rank", -1):4d} {q["lp"] / q["ms_max"]:8.4f} {q["ms_max"] / q["F_ref"]:12.6f} '
                          f'{q["ms_max"] / Fh:11.6f} {q["ref"]["unbroken"]:10d} {q["max"]["unbroken"]:8d} {q["max"]["subgroup"][:26]:26s} '
                          f'{q["status"]}' + ('; F CONSTANT on the real unit sphere' if q.get("span_rank", -1) == 0 else ("; Re(hw) maximal" if q["cat_is_max"] else "")))
    with open(os.path.join(os.path.dirname(OUT), 'cen_table.txt'), 'w') as fh:
        fh.write('COMPLEX FIELD\n' + '\n'.join(lines) + '\n\nREAL FIELD (real representations)\n' + '\n'.join(rlines) + '\n\ncounts: ' + str(counts) + '\n')
    with open(os.path.join(os.path.dirname(OUT), 'cen_details.txt'), 'w') as fh:
        fh.write('\n\n'.join(details) + '\n')
    print('\n'.join(lines))
    print()
    print('\n'.join(rlines))
    print(counts)


if __name__ == '__main__':
    main()
