"""Referee check 9 (Test MP): where the generic starts end. From my multistart records (ref_points_P*.json), count the
end classes of the 100 starts that are Gaussian in all 248 fields (the only starts not confined to a symmetric or
block subspace; Delta = 0 and the field blocks are invariant under the gradient flow, so block-confined and symmetric
starts can end on saddles), and of the other start groups. Reads only my own JSON files.
Usage: py -3.11 ref_basins.py > ref_basins_output.txt"""
import sys, json, pathlib, collections
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
for pid in ('P1', 'P2', 'P3'):
    p = HERE / f'ref_points_{pid}.json'
    if not p.exists():
        print(f'{pid}: no record yet'); continue
    d = json.load(open(p, encoding='utf-8'))
    VD5 = d['VD5']
    groups = collections.OrderedDict([('rand_all', []), ('rand_subset', []), ('deliberate', [])])
    for start, V, lab, gn in d['all']:
        g = 'rand_all' if start.startswith('rand_all_') else ('rand_subset' if start.startswith('rand_') else 'deliberate')
        groups[g].append((lab, V))
    print(f'{pid} {d["case"]} {d["fit"]} {d["which"]}: V_4(D5) = {VD5:.6f}')
    for g, lst in groups.items():
        c = collections.Counter((lab, round(V, 6)) for lab, V in lst)
        txt = '; '.join(f'{lab} {V:.6f} ({(V - VD5) / VD5:+.1%}) x{n}' for (lab, V), n in sorted(c.items(), key=lambda q: q[0][1]))
        print(f'   {g:11s} ({len(lst)} starts): {txt}')
