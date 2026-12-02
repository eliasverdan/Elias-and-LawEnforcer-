# Referee, 19 Nov 2026. Follow-up to ref_family.py:
#  (1) the classes of families F and G flagged CAPPED there, rerun with a much larger cap on refinement starts
#      (block-diagonal textures are skipped: with both sectors block-diagonal in one basis the mixing matrix has zero
#      entries, so three non-zero angles are impossible);
#  (2) a third family H: ONE zero and TWO equalities up to signs among the five remaining entries (three parameters).
# Run: py -3.11 ref_family2.py > ref_family2_output.txt
import itertools, sys, time
import numpy as np
import ref_family as rf
from ref_family import make_basis, canon, run_pair, hit, W13, W23, L13, L23, family_F, family_G, POS
def block_diagonal(spec):
    nz = {POS[q] for q in range(6) if spec[q] != 0}
    for i in range(3):
        if not any((min(i, j), max(i, j)) in nz for j in range(3) if j != i): return True
    return False
def set_partitions(items, k):
    if len(items) == 0:
        if k == 0: yield []
        return
    first, rest = items[0], items[1:]
    for p in set_partitions(rest, k - 1): yield [[first]] + p
    for p in set_partitions(rest, k):
        for i in range(len(p)): yield p[:i] + [[first] + p[i]] + p[i + 1:]
def family_H():
    out = []
    for z in range(6):
        rest = [q for q in range(6) if q != z]
        for part in set_partitions(rest, 3):
            blocks = [b for b in part]
            free = [q for b in blocks for q in b[1:]]
            for sg in itertools.product((1, -1), repeat=len(free)):
                spec = [0] * 6; it = iter(sg)
                for k, b in enumerate(blocks):
                    spec[b[0]] = k + 1
                    for q in b[1:]: spec[q] = (k + 1) * next(it)
                out.append(tuple(spec))
    return out
def summarise(name, fam, only_capped_from=None, cap=600):
    t0 = time.time(); classes = {}
    for spec in fam: classes.setdefault(canon(spec), []).append(spec)
    print('\n' + '=' * 120); print('FAMILY', name, ':', len(fam), 'textures,', len(classes), 'classes'); sys.stdout.flush()
    allk = []; nstrict = nloose = nany = nblock = nch = ncap = 0
    for ic, (key, specs) in enumerate(classes.items()):
        spec = specs[0]
        if only_capped_from is not None and ic not in only_capped_from: continue
        if block_diagonal(spec):
            nblock += 1; print('  class %3d spec %s (%d members): BLOCK-DIAGONAL, skipped' % (ic, spec, len(specs))); continue
        B = make_basis(spec)
        old = rf.nu_solutions.__defaults__; rf.nu_solutions.__defaults__ = (cap,)
        res = run_pair(B, B, orders=('NO',)); rf.nu_solutions.__defaults__ = old
        ks = sorted(k for k, _ in res['sol']['NO']); allk += ks
        h = [k for k in ks if hit(k, W13, W23)]; l = [k for k in ks if hit(k, L13, L23)]
        nstrict += bool(h); nloose += bool(l); nany += bool(ks); nch += res['nch'] > 0; ncap += res['capped']
        print('  class %3d spec %s (%d members): charged sols %2d | NO: %3d sol, strict %d %s, loose %d %s%s'
              % (ic, spec, len(specs), res['nch'], len(ks), len(h), h if h else '', len(l), l if l else '', '  [CAPPED]' if res['capped'] else ''))
        sys.stdout.flush()
    print('  SUMMARY %s (NO): block-diagonal %d; with a charged solution %d; with any (r, s12) solution %d; STRICT hit %d; LOOSE hit %d; still capped %d'
          % (name, nblock, nch, nany, nstrict, nloose, ncap))
    if allk:
        a13 = np.array([k[0] for k in allk]); a23 = np.array([k[1] for k in allk])
        in13 = (a13 >= W13[0]) & (a13 <= W13[1]); in23 = (a23 >= W23[0]) & (a23 <= W23[1])
        print('      %d solutions: fraction s13^2 strict %.4f, s23^2 strict %.4f, both %.4f (%d); both loose %.4f (%d)'
              % (len(allk), in13.mean(), in23.mean(), (in13 & in23).mean(), (in13 & in23).sum(),
                 np.mean((a13 >= L13[0]) & (a13 <= L13[1]) & (a23 >= L23[0]) & (a23 <= L23[1])), np.sum((a13 >= L13[0]) & (a13 <= L13[1]) & (a23 >= L23[0]) & (a23 <= L23[1]))))
    print('  elapsed %.0f s' % (time.time() - t0)); sys.stdout.flush()
if __name__ == '__main__':
    print('(1) RERUN of the capped classes of F and G with cap 4000 (class numbers as in ref_family_output.txt)')
    summarise('F, capped classes only', family_F(), only_capped_from={2, 9, 12, 13, 16, 17, 18, 19, 20}, cap=4000)
    summarise('G, capped classes only', family_G(), only_capped_from={2, 5}, cap=4000)
    print('\n(2) FAMILY H')
    summarise('H (one zero + two equalities up to signs)', family_H(), cap=600)
