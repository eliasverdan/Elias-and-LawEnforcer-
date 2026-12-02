"""r2h_rank.py - Scoping CB route R2: Lemma A in rank form, for every candidate of both passes (all classes).

For each candidate: n_pair = number of hyperfermion components that the standard pattern gives a mass through
hypercolour-singlet bilinears (complex R with partner Rbar: 2 min(dim V_R, dim V_Rbar); real R: dim V_R; pseudo-real
R: 2 floor(dim V_R / 2)); n_SM = the largest number of components that a G_SM-INVARIANT hypercolour-singlet bilinear
can pair (computed from the SM content of each sector, with the symmetry type of the form; best of the two
orientations L<->R). LA of r2c is n_SM = n_pair = all components.
If n_SM < n_pair, a condensate that leaves exactly G_SM unbroken must leave massless some hyperfermions that could
have condensed in a hypercolour-singlet channel (and these are then chiral under G_SM x H_C).

EXPECTED OUTCOME (written before the first run): for every candidate in which the wanted singlet occurs (W), in
every class, n_SM < n_pair. In pass 1 the ratio n_SM/n_pair is small (the 16 has one SM-invariant bilinear, of rank
one: ratio 1/16 for (16; real), 0 for (16; pseudo-real)). In pass 2 ratios can be close to 1 for LP sets with many
PS singlets, but never 1 together with W.
"""
import pickle
from cb_lib import *


def fname(f):
    (r, Rn), k = f
    return '%s%s;%s)' % ('' if k == 1 else '%d x ' % k, ps_name(r)[:-1], Rn)


def ranks(cd, mir):
    G = hc_group(cd['group'])
    reps = HC[cd['group']]['reps']
    inv = {v: k for k, v in reps.items()}
    sec, dim = {}, {}
    for (r, Rn), k in cd['fields']:
        rr = mirror(r) if mir else r
        d = sec.setdefault(Rn, {})
        dim[Rn] = dim.get(Rn, 0) + k * PS.dim(r)
        for s, m in ps_to_sm(rr).items():
            d[s] = d.get(s, 0) + m * k
    npair = nsm = 0
    for Rn, d in sec.items():
        Rc = inv[G.conj(reps[Rn])]
        if Rc != Rn:
            if Rc in sec and Rn < Rc:
                npair += 2 * min(dim[Rn], dim[Rc])
                nsm += 2 * sum(min(m, sec[Rc].get(sm_conj(s), 0)) * sm_dim(s) for s, m in d.items())
        else:
            eps = G.FS(reps[Rn])
            npair += dim[Rn] if eps == 1 else 2 * (dim[Rn] // 2)
            for s, m in d.items():
                sc = sm_conj(s)
                if sc != s:
                    if s < sc:
                        nsm += 2 * min(m, d.get(sc, 0)) * sm_dim(s)
                elif sm_FS(s) == eps:
                    nsm += m * sm_dim(s)
                else:
                    nsm += 2 * (m // 2) * sm_dim(s)
    return npair, nsm, sum(dim.values())


out = open('out_r2h.txt', 'w')
for which in ('1', '2'):
    R = pickle.load(open('analysed_pass%s.pkl' % which, 'rb'))
    rows = []
    for r in R:
        a, b = ranks(r, False), ranks(r, True)
        best = a if a[1] >= b[1] else b
        rows.append((r, best))
    out.write('PASS %s: %d candidates\n' % (which, len(R)))
    for cls in 'VTM':
        S = [(r, x) for r, x in rows if r['cls'] == cls]
        SW = [(r, x) for r, x in S if r['W']]
        full = sum(1 for r, x in S if x[1] == x[0] == x[2])
        fullW = sum(1 for r, x in SW if x[1] == x[0])
        out.write('  class %s: %5d; n_SM = n_pair = all (LA): %d;  with W: %d, of which n_SM = n_pair: %d; max n_SM/n_pair with W: %s\n' % (
            cls, len(S), full, len(SW), fullW, '%.3f' % max((x[1] / x[0] for r, x in SW if x[0]), default=float('nan'))))
        assert all((x[1] == x[0] == x[2]) == r['LA'] for r, x in S), 'rank form disagrees with LA of r2c'
    SW = sorted([(r, x) for r, x in rows if r['W'] and x[0]], key=lambda t: (-t[1][1] / t[1][0], t[1][2]))
    out.write('  candidates with W, largest n_SM/n_pair first (10 shown):\n')
    for r, x in SW[:10]:
        out.write('    [%s %s %s] %s | n_pair %d of %d, n_SM %d, IRFP %s, global PS winner %s\n' % (
            r['group'], r['tier'], r['cls'], ' + '.join(fname(f) for f in r['fields']), x[0], x[2], x[1], r['IRFP'], ','.join(r['gbest'])))
    S3 = [(r, x) for r, x in rows if r['tier'] in ('AF3', 'AF1') and x[0]]
    out.write('  AF3/AF1 candidates: %d with n_pair > 0; n_SM = n_pair: %d (their MAC winners: %s)\n\n' % (
        len(S3), sum(1 for r, x in S3 if x[0] == x[1]), sorted({b for r, x in S3 if x[0] == x[1] for b in r['gbest']})))
out.close()
