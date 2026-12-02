"""quotient_spectrum.py -- exploratory (27 Sep 2026, KK repair, lens: free quotients).

KK spectra of the odd scalar-channel field Phi (functions) and of C3 (co-exact 3-forms) on N3 = N/Z3, Z3 = <W_B>, for
field characters chi in {1, w, w^2}; plus the even co-exact 1-forms (metric vectors) that carry leptoquark (triality != 0)
components. Multiplicities and parities: the hybrid test's machinery (hyb_run.py: Gelfand-Tsetlin + Hodge recursion,
parity (-1)^(sum l6 + sum l4)), copied verbatim. W_B content of an SO(6) irrep: SU(4) -> SU(3) x U(1)_{B-L} branching by
interlacing partitions; W_B eigenvalue = w^{|mu|} (colour triality).
Masses m^2 = C6/a^2 + C4/b^2 (flux mixing of vectors ignored here; recorded).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

# ------------------------------------------------------------------ copied from scripts/hyb_run.py (unchanged logic)
def cas_so(lam):
    N = 2 * len(lam)
    return sum(l * (l + N - 2 * (i + 1)) for i, l in enumerate(lam))
def branch_so6(lam):
    l1, l2, l3 = lam
    return [(m1, m2) for m1 in range(l2, l1 + 1) for m2 in range(abs(l3), l2 + 1)]
def branch_so4(lam):
    l1, l2 = lam
    return list(range(abs(l2), l1 + 1))
P5 = {0: (0, 0), 1: (1, 0), 2: (1, 1), 3: (1, 1), 4: (1, 0), 5: (0, 0)}
P3 = {0: 0, 1: 1, 2: 1, 3: 0}
def so6_name(lam):
    names = {(0, 0, 0): '1', (1, 0, 0): '6', (1, 1, 0): '15', (1, 1, 1): '10', (1, 1, -1): '10bar', (2, 0, 0): "20'",
             (2, 1, 0): '64', (2, 1, 1): '45', (2, 1, -1): '45bar', (2, 2, 0): "84", (3, 0, 0): '50',
             (2, 2, 1): '70', (2, 2, -1): '70bar', (2, 2, 2): '35', (2, 2, -2): '35bar', (3, 1, 0): '175'}
    return names.get(tuple(lam), str(tuple(lam)))
def so4_name(lam):
    jl, jr = (lam[0] + lam[1]) / 2, (lam[0] - lam[1]) / 2
    return '%d,%d' % (int(2 * jl + 1), int(2 * jr + 1))
def coexact(lam6, lam4, k):
    m5 = [sum(1 for m in branch_so6(lam6) if m == P5[p]) for p in range(6)]
    m3 = [sum(1 for m in branch_so4(lam4) if m == P3[q]) for q in range(4)]
    om = [sum(m5[p] * m3[kk - p] for p in range(6) if 0 <= kk - p <= 3) for kk in range(9)]
    triv = (tuple(lam6) == (0, 0, 0) and tuple(lam4) == (0, 0))
    H = [1 if triv and kk in (0, 3, 5, 8) else 0 for kk in range(9)]
    co = []
    for kk in range(9):
        co.append(om[kk] - (co[kk - 1] if kk else 0) - H[kk])
    return co[k], om, co
def irreps6(maxl=4):
    return [(l1, l2, l3) for l1 in range(maxl + 1) for l2 in range(l1 + 1) for l3 in range(-l2, l2 + 1)]
def irreps4(maxl=4):
    return [(l1, l2) for l1 in range(maxl + 1) for l2 in range(-l1, l1 + 1)]

# ------------------------------------------------------------------ SU(4) -> SU(3) x U(1)_{B-L}
def su4_partition(lam):
    l1, l2, l3 = lam
    a1, a2, a3 = l2 + l3, l1 - l2, l2 - l3
    return (a1 + a2 + a3, a2 + a3, a3, 0), (a1, a2, a3)
def su4_dim(d):
    a1, a2, a3 = d
    return (a1 + 1) * (a2 + 1) * (a3 + 1) * (a1 + a2 + 2) * (a2 + a3 + 2) * (a1 + a2 + a3 + 3) // 12
def su3_dim(p, q):
    return (p + 1) * (q + 1) * (p + q + 2) // 2
def su3_name(p, q):
    d = su3_dim(p, q)
    return str(d) + ('bar' if q > p else '') + ("'" if (p, q) in ((4, 0), (0, 4)) else '')
def branch_su4_su3(lam):
    """list of (su3 (p,q), B-L, triality) with multiplicity, by interlacing lambda1>=mu1>=lambda2>=mu2>=lambda3>=mu3>=lambda4."""
    part, dyn = su4_partition(lam)
    L1, L2, L3, L4 = part
    tot = sum(part)
    res = {}
    for m1 in range(L2, L1 + 1):
        for m2 in range(L3, L2 + 1):
            for m3 in range(L4, L3 + 1):
                p, q = m1 - m2, m2 - m3
                nmu = m1 + m2 + m3
                bl = nmu / 3.0 - (tot - nmu)
                # normalise B-L for SU(4): subtract the det part (sum over the 4 of B-L is 0, so |lambda| boxes shift
                # by a constant; fix by requiring the weighted average to vanish)
                key = (p, q, nmu)
                res[key] = res.get(key, 0) + 1
    # B-L normalisation: average over the rep must vanish
    tot_d = sum(su3_dim(p, q) * m for (p, q, n), m in res.items())
    avg = sum(su3_dim(p, q) * m * (n / 3.0 - (tot - n)) for (p, q, n), m in res.items()) / tot_d
    out_ = []
    for (p, q, n), m in res.items():
        bl = n / 3.0 - (tot - n) - avg
        out_.append(((p, q), round(bl, 6), n % 3, m))
    assert tot_d == su4_dim(dyn), (lam, tot_d, su4_dim(dyn))
    return out_

say('Checks of the SU(4) -> SU(3) x U(1)_{B-L} branching (triality t: W_B = w^t):')
for lam in [(1, 0, 0), (1, 1, 1), (1, 1, -1), (1, 1, 0), (2, 0, 0), (2, 1, 0), (3, 0, 0)]:
    br = branch_su4_su3(lam)
    s = ' + '.join('%s(%+.3g)[t%d]%s' % (su3_name(*pq), bl, t, '' if m == 1 else 'x%d' % m) for pq, bl, t, m in sorted(br))
    inv = sum(su3_dim(*pq) * m for pq, bl, t, m in br if t == 0)
    say('  %-6s dim %3d -> %s ; W_B-invariant dim %d' % (so6_name(lam), su4_dim(su4_partition(lam)[1]), s, inv))

def surviving(lam6, chi):
    """components of the SO(6) irrep with W_B eigenvalue w^t such that w^t * chi = 1, chi = w^c: t = -c mod 3."""
    return [(pq, bl, m) for pq, bl, t, m in branch_su4_su3(lam6) if (t + chi) % 3 == 0]

def spectrum(k, parity_req):
    rows = []
    for l6 in irreps6():
        for l4 in irreps4():
            c, om, co = coexact(l6, l4, k)
            if c > 0 and not (k == 0 and l6 == (0, 0, 0) and l4 == (0, 0)):
                par = (-1) ** (sum(l6) + sum(l4))
                if par == parity_req:
                    rows.append(dict(l6=l6, l4=l4, mult=c, c6=cas_so(l6), c4=cas_so(l4)))
    return rows

def m2(r, rho):  # in units of 1/a^2, rho = a/b
    return r['c6'] + rho ** 2 * r['c4']

RHOS = {'N data (flux-corrected, central)': 1.32716, 'Einstein sqrt2': math.sqrt(2.0), 'equal radii': 1.0}
A_INV = 4.804e17  # 1/a central (GeV), kkt T1

def table(k, parity, chi, rho, nmax=10, title=''):
    rows = spectrum(k, parity)
    lst = []
    for r in rows:
        sv = surviving(r['l6'], chi)
        if not sv: continue
        lst.append((m2(r, rho), r, sv))
    lst.sort(key=lambda x: x[0])
    say(title)
    for mm, r, sv in lst[:nmax]:
        comp = ' + '.join('(%s,%s)_{B-L=%+.3g}%s' % (su3_name(*pq), so4_name(r['l4']), bl, '' if m == 1 else 'x%d' % m)
                          for pq, bl, m in sorted(sv))
        say('    %-7s %-5s mult %d  m^2 a^2 = %6.3f  m = %.3e GeV  -> %s' % (so6_name(r['l6']), so4_name(r['l4']),
            r['mult'], mm, math.sqrt(mm) * A_INV, comp))
    return lst

rho = RHOS['N data (flux-corrected, central)']
say('\n==== Phi (functions, odd under the antipode), N3, rho = a/b = %.5f, 1/a = %.3e GeV ====' % (rho, A_INV))
for chi in (0, 1, 2):
    table(0, -1, chi, rho, 6, '  field character chi = w^%d' % chi)
say('  (reference: on N the lowest odd Phi modes were (6,1,1) at 5 and (1,2,2) at 3 rho^2 = %.3f)' % (3 * rho ** 2))

say('\n==== C3 (co-exact 3-forms, odd), N3 ====')
for chi in (0, 1, 2):
    table(3, -1, chi, rho, 8, '  field character chi = w^%d' % chi)

say('\n==== the (1,1,3)_{B-L=2} in C3 (chi=1) against lighter surviving odd C3 modes, rho scan ====')
for rr in (1.0, 1.2, 1.32716, math.sqrt(2.0), 1.6, 2.0, 3.0):
    lst = []
    for r in spectrum(3, -1):
        sv = surviving(r['l6'], 0)
        if sv: lst.append((m2(r, rr), so6_name(r['l6']) + '/' + so4_name(r['l4'])))
    lst.sort()
    m113 = 9 + 4 * rr ** 2
    below = [n for mm, n in lst if mm < m113 - 1e-9]
    say('  rho %.4f: (10,1,3)->(1,1,3) at %.3f; surviving odd C3 irreps below it: %s' % (rr, m113, ', '.join(below)))

say('\n==== leptoquark vectors: even co-exact 1-forms (metric-type) with triality != 0 components, chi = 1 ====')
lst = []
for r in spectrum(1, +1):
    sv = [(pq, bl, m) for pq, bl, t, m in branch_su4_su3(r['l6']) if t != 0]
    if sv: lst.append((m2(r, rho), r, sv))
lst.sort(key=lambda x: x[0])
for mm, r, sv in lst[:5]:
    say('    %-7s %-5s mult %d m^2 a^2 = %6.3f (m = %.3e GeV); its triality-0 part survives, triality!=0 part projected'
        % (so6_name(r['l6']), so4_name(r['l4']), r['mult'], mm, math.sqrt(mm) * A_INV))
say('  NOTE: on N3 every harmonic keeps only its triality-0 components for an untwisted field. The massive leptoquark')
say('  vectors therefore come from twisted sectors only if the metric were twisted -- it is not: the metric is untwisted,')
say('  so leptoquark vectors (triality 1) are ABSENT from the whole metric tower on N3; SU(4)-breaking thresholds come')
say('  from the absence of the triality != 0 towers (the SU(3) and U(1)_{B-L} towers differ).')

# count of triality content in the vector tower up to a cutoff (non-universal threshold size indicator)
say('\n==== tower asymmetry: sum over surviving even 1-form modes below m^2 a^2 < X of T3 vs T_{B-L} (SU(4)-normalised) ====')
def T_su3(p, q):
    d = su3_dim(p, q)
    C2 = (p * p + q * q + p * q + 3 * p + 3 * q) / 3.0
    return d * C2 / 8.0
for X in (20, 40, 60):
    t3 = tbl = 0.0
    for r in spectrum(1, +1):
        if m2(r, rho) >= X: continue
        dim4 = (r['l4'][0] + 1) ** 2 - r['l4'][1] ** 2  # so(4) irrep dim ( (2jl+1)(2jr+1) )
        jl, jr = (r['l4'][0] + r['l4'][1]) / 2, (r['l4'][0] - r['l4'][1]) / 2
        dim4 = int((2 * jl + 1) * (2 * jr + 1))
        for pq, bl, t, m in branch_su4_su3(r['l6']):
            if t != 0: continue
            t3 += r['mult'] * m * dim4 * T_su3(*pq)
            tbl += r['mult'] * m * dim4 * su3_dim(*pq) * (3.0 / 8.0) * bl ** 2
    say('  X = %d: sum T3 = %.2f, sum T_BL(SU4 norm) = %.2f  (ratio %.3f; equal on N by SU(4) symmetry of full irreps)' % (X, t3, tbl, tbl / t3 if t3 else float('nan')))

open(str(_REPO / "code/studies/kk_repair_2026-09-27/working/quotient_spectrum_output.txt"),
     'w', encoding='utf-8').write('\n'.join(out) + '\n')
