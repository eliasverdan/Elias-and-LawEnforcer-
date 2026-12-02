"""nge_resummed.py (v2, post-referee) -- block U of the NG-V5-dagger scoping (post hoc, 15 Oct 2026): beyond first
order in the vev-dependent one loop.  v1: nge_resummed_v1.py, output nge_resummed_output_v1.txt.

Above sigma ~ 3 the vev-dependent one-loop terms exceed |V1| (ctl > 1): first-order perturbation theory (the energy at
the tree vacuum) no longer controls them.  Brackets:

U1 (resummed radial model). Per condensed sector, model the vev-dependent one loop as linear in u = mu^2 (the H
   singular value squared), the leading behaviour when the vev masses are small against 1/R (large sigma):
   V(u) = rank^2 [2 c4 u^2 - 2 c2 u] + (u/u0) vev_s.  With x_s = vev_s/(rank^2 |V1|) (orientation included) and c2
   re-tuned so that B-I-I keeps its tree vacuum (x -> x - x_B), the minimum is -rank^2 |V1| (1 - x'/2)^2 for x' < 2 and
   0 (the condensate disappears) for x' >= 2.  B-I-I: -|V1|.  Rank zero: no vev.  E_U(s) = flat(s) + that.
U2 (error bracket). Each sector's vev-dependent one loop uncertain by +-F |vev_s| (F = 1, 2): B-I-I at the lower end,
   every competitor at its upper end.
U3 (extreme, recorded). Competitors stripped of their condensates (flat one loop only).
   v1 stripped every competitor, including the B-class sectors, whose arenas are rank one with B-I-I's depth (B-w-I's
   arena is B-I-I's): that bookkeeping violates the setting's own structure (referee F10). v2 reports it as 'U3 as in
   v1' and adds U3c: the B-class sectors keep -|V1| as B-I-I does, the rank-two and rank-zero ones are stripped.
Margins: E(B-I-I) - min over the other sectors, in |V1| (positive: B-I-I is not the minimum).
Carriers: Test S-nu run 1 (sigma >= sigma_hi) and Test S-nu-T run 1 (z_tail 2 and 1, sigma >= sigma_hi); variants:
v1's 48 (orientation, kappa_L 0/1/2, tip, bidoublet off/on, X_L rule).
Writes nge_resummed_output.txt beside this file.
"""
import io
import os
import nge_sectors as S
import nge_common as N
import numpy as np                      # noqa: E402

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


BII = ('B', 'I', 'I')
BCLASS = [s for s in N.SECTORS if s[0] == 'B']


def parts(c, v):
    o, kL, tip, bid, xl, pk = v
    tab = S.sector_table(c['sigma'], c['rho'], c['gR'], c['g4'], orient=o, kappaL=kL, tip=tip, bidoublet=bid, xl=xl,
                         phik=pk)
    V1 = c['rho'] / c['gR'] ** 2
    out = {}
    for s in N.SECTORS:
        r = tab[s]['rank']
        loop = tab[s]['loop']
        fl = loop if r == 0 else S.flat_loop(s, c['sigma'], c['rho'], c['gR'], bid)
        out[s] = dict(rank=r, flat=o * fl, vev=o * (loop - fl), V1=V1)
    return out


def resummed(p):
    V1 = p[BII]['V1']
    xB = p[BII]['vev'] / V1
    E = {}
    lost = []
    for s, q in p.items():
        r = q['rank']
        if r == 0:
            E[s] = q['flat']
            continue
        x = q['vev'] / (r * r * V1) - xB
        g = (1 - x / 2.0) ** 2 if x < 2 else 0.0
        if x >= 2:
            lost.append(N.sname(s))
        E[s] = q['flat'] - r * r * V1 * g
    E[BII] = p[BII]['flat'] - V1
    return E, lost


def bracket(p, F):
    V1 = p[BII]['V1']
    E = {}
    for s, q in p.items():
        base = -q['rank'] ** 2 * V1 + q['flat'] + q['vev']
        E[s] = base - F * abs(q['vev']) if s == BII else base + F * abs(q['vev'])
    return (E[BII] - min(E[s] for s in E if s != BII)) / V1


def stripped(p, keep_bclass):
    V1 = p[BII]['V1']
    EB = p[BII]['flat'] - V1
    others = []
    for s, q in p.items():
        if s == BII:
            continue
        others.append(q['flat'] - V1 if (keep_bclass and s in BCLASS) else q['flat'])
    return (EB - min(others)) / V1


def main():
    say('nge_resummed.py v2 (post-referee)  (NG-V5-dagger scoping, block U, post hoc)')
    carriers = []
    for src in ('tsn', 'tst_z2', 'tst_z1'):
        carriers += [c for c in S.load_carriers(src) if c['sigma'] >= S.SIGMA_HI]
    variants = [v for v in S.BASE if S.is_kl2(v)]
    say('  carriers %d (Test S-nu %d, Test S-nu-T z2 %d, z1 %d) ; variants %d'
        % (len(carriers), sum(c['source'] == 'tsn' for c in carriers), sum(c['source'] == 'tst_z2' for c in carriers),
           sum(c['source'] == 'tst_z1' for c in carriers), len(variants)))
    acc = {}
    for c in carriers:
        for v in variants:
            p = parts(c, v)
            E, lost = resummed(p)
            best = min(E, key=E.get)
            mU = (E[BII] - min(E[s] for s in E if s != BII)) / p[BII]['V1']
            row = dict(src=c['source'], sigma=c['sigma'], rho=c['rho'], v=v, best=N.sname(best), mU=mU,
                       m1=bracket(p, 1.0), m2=bracket(p, 2.0), s1=stripped(p, False), s3=stripped(p, True),
                       lost=lost)
            acc.setdefault(c['source'], []).append(row)
    for src, rows in acc.items():
        n = len(rows)
        say('')
        say('  %s: %d carrier x variant cases' % (src, n))
        say('    U1 resummed: B-I-I the minimum in %d ; smallest margin %+.4f ; minima %s'
            % (sum(r['best'] == 'B-I-I' for r in rows), min(r['mU'] for r in rows),
               sorted(set(r['best'] for r in rows))))
        lost = {}
        for r in rows:
            for x in r['lost']:
                lost[x] = lost.get(x, 0) + 1
        lsig = [r['sigma'] for r in rows if r['lost']]
        say('    U1 condensates lost: %s%s' % (dict(sorted(lost.items(), key=lambda kv: -kv[1])),
                                              (' (sigma >= %.2f only)' % min(lsig)) if lsig else ''))
        say('    U2 F = 1: B-I-I the minimum in %d ; smallest margin %+.4f' % (sum(r['m1'] < 0 for r in rows),
                                                                             min(r['m1'] for r in rows)))
        say('    U2 F = 2: B-I-I the minimum in %d ; smallest margin %+.4f' % (sum(r['m2'] < 0 for r in rows),
                                                                             min(r['m2'] for r in rows)))
        f1 = [r for r in rows if r['s1'] < 0]
        say('    U3 as in v1 (every competitor stripped, the B-class included): %d flips%s'
            % (len(f1), (' ; sigma %.3f-%.3f, orientations %s, margins %+.3f to %+.3f'
                         % (min(r['sigma'] for r in f1), max(r['sigma'] for r in f1), sorted(set(r['v'][0] for r in f1)),
                            min(r['s1'] for r in f1), max(r['s1'] for r in f1))) if f1 else ''))
        say('    U3c consistent (the B-class keeps -|V1|): %d flips ; smallest margin %+.4f'
            % (sum(r['s3'] < 0 for r in rows), min(r['s3'] for r in rows)))
    with open(os.path.join(N.HERE, 'nge_resummed_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())


if __name__ == '__main__':
    main()
