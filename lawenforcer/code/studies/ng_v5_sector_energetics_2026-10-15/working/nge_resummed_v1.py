"""nge_resummed.py -- block U of the NG-V5-dagger scoping (post hoc, 15 Oct 2026): beyond first order in the
vev-dependent one loop.

Above sigma ~ 3 the vev-dependent one-loop terms exceed |V1| (nge_sectors.py, ctl > 1): first-order perturbation theory
(the energy at the tree vacuum) no longer controls them. Two brackets:

U1 (resummed radial model). Per condensed sector, model the vev-dependent one loop as linear in u = mu^2 (the H
   singular value squared), the leading behaviour when the vev masses are small against 1/R (large sigma):
   V(u) = rank^2 [2 c4 u^2 - 2 c2 u] + (u/u0) vev_s.  With x_s = vev_s/(rank^2 |V1|) (orientation included) and c2
   re-tuned so that B-I-I keeps its tree vacuum (x -> x - x_B), the minimum is -rank^2 |V1| (1 - x'/2)^2 for x' < 2 and
   0 (the condensate disappears) for x' >= 2.  B-I-I: -|V1|.  Rank zero: no vev.  E_U(s) = flat(s) + that.
U2 (error bracket). Each sector's vev-dependent one loop uncertain by +-F |vev_s| (F = 1, 2: a 100 % or 200 % error of
   the first-order value): B-I-I at the lower end, every competitor at its upper end. Is B-I-I then ever the minimum?
U3 (extreme, recorded). Every competitor stripped of its condensate (tree level and vev terms; flat one loop only), B-I-I
   at its tuned -|V1| + flat: a hypothetical that no computation here supports; it measures how much of the margin is
   the competitors' own condensation energy.
Margins: E(B-I-I) - min over the other sectors, in |V1| (positive: B-I-I is not the minimum).
Writes nge_resummed_output.txt beside this file.
"""
import io
import os
import sys
import nge_sectors as S
import nge_common as N
import numpy as np                      # noqa: E402

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


BII = ('B', 'I', 'I')


def parts(sig, rho, gR, g4, orient, kL, tip, bid, xl):
    tab = S.sector_table(sig, rho, gR, g4, orient=orient, kappaL=kL, tip=tip, bidoublet=bid, xl=xl)
    V1 = rho / gR ** 2
    out = {}
    for s in N.SECTORS:
        r = tab[s]['rank']
        loop = tab[s]['loop']
        if r == 0:
            fl = loop
        else:
            fl = S.flat_loop(s, sig, rho, gR, kL, tip, bid, xl)
        out[s] = dict(rank=r, flat=orient * fl, vev=orient * (loop - fl), V1=V1, E1=tab[s]['E'])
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
    """U2: tree + flat + vev -+ F |vev| (B-I-I at the lower end, competitors at the upper end). Margin in |V1|."""
    V1 = p[BII]['V1']
    E = {}
    for s, q in p.items():
        r = q['rank']
        base = -r * r * V1 + q['flat'] + q['vev']
        E[s] = base - F * abs(q['vev']) if s == BII else base + F * abs(q['vev'])
    m = E[BII] - min(E[s] for s in E if s != BII)
    return m < 0, m / V1


def stripped(p):
    """U3: competitors with flat one loop only; B-I-I at flat - |V1|. Margin in |V1|."""
    V1 = p[BII]['V1']
    EB = p[BII]['flat'] - V1
    m = EB - min(q['flat'] for s, q in p.items() if s != BII)
    return m < 0, m / V1


def main():
    say('nge_resummed.py  (NG-V5-dagger scoping, block U, post hoc)')
    d, carriers = S.load_carriers()
    dec = [c for c in carriers if c['sigma'] >= S.SIGMA_HI]
    variants = [(o, k, t, b, x) for o in (+1, -1) for k in (0.0, 1.0, 2.0) for t in ('T1', 'T2') for b in (False, True)
                for x in ('portal', 'fixed')]
    say('  decisive carriers %d ; variants %d' % (len(dec), len(variants)))
    nU = 0
    minU = (float('inf'), None)
    winners = {}
    lost_count = {}
    nB = {1.0: 0, 2.0: 0}
    minB = {1.0: (float('inf'), None), 2.0: (float('inf'), None)}
    nS = 0
    sS = []
    rows = []
    for c in dec:
        for v in variants:
            o, kL, tip, bid, xl = v
            p = parts(c['sigma'], c['rho'], c['gR'], c['g4'], o, kL, tip, bid, xl)
            E, lost = resummed(p)
            for name in lost:
                lost_count[name] = lost_count.get(name, 0) + 1
            best = min(E, key=E.get)
            winners[N.sname(best)] = winners.get(N.sname(best), 0) + 1
            mU = (E[BII] - min(E[s] for s in E if s != BII)) / p[BII]['V1']
            if best == BII:
                nU += 1
            if mU < minU[0]:
                minU = (mU, (c['sigma'], c['rho'], v, N.sname(best)))
            mB = {}
            for F in (1.0, 2.0):
                w, m = bracket(p, F)
                mB[F] = m
                nB[F] += w
                if m < minB[F][0]:
                    minB[F] = (m, (c['sigma'], c['rho'], v))
            w, mS = stripped(p)
            if w:
                nS += 1
                sS.append((c['sigma'], v[0], mS))
            if v == (+1, 1.0, 'T1', False, 'portal') or v == (-1, 1.0, 'T1', False, 'portal'):
                rows.append((c['sigma'], c['rho'], o, N.sname(best), mU, mB[1.0], mB[2.0], mS, len(lost)))
    ncase = len(dec) * len(variants)
    say('')
    say('U1 resummed radial model (c2 re-tuned in B-I-I; condensate lost where x\' >= 2):')
    say('  B-I-I global minimum in %d of %d carrier x variant cases ; minimum sectors %s'
        % (nU, ncase, dict(sorted(winners.items(), key=lambda kv: -kv[1]))))
    say('  smallest margin %+.4f |V1| at sigma %.3f rho %.4f variant %s (minimum %s)' % (minU[0], minU[1][0], minU[1][1],
                                                                                       minU[1][2], minU[1][3]))
    say('  sectors whose condensate is lost (cases): %s' % dict(sorted(lost_count.items(), key=lambda kv: -kv[1])))
    say('')
    for F in (1.0, 2.0):
        say('U2 error bracket F = %g (vev-dependent terms -+ %g00 %%, against B-I-I): B-I-I the minimum in %d of %d cases ;'
            ' smallest margin %+.4f |V1| at sigma %.3f rho %.4f variant %s'
            % (F, F, nB[F], ncase, minB[F][0], minB[F][1][0], minB[F][1][1], minB[F][1][2]))
    say('')
    say('U3 extreme (competitors stripped of their condensates; recorded): B-I-I the minimum in %d of %d cases%s'
        % (nS, ncase, (' ; sigma %.3f-%.3f, orientations %s, margins %+.3f to %+.3f |V1|'
                       % (min(x[0] for x in sS), max(x[0] for x in sS), sorted(set(x[1] for x in sS)),
                          min(x[2] for x in sS), max(x[2] for x in sS))) if sS else ''))
    say('')
    say('  per carrier (kappa_L = 1, T1, no bidoublet, portal): sigma, rho, orientation, U1 minimum, margins U1, U2(F=1),'
        ' U2(F=2), U3 (|V1|), sectors whose condensate U1 loses')
    for r in sorted(rows):
        say('   %8.3f %7.4f %+d  %-7s %+12.3f %+12.3f %+12.3f %+12.3f  %d' % r)
    with open(os.path.join(N.HERE, 'nge_resummed_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())


if __name__ == '__main__':
    main()
