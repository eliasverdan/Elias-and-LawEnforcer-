"""nge_controls.py -- controls C1-C4 of PLAN.txt for the NG-V5-dagger scoping (15 Oct 2026).

C1 cone model: V2/V1 = 4; the arena ranks reproduce block P of the door note; the X-block spectra at D5 and at the
   spread point; M_WR^2 = rho and |delta_LQ H|^2 = |delta_WR H|^2 at D5; Goldstone counts = broken generators; three
   families with one precursor (H (x) G_fam) keep V2/V1 = 4 (random family matrices).
C2 zeta machinery: t0-independence; the independent binomial-Hurwitz path at s = -2 (110 digits); Test S's zeta'(0)
   (its path A, copied) for the twisted scalar and co-exact towers; the large-mass limit (bulk 7D asymptotics and
   E_w - E_1 -> 0).
C3 the flat functional (all masses zero, X_R free at every sector) satisfies R1 exactly.
C4 multiplicities from the closed forms equal the Hopf-weight formulas (nu <= 60).
Writes nge_controls_output.txt (LF) beside this file.
"""
import io
import sys
import math
import nge_common as N                  # inserts SR/scripts/_deps on sys.path
import numpy as np                      # noqa: E402
import mpmath as mp                     # noqa: E402

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


RESULTS = []


def check(tag, cond, detail=''):
    RESULTS.append((tag, bool(cond)))
    say(('  [PASS] ' if cond else '  [FAIL] ') + tag + (('   ' + detail) if detail else ''))


def main():
    say('nge_controls.py  (NG-V5-dagger scoping, 15 Oct 2026)')
    say('python', sys.version.split()[0], '| numpy', np.__version__, '| scipy', N.scipy.__version__, '| mpmath', mp.__version__)
    say('')

    # ---------------------------------------------------------------------------------------------------- C4
    say('=' * 100)
    say('C4 multiplicities: closed forms (images) = Hopf-weight formulas (tss_common), nu <= 60')
    say('=' * 100)
    bad = 0
    for nu in range(1, 61):
        for c in range(3):
            if N.dS(nu, c) != N.s3_scalar_mult(nu - 1, c):
                bad += 1
            if nu >= 2 and N.dC(nu, c) != N.s3_coexact_mult(nu - 1, c):
                bad += 1
            if nu >= 2 and N.dS(nu, c) + N.dC(nu, c) * 0 < 0:
                bad += 1
        if sum(N.dS(nu, c) for c in range(3)) != nu * nu:
            bad += 1
        if nu >= 2 and sum(N.dC(nu, c) for c in range(3)) != 2 * (nu * nu - 1):
            bad += 1
    check('C4 multiplicities (scalar, co-exact) and full dimensions', bad == 0, 'mismatches %d' % bad)
    low = {c: min(nu * nu - 1 for nu in range(1, 10) if N.dS(nu, c) and nu * nu - 1 > 0) for c in range(3)}
    lowc = {c: min(nu * nu for nu in range(2, 10) if N.dC(nu, c)) for c in range(3)}
    check('C4 lowest non-zero eigenvalues: scalars (8, 3, 3), co-exact (4, 4, 4) (Test S T5)',
          (low[0], low[1], low[2]) == (8, 3, 3) and (lowc[0], lowc[1], lowc[2]) == (4, 4, 4),
          'scalars %s co-exact %s' % (low, lowc))
    hmax = 0.0
    for typ in ('S', 'AY'):
        for k in (0, 1):
            for a in (0.0, 0.7, -0.5):
                for t in (0.1, 0.3, 1.0):
                    hs = N.heat_trace_spec(typ, k, a, t, numax=600)
                    hi = N.heat_trace_img(typ, k, a, t)
                    hmax = max(hmax, abs(hs - hi) / abs(hs))
    check('C4 heat traces: image closed forms = spectral sums', hmax < 1e-13, 'max rel. dev. %.2e' % hmax)
    say('')

    # ---------------------------------------------------------------------------------------------------- C2
    say('=' * 100)
    say('C2 zeta machinery')
    say('=' * 100)
    spread = 0.0
    for typ in ('S', 'AY'):
        for k in (0, 1):
            for a in (0.0, 0.3, 1.5, 8.0, -1.0, -2.5):
                if k == 0 and a < 0 and typ == 'S':
                    continue
                vals = [N.zeta_prime(typ, k, a, -2, t0) for t0 in (0.12, 0.3, 0.6, 1.0)]
                spread = max(spread, (max(vals) - min(vals)) / max(1.0, abs(vals[0])))
    check('C2 (a) t0-independence of zeta\'(-2) (t0 = 0.12, 0.3, 0.6, 1.0)', spread < 1e-11, 'max rel. spread %.2e' % spread)

    coefS = {c: N.fit_quasipoly(lambda nu, c=c: N.s3_scalar_mult(nu - 1, c), 2, 2) for c in range(3)}
    coefC = {c: N.fit_quasipoly(lambda nu, c=c: N.s3_coexact_mult(nu - 1, c), 2, 2) for c in range(3)}
    dev = 0.0
    with mp.workdps(110):
        for a in (0.0, 0.3, 1.5, -1.0, 2.9):
            f = lambda s: N.zeta_closed_s(coefS[1], 2, mp.mpf(1) - mp.mpf(a), s, jmax=320)
            h = mp.mpf('1e-20')
            zA = float((f(-2 + h) - f(-2 - h)) / (2 * h))
            zH = N.zeta_prime('S', 1, a, -2)
            dev = max(dev, abs(zA - zH) / max(1.0, abs(zH)))
            say('    twisted scalar tower, a = %5.2f: Hurwitz path %.13f  heat-kernel %.13f' % (a, zA, zH))
        for a in (0.0, 0.5, -2.0):
            f = lambda s: N.zeta_closed_s(coefC[1], 2, -mp.mpf(a), s, jmax=320)
            h = mp.mpf('1e-20')
            zA = float((f(-2 + h) - f(-2 - h)) / (2 * h))
            zH = N.zeta_prime('AY', 1, a, -2) - N.zeta_prime('S', 1, a, -2)
            dev = max(dev, abs(zA - zH) / max(1.0, abs(zH)))
            say('    twisted co-exact tower, a = %5.2f: Hurwitz path %.13f  heat-kernel %.13f' % (a, zA, zH))
    check('C2 (b) independent binomial-Hurwitz path at s = -2 (110 digits)', dev < 1e-11, 'max rel. dev. %.2e' % dev)

    # Test S's own zeta'(0) of the twisted towers (path A of tss_common, copied) against the heat-kernel code at s = 0
    dev0 = 0.0
    with mp.workdps(30):
        z0s, zps = N.zeta_closed(coefS[1], 2, 1)
        z0c, zpc = N.zeta_closed(coefC[1], 2, 0)
    hs = N.zeta_prime('S', 1, 0.0, 0)
    hc = N.zeta_prime('AY', 1, 0.0, 0) - hs
    dev0 = max(abs(float(zps) - hs), abs(float(zpc) - hc))
    say("    Test S path A: zeta'(0) twisted scalar %.13f (zeta(0) %.1e), co-exact %.13f (zeta(0) %.1e)"
        % (float(zps), float(z0s), float(zpc), float(z0c)))
    say("    heat-kernel code at s = 0:      twisted scalar %.13f, co-exact %.13f" % (hs, hc))
    check("C2 (c) Test S's zeta'(0) of the twisted towers reproduced by the same code at s = 0", dev0 < 1e-11 and
          abs(float(z0s)) < 1e-20 and abs(float(z0c)) < 1e-20, 'max abs. dev. %.2e' % dev0)

    # large mass: bulk asymptotics and the image suppression
    rows = []
    for a in (20.0, 60.0, 150.0):
        E0 = N.E1('S', 0, a)
        Ew = N.E1('S', 1, a)
        bulk = -(a - 1.0) ** 3.5 / (2520.0 * math.pi)
        rows.append((a, E0, Ew, bulk, (Ew - E0)))
        say('    a = %6.1f  E_1(a) = %.6e  E_w(a) = %.6e  bulk -(a-1)^3.5/(2520 pi) = %.6e  E_w - E_1 = %.3e'
            % (a, E0, Ew, bulk, Ew - E0))
    ok = all(abs(r[1] / r[3] - 1) < 2e-2 for r in rows[1:]) and abs(rows[-1][4]) < 1e-6 * abs(rows[-1][1]) \
        and abs(rows[-1][4]) < abs(rows[0][4])
    check('C2 (d) large mass: E -> the 7D bulk value -(a-1)^(7/2)/(2520 pi); E_w - E_1 -> 0', ok)
    # sign of the twisting energy for massless bosons (images positive => twisting raises a boson's energy)
    dS0 = N.E1('S', 1, 0.0) - N.E1('S', 0, 0.0)
    dV0 = (2 * N.E1('S', 1, 0.0) + N.E1('AY', 1, 0.0)) - (2 * N.E1('S', 0, 0.0) + N.E1('AY', 0, 0.0))
    check('C2 (e) twisting raises the energy of a massless boson tower (s = +1): Delta_S > 0, Delta_V > 0',
          dS0 > 0 and dV0 > 0, 'Delta_S = %.6e, Delta_V = %.6e (units R^-4)' % (dS0, dV0))
    say('')

    # ---------------------------------------------------------------------------------------------------- C1
    say('=' * 100)
    say('C1 the cone model and the sectors')
    say('=' * 100)
    # block P of the door note: X_R zero modes per sector (complex components) and ranks
    P_xr = {'A-I-I': 8, 'A-I-w': 0, 'A-w-I': 8, 'A-w-w': 0, 'B-I-I': 2, 'B-I-w': 3, 'B-w-I': 2, 'B-w-w': 3,
            'C-I-I': 4, 'C-I-w': 2, 'C-w-I': 4, 'C-w-w': 2, 'D-I-I': 0, 'D-I-w': 4, 'D-w-I': 0, 'D-w-w': 4}
    P_rank = {'A-I-I': 2, 'A-w-I': 2, 'C-I-I': 2, 'C-I-w': 2, 'C-w-I': 2, 'C-w-w': 2, 'D-I-w': 2, 'D-w-w': 2,
              'B-I-I': 1, 'B-I-w': 1, 'B-w-I': 1, 'B-w-w': 1, 'A-I-w': 0, 'A-w-w': 0, 'D-I-I': 0, 'D-w-I': 0}
    badP = []
    for s in N.SECTORS:
        n = N.sname(s)
        zm = 8 - int(N.xr_twisted_coords(s).sum()) // 2
        r, _ = N.arena_rank(s)
        if zm != P_xr[n] or r != P_rank[n]:
            badP.append((n, zm, r))
    check('C1 (a) X_R zero modes and arena ranks = door note block P and sec. 3.4 (16 sectors)', not badP, str(badP))

    # V2/V1 and spectra
    r1, p1 = N.vacuum_points(('B', 'I', 'I'))
    r2, p2 = N.vacuum_points(('A', 'I', 'I'), nsample=3, seed=7)
    V1 = N.Vcone(N.X_to_xvec(p1[0]))
    V2s = [N.Vcone(N.X_to_xvec(X)) for X in p2]
    check('C1 (b) V2/V1 = 4 at every spread point sampled (one family)', all(abs(v / V1 - 4) < 1e-12 for v in V2s),
          'V1 = %.12f, V2/V1 = %s' % (V1, sorted(set(round(v / V1, 12) for v in V2s))))
    # three families with one precursor: H (x) G_fam
    rng = np.random.default_rng(20261015)
    okf = True
    for hier in ((1, 0.3, 0.05), (1, 0.1, 0.001), (1, 0.6, 0.3)):
        U, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        Gf = U @ np.diag(hier) @ U.T
        a = np.sum(np.abs(np.linalg.svd(Gf, compute_uv=False)) ** 2)
        b = np.sum(np.abs(np.linalg.svd(Gf, compute_uv=False)) ** 4)
        c2, c4 = 1.0, 0.5

        def V3(X, sc):
            H = np.kron(N.composite(sc * X), Gf)
            HH = H @ H.conj().T
            return c4 * 2 * np.trace(HH @ HH).real - c2 * 2 * np.sum(np.abs(H) ** 2)
        from scipy.optimize import minimize_scalar
        e1 = minimize_scalar(lambda sc: V3(p1[0], sc), bounds=(0.01, 5), method='bounded', options={'xatol': 1e-12}).fun
        e2 = minimize_scalar(lambda sc: V3(p2[0], sc), bounds=(0.01, 5), method='bounded', options={'xatol': 1e-12}).fun
        Mi = np.linalg.svd(Gf, compute_uv=False)
        okf = okf and abs(e2 / e1 - 4) < 1e-9
        say('    family hierarchy %s: V2/V1 = %.12f ; V1 = %.10f vs -c2^2 a^2/(2 c4 b) = %.10f'
            % (hier, e2 / e1, e1, -c2 ** 2 * a ** 2 / (2 * c4 * b)))
        okf = okf and abs(e1 + c2 ** 2 * a ** 2 / (2 * c4 * b)) < 1e-8
    check('C1 (c) three families with one precursor: V2/V1 = 4 and V1 = -c2^2 a^2/(2 c4 b)', okf)

    md, dg = N.sector_spectrum(('B', 'I', 'I'), p1[0], gR=0.543, g4=0.565, rho=0.125)
    xall = sorted(np.concatenate([dg['xspec'][False][0], dg['xspec'][True][0]]))
    want = sorted([-2.0] * 6 + [0.0] * 9 + [4.0])
    ok = np.allclose(xall, want, atol=1e-8)
    mwr = sorted(m['m2'] for m in md if m['kind'] == 'V' and not m['tw'] and m['m2'] > 0)
    lq = sorted(m['m2'] for m in md if m['kind'] == 'V' and m['tw'] and m['m2'] > 0)
    check('C1 (d) D5: X block {-2:6, 0:9, 4:1}; shape modes twisted; W_R^2 = rho; leptoquarks rho (g4/gR)^2; 9 broken',
          ok and abs(mwr[0] - 0.125) < 1e-12 and abs(mwr[1] - 0.125) < 1e-12 and len(lq) == 6
          and all(abs(v - 0.125 * (0.565 / 0.543) ** 2) < 1e-12 for v in lq)
          and dg['nbroken'][False] + dg['nbroken'][True] == 9,
          'X %s ; W_R %s ; LQ %.6f ; Z\' %.6f' % (np.round(xall, 8).tolist(), mwr[:2], lq[0], mwr[2]))
    md2, dg2 = N.sector_spectrum(('A', 'I', 'I'), p2[0], gR=0.543, g4=0.565, rho=0.125)
    x2 = sorted(dg2['xspec'][False][0])
    check('C1 (e) spread point: X block {0:12, 4:4}; 12 broken generators; no moduli',
          np.allclose(x2, sorted([0.0] * 12 + [4.0] * 4), atol=1e-8) and dg2['nbroken'][False] == 12 and dg2['nmoduli'] == 0)
    # every sector: stationarity, block structure, Goldstone counts, no moduli
    worst = 0.0
    okall = True
    info = []
    for s in N.SECTORS:
        r, pts = N.vacuum_points(s, nsample=2, seed=3)
        for X0 in pts:
            m, d = N.sector_spectrum(s, X0, gR=0.543, g4=0.565, rho=0.125)
            if d['tip']:
                continue
            worst = max(worst, d['grad'], d['hess_mix'], d['G_mix'], d['gauge_mix_offblock'])
            okall = okall and d['nmoduli'] == 0 and abs(d['V'] + r * r) < 1e-10
        info.append('%s:%d' % (N.sname(s), r))
    check('C1 (f) all sector vacua: stationary, character blocks decoupled (Hess, G, gauge), V = -rank^2, no moduli',
          okall and worst < 1e-9, 'max residual %.2e ; ranks %s' % (worst, ' '.join(info)))
    # the cached path used by nge_sectors.py (sector_raw + assemble_modes) equals sector_spectrum
    dmax = 0.0
    okm = True
    for s in N.SECTORS:
        r, pts = N.vacuum_points(s, nsample=1, seed=5)
        for X0 in pts:
            for (gR, g4, rho) in ((0.543, 0.565, 0.125), (0.5457, 0.5562, 0.1405)):
                m1, _ = N.sector_spectrum(s, X0, gR=gR, g4=g4, rho=rho)
                m2 = N.assemble_modes(N.sector_raw(s, X0), gR, g4, rho)
                k1 = sorted((m['kind'], m['tw'], round(m['m2'], 9)) for m in m1)
                k2 = sorted((m['kind'], m['tw'], round(m['m2'], 9)) for m in m2)
                okm = okm and [x[:2] for x in k1] == [x[:2] for x in k2]
                if okm:
                    dmax = max(dmax, max(abs(a[2] - b[2]) for a, b in zip(k1, k2)))
    check('C1 (g) the cached spectrum path (sector_raw + assemble_modes) = sector_spectrum, every sector',
          okm and dmax < 1e-9, 'max |dm^2| %.1e' % dmax)
    say('')

    # ---------------------------------------------------------------------------------------------------- C3
    say('=' * 100)
    say('C3 R1 for the flat functional (all masses zero; X_R free massless at every sector; X_L massless)')
    say('=' * 100)
    sig = 2.0408163265
    F = {}
    for s in N.SECTORS:
        m, d = N.sector_spectrum(s, np.zeros((4, 2), complex))
        tot = N.sector_energy(s, m, 0, sig, 0.125, 0.543, orient=+1, kappaL=0.0, tip='T1')
        F[N.sname(s)] = tot
    lhs = F['B-I-I']
    rhs = 0.25 * F['A-I-I'] + 0.75 * F['D-I-I']
    say('    F(A-I-I) = %.12f  F(B-I-I) = %.12f  F(D-I-I) = %.12f  (units M_eff^4 at sigma_hi)' %
        (F['A-I-I'], F['B-I-I'], F['D-I-I']))
    check('C3 R1: F(B-I-I) = F(A-I-I)/4 + 3 F(D-I-I)/4', abs(lhs - rhs) < 1e-10 * abs(lhs), 'defect %.2e' % (lhs - rhs))
    say('')
    npass = sum(1 for _, c in RESULTS if c)
    say('CONTROLS: %d/%d PASS' % (npass, len(RESULTS)))
    with open(__file__.replace('.py', '_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())
    return npass == len(RESULTS)


if __name__ == '__main__':
    sys.exit(0 if main() else 1)
