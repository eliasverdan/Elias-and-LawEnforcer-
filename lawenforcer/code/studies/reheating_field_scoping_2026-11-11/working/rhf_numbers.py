# Scoping RHF: widths, implied T_RH and branching ratios of in-model scalars, from stored records only.
# Reads (read-only) GL-JN's S2/S3 json records and S1 rows. Loads no engine. Light arithmetic.
import sys, json, math, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, '..', '..', 'gl_joint_nt_2026-11-10', 'gljn', 'out'))
MBAR = 2.435e18
PI = math.pi


def load(n):
    with open(os.path.join(OUT, n)) as f:
        return json.load(f)


def beta3(m, M):
    x = 1.0 - 4.0 * M * M / (m * m)
    return x ** 1.5 if x > 0 else 0.0


def point(tag, s2name, s3name):
    s2 = load(s2name)['final']
    s3 = load(s3name)
    best = s3['best']
    gw = s2['base']['GW']
    B, v, MWR = gw['B'], gw['v'], gw['MWR']
    K = s2['base']['match']['K']
    lam_h = s2['base']['lam_h']
    M4 = s2['base']['M4_eig']
    Mfit = s3['M_fit']
    T, mthr, BRthr, Hrh = best['T_RH'], best['m_phi'], best['BR_adm'], best['H_RH']
    c = Hrh / T ** 2                      # GL-NT's own H(T) = c T^2
    print('=' * 100)
    print(tag, ' B %.6g  v %.6g  M_WR %.6g  K %.6g' % (B, v, MWR, K))
    print(' fit masses', ['%.4g' % m for m in Mfit], ' f_3 = sqrt2 M_3/v = %.4f' % (math.sqrt(2) * Mfit[2] / v))
    print(' H3 best row: producer N_%d z_p %.0f T_RH %.4g m_phi %.4g BR %.4g H %.4g lam_eff %.4g'
          % (best['p'] + 1, best['z_p'], T, mthr, BRthr, Hrh, best['lam_eff']))
    print(' c = H/T^2 = %.5g  (pi sqrt(g/90)/Mbar with g = %.2f)' % (c, 90 * (c * MBAR / PI) ** 2))
    print(' Q-b check: H/m_phi at threshold = %.3g' % (Hrh / mthr))
    # --- S: scalon
    ms = math.sqrt(8 * B) * v
    print(' [S] m_s = sqrt(8B) v = %.4g GeV = %.3f M_WR; m_s/2 = %.4g' % (ms, ms / MWR, ms / 2))
    gam = {}
    for i, M in enumerate(Mfit):
        gam['N%dN%d' % (i + 1, i + 1)] = (M / v) ** 2 * ms * beta3(ms, M) / (16 * PI)
    gam['HH(4 real comps of the light doublet)'] = K * K * ms / (4 * PI * B)   # = 2 K^2 v^2/(pi m_s)
    for k_, g_ in gam.items():
        print('     Gamma(s -> %s) = %.4g GeV   (Gamma/m_s %.3g)' % (k_, g_, g_ / ms))
    tot = sum(gam.values())
    totN = sum(g_ for k_, g_ in gam.items() if k_.startswith('N'))
    print('     Gamma_tot >= %.4g GeV; heavy-neutrino channels alone %.4g GeV' % (tot, totN))
    print('     needed Gamma = H(T_RH): %.4g GeV at the benchmark row; ratio tot/needed %.3g; N-only/needed %.3g;'
          ' N2-only/needed %.3g' % (Hrh, tot / Hrh, totN / Hrh, gam['N2N2'] / Hrh))
    for lab, g_ in (('total', tot), ('N channels only', totN), ('N2N2 only', gam['N2N2'])):
        print('     T_RH from Gamma = c T^2 (%s): %.4g GeV   [M_2/12 = %.4g, T_g = M_WR/13 = %.4g]'
              % (lab, math.sqrt(g_ / c), Mfit[1] / 12, MWR / 13))
    rho = 0.5 * B * v ** 4
    Tcap = (30 * rho / (PI ** 2 * 106.75)) ** 0.25
    print('     energy cap: GW well depth B v^4/2 = %.4g GeV^4 -> T = %.4g GeV (g 106.75); H = %.4g GeV; '
          'Gamma_tot/H = %.3g' % (rho, Tcap, math.sqrt(rho / 3) / MBAR, tot / (math.sqrt(rho / 3) / MBAR)))
    print('     restoration T_c ~ 0.14 v = %.4g GeV (GL-I); m_R = M_WR/k' % (0.14 * v))
    print('     BR(N2N2) computed = %.4g (with HH), %.4g (N channels only)' % (gam['N2N2'] / tot, gam['N2N2'] / totN))
    print('     BR_req at m_s, same row (linear in m_phi): %.4g' % (BRthr * ms / mthr))
    print('     largest m_phi with BR_req <= 1 on that row: %.4g GeV' % (mthr / BRthr))
    g_need = math.sqrt(16 * PI * min(1.0, BRthr * ms / mthr) * Hrh / ms / max(beta3(ms, Mfit[1]), 1e-30))
    print('     coupling to N_2 that H3 would need at m_s on that row: %.3g ; the scalon has M_2/v = %.3g (ratio %.3g)'
          % (g_need, Mfit[1] / v, (Mfit[1] / v) / g_need))
    # --- H: representatives
    lev = s2['L_levels']['M_over_MWR']
    mD = lev[0][0] * MWR
    f3 = math.sqrt(2) * Mfit[2] / v
    gD = mD * f3 ** 2 / (32 * PI)
    print(' [H] Delta_L colour-singlet level %.4f M_WR = %.4g GeV; Gamma(-> l l, family 3) ~ f_3^2 m/(32 pi) = %.3g GeV'
          ' (Gamma/m %.3g); T from Gamma=cT^2: %.3g' % (lev[0][0], mD, gD, gD / mD, math.sqrt(gD / c)))
    y = s2['y']
    for j in (1, 2, 3):
        m2 = M4[j] - lam_h
        mH = math.sqrt(m2) * v
        gH = 3 * y * y * mH / (16 * PI)
        print('     heavy doublet %d: m^2/v^2 = M4_eig - lam_h = %.5f -> m = %.4g GeV (%.3f M_WR); '
              'Gamma(-> q q) ~ 3 y^2 m/(16 pi) = %.3g GeV' % (j, m2, mH, mH / MWR, gH))
    print('     Delta_L levels / M_WR:', lev)
    # --- domination estimate for S (oscillation after inflation)
    Hmax = 0.78 * math.sqrt(B) * v
    print(' [Q-d] GL-I bound H_inf < 0.78 sqrt(B) v = %.4g GeV; rho_s,max/rho_inf at that H: %.3g'
          % (Hmax, rho / (3 * Hmax ** 2 * MBAR ** 2)))
    print('       radiation-era growth of the fraction until H = Gamma_tot: factor sqrt(H_inf/Gamma) <= %.3g'
          % math.sqrt(max(Hmax / tot, 1.0)))
    return dict(c=c, v=v, M=Mfit, mthr=mthr, BRthr=BRthr, T=T, MWR=MWR)


def outside(tag, p, rows):
    # X: gauge-singlet phi with (y/Lambda_5) phi F^c F^c Delta_R, coupling aligned with the Majorana matrix.
    c, v, M = p['c'], p['v'], p['M']
    vR = v / math.sqrt(2)
    print('=' * 100)
    print('[X]', tag, ' v_R = %.4g; window 2 M_2 = %.4g < m_phi < 2 M_3 = %.4g (N_2 N_2 the only open pair: BR = 1)'
          % (vR, 2 * M[1], 2 * M[2]))
    print('   rows (z_p, BR at threshold) from GL-JN S1; BR_req(m) = BR_thr m/m_thr')
    for z, br in rows:
        T = M[1] / z
        m1 = p['mthr'] / br                     # mass at which BR_req = 1
        ok = m1 < 2 * M[2]
        g2 = 16 * PI * c * T * T / m1 / max(beta3(m1, M[1]), 1e-30)
        print('   z_p %6.0f T_RH %.3g  BR_thr %.4g  m_phi(BR_req=1) %.4g %s  lam_eff %.3g  Lambda_5/Mbar (y=1) %.3g'
              % (z, T, br, m1, 'inside' if ok else 'ABOVE 2M_3', math.sqrt(g2), vR / math.sqrt(g2) / MBAR))
    gP = vR / MBAR
    print('   Planck-suppressed operator, y = 1, Lambda_5 = Mbar: lam_eff = %.4g; Gamma/m = %.4g' % (gP, gP * gP / (16 * PI)))
    for z, br in rows:
        T = M[1] / z
        m = 16 * PI * c * T * T / (gP * gP)       # mass giving this T_RH (beta ~ 1)
        if m > 2 * M[1]:
            print('     z_p %6.0f: m_phi %.4g  BR_req there %.4g  (BR = 1 available)%s'
                  % (z, m, br * m / p['mthr'], '' if m < 2 * M[2] else '  ABOVE 2M_3'))


C1ROWS = [(10, 0.8101), (12, 0.004517), (15, 0.002146), (20, 0.002592), (25, 0.00321), (30, 0.003831),
          (40, 0.005073), (60, 0.007556), (100, 0.01252), (300, 0.03737), (1000, 0.1243)]

if __name__ == '__main__':
    p1 = point('C1', 'S2_c1_it1.json', 'S3_c1_it1.json')
    p5 = point('X5', 'S2_c5_it0.json', 'S3_c5_it0.json')
    outside('C1 (rows of the S1 record, A frame, fit M = 4.43e4, 5.78e10, 7.19e12)', p1, C1ROWS)
    print('scalon at C1 against the S1 rows: BR_req(m_s) =',
          ['z%d: %.3g' % (z, br * math.sqrt(8 * 0.008130625) * p1['v'] / p1['mthr']) for z, br in C1ROWS])
