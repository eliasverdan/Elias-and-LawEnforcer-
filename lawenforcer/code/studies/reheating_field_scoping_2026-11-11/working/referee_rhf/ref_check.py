# Referee RHF: independent recomputation from stored records only (no engine, no GL-NT code).
import sys, json, math, os, glob
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
NOTES = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
JN = os.path.join(NOTES, 'gl_joint_nt_2026-11-10', 'gljn', 'out')
NT = os.path.join(NOTES, 'gl_mechanisms_2026-11-06', 'glnt', 'h3_out')
MBAR = 2.435e18
PI = math.pi
CH = PI * math.sqrt(106.75 / 90.0) / MBAR          # H = CH T^2


def jl(path):
    with open(path) as f:
        return json.load(f)


def num(x):
    if isinstance(x, str):
        return float(x)
    return x


def walk_rows(o, out):
    # collect every dict that looks like an H3 row
    if isinstance(o, dict):
        if 'z_p' in o and 'p' in o and 'T_RH' in o and 'm_phi' in o:
            out.append(o)
        for v in o.values():
            walk_rows(v, out)
    elif isinstance(o, list):
        for v in o:
            walk_rows(v, out)


def find_key(o, key):
    if isinstance(o, dict):
        if key in o:
            return o[key]
        for v in o.values():
            r = find_key(v, key)
            if r is not None:
                return r
    elif isinstance(o, list):
        for v in o:
            r = find_key(v, key)
            if r is not None:
                return r
    return None


def b3(m, M):
    x = 1 - 4 * M * M / (m * m)
    return x ** 1.5 if x > 0 else 0.0


def b1(m, M):
    x = 1 - 4 * M * M / (m * m)
    return math.sqrt(x) if x > 0 else 0.0


print('CH = pi sqrt(g/90)/Mbar = %.5e (g 106.75, Mbar 2.435e18)' % CH)
print()
print('=' * 110)
print('A. THE TWO BENCHMARKS, own arithmetic')
for tag, s2n, s3n in (('C1', 'S2_c1_it1.json', 'S3_c1_it1.json'), ('X5', 'S2_c5_it0.json', 'S3_c5_it0.json')):
    s2 = jl(os.path.join(JN, s2n))
    s3 = jl(os.path.join(JN, s3n))
    fin = s2['final']
    base = fin['base']
    B, v, MWR = base['GW']['B'], base['GW']['v'], base['GW']['MWR']
    mt = base['match']
    K, Lam_h, lam_h = mt['K'], mt['Lam_h'], base['lam_h']
    M4 = base['M4_eig']
    best = s3['best']
    M = s3['M_fit']
    T, mphi, BR, H = best['T_RH'], best['m_phi'], num(best['BR_adm']), best['H_RH']
    print('-' * 110)
    print(tag, 'B %.7g v %.7g MWR %.7g K %.7g Lam_h %.7g lam_h %.7g' % (B, v, MWR, K, Lam_h, lam_h))
    print('  K - lam_h/2 = %.3g ; 4(Lam_h - K^2/4B) = %.6f (stored two_field %.6f)'
          % (K - lam_h / 2, 4 * (Lam_h - K * K / (4 * B)), mt['two_field']))
    print('  row: p %d z_p %g T_RH %.5g m_phi %.5g (= %.4f x 2 M_p) BR %.5g H_RH stored %.5g ; CH T^2 = %.5g'
          % (best['p'], best['z_p'], T, mphi, mphi / (2 * M[best['p']]), BR, H, CH * T * T))
    print('  R_lo at BR = 1 on this row: %.4g (one-sided rule: admitted for every BR >= BR_req)' % best['at1']['R_lo'])
    lam_chk = math.sqrt(16 * PI * BR * H / (mphi * b3(mphi, M[best['p']])))
    print('  lam_eff from BR H = lam^2 m beta^3/16pi: %.6g (stored %.6g)' % (lam_chk, best['lam_eff']))
    ms = math.sqrt(8 * B) * v
    print('  m_s = %.5g = %.4f MWR ; H/m_phi %.3g ; H/m_s %.3g' % (ms, ms / MWR, H / mphi, H / ms))
    gN = [(Mi / v) ** 2 * ms * b3(ms, Mi) / (16 * PI) for Mi in M]
    print('  Gamma(s->NiNi) = %s' % ['%.4g' % g for g in gN])
    # light doublet: V = K phi^2 rho^2, rho^2 = sum of 4 canonical real fields; vertex 2 K v s h_a^2
    # amplitude 4 K v, Gamma per real component = (4Kv)^2/(2 * 16 pi m_s); times 4
    gHH = 4 * (4 * K * v) ** 2 / (32 * PI * ms)
    print('  Gamma(s->HH light, 4 real comps) = %.4g  [K^2 m_s/(4 pi B) = %.4g]; /m_s = %.3g'
          % (gHH, K * K * ms / (4 * PI * B), gHH / ms))
    # heavy doublets: mass^2 = (M4_j - lam_h) v^2 (declared common mass), portal K_j = M4_j/2
    gheavy = 0.0
    for j in (1, 2, 3):
        m2 = (M4[j] - lam_h)
        mH = math.sqrt(m2) * v
        Kj = M4[j] / 2
        g = 4 * (4 * Kj * v) ** 2 / (32 * PI * ms) * b1(ms, mH)
        gheavy += g
        print('    heavy doublet %d: m %.4g (%.3f MWR, %.3f m_s) ; pair channel beta %.3f ; Gamma(s->pair) %.4g'
              % (j, mH, mH / MWR, mH / ms, b1(ms, mH), g))
    tot = sum(gN) + gHH + gheavy
    print('  total (N + light HH + heavy-doublet pairs) = %.4g ; needed %.4g ; ratio %.3g' % (tot, H, tot / H))
    print('  ratios to needed: N2 only %.4g ; all N %.4g ; N + heavy pairs (no light HH) %.4g'
          % (gN[1] / H, sum(gN) / H, (sum(gN) + gheavy) / H))
    print('  M2-independent form z_p^2 sqrt(8B) beta^3/(16 pi CH v) = %.4g'
          % (best['z_p'] ** 2 * math.sqrt(8 * B) * b3(ms, M[1]) / (16 * PI * CH * v)))
    print('  z_p below which the N2 channel alone would fit: %.3f'
          % math.sqrt(16 * PI * CH * v / math.sqrt(8 * B)))
    print('  BR(N2N2): %.3g (N + light HH) ; %.3g (N only) ; %.3g (all incl. heavy pairs)'
          % (gN[1] / (sum(gN) + gHH), gN[1] / sum(gN), gN[1] / tot))
    print('  BR_req at m_s on this row = %.4g ; largest m_phi with BR_req<=1: %.4g' % (BR * ms / mphi, mphi / BR))
    rho = 0.5 * B * v ** 4
    Tcap = (30 * rho / (PI ** 2 * 106.75)) ** 0.25
    Hcap = math.sqrt(rho / 3) / MBAR
    print('  well depth %.4g ; T_cap %.4g (g 106.75) ; H_cap %.4g ; Gamma_N/H_cap %.3g ; Gamma_tot/H_cap %.3g'
          % (rho, Tcap, Hcap, sum(gN) / Hcap, tot / Hcap))
    print('  T from Gamma=CH T^2: total %.4g ; N only %.4g ; N2 only %.4g ; M2/12 %.4g ; T_g %.4g'
          % (math.sqrt(tot / CH), math.sqrt(sum(gN) / CH), math.sqrt(gN[1] / CH), M[1] / 12, MWR / 13))
    Hmax = 0.78 * math.sqrt(B) * v
    sh = rho / (3 * Hmax ** 2 * MBAR ** 2)
    print('  H_inf max %.4g (m_s/H_max = %.2f) ; share %.3g ; growth sqrt(Hmax/Gamma): tot %.3g, N-only %.3g'
          ' -> share at decay <= %.2g (tot), %.2g (N only)'
          % (Hmax, ms / Hmax, sh, math.sqrt(Hmax / tot), math.sqrt(Hmax / sum(gN)),
             sh * math.sqrt(Hmax / tot), sh * math.sqrt(Hmax / sum(gN))))
    # mixing bound for an outside singlet of mass m_phi mixing by theta with the scalon:
    # Gamma(phi->HH) = theta^2 * 2 K^2 v^2/(pi m_phi)  (the width scales as 1/m, NOT the scalon's own width)
    g_at_mphi = 2 * K * K * v * v / (PI * mphi)
    print('  mixing bound: report-style sqrt(H/Gamma(s->HH at m_s)) = %.3g ; correct sqrt(H/(2K^2v^2/(pi m_phi))) = %.3g'
          '  (ratio %.1f = sqrt(m_s/m_phi))' % (math.sqrt(H / gHH), math.sqrt(H / g_at_mphi),
                                               math.sqrt(H / gHH) / math.sqrt(H / g_at_mphi)))
    print('  for the computed BR = 1 the HH width must be << BR x H: theta << %.3g' % math.sqrt(BR * H / g_at_mphi))
    # trilinear portal mu phi H^dag H (H^dag H = sum h_a^2/2): Gamma = mu^2/(8 pi m_phi)
    mu = math.sqrt(8 * PI * mphi * H)
    print('  trilinear portal mu phi H^dag H: Gamma = mu^2/(8 pi m) < H -> mu < %.3g GeV (mu/m_phi < %.3g)'
          % (mu, mu / mphi))
    print('  quartic portal lam phi^2 |Delta_R|^2: mass shift lam v^2/.. <~ m_phi^2 -> lam <~ %.2g' % ((mphi / v) ** 2))
    # GL-NT's "equally declared alternative": radial mixing only. BR(NN) = Gamma_NN/Gamma_HH
    for m in (mphi, 1e12, 1e13):
        if m < 2 * M[2] or True:
            r = ((M[1] / v) ** 2 * m * b3(m, M[1]) / (16 * PI)) / (2 * K * K * v * v / (PI * m))
            print('    radial-mixing-only portal at m_phi %.3g: BR(N2N2) = %.3g ; BR_req there %.3g'
                  % (m, r / (1 + r), BR * m / mphi))
    # Delta_L and doublet estimates
    f3 = math.sqrt(2) * M[2] / v
    lev = fin['L_levels']['M_over_MWR']
    mD = lev[0][0] * MWR
    print('  Delta_L singlet level %.4g ; f3 %.4f ; f3^2 m/(32pi) = %.3g ; H(M2/12) = %.3g'
          % (mD, f3, f3 * f3 * mD / (32 * PI), CH * (M[1] / 12) ** 2))
    print('  lowest heavy doublet / MWR = %.4f ; unsubtracted sqrt(M4_1) v / MWR = %.4f ; X2 floor 0.6349'
          % (math.sqrt(M4[1] - lam_h) * v / MWR, math.sqrt(M4[1]) * v / MWR))

print()
print('=' * 110)
print('B. EVERY STORED H3 ROW: producers of admitted rows, smallest z_p, and the N_p-channel margin')
files = [os.path.join(JN, 'S1_FREE_run1.json'), os.path.join(JN, 'S1_BF_run1.json')] + sorted(glob.glob(
    os.path.join(NT, 'h3_job_*_run1.json')))
BREF = 0.0081
allmin = None
for fn in files:
    d = jl(fn)
    fr = find_key(d, 'frame')
    w = None
    if isinstance(fr, dict):
        w = fr.get('w')
    if w is None:
        k = find_key(d, 'k')
        w = (k if isinstance(k, (int, float)) else 1.0) * 4.5179895e13 * math.sqrt(2) / 0.540755
    rows = []
    walk_rows(d, rows)
    adm = [r for r in rows if r.get('admitted') is True]
    prod = {}
    for r in adm:
        prod[r['p']] = prod.get(r['p'], 0) + 1
    fin_p = {}
    for r in rows:
        try:
            ok = math.isfinite(num(r.get('BR_req', 'inf')))
        except Exception:
            ok = False
        if ok and r.get('constraints_ok'):
            fin_p[r['p']] = fin_p.get(r['p'], 0) + 1
    if adm:
        zmin = min(r['z_p'] for r in adm)
        zmax = max(r['z_p'] for r in adm)
        ms = math.sqrt(8 * BREF) * w
        rat = [(r['M_p'] / w) ** 2 * ms * b3(ms, r['M_p']) / (16 * PI) / (CH * r['T_RH'] ** 2) for r in adm]
        closed = sum(1 for r in adm if 2 * r['M_p'] >= ms)
        m2 = [r['M_p'] for r in adm]
        hdev = max(abs(r['H_RH'] / (CH * r['T_RH'] ** 2) - 1) for r in adm if 'H_RH' in r) if any(
            'H_RH' in r for r in adm) else float('nan')
        print('%-22s w %.4g rows %4d admitted %4d producers(adm) %s finite-BR_req producers %s z_p %g-%g'
              % (os.path.basename(fn), w, len(rows), len(adm), prod, fin_p, zmin, zmax))
        print('      M_p of admitted rows %.3g-%.3g ; Gamma(s->NpNp)/H(T_RH) min %.4g max %.4g ; rows with the'
              ' channel closed %d ; max |H_RH/(CH T^2)-1| %.2g' % (min(m2), max(m2), min(rat), max(rat), closed, hdev))
        mn = min(rat)
        allmin = mn if allmin is None else min(allmin, mn)
    else:
        print('%-22s rows %d admitted 0' % (os.path.basename(fn), len(rows)))
print('smallest Gamma(s -> N_p N_p)/H(T_RH) over every admitted stored row (B = %.4f assumed, v = frame w): %.4g'
      % (BREF, allmin))

print()
print('=' * 110)
print('C. C1 fit in the S1 record (A frame): rows of the candidate whose M matches C1')
for fn in ('S1_FREE_run1.json', 'S1_BF_run1.json'):
    d = jl(os.path.join(JN, fn))
    for c in d['h3']['candidates'] if 'h3' in d and 'candidates' in d['h3'] else []:
        pass


def cands(o, out):
    if isinstance(o, dict):
        if 'h3' in o and isinstance(o['h3'], dict) and 'rows' in o['h3']:
            out.append(o)
        for v in o.values():
            cands(v, out)
    elif isinstance(o, list):
        for v in o:
            cands(v, out)


for fn, target in (('S1_FREE_run1.json', 5.7784e10), ('S1_BF_run1.json', 6.460e9)):
    d = jl(os.path.join(JN, fn))
    cs = []
    cands(d, cs)
    for c in cs:
        Mv = find_key(c, 'M')
        if Mv and abs(Mv[1] / target - 1) < 2e-3:
            print(fn, 'candidate M =', ['%.5g' % x for x in Mv])
            for r in c['h3']['rows']:
                brq = num(r.get('BR_req', 'inf'))
                if r['p'] != 1:
                    if math.isfinite(brq):
                        print('    producer N_%d z_p %g BR_req %.4g admitted %s' % (r['p'] + 1, r['z_p'], brq, r['admitted']))
                    continue
                print('   N_2 z_p %7g T_RH %.4g m_phi %.4g BR_req %-10.4g BR_adm %-10.4g adm %s  m(BR_req=1) %.4g'
                      % (r['z_p'], r['T_RH'], r['m_phi'], brq, num(r.get('BR_adm', 'inf')), r['admitted'],
                         r['m_phi'] / brq if math.isfinite(brq) and brq > 0 else float('nan')))
            break
