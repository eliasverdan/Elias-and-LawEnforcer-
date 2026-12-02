"""GL-EB controls (pre-freeze machinery; protocol ../working/GLEB_PROTOCOL.txt s.6). No decisive quantity: no nonzero
PQ-charged boundary at B1 goes through the light fit, the matching or the amplitude solve here.
Usage: python gleb_controls.py [parts]   (parts: any of C1 C2 C3 C4 C5 C6; default all) -> gleb_controls_output_<parts>.json
  C1  GL-HS's corner record (0.4, D) L_c, B1, branch -, model G, tan b 0.985 / 0.990 / 0.9965 with E declared (S2
      ignored at 0.9965): the main session's numbers (working/main_checks/check_glhs_corners_output.txt) to 1e-6 rel.
  C2  191 -> 83 at zero charged couplings, lambda_N = 1e4, at C1's tan b 0.9965 root: c_m, blocks, GW point; charged
      couplings stay zero (T1); GL-HR's declared chain on the 191 model against C1.
  C3  GL-HE's K1-K3 on the vendor copy (structure constants vs gls/, holomorphic analytic check, E convention).
  C4  GL-HE's stage A point (idx 134, lambda_N = 1) with the vendor copy, against vendor out/A.json, to 1e-6.
  C5  analytic: spectrum of the charged block of Gamma_iso = Gm(cN, .) (expected 24 x 104 and 528 x 4); the pure
      quartic one-loop flow from lambda_N cN + eps v for one [4] and one [2] eigenvector against the power laws
      (lambda/lambda_N)^(24/512) and (lambda/lambda_N)^(528/512); the re/im (CP) block of Gm on neutral couplings.
  C6  timing: one controlled evaluation at B1 (191 model, lambda_N 1e3, 1e4, 1e5); flat_first on the 191 model.
  C7  BlockBeta (PQ selection rule imposed on Gm) against glw_lib.FastBeta: single calls; one down-run at GL-HS's
      non-evaluation point NE (3e15 GeV, case (0.2, H)) with a random charged boundary: c(m_R) only."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import solve_ivp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gleb_lib as EB
VE, RL, G, L, gr, gm = EB.VE, EB.RL, EB.G, EB.L, EB.gr, EB.gm
log = EB.log
parts = sys.argv[1:] or ['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7']
out = dict(parts=parts)
t00 = time.time()


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# the main session's printed record (check_glhs_corners_output.txt): full-precision entries are compared to 1e-6
MAIN = {0.985: dict(MWR=1.4026810795670375, lam=-0.11689339583154153, Mh=68.58499010815677, lam_min=-0.1275983228255235,
                    margin=-0.07226049533840007, lam_col=0.07609863736442292, lam_light=0.08673551853819647,
                    iv_tree=-0.010636881173773552, dcol=-0.011238635008377504, dlight=-0.015583673865800103,
                    iv_CW=-0.006291842316350951, y=0.75228, s=0.01985, S1m=1.132e-03, E=0.0054),
        0.990: dict(MWR=1.4026792429472656, lam=-0.10329692305418764, Mh=79.66259272105808, lam_min=-0.10893895333054493,
                    margin=-0.054633125201403024, lam_col=0.07609867661022196, lam_light=0.08400361971590169,
                    iv_tree=-0.007904943105679726, dcol=-0.01123863310793042, dlight=-0.015713391608856427,
                    iv_CW=-0.0034301846047537082, y=0.75237, s=0.01980, S1m=3.891e-03, E=0.0081),
        0.9965: dict(MWR=1.4026768086296646, lam=-0.03724861077934195, Mh=115.24868645065132, lam_min=-0.037248610779079906,
                     margin=0.014261294929753934, lam_col=0.07609872818190996, lam_light=0.06864984492769513,
                     iv_tree=0.007448883254214833, dcol=-0.011238630526786988, dlight=-0.01587521246678223,
                     iv_CW=0.012085465194210075, y=0.75249, s=0.01973, S1m=1.928e-02, E=0.0235)}
REF_M1 = {0.985: (0.75228, 0.01985), 0.990: (0.75237, 0.01980), 0.9965: (0.75249, 0.01973)}
P1 = EB.corner_points()[0]
st1, Lb1, sig1 = P1[2], P1[3], P1[4]
C1root = None

if 'C1' in parts or 'C2' in parts:
    DEC = EB.Declared()
    log(f'C1: (0.4, D) L_c Lambda_b {Lb1:.6e}, branch {sig1:+d}; declared model built ({time.time() - t00:.0f} s)')
    XD, YD = G.branch_data(sig1, st1.yb, st1.ytau)
    c1 = {}
    for tb, (yr, sr) in REF_M1.items():
        ur = (yr / sr) * abs(XD) / YD
        root = DEC.root(st1, Lb1, sig1, tb, 0.97 * ur, 1.03 * ur)
        if root is None:
            c1[tb] = dict(fail='noroot'); log('  no root', tb); continue
        if tb == 0.9965:
            C1root = root
        rec = DEC.chain(st1, Lb1, sig1, root[0], root[1], ignore_S2=True)
        m = rec['match']; iv = m['iv']; stb = m['stability']; ref = MAIN[tb]
        dev = dict(MWR=rel(rec['MWR_over_mR'], ref['MWR']), lam=rel(m['lam_mR'], ref['lam']), Mh=rel(m['Mh'], ref['Mh']),
                   lam_min=rel(stb['lam_min'], ref['lam_min']), margin=rel(stb['margin_min'], ref['margin']),
                   lam_col=rel(iv['lam_col'], ref['lam_col']), lam_light=rel(iv['lam_light'], ref['lam_light']),
                   iv_tree=rel(iv['Delta_iv_tree'], ref['iv_tree']), dcol=rel(iv['dcol'], ref['dcol']),
                   dlight=rel(iv['dlight'], ref['dlight']), iv_CW=rel(iv['Delta_iv_CW'], ref['iv_CW']))
        printed = dict(y=abs(round(rec['y'], 5) - ref['y']), s=abs(round(rec['s'], 5) - ref['s']),
                       S1m=abs(float(f"{rec['S1_margin']:.3e}") - ref['S1m']), E=abs(round(rec['Enorm'], 4) - ref['E']))
        c1[tb] = dict(y=rec['y'], s=rec['s'], tanb=rec['tanb'], Enorm=rec['Enorm'], S1=rec['S1'], S1_margin=rec['S1_margin'],
                      S3=rec['S3'], RG=rec['RG'], band=rec['band'], ORDER=rec['ORDER'], Lam_h=m['Lam_h'], K=m['K'], B=rec['B'],
                      two_field=m['two_field'], dl_mf=m['dl_mf'], dl_1loop=m['dl_1loop'], lam_mR=m['lam_mR'], Mh=m['Mh'],
                      stability=stb, iv=iv, maxreldev=max(dev.values()), dev=dev, printed_dev=printed,
                      pass_1e6=bool(max(dev.values()) <= 1e-6 and max(printed.values()) < 1e-12))
        log(f'  tan b {tb}: y {rec["y"]:.8f} s {rec["s"]:.8f} |E| {rec["Enorm"]:.6f} M_h {m["Mh"]:.8f} lam {m["lam_mR"]:.10f} '
            f'iv_CW {iv["Delta_iv_CW"]:+.8f} maxreldev {max(dev.values()):.2e} printed {max(printed.values()):.1e} '
            f'({time.time() - t00:.0f} s)')
    out['C1'] = c1

if 'C2' in parts or 'C5' in parts or 'C6' in parts or 'C3' in parts or 'C7' in parts:
    CT = EB.Controlled()
    R = CT.R; S = CT.S
    log(f'191 model built ({time.time() - t00:.0f} s); HR expansion residual {R.exp_res:.1e}')

if 'C2' in parts:
    y, s = C1root
    hs83 = DEC.hs
    r83 = DEC.ev.at(st1, Lb1, EB.B1, y, s, want_gw=True, lN=EB.LN)
    c0_191 = CT.c0(EB.LN)
    c0_83 = hs83.c0(EB.LN, 1.0, 1.0)
    r191 = CT.evaluate(st1, Lb1, c0_191, y, s, want_gw=True)
    cm83, cm191 = np.asarray(r83['c_m']), np.asarray(r191['c_m'])
    sc = np.abs(cm83).max()
    g83, g191 = r83['gw'], r191['gw']
    Mu83 = np.real(r83['bl']['Mu']); Md83 = np.real(r83['bl']['Md'])
    Mu191 = np.real(r191['Mu']); Md191 = np.real(r191['Md'])
    c2 = dict(c0_neutral_maxdiff=float(np.abs(c0_191[:EB.NN] - c0_83).max() / np.abs(c0_83).max()),
              c_m_neutral_maxreldiff=float(np.abs(cm191[:EB.NN] - cm83).max() / sc),
              c_m_charged_max=float(np.abs(cm191[EB.NN:]).max()),
              blocks_maxdiff=float(max(np.abs(Mu191 - Mu83).max(), np.abs(Md191 - Md83).max())),
              E_at_zero_b=float(np.abs(r191['E']).max()),
              GW=dict(conv=(g83['conv'], g191['conv']), mu_e=rel(g191['mu_e'], g83['mu_e']), A=rel(g191['A'], g83['A']),
                      B=rel(g191['B'], g83['B']), v=rel(g191['v'], g83['v']), MWR=rel(g191['MWR'], g83['MWR'])))
    log('C2 reduction', c2)
    ch = RL.chain(R, st1, Lb1, c0_191, 'c2', sig1, y, s, 'G')
    m = ch.get('match') or {}
    ref = out['C1'][0.9965]
    c2['declared_chain_191'] = dict(Mh=m.get('Mh'), lam_mR=m.get('lam_mR'), Enorm=ch.get('Enorm'), ORDER=ch.get('ORDER'),
                                    MWR=ch.get('MWR_over_mR'), dev_Mh=rel(m.get('Mh'), ref['Mh']),
                                    dev_lam=rel(m.get('lam_mR'), ref['lam_mR']),
                                    dev_ivCW=rel((ch.get('iv') or {}).get('Delta_iv_CW', np.nan), ref['iv']['Delta_iv_CW']))
    log('C2 declared chain on the 191 model', c2['declared_chain_191'], f'({time.time() - t00:.0f} s)')
    out['C2'] = c2

if 'C3' in parts:
    import pickle
    d1 = np.load(EB.VEND / 'm191' / 'gls_fit_sigma.npz', allow_pickle=True)
    d0 = np.load(EB.GLMF / 'gls' / 'gls_fit_sigma.npz', allow_pickle=True)
    Gm1, Gm0 = d1['Gm'], d0['Gm']; n = EB.NN
    basis = pickle.load(open(EB.VEND / 'basis_191.pkl', 'rb'))
    pq = np.array([abs(gm.pq_charge(b[0])) for b in basis])
    k1 = dict(Gm_neutral_maxdiff=float(np.abs(Gm1[:n, :n, :n] - Gm0).max()), Gm_scale=float(np.abs(Gm0).max()),
              Gm_neutral_from_neutral_x_charged=float(np.abs(Gm1[:n, :n, n:]).max()),
              Gm_charged_from_neutral_x_neutral=float(np.abs(Gm1[n:, :n, :n]).max()))
    T1 = dict(zip(d1['Tkeys'], d1['Tvals'])); T0 = dict(zip(d0['Tkeys'], d0['Tvals']))
    F1 = dict(zip(d1['Fkeys'], d1['Fvals'])); F0 = dict(zip(d0['Fkeys'], d0['Fvals']))
    k1['T_neutral_maxdiff'] = float(max(np.abs(T1[k][:n] - T0[k]).max() for k in T0))
    k1['T_charged_max'] = float(max(np.abs(T1[k][n:]).max() for k in T1))
    k1['F_neutral_maxdiff'] = float(max(np.abs(F1[k][:n] - F0[k]).max() for k in F0))
    k1['F_charged_max'] = float(max(np.abs(F1[k][n:]).max() for k in F1))
    k1['deg_equal'] = bool(np.array_equal(d1['deg'][:n], d0['deg']))
    viol = 0.0
    for qm in (2, 4):
        for qk in (0, 2, 4):
            for ql in (0, 2, 4):
                if not (qm in (abs(qk - ql), qk + ql)):
                    viol = max(viol, float(np.abs(Gm1[np.ix_(pq == qm, pq == qk, pq == ql)]).max()))
    k1['Gm_charge_violation_max'] = viol
    k1['counts'] = {int(q): int((pq == q).sum()) for q in (0, 2, 4)}
    k1['vendor_equals_loaded'] = bool(np.array_equal(Gm1, S.Gm))
    k1['GLHE_K1_record'] = json.load(open(EB.VEND / 'glhe_controls_output.json'))['K1']
    cN = d1['cN']
    hol = [i for i, b in enumerate(basis) if all(not cj for f, cj in b[0]) or all(cj for f, cj in b[0])]
    k2 = {}
    for i in hol:
        v = np.einsum('mk,k->m', Gm1[:, :, i], cN)
        e = np.zeros(EB.KTOT); e[i] = 24.0
        k2[i] = float(np.abs(v - e).max())
    rng = np.random.default_rng(4); worst = 0.0
    for _ in range(3):
        E0 = rng.normal(size=(2, 2))
        Vpp = CT.hs.E_hess(E0)
        xi, yi = S.xi, S.yi
        Vxx = Vpp[np.ix_(xi, xi)]; Vyy = Vpp[np.ix_(yi, yi)]; Vxy = Vpp[np.ix_(xi, yi)]; Vyx = Vpp[np.ix_(yi, xi)]
        Mhol = 0.5 * (Vxx - Vyy - 1j * (Vxy + Vyx)); Mh = 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy))
        worst = max(worst, float(np.abs(Mhol[np.ix_(EB.IU, EB.ID)] - E0).max()), float(np.abs(Mh).max()))
    out['C3'] = dict(K1=k1, K2=dict(maxdev=max(k2.values()), n_hol=len(k2)), K3=dict(E_readback_maxdev=worst))
    log('C3 K1', k1); log('C3 K2', out['C3']['K2']); log('C3 K3', out['C3']['K3'])

if 'C4' in parts:
    # GL-HE stage A (glhe_run.py, stage 'A'), re-run with the vendor copy's own functions (its globals ST, LB, P134, R6
    # are exactly idx 134's): response, R6 target, 4 x 4 solve, amplitude solve, full record.
    RA = VE.make_HR('191')
    p = VE.P134; sig = VE.R6['sig']; n = VE.NN
    JSET = [84, 85, 86, 90, 93, 94, 96]
    c00 = VE.c0_L1(RA, p)
    r0 = VE.evaluate(RA, c00, VE.R6['y'], VE.R6['s'], want_gw=False)
    J = np.zeros((4, len(JSET)))
    for i, j in enumerate(JSET):
        b = np.zeros(VE.KTOT - n); b[j - n] = 1e-3
        r1 = VE.evaluate(RA, VE.c0_L1(RA, p, b), VE.R6['y'], VE.R6['s'], want_gw=False)
        J[:, i] = (np.real(np.asarray(r1['E'])).reshape(-1) - np.real(np.asarray(r0['E'])).reshape(-1)) / 1e-3
    r = VE.evaluate(RA, VE.c0_L1(RA, p), VE.R6['y'], VE.R6['s'], want_gw=False)
    le = RL.light_eval(np.real(r['Mu']), np.real(r['Md']), VE.R6['y'], VE.R6['s'], VE.R6['sig'])
    LS, u0 = G.light_from(RA.hs, r['bl'], le['d'], math.atan(le['tb']), VE.R6['y'], VE.R6['s'])
    ER6 = np.real(LS['M4'][:2, 2:])
    SUB = [84, 85, 86, 93]; cols = [JSET.index(j) for j in SUB]
    bsub, *_ = np.linalg.lstsq(J[:, cols], ER6.reshape(-1), rcond=None)
    bfull = np.zeros(VE.KTOT - n)
    for i, j in enumerate(SUB):
        bfull[j - n] = bsub[i]
    a, ys = VE.solve_amp(RA, p, bfull, sig, 0.7, 1.3, VE.R6['y'], VE.R6['s'])
    c0 = VE.c0_L1(RA, p, a * bfull)
    lf, rr = VE.fixed_point(RA, c0, sig, *ys, tol=1e-11)
    rec = VE.full_record(RA, c0, sig, lf['y'], lf['s'], 'A')
    A = json.load(open(EB.VEND / 'out' / 'A.json'))
    keys = dict(a=(a, A['a']), y=(rec['y'], A['y']), s=(rec['s'], A['s']), tb=(rec['tb'], A['tb']),
                Enorm=(rec['Enorm'], A['Enorm']), MWR=(rec['MWR_over_mR'], A['MWR_over_mR']),
                Mh=(rec['match']['Mh'], A['match']['Mh']), lam=(rec['match']['lam_mR'], A['match']['lam_mR']),
                ivCW=(rec['iv']['Delta_iv_CW'], A['iv']['Delta_iv_CW']))
    devs = {k: rel(v[0], v[1]) for k, v in keys.items()}
    out['C4'] = dict(values=keys, devs=devs, maxdev=max(devs.values()), ORDER=rec.get('ORDER'), all=rec.get('all'),
                     b_A=[float(a * x) for x in bsub], pass_1e6=bool(max(devs.values()) <= 1e-6))
    log('C4 GL-HE A point', out['C4'], f'({time.time() - t00:.0f} s)')
    del RA

if 'C5' in parts:
    Gm = S.Gm; cN = np.asarray(S.cN, float); n = EB.NN
    Giso = np.einsum('mkl,k->ml', Gm, cN)
    Gc = Giso[n:, n:]
    w = np.sort(np.real(np.linalg.eigvals(Gc)))
    wi = np.abs(np.imag(np.linalg.eigvals(Gc))).max()
    n24 = int((np.abs(w - 24) < 1e-6).sum()); n528 = int((np.abs(w - 528) < 1e-6).sum())
    off = float(max(np.abs(Giso[n:, :n]).max(), np.abs(Giso[:n, n:]).max()))
    # the singlet: Gm(cN, cN) = 1024 cN (beta of lambda_N = 512 lambda_N^2 / 16 pi^2)
    sing = float(np.abs(np.einsum('mkl,k,l->m', Gm, cN, cN) - 1024 * cN).max())
    c5 = dict(charged_eigs_min=float(w.min()), charged_eigs_max=float(w.max()), n24=n24, n528=n528, imag_max=float(wi),
              other=[float(x) for x in w if abs(x - 24) > 1e-6 and abs(x - 528) > 1e-6],
              neutral_charged_offblock=off, singlet_dev=sing,
              eig24_maxdev=float(np.abs(w[np.abs(w - 24) < 1]).max() - 24 if n24 else np.nan))
    log('C5 Gamma_iso charged spectrum', c5)
    # eigenvectors for the flow check
    ww, VV = np.linalg.eig(Gc)
    v4 = np.real(VV[:, int(np.argmin(np.abs(ww - 24)))]); v2 = np.real(VV[:, int(np.argmin(np.abs(ww - 528)))])
    K16 = 16 * math.pi ** 2

    def flow(lam0, v, eps, dT):
        c0 = lam0 * cN.copy(); c0[n:] += eps * v / np.abs(v).max()
        f = lambda t, c: 0.5 * ((Gm.reshape(EB.KTOT * EB.KTOT, EB.KTOT) @ c).reshape(EB.KTOT, EB.KTOT) @ c) / K16
        sol = solve_ivp(f, (0.0, -dT), c0, method='LSODA', rtol=1e-11, atol=1e-14, dense_output=True)
        res = []
        for t in (-0.001, -0.01, -0.1, -dT):
            c = sol.sol(t)
            X = np.stack([cN, np.concatenate([np.zeros(n), v / np.abs(v).max()])], axis=1)
            co, *_ = np.linalg.lstsq(X, c, rcond=None)
            lam_t, b_t = co
            res.append((t, float(lam_t), float(b_t / eps)))
        return res
    for tag, v, gam in (('[4]', v4, 24.0), ('[2]', v2, 528.0)):
        rows = []
        for (t, lam_t, ratio) in flow(1e4, v, 1e-3, 1.0):
            pred = (lam_t / 1e4) ** (gam / 512)
            rows.append(dict(t=t, lam=lam_t, ratio=ratio, pred=pred, reldev=rel(ratio, pred)))
        c5[f'flow{tag}'] = rows
        log(f'C5 flow {tag}', rows)
    # the CP (re/im) block of Gm on neutral couplings
    import pickle
    basis = pickle.load(open(EB.VEND / 'basis_191.pkl', 'rb'))
    re_ = [i for i in range(n, EB.KTOT) if basis[i][3] == 're']; im_ = [i for i in range(n, EB.KTOT) if basis[i][3] == 'im']
    c5['n_re'] = len(re_); c5['n_im'] = len(im_)
    c5['Gm_re_neutral_im_max'] = float(np.abs(Gm[np.ix_(re_, list(range(n)), im_)]).max())
    c5['Gm_im_neutral_re_max'] = float(np.abs(Gm[np.ix_(im_, list(range(n)), re_)]).max())
    c5['Gm_scale_charged'] = float(np.abs(Gm[n:, :n, n:]).max())
    log('C5 CP block', {k: c5[k] for k in ('n_re', 'n_im', 'Gm_re_neutral_im_max', 'Gm_im_neutral_re_max', 'Gm_scale_charged')})
    out['C5'] = c5

if 'C6' in parts:
    y, s = (0.75249, 0.01973) if C1root is None else C1root
    c6 = {}; r4 = None
    for lN in (1e3, 1e4, 1e5):
        ta = time.time(); r = CT.evaluate(st1, Lb1, CT.c0(lN), y, s, want_gw=True)
        c6[f'eval_{lN:.0e}'] = dict(sec=time.time() - ta, adm=r['adm'], nfev=int(r['sd'].nfev) if r['adm'] else None,
                                    MWR=r['gw']['MWR'] if r['adm'] else None)
        if lN == 1e4:
            r4 = r
        log('C6 eval', lN, c6[f'eval_{lN:.0e}'])
    ta = time.time()
    ff, _ = gr.flat_first(S, r4['gw']['c_e'], nrand=6)
    c6['flat_first_191_sec'] = time.time() - ta; c6['flat_first_191'] = dict(minV=ff['minV'], isD5=ff['isD5'])
    log('C6 flat_first', c6['flat_first_191_sec'], c6['flat_first_191'])
    out['C6'] = c6

if 'C7' in parts:
    # BlockBeta (the PQ selection rule imposed on Gm) against glw_lib.FastBeta: single calls, and one full down-run at
    # the non-evaluation point NE of GL-HS (Lambda_b 3e15 GeV, case (0.2, H); outside every window and case list) with a
    # random charged boundary (all 108 entries, size 0.1) at lambda_N = 1e4. Only c(m_R) is compared there (no light
    # fit, no E, no matching).
    BB, FB = CT.BB, CT.FB_orig
    rng = np.random.default_rng(21)
    worst = 0.0
    for scale_n, scale_c in ((1e4, 0.1), (1.0, 0.03), (0.1, 0.05)):
        for _ in range(3):
            c = np.concatenate([scale_n * rng.normal(size=EB.NN), scale_c * rng.normal(size=EB.KTOT - EB.NN)])
            v = np.concatenate([[0.57, 0.54, 0.54], 0.5 * rng.normal(size=9)])
            b1, b0 = BB.beta(c, v), FB.beta(c, v)
            worst = max(worst, float(np.abs(b1 - b0).max() / np.abs(b0).max()))
    c7 = dict(dropped_block_max=BB.dropped_max, single_call_maxreldiff=worst)
    stNE = G.Setting(0.2, 'H', label='NE'); LbNE = 3e15; yNE, sNE = 0.3, 0.5
    bNE = 0.1 * rng.normal(size=EB.KTOT - EB.NN)
    res = {}
    for tag_, fbx in (('fast', BB), ('orig', FB)):
        CT.hs.FB = fbx
        ta = time.time(); r = CT.R.at(stNE, LbNE, CT.c0(EB.LN, bNE), yNE, sNE, want_gw=False)
        res[tag_] = (np.asarray(r['c_m']), time.time() - ta, int(r['sd'].nfev))
    CT.hs.FB = BB
    cf, co = res['fast'][0], res['orig'][0]
    c7.update(NE_cm_maxreldiff=float(np.abs(cf - co).max() / np.abs(co).max()),
              NE_cm_charged_maxreldiff=float(np.abs(cf[EB.NN:] - co[EB.NN:]).max() / np.abs(co[EB.NN:]).max()),
              sec_fast=res['fast'][1], sec_orig=res['orig'][1], nfev_fast=res['fast'][2], nfev_orig=res['orig'][2])
    log('C7 BlockBeta', c7)
    out['C7'] = c7

out['total_sec'] = time.time() - t00
tag = '_'.join(parts)
json.dump(EB.clean(out), open(HERE / f'gleb_controls_output_{tag}.json', 'w'), indent=1, default=str)
log(f'total {time.time() - t00:.0f} s')
