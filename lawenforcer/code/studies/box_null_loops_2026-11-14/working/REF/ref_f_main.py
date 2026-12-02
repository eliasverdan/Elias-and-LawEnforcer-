"""ref_f_main.py -- referee tasks (2), (3), (5): the leading log on N0 in the F arena (decisive) or V (control), with the
referee's own engine (ref_lib.py).  Usage:  python ref_f_main.py ARENA TAG tex1,tex2,... maj1,maj2,...
  ARENA in {F, V}; textures by r_data names (T0, r=0.3, r=0.01, generic#1, generic#2, Ynu=0);
  Majorana matrices: seesaw (II-3F default), random (REF_A seed 777), democratic (II-3F second), quasideg.
Per case: tree box on the Dirac arena, s_max (largest colour-singlet box level), N0 (F: singlets within 1e-3 s_max of
the lowest + all octets + all (3,2)_{7/6}; V: box-null singlets + octets + (3,2)_{7/6}); beta on all Dirac fields by
piece; M(t_R) = B + t_R beta/(16 pi^2) on N0 per sector; read-out of (a), (b), (b'), (c), perturbative control; the
structural tests (vector = v1 (1 + 4 G15) on singlets, scalar universality, T3R-odd fit); the near-null (3,2)_{1/6};
and a brute-force finite-difference check of beta on one N0 direction."""
import sys, json, math, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R
L, Dt = R.L, R.Dt

arena, tag = sys.argv[1], sys.argv[2]
TEXS = sys.argv[3].split(',')
MAJS = sys.argv[4].split(',')
T0 = time.time()
YT = Dt.YT
YB = Dt.MASS['b'] / Dt.VH
YTAU = Dt.MASS['tau'] / Dt.VH
TRS = (-2.0, -4.0, -6.0)
OUTF = HERE / ('ref_%s_%s.json' % (arena, tag))
OUT = json.loads(OUTF.read_text()) if OUTF.exists() else {}


def up_rows_form(Ks):
    rows = [L.kidx(f, c, 0) for f in range(3) for c in range(4)]
    U = Ks[:, rows, :]
    F = U.reshape(len(Ks), -1)
    return np.real(F.conj() @ F.T)


def lepton_cols_form(Ks):
    cols = [L.kidx(f, 3, w) for f in range(3) for w in range(2)]
    U = Ks[:, :, cols]
    F = U.reshape(len(Ks), -1)
    return np.real(F.conj() @ F.T)


def readout_sector(M, C, Ks, tol=1e-9):
    lam, Z = np.linalg.eigh(C.T @ M @ C)
    return lam, Z


def singlet_table(M, CN, Ks, pieces=None, smax=1.0):
    lam, Z = np.linalg.eigh(CN.T @ M @ CN)
    cl = R.clusters(lam, Z, 1e-9 * max(1.0, float(np.max(np.abs(lam)))))
    rows = []
    for lv, Zc in cl:
        coef = CN @ Zc
        Kc = np.tensordot(coef.T, Ks, axes=1)
        yt, yb, ye = R.level_readout(Kc)
        f15 = float(np.trace(R.gram(np.array([R.p15(k) for k in Kc])))) / len(Kc)
        up = float(np.trace(up_rows_form(Kc))) / len(Kc)
        lep = float(np.trace(lepton_cols_form(Kc))) / len(Kc)
        r = dict(level=lv, mult=Zc.shape[1], ytt=yt, ybb=yb, ytautau=ye, f15=f15, up_frac=up, lep_col_frac=lep)
        if pieces is not None:
            r['pieces'] = {k: float(np.trace(coef.T @ P @ coef)) / Zc.shape[1] / smax for k, P in pieces.items()}
        rows.append(r)
    return rows


def run_case(tname, Ynu, fname):
    t0 = time.time()
    Ks = R.F_basis(Ynu) if arena == 'F' else R.V_basis(Ynu)
    Fm = R.maj_matrix(fname)
    m = R.Model(Ks, Fm)
    nD = m.nD
    idx = list(range(nD))
    sec = R.sectors(Ks)
    res_cl, _ = m.closure()
    P = R.beta_pieces(m, idx)
    C2 = R.casimir_op(m, idx)
    Lg, gw, Cw = R.legs(m, P['tree'], C2, idx)
    B = P['tree']
    pieces = dict(S1_H=P['S1_H_om'] + P['S1_H_cross'], S1_D=P['S1_D_om'] + P['S1_D_cross'], S2=P['S2'],
                  vec=P['vec'], ferm=P['ferm'], legs=Lg)
    beta = sum(pieces.values())
    scal = pieces['S1_H'] + pieces['S1_D'] + pieces['S2']
    s1chk = float(np.max(np.abs(P['S1'] - pieces['S1_H'] - pieces['S1_D'])))
    Cs = sec['sing']
    evs, Zs = np.linalg.eigh(Cs.T @ B @ Cs)
    smax = float(evs.max())
    if arena == 'F':
        low = evs <= evs.min() + 1e-3 * smax
    else:
        low = evs <= 1e-9 * smax
    CN0s = Cs @ Zs[:, low]
    Co, C7, C16 = sec['oct'], sec['lq76'], sec['lq16']
    # near-null half of the (3,2)_{1/6}
    e16, Z16 = np.linalg.eigh(C16.T @ B @ C16)
    C16n = C16 @ Z16[:, e16 <= e16.min() + 1e-3 * smax]
    case = dict(arena=arena, texture=tname, majorana=fname, nD=nD, dims=dict(sing=Cs.shape[1], oct=Co.shape[1],
                lq76=C7.shape[1], lq16=C16.shape[1], N0_sing=CN0s.shape[1], lq16_near_null=C16n.shape[1]),
                closure=res_cl, smax=smax, S1_split_check=s1chk,
                checks=dict(dM_DD=P['dM_DD_max'], dM_HH=P['dM_HH_max'], dMV=P['dMV_max'], MS0_off=P['MS0_offblock_max']),
                MV0_eigs_over_mWR2=None, gamma_w=gw, C2_w=Cw)
    mv = np.sort(P['MV0_eigs'][P['MV0_eigs'] > 1e-12])
    case['MV0_eigs_over_mWR2'] = [round(float(x / mv[0]), 6) for x in mv]
    case['smax_over_mWR2'] = smax / float(mv[0])
    # tree on the singlets
    case['tree_singlets'] = singlet_table(B, Cs, Ks, smax=smax)
    for r in case['tree_singlets']:
        r['level'] /= smax
    # coloured sectors: exact box-nullness
    case['tree_oct_max'] = float(np.max(np.abs(Co.T @ B @ Co))) / smax
    case['tree_lq76_max'] = float(np.max(np.abs(C7.T @ B @ C7))) / smax
    case['tree_lq16_near_null_levels'] = [float(x) / smax for x in np.sort(e16)[:C16n.shape[1]]]
    # ---------- structural tests
    v_oct = Co.T @ pieces['vec'] @ Co / smax
    v1 = float(np.mean(np.diag(v_oct))) / 2
    G15s = R.gram(np.array([R.p15(k) for k in np.tensordot(Cs.T, Ks, axes=1)]))
    v_s = Cs.T @ pieces['vec'] @ Cs / smax
    case['vector_test'] = dict(v1=v1, oct_dev=float(np.max(np.abs(v_oct - 2 * v1 * np.eye(len(v_oct))))) / v1,
                               sing_dev=float(np.max(np.abs(v_s - v1 * (np.eye(len(v_s)) + 4 * G15s)))) / v1,
                               lq76_over_v1=float(np.mean(np.diag(C7.T @ pieces['vec'] @ C7))) / smax / v1,
                               lq76_dev=float(np.max(np.abs(C7.T @ pieces['vec'] @ C7 / smax - np.mean(np.diag(C7.T @ pieces['vec'] @ C7 / smax)) * np.eye(C7.shape[1])))) / v1,
                               lq16_near_over_v1=float(np.mean(np.diag(C16n.T @ pieces['vec'] @ C16n))) / smax / v1,
                               by_mass={str(k): float(np.trace(Cs.T @ v @ Cs)) / smax for k, v in P['vec_by_mass'].items()})
    # vector by boson type on the three N0 singlet doublets reported below
    # scalar universality on N0
    sc = {}
    for nm, C in (('N0_sing', CN0s), ('oct', Co), ('lq76', C7), ('lq16_near', C16n)):
        S = C.T @ scal @ C / smax
        d = np.diag(S)
        sc[nm] = dict(mean=float(np.mean(d)), min=float(d.min()), max=float(d.max()),
                      dev_opnorm=float(np.linalg.norm(S - np.mean(d) * np.eye(len(S)), 2)))
        for k in ('S1_H', 'S1_D', 'S2'):
            Sk = C.T @ pieces[k] @ C / smax
            dk = np.diag(Sk)
            sc[nm][k] = [float(np.mean(dk)), float(np.linalg.norm(Sk - np.mean(dk) * np.eye(len(Sk)), 2))]
    case['scalar_test'] = sc
    # T3R-odd and lepton-column fits on the N0 singlets: beta = a + b G15 + c U + d Lc
    KN = np.tensordot(CN0s.T, Ks, axes=1)
    G15N = R.gram(np.array([R.p15(k) for k in KN]))
    UN = up_rows_form(KN)
    LN = lepton_cols_form(KN)
    bN = CN0s.T @ beta @ CN0s / smax
    sN = CN0s.T @ scal @ CN0s / smax
    I = np.eye(len(bN))
    fits = {}
    for tgt_nm, tgt in (('beta', bN), ('scalar', sN)):
        for basis_nm, basis in (('1,G15', [I, G15N]), ('1,G15,U', [I, G15N, UN]), ('1,G15,U,Lcol', [I, G15N, UN, LN])):
            A = np.array([b.ravel() for b in basis]).T
            coef, *_ = np.linalg.lstsq(A, tgt.ravel(), rcond=None)
            resid = tgt - (A @ coef).reshape(tgt.shape)
            fits['%s ~ %s' % (tgt_nm, basis_nm)] = dict(coef=[float(c) for c in coef],
                                                       resid_opnorm=float(np.linalg.norm(resid, 2)))
    case['fits_N0_singlets'] = fits
    # ---------- leading log readings
    rd = {}
    for tR in TRS:
        Mt = B + tR / R.PI16 * beta
        st = singlet_table(Mt, CN0s, Ks, pieces=dict(pieces, beta=beta), smax=smax)
        for r in st:
            r['level'] /= smax
        lo = st[0]
        top_cl = [r for r in st if r['ytt'] >= 0.5 * YT]
        non_top = [r for r in st if r['ytt'] < 0.5 * YT]
        eo = np.linalg.eigvalsh(Co.T @ Mt @ Co) / smax
        e7 = np.linalg.eigvalsh(C7.T @ Mt @ C7) / smax
        e16n = np.linalg.eigvalsh(C16n.T @ Mt @ C16n) / smax if C16n.shape[1] else np.array([np.nan])
        # perturbative control: sorted eigenvalue shifts per sector on N0
        shifts = []
        for C in (CN0s, Co, C7):
            e1 = np.linalg.eigvalsh(C.T @ Mt @ C) / smax
            e0 = np.linalg.eigvalsh(C.T @ B @ C) / smax
            shifts.append(e1 - e0)
        sh = np.concatenate(shifts)
        rd[str(tR)] = dict(singlets=st, lowest_top_coupled=lo['ytt'] >= 0.5 * YT,
                           Delta_a=(st[1]['level'] - st[0]['level']) if len(st) > 1 else None,
                           Delta_t=(top_cl[0]['level'] - non_top[0]['level']) if (top_cl and non_top) else None,
                           oct_min=float(eo.min()), lq76_min=float(e7.min()), lq16_near_min=float(np.min(e16n)),
                           max_abs_shift=float(np.max(np.abs(sh))), mean_shift=float(np.mean(sh)),
                           noncommon_max=float(np.max(np.abs(sh - np.mean(sh)))),
                           c_ratio=dict(ybb=lo['ybb'] / YB, ytautau=lo['ytautau'] / YTAU))
    case['LL'] = rd
    # ---------- (b'): delta scan at t_R = -4 (N0 restricted; coloured N0 states are pure (15,2,2))
    tR = -4.0
    Mt = B + tR / R.PI16 * beta
    MsN = CN0s.T @ Mt @ CN0s / smax
    eo4 = np.linalg.eigvalsh(Co.T @ Mt @ Co) / smax
    e74 = np.linalg.eigvalsh(C7.T @ Mt @ C7) / smax
    grid = np.concatenate([[0.0], np.logspace(-6, 1, 3501)])
    ok = []
    for dl in grid:
        lam, Z = np.linalg.eigh(MsN + dl * G15N)
        cl = R.clusters(lam, Z, 1e-9 * max(1.0, float(np.max(np.abs(lam)))))
        lv, Zc = cl[0]
        Kc = np.tensordot((CN0s @ Zc).T, Ks, axes=1)
        yt = R.level_readout(Kc)[0]
        colmin = min(eo4.min(), e74.min()) + dl
        ok.append(bool(yt >= 0.5 * YT and colmin > lv))
    ok = np.array(ok)
    wins = []
    i = 0
    while i < len(grid):
        if ok[i]:
            j = i
            while j + 1 < len(grid) and ok[j + 1]:
                j += 1
            wins.append((float(grid[i]), float(grid[j])))
            i = j + 1
        else:
            i += 1
    case['bprime_windows_tR-4'] = wins
    case['bprime_max_factor'] = max([w[1] / w[0] for w in wins if w[0] > 0] + [0.0])
    # ---------- brute-force check of beta on one N0 singlet direction (finite differences of the full STr M^4)
    a_dir = CN0s[:, 0]
    Da = np.tensordot(a_dir, m.Ds[:nD], axes=1)

    def strM4(D):
        MS = m.hess(D)
        MV = m.MV2(D)
        return float(np.sum(MS * MS) + 3 * np.sum(MV * MV) - np.real(np.trace(np.linalg.matrix_power(D, 4))))
    f0 = strM4(m.D0)
    c2s = []
    for h in (0.05, 0.1):
        fp, fm = strM4(m.D0 + h * Da), strM4(m.D0 - h * Da)
        c2s.append(((fp + fm - 2 * f0) / 2, h))
    (y1, h1), (y2, h2) = c2s
    c4 = (y2 / h2 ** 2 - y1 / h1 ** 2) / (h2 ** 2 - h1 ** 2)
    c2 = y1 / h1 ** 2 - c4 * h1 ** 2
    pred = float(a_dir @ (beta - Lg) @ a_dir)
    case['bruteforce_check'] = dict(fd=c2, engine=pred, rel=abs(c2 - pred) / max(1e-30, abs(pred)))
    case['seconds'] = time.time() - t0
    return case


Yu, Yd, Ye = Dt.base_yukawas()
TEXD = dict(Dt.textures())
for tn in TEXS:
    for fn in MAJS:
        key = '%s|%s' % (tn, fn)
        if key in OUT:
            print('skip', key); continue
        c = run_case(tn, TEXD[tn], fn)
        OUT[key] = c
        OUTF.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
        r4 = c['LL']['-4.0']
        print('== %s %s  (%.0f s)  smax/mWR2 %.3f  N0 sing dims %d  closure %.1e  FD check rel %.1e' % (
            arena, key, c['seconds'], c['smax_over_mWR2'], c['dims']['N0_sing'], c['closure'], c['bruteforce_check']['rel']))
        print('   tree singlets:', [(round(r['level'], 10), r['mult'], round(r['ytt'], 4), round(r['ybb'], 4), round(r['ytautau'], 4)) for r in c['tree_singlets']])
        print('   vector test: v1 %.5f  oct dev %.1e  sing dev %.1e  lq76/v1 %.4f  lq16near/v1 %.4f' % (
            c['vector_test']['v1'], c['vector_test']['oct_dev'], c['vector_test']['sing_dev'], c['vector_test']['lq76_over_v1'], c['vector_test']['lq16_near_over_v1']))
        print('   scalar test:', {k: (round(v['mean'], 5), round(v['dev_opnorm'], 6)) for k, v in c['scalar_test'].items()})
        print('   fits:', {k: ([round(x, 5) for x in v['coef']], '%.1e' % v['resid_opnorm']) for k, v in c['fits_N0_singlets'].items()})
        for tR in ('-2.0', '-4.0', '-6.0'):
            r = c['LL'][tR]
            print('   tR %s: lowest top? %s  Delta_a %.5f  Delta_t %s  oct_min %.5f  lq76_min %.5f  lq16near_min %.5f  maxshift %.4f (mean %.4f, noncommon %.4f)' % (
                tR, r['lowest_top_coupled'], r['Delta_a'], ('%.5f' % r['Delta_t']) if r['Delta_t'] is not None else None,
                r['oct_min'], r['lq76_min'], r['lq16_near_min'], r['max_abs_shift'], r['mean_shift'], r['noncommon_max']))
        for s in c['LL']['-4.0']['singlets']:
            pc = s['pieces']
            print('     level %.5f mult %d ytt %.4f ybb %.4f ytau %.4f f15 %.4f up %.4f lepcol %.4f | beta %.4f S1_H %.4f S1_D %.4f S2 %.4f vec %.4f ferm %.2e legs %.2e' % (
                s['level'], s['mult'], s['ytt'], s['ybb'], s['ytautau'], s['f15'], s['up_frac'], s['lep_col_frac'],
                pc['beta'], pc['S1_H'], pc['S1_D'], pc['S2'], pc['vec'], pc['ferm'], pc['legs']))
        print("   (b') windows tR=-4:", c['bprime_windows_tR-4'], ' max factor', c['bprime_max_factor'], flush=True)
print('DONE %.0f s' % (time.time() - T0))
