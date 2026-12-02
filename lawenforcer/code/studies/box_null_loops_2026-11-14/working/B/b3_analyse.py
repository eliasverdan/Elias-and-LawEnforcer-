"""b3_analyse.py -- Test BNL, Agent B: B3 (leading log on N0) and B4 ((iv) window) from the matrices saved by
b3_run.py. Follows the plan of REPORT_B sec. 0.6 (written before any loop matrix was looked at).
usage: python -B b3_analyse.py [scheme]   (scheme CCM (default) or P2norm) -> b3_analyse_<scheme>.json + stdout"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import b_engine as BE
AUD_REF = pathlib.Path(str(_REPO / "code/studies/requirements_audit_2026-11-13/working/REF_A"))
sys.path.insert(0, str(AUD_REF))
import r_data as Dt

SCHEME = sys.argv[1] if len(sys.argv) > 1 else 'CCM'
CASEDIR = HERE / 'b3_cases'
PI16 = 16 * np.pi ** 2
G_READ = Dt.G_R                     # II-3F read-out convention y = 2 g x
VH = Dt.VH
YT = Dt.MASS['t'] / VH; YB = Dt.MASS['b'] / VH; YTAU = Dt.MASS['tau'] / VH
TOPCUT = 0.5 * YT
TRS = (-2.0, -4.0, -6.0)
TEXS = ['T0', 'r=0.3', 'r=0.01', 'generic#1', 'generic#2', 'Ynu=0']
MAJS = ['M1', 'M2', 'M3']
PIECES = ('scal', 'scal_part1', 'scal_part2', 'vec', 'ferm', 'legs', 'total')


def fname(arena, t, mj):
    return CASEDIR / ('%s_%s_%s%s.npz' % (arena, t.replace('=', '').replace('#', 'n').replace('.', 'p'), mj,
                                          '' if SCHEME == 'CCM' else '_' + SCHEME))


def clusters(ev, Z, tol):
    out = []; i = 0
    while i < len(ev):
        j = i + 1
        while j < len(ev) and abs(ev[j] - ev[i]) <= tol:
            j += 1
        out.append((float(np.mean(ev[i:j])), Z[:, i:j]))
        i = j
    return out


def readout(Vlev, KE):
    """Vlev: columns = orthonormal coefficient vectors (in the arena sector coordinates) spanning one level."""
    Ks = np.tensordot(Vlev.T, KE, axes=1)
    yt = BE.level_max(Ks, lambda k: BE.ycouplings(k, 3, G_READ, Dt.VCKM)[0])
    yb = BE.level_max(Ks, lambda k: BE.ycouplings(k, 3, G_READ, Dt.VCKM)[1])
    ytau = BE.level_max(Ks, lambda k: BE.ycouplings(k, 3, G_READ, Dt.VCKM)[2])
    return yt, yb, ytau


def piece_expect(Vlev, D, smax):
    return {p: float(np.trace(Vlev.T @ D[p] @ Vlev) / Vlev.shape[1] / smax) for p in PIECES}


def analyse_case(arena, t, mj):
    D = dict(np.load(fname(arena, t, mj)))
    lab = D['labels']; rows = D['rows']; Kb = D['Kb']
    KE = np.tensordot(rows, Kb, axes=1)
    iS = np.where(lab == 'S')[0]; iO = np.where(lab == 'O')[0]; i7 = np.where(lab == 'T7')[0]; i1 = np.where(lab == 'T1')[0]
    n = len(lab)
    tree = D['tree']; tot = D['total']
    tS = tree[np.ix_(iS, iS)]
    evS, ZS = np.linalg.eigh(0.5 * (tS + tS.T))
    smax = float(evS.max())
    if arena == 'F':
        selS = evS <= evS.min() + 1e-3 * smax
    else:
        selS = evS <= 1e-10 * smax
    # N0 basis vectors in the n-dim arena sector coordinates
    N0S = np.zeros((n, int(selS.sum()))); N0S[iS, :] = ZS[:, selS]
    N0O = np.eye(n)[:, iO]; N0T = np.eye(n)[:, i7]
    Bn = np.hstack([N0S, N0O, N0T])
    secn = ['S'] * N0S.shape[1] + ['O'] * len(iO) + ['T7'] * len(i7)
    res = dict(smax_tree=smax, N0_dims=dict(S=N0S.shape[1], O=len(iO), T7=len(i7)),
               tree_singlet_levels=[float('%.4g' % x) for x in sorted(set(np.round(evS / smax, 12)))][:8],
               tree_max_on_coloured=float(max(np.max(np.abs(tree[np.ix_(iO, iO)])), np.max(np.abs(tree[np.ix_(i7, i7)]))) / smax))
    # symmetry check: sector off-diagonal blocks of the loop matrix on the whole arena
    off = 0.0
    for a_, b_ in ((iS, iO), (iS, i7), (iO, i7), (iS, i1), (iO, i1), (i7, i1)):
        off = max(off, float(np.max(np.abs(tot[np.ix_(a_, b_)]))))
    res['loop_offsector_max_over_smax'] = off / smax
    # beta eigenvalues on the N0 sectors (16pi^2 d/dt, s_max units)
    res['beta_eigs_N0'] = {}
    for nm, Bm in (('S', N0S), ('O', N0O), ('T7', N0T)):
        ev = np.linalg.eigvalsh(Bm.T @ tot @ Bm) / smax
        res['beta_eigs_N0'][nm] = [float('%.5g' % x) for x in sorted(set(np.round(ev, 6)))]
    # piece eigen-ranges on the coloured sectors
    res['beta_piece_ranges'] = {}
    for nm, Bm in (('S', N0S), ('O', N0O), ('T7', N0T)):
        res['beta_piece_ranges'][nm] = {p: [float('%.5g' % x) for x in (np.linalg.eigvalsh(Bm.T @ D[p] @ Bm) / smax)[[0, -1]]]
                                        for p in ('scal', 'vec', 'ferm', 'legs', 'total')}
    tol = 1e-9 * smax
    res['tR'] = {}
    for tR in TRS:
        M = tree + tR * tot / PI16
        r = {}
        # N0 sectors
        lvS = clusters(*np.linalg.eigh(N0S.T @ M @ N0S), tol)
        lvO = clusters(*np.linalg.eigh(N0O.T @ M @ N0O), tol)
        lv7 = clusters(*np.linalg.eigh(N0T.T @ M @ N0T), tol)
        sl = []
        for lev, Zl in lvS:
            V = N0S @ Zl
            yt, yb, ytau = readout(V, KE)
            sl.append(dict(level=lev / smax, mult=Zl.shape[1], ytt=yt, ybb=yb, ytautau=ytau,
                           pieces=piece_expect(V, D, smax), G15=float(np.trace(V.T @ D['G15'] @ V) / V.shape[1])))
        r['singlet_levels'] = sl
        r['octet_levels'] = [(lev / smax, Zl.shape[1]) for lev, Zl in lvO]
        r['lq76_levels'] = [(lev / smax, Zl.shape[1]) for lev, Zl in lv7]
        low = sl[0]
        r['a_top_lowest'] = bool(low['ytt'] >= TOPCUT)
        r['a_margin'] = (sl[1]['level'] - low['level']) if len(sl) > 1 else None
        oc = min(lvO[0][0], lv7[0][0]) / smax
        r['b_colour_above'] = bool(oc > low['level'])
        r['b_margin'] = oc - low['level']
        r['c_ybb_ratio'] = low['ybb'] / YB; r['c_ytau_ratio'] = low['ytautau'] / YTAU
        r['c_sm_like'] = bool(0.1 <= r['c_ybb_ratio'] <= 10 and 0.1 <= r['c_ytau_ratio'] <= 10)
        # perturbative control: sorted shifts per sector
        shifts = []
        for Bm in (N0S, N0O, N0T):
            e0 = np.linalg.eigvalsh(Bm.T @ tree @ Bm); e1 = np.linalg.eigvalsh(Bm.T @ M @ Bm)
            shifts.append((e1 - e0) / smax)
        sh = np.concatenate(shifts)
        r['pc_max_abs_shift'] = float(np.max(np.abs(sh)))
        r['pc_mean_shift'] = float(np.mean(sh)); r['pc_shift_spread'] = float(sh.max() - sh.min())
        r['pc_loop_norm_N0'] = float(np.linalg.norm(Bn.T @ (tR * tot / PI16) @ Bn, 2) / smax)
        # split decomposition: lowest top-coupled singlet level vs lowest non-top singlet level
        tops = [x for x in sl if x['ytt'] >= TOPCUT]; nons = [x for x in sl if x['ytt'] < TOPCUT]
        if tops and nons:
            r['split_top_minus_nontop'] = dict(level=tops[0]['level'] - nons[0]['level'],
                                               beta_pieces={p: tops[0]['pieces'][p] - nons[0]['pieces'][p] for p in PIECES})
        # full singlet block (all singlets, not only N0) and the (3,2)_{1/6} block: information
        evF = np.linalg.eigvalsh(M[np.ix_(iS, iS)]) / smax
        r['all_singlets_lowest4'] = [float('%.6g' % x) for x in evF[::4][:6]]
        r['lq16_lowest'] = float(np.linalg.eigvalsh(M[np.ix_(i1, i1)]).min() / smax)
        res['tR'][str(tR)] = r
    # ---- B4: (iv) window on the full singlet block (primary) and on N0 (secondary) ----
    deltas = np.concatenate([[0.0], np.logspace(-9, 1, 41)])
    G15 = D['G15']
    res['B4'] = {}
    for tR in TRS:
        M = tree + tR * tot / PI16
        rowsB4 = []
        for mode in ('full', 'N0'):
            ok = []
            for d in deltas:
                Md = M + d * smax * G15
                if mode == 'full':
                    BmS = np.eye(n)[:, iS]
                else:
                    BmS = N0S
                ev, Z = np.linalg.eigh(BmS.T @ Md @ BmS)
                lv = clusters(ev, Z, tol)
                V = BmS @ lv[0][1]
                yt, yb, ytau = readout(V, KE)
                oc = min(np.linalg.eigvalsh(Md[np.ix_(iO, iO)]).min(), np.linalg.eigvalsh(Md[np.ix_(i7, i7)]).min())
                good = bool(yt >= TOPCUT and oc > lv[0][0])
                ok.append(good)
                rowsB4.append(dict(mode=mode, delta=float(d), lowest_singlet=lv[0][0] / smax, ytt=yt, ybb=yb,
                                   ytau=ytau, next_singlet=(lv[1][0] / smax) if len(lv) > 1 else None,
                                   colour_lowest=float(oc / smax), window=good))
            # contiguous windows
            wins = []
            k = 0
            while k < len(deltas):
                if ok[k]:
                    j = k
                    while j + 1 < len(deltas) and ok[j + 1]:
                        j += 1
                    lo, hi = deltas[k], deltas[j]
                    wins.append([float(lo), float(hi), (float(hi / lo) if lo > 0 else float('inf'))])
                    k = j + 1
                else:
                    k += 1
            res['B4']['%s|%s' % (tR, mode)] = wins
        res['B4_rows_%s' % tR] = rowsB4
    return res


def fmt_levels(lv, k=4):
    return ', '.join('%.4g(x%d)' % (a, b) for a, b in lv[:k])


if __name__ == '__main__':
    ALL = {}
    for arena in ('F', 'V'):
        for t in TEXS:
            for mj in MAJS:
                if not fname(arena, t, mj).exists():
                    continue
                key = '%s|%s|%s' % (arena, t, mj)
                r = analyse_case(arena, t, mj)
                ALL[key] = r
                print('=' * 100)
                print(key, 's_max(tree) =', '%.6g' % r['smax_tree'], 'N0 dims', r['N0_dims'],
                      'tree singlet levels/smax', r['tree_singlet_levels'][:5],
                      'tree on coloured/smax %.1e' % r['tree_max_on_coloured'],
                      'loop off-sector/smax %.1e' % r['loop_offsector_max_over_smax'])
                print('  beta eigs on N0 (16pi^2 d/dt, s_max units):', json.dumps(r['beta_eigs_N0']))
                print('  piece ranges on N0 sectors:', json.dumps(r['beta_piece_ranges']))
                for tR in TRS:
                    x = r['tR'][str(tR)]
                    sl = x['singlet_levels']
                    print('  t_R=%g: singlets %s' % (tR, ' | '.join('%.5g x%d yt %.4f yb %.4f ytau %.4f G15 %.3f'
                                                                    % (s['level'], s['mult'], s['ytt'], s['ybb'], s['ytautau'], s['G15'])
                                                                    for s in sl)))
                    print('          octet %s ; lq76 %s ; lq16 lowest %.4g ; all-singlet lowest %s' %
                          (fmt_levels(x['octet_levels']), fmt_levels(x['lq76_levels']), x['lq16_lowest'], x['all_singlets_lowest4']))
                    print('          (a) %s margin %s | (b) %s margin %.4g | (c) %s yb/yb %.3g ytau/ytau %.3g | PC max|shift| %.4g mean %.4g spread %.4g norm %.4g'
                          % (x['a_top_lowest'], ('%.4g' % x['a_margin']) if x['a_margin'] is not None else None,
                             x['b_colour_above'], x['b_margin'], x['c_sm_like'], x['c_ybb_ratio'], x['c_ytau_ratio'],
                             x['pc_max_abs_shift'], x['pc_mean_shift'], x['pc_shift_spread'], x['pc_loop_norm_N0']))
                    if 'split_top_minus_nontop' in x:
                        sp = x['split_top_minus_nontop']
                        print('          split(top - nontop) %.4g ; beta pieces of the split: %s' %
                              (sp['level'], {k: round(v, 4) for k, v in sp['beta_pieces'].items()}))
                    print('          lowest-singlet beta pieces: %s' % {k: round(v, 4) for k, v in sl[0]['pieces'].items()})
                print('  B4 windows (delta/s_max lo, hi, ratio):', json.dumps(r['B4']))
    (HERE / ('b3_analyse_%s.json' % SCHEME)).write_text(json.dumps(ALL, indent=1, default=float), encoding='utf-8')
    print('DONE')
