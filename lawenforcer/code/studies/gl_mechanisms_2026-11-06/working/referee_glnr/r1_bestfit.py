"""r1_bestfit.py -- referee item 1: the two best-fit window points (GL-NR search jobs 22 and 23) re-evaluated with the
referee's own frame (rlib.Frame, not glnr_lib.set_k) at k = 1, 1.40, 1.55, 1.70, in H2 and H1, absolute band (and the
moving band and the literal tail rule for information).  Also:
- the chart-route reproduction of the recorded search point at its job's k (exact_eval through the card, u, class);
- the untouched record (no frame at all) at k = 1 with vt/k_job (V2);
- an independent P_F computation (own Takagi, own T_b and shares) against S.pf_record;
- the seesaw check mhat = vt G* + m_D (w G)^-1 m_D^T for the reconstructed G;
- the P_F window with Lambda_beta restricted to the gauge-loop window's Lambda_b at each k (referee reading).
Output: r1_bestfit_run1_output.txt and r1_bestfit_run1.json."""
import sys
import json
import math
import time
sys.dont_write_bytecode = True
import rlib as L

B, S, np = L.B, L.S, L.np
sys.stdout = L.Tee(L.HERE / 'r1_bestfit_run1_output.txt')
print('referee r1_bestfit run 1, start %s' % L.utc())

# ---- the gauge-loop window's Lambda_b as a function of k (glw/glw_windows.json; k = M_WR / 4.518e13) ------------------
GLW = json.loads((L.NOTE / 'glw' / 'glw_windows.json').read_text(encoding='utf-8'))
MR_W1 = 4.518e13


def lb_curves():
    cur = []
    for r in GLW['rows']:
        w = r['window']
        pts = [(w[p]['MWR'] / MR_W1, w[p]['Lb']) for p in ('pt_LO', 'pt_Lc', 'pt_HI') if p in w]
        pts += [(q['MWR'] / MR_W1, q['Lb']) for q in r.get('inside', [])]
        pts = sorted(pts)
        cur.append((tuple(r['case']), r['fit'], pts))
    return cur


CURVES = lb_curves()


def lb_range(k):
    """[min, max] over the 36 combos of Lambda_b at M_WR = k m_R (log-log interpolation inside each combo's points);
    None if no combo reaches k."""
    vals = []
    for case, fit, pts in CURVES:
        ks = [p[0] for p in pts]
        if not (ks[0] - 1e-9 <= k <= ks[-1] + 2e-3):
            continue
        kk = min(max(k, ks[0]), ks[-1])
        lk = [math.log(x) for x in ks]
        ll = [math.log(p[1]) for p in pts]
        vals.append(math.exp(float(np.interp(math.log(kk), lk, ll))))
    return (min(vals), max(vals)) if vals else None


# ---- independent P_F computation -----------------------------------------------------------------------------------
def takagi_own(A):
    """A complex symmetric = U diag(s) U^T, s ascending, from eigh(A A^dag) with column phases fixed."""
    H = A @ A.conj().T
    lam, U = np.linalg.eigh(H)
    U = U.astype(complex)
    for i in range(3):
        d = U[:, i].conj() @ A @ U[:, i].conj()
        U[:, i] = U[:, i] * np.exp(0.5j * np.angle(d))
    s = np.real(np.array([U[:, i].conj() @ A @ U[:, i].conj() for i in range(3)]))
    return s, U


def pf_own(vt, G, V, Dm, w, md_lo, md_hi, lam_lo, lam_hi):
    mD = V.conj().T @ np.diag(Dm) @ V
    Tb = float(np.real(np.trace(G.conj() @ mD.conj() @ G @ mD.conj().T)))
    M, U = takagi_own(w * G)
    Q = U.T @ mD @ U.conj()
    X = M[:, None] * M[None, :] * Q ** 2
    Tb_c = float(np.real(X.sum())) / w ** 2
    s = np.real(X.sum(axis=1)) / (w ** 2 * Tb_c)
    Ls = float(np.sum(s * np.log(M ** 2)))
    d = 1.0 / (32 * math.pi ** 2)
    cL = (math.log(lam_lo ** 2) - Ls) / (32 * math.pi ** 2)
    cP = (math.log(lam_hi ** 2) - Ls) / (32 * math.pi ** 2)
    lo = (cL / 2 if cL >= 0 else 2 * cL) - d
    hi = (2 * cP if cP >= 0 else cP / 2) + d
    if vt > 0:
        cmin, cmax = max(lo, 0.0), max(hi, 0.0)
    else:
        cmin, cmax = max(-hi, 0.0), max(-lo, 0.0)
    wlo = 4 * cmin * w * Tb_c / md_hi ** 2
    whi = 4 * cmax * w * Tb_c / md_lo ** 2
    sign_ok = Tb_c > 0 and ((vt > 0 and hi > 0) or (vt < 0 and lo < 0))
    ok = bool(sign_ok and wlo <= abs(vt) <= whi)
    return dict(T_b=Tb_c, T_b_frob=Tb, shares=s.tolist(), L_s=Ls, cL=cL, cP=cP, band=(lo, hi), win=(wlo, whi),
                pf_ok=ok, M=M.tolist())


def seesaw_dev(mh, G, V, Dm, w, vt):
    mD = V.conj().T @ np.diag(Dm) @ V
    rec = vt * G.conj() + mD @ np.linalg.inv(w * G) @ mD.T
    return float(np.linalg.norm(rec - mh) / np.linalg.norm(mh))


def line(tag, k, hist, c, extra=''):
    return ('%-34s k %.2f %s | M %s ratio %.4f cap %s | R_lo %.5f R_core_lo %.5f DL2 %s (%.3f) hier %s Delta %.3f '
            'strict %s | vt %.4e >0 %s | P_F %s win [%.3e, %.3e] margin_hi %.4f | tail %s staged %s | ADMITTED %s%s'
            % (tag, k, hist, ['%.4e' % x for x in c['M']], c['ratio'], c['in_window_cap'], c['R_lo'], c['R_core_lo'],
               not c['not_DL2'], c['DL2_max'], c['hier'], c['Delta'], c['strict'], c['vt'], c['vt_pos'], c['pf_verdict'],
               c['win'][0], c['win'][1], c['pf_margin_hi'], c['tail'], c['staged'], c['admitted'], extra))


results = []
tabs_needed = False
for idx in (22, 23):
    jb = L.load_job(idx)
    kj = jb['job']['k']
    st = [L.num(e) for e in jb['res']['exact'] if e.get('accepted') and L.strict(L.num(e))]
    assert len(st) == 1, (idx, len(st))
    e = st[0]
    vt1 = L.vt_signed(e) / kj                  # the k = 1 preimage
    print('\n=== job %d (search k %.2f, %s, %s): recorded strict point cls %d, vt %.6e, M %s, R_lo %.6f'
          % (idx, kj, jb['job']['hist'], jb['job']['ang'], e['cls'], L.vt_signed(e), e['M'], e['R_lo']))
    print('    u %s' % e['u'])
    # (a) chart-route reproduction at the job's k with the job's cap (the window's m3max(k_job))
    with L.Frame(kj, 'abs', 'mov', cap=L.m3max(kj)):
        card = B.Card('T0-P(real)', 'R', history='H2', free_osc=False)
        cls = [c for c in card.classes if c[0] == int(e['cls'])][0]
        t0 = time.time()
        o = B.exact_eval(card, e['u'], cls)
        Gd, V, vtu, p = S.exact_G(card, e['u'], cls)
        pf = S.pf_record(vtu, Gd, V, card.D)
        dt = time.time() - t0
    fields = ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_c', 'Delta', 'DL2_max')
    dev = max(abs(o[f] - e[f]) / max(abs(e[f]), 1e-300) for f in fields)
    devM = max(abs(a - b) / b for a, b in zip(o['M'], e['M']))
    devvt = abs(o['avt'] - e['avt']) / e['avt']
    devw = max(abs(a - b) / b for a, b in zip(pf['window_abs_vt'], e['pf']['window_abs_vt']))
    print('(a) chart route at k_job, referee frame: worst rel dev R/Delta/DL2 %.2e, M %.2e, |vt| %.2e, P_F window %.2e ;'
          ' verdict %s (rec %s) ; %.1f s' % (dev, devM, devvt, devw, pf['verdict'], e['pf']['verdict'], dt))
    results.append(dict(job=idx, part='chart_repro', dev=dev, devM=devM, devvt=devvt, devw=devw))
    # (b) the untouched record at k = 1 with vt / k_job (V2), no frame at all
    assert L.is_record()
    o = L.evaluate(e, vt1, 'H2')
    o['vt'] = o['vt_real']
    c = L.conditions(o, 1.0)
    c['vt'] = o['vt_real']
    print(line('(b) record untouched, k=1 (V2)', 1.0, 'H2', c))
    own = pf_own(o['vt_real'], o['G'], o['V'], B.IN['MD'], B.IN['w'], S.MD_LO, S.MD_HI, S.LAMBDA_U, S.MBAR_PL)
    print('    own P_F: T_b %.6e (frob %.6e) L_s %.6f band (%.5f, %.5f) win [%.4e, %.4e] ok %s ; record pf T_b %.6e L_s %.6f'
          ' win %s ; seesaw dev %.1e' % (own['T_b'], own['T_b_frob'], own['L_s'], own['band'][0], own['band'][1],
                                         own['win'][0], own['win'][1], own['pf_ok'], o['pf']['T_b'], o['pf']['L_s'],
                                         ['%.4e' % x for x in o['pf']['window_abs_vt']],
                                         seesaw_dev(o['mh'], o['G'], o['V'], B.IN['MD'], B.IN['w'], o['vt_real'])))
    results.append(dict(job=idx, part='V2', k=1.0, hist='H2', cond={kk: v for kk, v in c.items()}))
    # (c) the grid
    for hist in ('H2', 'H1'):
        for band, tail in (('abs', 'mov'), ('mov', 'mov'), ('abs', 'lit')):
            if band == 'mov' and hist == 'H1':
                pass
            for k in (1.0, 1.40, 1.55, 1.70):
                if tail == 'lit' and k not in (1.40, 1.55, 1.70):
                    continue
                with L.Frame(k, band, tail):
                    t0 = time.time()
                    o = L.evaluate(e, k * vt1, hist)
                    c = L.conditions(o, k)
                    c['vt'] = o['vt_real']
                    extra = ''
                    if o.get('pf'):
                        own = pf_own(o['vt_real'], o['G'], o['V'], B.IN['MD'], B.IN['w'], S.MD_LO, S.MD_HI,
                                     S.LAMBDA_U, S.MBAR_PL)
                        dw = max(abs(a - b) / b for a, b in zip(own['win'], o['pf']['window_abs_vt']))
                        lb = lb_range(k)
                        if lb is not None:
                            ownb = pf_own(o['vt_real'], o['G'], o['V'], B.IN['MD'], B.IN['w'], S.MD_LO, S.MD_HI,
                                          lb[0], lb[1])
                            extra = (' | own-P_F dev %.1e | Lambda_b(k) [%.3e, %.3e]: band (%.5f, %.5f) win_hi %.3e '
                                     'margin %.3f P_F %s' % (dw, lb[0], lb[1], ownb['band'][0], ownb['band'][1],
                                                             ownb['win'][1], ownb['win'][1] / abs(o['vt_real']),
                                                             ownb['pf_ok']))
                            c['lb'] = lb
                            c['pf_lb_ok'] = ownb['pf_ok']
                            c['pf_lb_margin'] = ownb['win'][1] / abs(o['vt_real'])
                        else:
                            extra = ' | own-P_F dev %.1e | no window combo at this k' % dw
                    dt = time.time() - t0
                print(line('(c) job %d %s band %s tail' % (idx, band, tail), k, hist, c, extra + ' [%.1f s]' % dt))
                results.append(dict(job=idx, part='grid', k=k, hist=hist, band=band, tail=tail,
                                    cond={kk: v for kk, v in c.items()}))
    assert L.is_record()

print('\nLambda_b(k) over the 36 window combos:')
for k in (1.14, 1.25, 1.30, 1.40, 1.55, 1.65, 1.70):
    print('  k %.2f: %s' % (k, lb_range(k)))
(L.HERE / 'r1_bestfit_run1.json').write_text(json.dumps(B._jsonable(results), indent=1), encoding='utf-8')
print('done %s' % L.utc())
