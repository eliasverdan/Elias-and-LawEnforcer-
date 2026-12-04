"""Referee B, run 2: the (0.95, 1, 1) point [AF095] and the jump of M_h at t84 = 0.
 1. The edge point t84 = 0.003 (stored): residuals; is light_fit's h the lowest eigenvector of M4?
 2. The stored negative-side point (t84 = -0.1, s < 0) and its mirror (t84 = +0.1, same a, y, -s):
    - residuals at both (is (t84, s) -> (-t84, -s) a symmetry of the fit?);
    - M4 at both (is M4' = D M4 D with D = diag(1, -1, -1, 1)?), the couplings at m_R (|c_m| equal entry by entry?);
    - is light_fit's h an eigenvector of M4 on the negative side, or the eigenvector with the up-down sign flipped?
    - M_h(dK1) at both through EN.record (as sqo_release.mh_of).
 3. M_h(dK1) on the negative side with light_fit's h REPLACED by the true lowest eigenvector of M4 (this process
    only; a wrapper around glhe_lib.light_fit; no file is changed): does the jump go away?
py -3.11 -B refb_af.py"""
import json, sys, time
import numpy as np
import refb_common as C

log = C.mklog('refb_af_log.txt')
OUT = {}
W = C.W; HE = C.HE; EN = C.EN
spec = C.SPEC['AF095']


def save():
    C.dump('refb_af.json', OUT)


def mh(x4):
    HE.LN = float(spec[0]); HE.LB = W.LB_B
    fb = W.boundary(spec, x4)
    c0 = W.E4.c0_of(W.R, fb)
    rec = EN.record(W.R, c0, W.SIG, fb['y'], fb['s'], do_order=False, do_iv=False, do_t2=False)
    mt = (rec.get('base') or {}).get('match') or {}
    dk = rec.get('dk1') or {}
    return dict(Mh_dK1=rec.get('Mh_dK1'), Mh=rec.get('Mh'), k=rec.get('MWR_over_mR'), conv=rec.get('conv'),
                match={k: mt.get(k) for k in ('Lam_h', 'K', 'K_lamh2', 'lD', 'two_field', 'dl_mf', 'dl_1loop', 'lam_mR')},
                dk1={k: dk.get(k) for k in ('dK1', 'dK1_over_K', 'dl_cubic', 'lam_dK1')},
                gw={k: (rec.get('base') or {}).get('GW', {}).get(k) for k in ('conv', 'mu_e', 'B', 'v', 'MWR')})


def look(tag, x4, with_mh=True):
    o = dict(x4=[float(q) for q in x4])
    o['resid'] = C.resid(spec, x4)
    lt = C.light(spec, x4)
    cm = lt.pop('c_m')
    o['light'] = lt
    log(f"{tag}: x4 {o['x4']}")
    log(f"{tag}: resid (y, s, RG, E - E_Hb) {o['resid']}")
    log(f"{tag}: M4 eig {lt['eig']} gap {lt['gap']:.3e}; h_fit {lt['h_fit']}; U0 {lt['U0']}")
    log(f"{tag}: overlap of light_fit's h with eigenvectors 0..3 {lt['overlap_h_with_eigvecs']}; with up-down sign "
        f"flipped {lt['overlap_flipped_h_with_eigvecs']}; Rayleigh quotient of h {lt['rayleigh_h']:.6e} vs lowest "
        f"eigenvalue {lt['eig'][0]:.6e}")
    if with_mh:
        t1 = time.time(); o['mh'] = mh(x4)
        log(f"{tag}: M_h(dK1) {o['mh']['Mh_dK1']} (without dK1 {o['mh']['Mh']}) k {o['mh']['k']} match {o['mh']['match']} "
            f"dk1 {o['mh']['dk1']} [{time.time() - t1:.0f} s]")
    OUT[tag] = o; save()
    return o, cm


def main():
    C.start(log)
    S = C.SQO
    pos = json.loads((S / 'release_AF095.json').read_text(encoding='utf-8'))
    neg = json.loads((S / 'release_AF095neg.json').read_text(encoding='utf-8'))
    e = pos['steps'][-1]
    o_edge, _ = look('edge_t84_0.003', (e['a'], e['y'], e['s'], e['t84']))
    n = neg['steps'][0]                                        # t84 = -0.1, s < 0
    assert abs(n['t84'] + 0.1) < 1e-12
    o_neg, cm_neg = look('neg_t84_-0.1', (n['a'], n['y'], n['s'], n['t84']))
    o_mir, cm_mir = look('mirror_t84_+0.1', (n['a'], n['y'], -n['s'], -n['t84']))
    # symmetry tests
    D = np.diag([1.0, -1.0, -1.0, 1.0])

    def M4(o):
        l = o['light']
        Mu = np.array(l['Mu']); Md = np.array(l['Md']); E = np.array(l['E'])
        return np.block([[Mu, E], [E.T, Md]])
    A = M4(o_neg); B = M4(o_mir)
    sym = dict(max_abs_M4=float(np.abs(A).max()))
    for nm, d in (('D(1,-1,-1,1)', D), ('Sigma->-Sigma D(1,-1,1,-1)', np.diag([1.0, -1.0, 1.0, -1.0])),
                  ('D(1,1,-1,1)', np.diag([1.0, 1.0, -1.0, 1.0])), ('D(1,1,1,-1)', np.diag([1.0, 1.0, 1.0, -1.0])),
                  ('identity', np.eye(4))):
        sym['M4neg - D M4mir D, ' + nm] = float(np.abs(A - d @ B @ d).max())
    sym['resid_diff'] = [abs(abs(a) - abs(b)) for a, b in zip(o_neg['resid'], o_mir['resid'])]
    sym['c_m max | |c_neg| - |c_mir| |'] = float(np.abs(np.abs(cm_neg) - np.abs(cm_mir)).max())
    sym['c_m max |c_neg - c_mir|'] = float(np.abs(cm_neg - cm_mir).max())
    flip = np.where(np.abs(cm_neg + cm_mir) < 1e-9 * (1 + np.abs(cm_neg)))[0]
    flip = [int(i) for i in flip if abs(cm_neg[i]) > 1e-12]
    sym['c_m entries that flip sign (index)'] = flip
    sym['n nonzero c_m'] = int((np.abs(cm_neg) > 1e-12).sum())
    OUT['symmetry'] = sym; save()
    log('symmetry:', json.dumps(sym))
    if o_neg.get('mh') and o_mir.get('mh'):
        log(f"M_h(dK1): negative side {o_neg['mh']['Mh_dK1']}  mirror (positive side) {o_mir['mh']['Mh_dK1']}  "
            f"difference {o_neg['mh']['Mh_dK1'] - o_mir['mh']['Mh_dK1']:+.6f}")
    # 3. the negative side with the true eigenvector as the light direction (this process only)
    orig = HE.light_fit
    nfix = [0]

    def light_fit_eig(Mu, Md, E, sig):
        lf = orig(Mu, Md, E, sig)
        M = np.block([[np.real(Mu), np.real(E)], [np.real(E).T, np.real(Md)]])
        w, U = np.linalg.eigh(M)
        h = np.asarray(lf['h'], float); u0 = U[:, 0]
        if abs(u0 @ h) < 1 - 1e-9:                          # light_fit's h is not the lowest eigenvector
            nfix[0] += 1
            sg = 1.0 if (u0[:2] @ h[:2]) >= 0 else -1.0     # keep the up part's sign as light_fit set it
            lf = dict(lf); lf['h'] = sg * u0
        return lf
    HE.light_fit = light_fit_eig
    try:
        for tag, x4 in (('neg_t84_-0.1_TRUE_EIGENVECTOR', (n['a'], n['y'], n['s'], n['t84'])),
                        ('mirror_t84_+0.1_TRUE_EIGENVECTOR', (n['a'], n['y'], -n['s'], -n['t84']))):
            nfix[0] = 0; t1 = time.time()
            m = mh(x4)
            OUT[tag] = dict(mh=m, n_replaced=nfix[0]); save()
            log(f"{tag}: M_h(dK1) {m['Mh_dK1']} (without dK1 {m['Mh']}) k {m['k']} match {m['match']} dk1 {m['dk1']} "
                f"[h replaced in {nfix[0]} light_fit calls; {time.time() - t1:.0f} s]")
        n2 = neg['steps'][4]                                # t84 = -0.0062, the "124.13 at 0-" point
        nfix[0] = 0
        m = mh((n2['a'], n2['y'], n2['s'], n2['t84']))
        OUT['neg_t84_-0.0062_TRUE_EIGENVECTOR'] = dict(mh=m, n_replaced=nfix[0], stored_Mh=n2['Mh_dK1']); save()
        log(f"neg_t84_-0.0062_TRUE_EIGENVECTOR: M_h(dK1) {m['Mh_dK1']} (stored by sqo_release_neg {n2['Mh_dK1']}) "
            f"[h replaced in {nfix[0]} calls]")
    finally:
        HE.light_fit = orig
    log('=== refb_af done')


if __name__ == '__main__':
    try:
        main()
    except Exception as e:                                # noqa: BLE001
        import traceback
        OUT['ERROR'] = dict(error=repr(e), traceback=traceback.format_exc()); save()
        log('ERROR', repr(e)); log(OUT['ERROR']['traceback'])
