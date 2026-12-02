"""Step 1 of the full-density exchange test (S1_FROZEN.txt): the tree-level doublet ratio at mu0.
Usage: python fd_step1.py > fd_step1_run<k>_output.txt   (results in fd_step1_run<k>.json; k from FD_RUN, default 1)
"""
import os
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fd_common as FD  # noqa: E402
import numpy as np  # noqa: E402
BC, GC, EC = FD.BC, FD.GC, FD.EC
RUN = os.environ.get('FD_RUN', '1')
OUTJ = HERE / f'fd_step1_run{RUN}.json'
GRID = [1.00, 1.01, 1.02, 1.03, 1.05, 1.07, 1.10, 1.13, 1.1425, 8/7]
F10_K = [1.00, 1.05, 1.07, 1.10, 1.13]
T0 = time.time()


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


def relmax(a, b):
    return float(np.max(np.abs(a - b))/max(float(np.max(np.abs(b))), 1e-300))


def main():
    if not FD.S1_FROZEN:
        raise SystemExit('S1_FROZEN.txt is not pinned: refusing to run')
    out = dict(protocol_sha256=FD.S1_SHA, checks={}, b=FD.B, g=EC.G_COUP)
    chk = out['checks']
    E = BC.setup()
    Y0, lam_spec, lam_X, ker = E['Y0'], E['lam_spec'], E['lam_X'], E['ker']
    del E
    log('record engine set up (gw_common.setup_engine via bd_common.setup)')
    F = FD.step1_forms(Y0)
    log('quartic forms built')
    # K1
    lam_full = FD.lam_of_form(F['T_full'], FD.B)
    chk['K1'] = relmax(lam_full, lam_spec)
    del lam_full
    # K2 (forms, then tensors, then the identity of F2 at 5 random points)
    d = F['T_J'] + F['T_JL'] + 2*F['T_O'] - F['T_full']
    chk['K2_forms'] = float(np.max(np.abs(d))/np.max(np.abs(F['T_full'])))
    del d
    pieces = {}
    lam_sum = None
    for name, key, coef in (('Tr J^2', 'T_J', FD.B), ('Tr J_L^2', 'T_JL', FD.B), ('2 Tr O O^dag', 'T_O', 2*FD.B)):
        lp = FD.lam_of_form(F[key], coef)
        pieces[name] = FD.portal_summary(FD.K_phi(lp))
        if lam_sum is None:
            lam_sum = lp
        else:
            lam_sum += lp
            del lp
    chk['K2_tensors'] = relmax(lam_sum, lam_spec)
    del lam_sum
    rng = np.random.default_rng(20261024)
    k2p = 0.0
    for _ in range(5):
        x = rng.normal(size=80)
        P, J2, JL2, O2 = FD.trace_pieces_direct(x, Y0)
        k2p = max(k2p, abs(J2 + JL2 + O2 - P)/abs(P))
    chk['K2_points'] = k2p
    lXF = FD.lam_XF(F)
    del F
    log('exchange tensor lam_XF built; forms freed')
    # K3
    chk['K3'] = relmax(lXF[:72, :72, :72, :72], lam_X[:72, :72, :72, :72])
    lam_ref = lam_spec + FD.KAP_REF*lXF
    chk['K3_kappa_ref_H_block'] = relmax(lam_ref[:72, :72, :72, :72],
                                         lam_spec[:72, :72, :72, :72] + FD.KAP_REF*lam_X[:72, :72, :72, :72])
    # K4
    K_s, K_x = FD.K_phi(lam_spec), FD.K_phi(lXF)
    chk['K4_affine'] = relmax(FD.K_phi(lam_ref), K_s + FD.KAP_REF*K_x)
    k4 = 0.0
    for _ in range(5):
        x = rng.normal(size=80)
        k4 = max(k4, abs(FD.V4(lXF, x) - FD.W_F_direct(x, Y0))/abs(FD.W_F_direct(x, Y0)))
    chk['K4_points'] = k4
    # K5
    e5 = np.linalg.eigvalsh(K_s)
    chk['K5'] = float(max(np.max(np.abs(e5[:4])), np.max(np.abs(e5[4:] - 1/(2*FD.B))))*2*FD.B)
    tol = dict(K1=1e-12, K2_forms=1e-12, K2_tensors=1e-12, K2_points=1e-12, K3=1e-12, K3_kappa_ref_H_block=1e-12,
               K4_affine=1e-12, K4_points=1e-12, K5=1e-12)
    out['checks_pass'] = {k: bool(chk[k] <= tol[k]) for k in tol}
    for k in tol:
        log(f'{k}: {chk[k]:.3e} (tol {tol[k]:.0e}) {"PASS" if out["checks_pass"][k] else "FAIL"}')
    if not all(out['checks_pass'].values()):
        out['stopped'] = 'a check failed'
        OUTJ.write_text(json.dumps(GC.jsonable(out), indent=1), encoding='utf-8')
        log('STOPPED: a check failed')
        return
    del lam_ref
    # F5, F6: the portal pieces and the cross-term coefficient
    s_spec, s_x = FD.portal_summary(K_s), FD.portal_summary(K_x)
    out['portal_spec'] = s_spec
    out['portal_exchange_per_kappa'] = s_x
    out['portal_spec_pieces'] = pieces
    out['c_cross'] = 8*FD.B*s_spec['k_u']
    out['c_cross_pieces'] = {k: 8*FD.B*v['k_u'] for k, v in pieces.items()}
    out['c_cross_d_pieces'] = {k: 8*FD.B*v['k_d'] for k, v in pieces.items()}
    out['exchange_8b'] = dict(k_u=8*FD.B*s_x['k_u'], k_d=8*FD.B*s_x['k_d'])
    log(f"spectral portal (unit T): k_u {s_spec['k_u']:.12f} k_d {s_spec['k_d']:.3e}; c_cross = 8b k_u = "
        f"{out['c_cross']:.12f}; pieces (8b k_u): " + ', '.join(f'{k} {v:.12f}' for k, v in out['c_cross_pieces'].items()))
    log(f"exchange per unit kappa (8b k): k_u {out['exchange_8b']['k_u']:+.12f} k_d {out['exchange_8b']['k_d']:+.12f}; "
        f"mixing spec {s_spec['mixing_rel']:.2e} exchange {s_x['mixing_rel']:.2e}")
    # F7: the flip
    ku0, kd0, ku1, kd1 = s_spec['k_u'], s_spec['k_d'], s_x['k_u'], s_x['k_d']
    if abs(kd1 - ku1) < 1e-14*max(abs(ku0), 1e-300):
        kf, label = None, 'NO-FLIP'
    else:
        kf = (ku0 - kd0)/(kd1 - ku1)
        label = ('FLIP-IN-WINDOW' if 1 < kf < FD.KAP_TOP else 'FLIP-BELOW-WINDOW' if kf <= 1 else 'FLIP-ABOVE-WINDOW')
    out['kappa_flip'] = kf
    out['label'] = label
    rows = []
    for kap in GRID:
        K = K_s + kap*K_x
        s = FD.portal_summary(K)
        rows.append(dict(kappa=kap, k_u=s['k_u'], k_d=s['k_d'], k_u_8b=8*FD.B*s['k_u'], k_d_8b=8*FD.B*s['k_d'],
                         ratio_d_over_u=s['k_d']/s['k_u'], mixing_rel=s['mixing_rel'],
                         spreads=[s['k_u_spread'], s['k_d_spread']], eig=s['eig_all']))
        log(f"kappa {kap:.6f}: k_u {s['k_u']:.10f} k_d {s['k_d']:.10f} (8b: {8*FD.B*s['k_u']:.10f}, "
            f"{8*FD.B*s['k_d']:.10f}); k_d/k_u {s['k_d']/s['k_u']:.6f}; mixing {s['mixing_rel']:.1e}")
    out['grid'] = rows
    log(f'kappa_flip = {kf}; label {label}')
    # F8: the bidoublet's own quartic
    q8 = []
    for kap in GRID:
        lam = lam_spec + kap*lXF
        m = FD.phi_quartic_min(lam)
        nm = FD.phi_quartic_named(lam)
        q8.append(dict(kappa=kap, min=m['min'], descended_min=m['descended_min'], Phi_sv_at_min=m['Phi_sv'],
                       named=nm, g2_over_8=EC.GSQ/8, g2_16_4mk=EC.GSQ/16*(4 - kap)))
        log(f"kappa {kap:.6f}: phi-sphere min V4 {m['min']:.10f} (Phi sv {np.round(m['Phi_sv'], 6).tolist()}); "
            f"phi_u {nm['phi_u']:.10f} phi_d {nm['phi_d']:.10f} unitary {nm['unitary']:.10f}")
        del lam
    out['phi_quartic'] = q8
    out['phi_quartic_label'] = 'POSITIVE' if all(r['min'] > 0 for r in q8) else 'NOT-POSITIVE'
    log(f"bidoublet quartic: {out['phi_quartic_label']}")
    # F10: information for step 2
    ss = BC.sphere_starts(ker)
    f10 = []
    for kap in F10_K:
        lam = lam_spec + kap*lXF
        pl = BC.plane80(lam)
        L = BC.Lsparse(lam)
        R0 = BC.R80(BC.XD5, L)
        sm = BC.sphere_min80(L, ss, abs(R0), Y0)
        c = sm['cls']
        f10.append(dict(kappa=kap, plane=pl, R_D5=R0, sphere_Rmin=sm['Rmin'], sphere_start=sm['start'],
                        sphere_cls=dict(phi_share=c['phi_share'], D5_orbit80=c['D5_orbit80'],
                                        H_D5_orbit=(c['H'] or {}).get('D5_orbit'),
                                        sigma_ratios=(c['H'] or {}).get('sigma_ratios'),
                                        colour_marg=(c['H'] or {}).get('colour_marg'),
                                        phi_in_light_R=c.get('phi_in_light_R')),
                        sphere_n_below_zero=sm['n_below'],
                        second_orbit=(None if sm['second_orbit'] is None else
                                      dict(R=sm['second_orbit']['R'], start=sm['second_orbit']['start'],
                                           phi_share=sm['second_orbit']['cls']['phi_share']))))
        log(f"F10 kappa {kap}: plane Q {pl['Q']:.6e} k {pl['k']:+.6e} d {pl['d']:.6e} disc {pl['disc']:+.4e}; "
            f"R(D5) {R0:.6e}; 80-sphere min R {sm['Rmin']:.6e} (phi share {c['phi_share']:.4f}, D5 orbit80 "
            f"{c['D5_orbit80']})")
        del lam, L
    out['F10'] = f10
    out['sparse_gap'] = BC.GAP_LOG
    out['seconds'] = round(time.time() - T0, 1)
    OUTJ.write_text(json.dumps(GC.jsonable(out), indent=1), encoding='utf-8')
    log(f'written {OUTJ.name}')


if __name__ == '__main__':
    main()
