"""E3F engine stages (E3F_FROZEN.txt F1-F3, F6; Q1a-Q1e, Q1i-Q1j inputs).

  python e3f_engine.py n1 <run_id> <texture> [<texture> ...]
      For each texture: the Yukawa tensor, Q1a, Q1b, Q1d (and Q1c once), lam_spec, the exchange tensor, the one-step
      beta decomposition beta = P + kappa Q + kappa^2 R on the H block (three engine calls), the mass-beta matrix
      B(kappa) = B0 + kappa dB, the portal block. P-H (always first if listed) also writes the reference S tensor and
      runs Q1e against the one-family engine; P-H and P-U also check the quadratic decomposition at kappa = 0.5.
  python e3f_engine.py n2 <run_id> <texture> <kappa,kappa,...> <n_rk4>
      Resummed RK4 flows (lam, Y, g, block masses) from mu0 = Lambda to w = M_N at each kappa; saves the H block, the
      portal block, u, g(w), Y_M(w) and the factorisation residual, and Q_D5, Q_C4 at w.
Large tensors go to e3f_common.SCRATCH/<texture>/. The JSON and log go to working/.
"""
import sys
import time
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e3f_deps  # noqa: E402,F401  (numpy 2.5.3, scipy 1.18.1 from scripts/_deps; before numpy)
import numpy as np  # noqa: E402
import e3f_common as C  # noqa: E402
import ro_common as RC  # noqa: E402
import e2e_common as EC  # noqa: E402

T0 = time.time()
MODE = sys.argv[1]
RUN = sys.argv[2]
JS = HERE / f'e3f_engine_{MODE}_run{RUN}.json'
OUT = dict(protocol_sha256=C.protocol_sha(), mode=MODE, argv=sys.argv[1:], checks=[], textures={})


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def dump():
    C.jdump(JS, OUT)


def check(name, ok, detail=''):
    OUT['checks'].append(dict(name=name, ok=bool(ok), detail=str(detail)))
    log(('[PASS] ' if ok else '[FAIL] ') + name + ' | ' + str(detail))
    dump()


log(f'E3F engine stage {MODE}; protocol sha256 {OUT["protocol_sha256"]}')
G3 = np.array([C.G_COUP]*3)
RNG = np.random.default_rng(20261019)


def S_of(qH):
    _, G, T, S = EC.tree_parts(qH)
    return T, S


def run_n1(names):
    eng = C.engine48()
    eng16 = C.engine16()
    check('Q1c gauge b: three-family engine (48 Weyl, nfam=1) = one-family engine (16 Weyl, nfam=3)',
          np.max(np.abs(eng.b - eng16.b)) < 1e-12, f'b48 {eng.b.tolist()} b16 {eng16.b.tolist()}')
    S_ref_path = C.SCRATCH / 'S_H_ref.npy'
    names = sorted(names, key=lambda n: 0 if n == 'P-H' else 1)
    for name in names:
        t_tex = time.time()
        fd = C.family_data(name)
        F, D = fd.pop('F'), fd.pop('D')
        d = C.tdir(name)
        rec = dict(family=fd, F=F.tolist(), D=D.tolist())
        OUT['textures'][name] = rec
        log(f'--- texture {name}: fhat {np.round(fd["fhat"], 6).tolist()} rho_M {fd["rho_M"]:.6f} c {fd["c"]:.6f} '
            f'Tr YM^2/g^2 {fd["trYM2_over_g2"]:.6f} lam_S {fd["lam_S"]:.6f}')
        Y = C.yukawa48(F, D)
        res = RC.invariance_residual(Y, C.MODEL.theta, C.tauF48(), RNG)
        check(f'Q1a {name}: gauge invariance of Y48', res < 1e-9, f'{res:.2e}')
        Gam = np.real(np.einsum('aij,bij->ab', np.conj(Y), Y))
        gdev = float(np.max(np.abs(Gam - 4*C.GSQ*np.eye(80))))
        if fd['kind'] == 'record':
            check(f'Q1b {name}: Re tr(Y^A^dag Y^B) = 4 g^2 delta_AB (80 fields)', gdev < 1e-12, f'max dev {gdev:.2e}')
        else:
            rec['Gamma_diag'] = [float(Gam[0, 0]), float(Gam[79, 79])]
            log(f'{name} (illustration): Gamma_HH/g^2 = {Gam[0, 0]/C.GSQ:.4f}, Gamma_phiphi/g^2 = {Gam[79, 79]/C.GSQ:.4f}')
        # spectral quartic (X3: the P-H boundary is held fixed)
        if name == 'X3':
            Yb = C.yukawa48(C.E3, C.E3)
            lam_spec = C.lam_spec_of(eng, Yb)
            lam_S = 8*C.GSQ
            del Yb
        else:
            lam_spec = C.lam_spec_of(eng, Y)
            lam_S = fd['lam_S']
            # Q1d (i): the quartic is tr((M^dag M)^2)/(8 g^2)
            worst = 0.0
            for _ in range(3):
                q = RNG.normal(size=80)*0.3
                M = np.tensordot(q, Y, axes=(0, 0))
                MM = M.conj().T @ M
                ref = float(np.real(np.trace(MM @ MM)))/(8*C.GSQ)
                worst = max(worst, abs(RC.quartic_value(lam_spec, q) - ref)/abs(ref))
            check(f'Q1d {name}: quartic(lam_spec, q) = tr((M^dag M)^2)/(8 g^2) at 3 random q (H and phi)', worst < 1e-10,
                  f'max rel {worst:.2e}')
            worst = 0.0
            for _ in range(5):
                qH = RNG.normal(size=72)*0.3
                T, S = S_of(qH)
                val = RC.quartic_value(lam_spec, np.concatenate([qH, np.zeros(8)]))
                worst = max(worst, abs(val - lam_S*S)/abs(lam_S*S))
            check(f'Q1d {name}: H block of lam_spec = 8 g^2 rho_M S at 5 random H-only q', worst < 1e-10,
                  f'max rel {worst:.2e}; lam_S = {lam_S:.8f}')
        LspH = C.H_block(lam_spec)
        if name == 'P-H':
            np.save(S_ref_path, LspH/(8*C.GSQ))
            log('reference S tensor saved')
        if name not in ('P-H', 'X3'):
            Sref = np.load(S_ref_path, mmap_mode='r')
            dev = float(np.max(np.abs(LspH - lam_S*Sref)))
            check(f'Q1d {name}: tensor level, H block of lam_spec = lam_S S_ref', dev < 1e-12, f'max abs {dev:.2e}')
            del Sref
        T2t = C.T2_tensor_H()
        lam_X_H = -LspH + (lam_S/8)*T2t
        del T2t, LspH
        # exchange check on 3 random H-only q
        worst = 0.0
        for _ in range(3):
            qH = RNG.normal(size=72)*0.3
            T, S = S_of(qH)
            qq = np.kron(qH, qH)
            val = float(qq @ (lam_X_H @ qq))/24
            ref = -lam_S*(S - T*T/8)
            worst = max(worst, abs(val - ref)/abs(ref))
        check(f'Q1d {name}: exchange tensor = -lam_S (S - T^2/8) on H (3 random q)', worst < 1e-10, f'max rel {worst:.2e}')
        rec['lam_S'] = lam_S
        # one-family comparison (Q1e)
        if name == 'P-H':
            Y16 = C.yukawa16()
            ls16 = C.lam_spec_of(eng16, Y16)
            dev = float(np.max(np.abs(ls16 - lam_spec)))
            check('Q1e P-H: lam_spec (48 Weyl) = lam_spec (one-family engine)', dev < 1e-12, f'max abs {dev:.2e}')
            l16 = C.lam0_full(ls16, lam_X_H, 1.07)
            del ls16
            b16 = eng16.beta(l16, Y16, G3)
            B16, off16 = RC.mass_beta_matrix(eng16, C.MODEL, l16, Y16, G3)
            del l16
            l48 = C.lam0_full(lam_spec, lam_X_H, 1.07)
            b48 = eng.beta(l48, Y, G3)
            B48, off48 = RC.mass_beta_matrix(eng, C.MODEL, l48, Y, G3)
            del l48
            dl = float(np.max(np.abs(b48[0] - b16[0]))/np.max(np.abs(b16[0])))
            dg = float(np.max(np.abs(b48[2] - b16[2])))
            check('Q1e P-H: beta_lambda(lam0(1.07)), 48 Weyl vs one-family engine', dl < 1e-10, f'max rel {dl:.2e}')
            check('Q1e P-H: beta_g, 48 Weyl vs one-family engine', dg < 1e-12, f'max abs {dg:.2e}')
            dB = float(np.max(np.abs(B48 - B16)))
            check('Q1e P-H: mass_beta_matrix at 1.07, 48 Weyl vs one-family engine', dB < 1e-12,
                  f'max abs {dB:.2e}; offd {off48:.1e}/{off16:.1e}')
            # the Yukawa beta: the family-3 block of the 48-Weyl beta_Y equals the one-family beta_Y
            Y48b = b48[1].reshape(80, 2, 8, 3, 2, 8, 3)
            Y16b = b16[1].reshape(80, 2, 8, 2, 8)
            dYb = float(np.max(np.abs(Y48b[:, :, :, 2, :, :, 2] - Y16b)))
            rest = Y48b.copy()
            rest[:, :, :, 2, :, :, 2] = 0
            check('Q1e P-H: beta_Y, family-3 block = one-family beta_Y; other families zero', dYb < 1e-12 and
                  float(np.max(np.abs(rest))) < 1e-14, f'max abs {dYb:.2e}; rest {float(np.max(np.abs(rest))):.1e}')
            del b16, b48, Y48b, Y16b, rest
        # one-step decomposition on the H block
        files = {}
        for tag, kap in (('P', 0.0), ('bp', 1.0), ('bm', -1.0)):
            lam = C.lam0_full(lam_spec, lam_X_H, kap) if kap != 0.0 else lam_spec
            b = eng.beta(lam, Y, G3)[0]
            if kap != 0.0:
                del lam
            np.save(d / f'{tag}_H.npy', C.H_block(b))
            del b
            log(f'{name}: beta({tag}) done')
        P_H = np.load(d / 'P_H.npy')
        bp = np.load(d / 'bp_H.npy')
        bm = np.load(d / 'bm_H.npy')
        np.save(d / 'Q_H.npy', (bp - bm)/2)
        np.save(d / 'R_H.npy', (bp + bm)/2 - P_H)
        del bp, bm, P_H
        (d / 'bp_H.npy').unlink()
        (d / 'bm_H.npy').unlink()
        if name in ('P-H', 'P-U'):
            l05 = C.lam0_full(lam_spec, lam_X_H, 0.5)
            b05 = C.H_block(eng.beta(l05, Y, G3)[0])
            del l05
            pred = np.load(d / 'P_H.npy') + 0.5*np.load(d / 'Q_H.npy') + 0.25*np.load(d / 'R_H.npy')
            dq = float(np.max(np.abs(b05 - pred))/np.max(np.abs(b05)))
            del b05, pred
            check(f'{name}: beta quadratic in kappa (direct at 0.5 vs P + kQ + k^2 R, H block)', dq < 1e-10,
                  f'max rel {dq:.2e}')
        # mass running
        B0, off0 = RC.mass_beta_matrix(eng, C.MODEL, lam_spec, Y, G3)
        l1 = C.lam0_full(lam_spec, lam_X_H, 1.0)
        B1, off1 = RC.mass_beta_matrix(eng, C.MODEL, l1, Y, G3)
        del l1
        rec['B0'] = B0.tolist()
        rec['dB'] = (B1 - B0).tolist()
        rec['mass_offd'] = [off0, off1]
        log(f'{name}: B0 {np.round(B0, 5).tolist()}, dB/dkappa {np.round(B1 - B0, 5).tolist()}, offd {off0:.1e} {off1:.1e}')
        np.save(d / 'portal.npy', C.portal_block(lam_spec))
        np.save(d / 'X_H.npy', lam_X_H)
        np.save(d / 'spec_H.npy', C.H_block(lam_spec))
        del lam_spec, lam_X_H, Y
        rec['seconds'] = round(time.time() - t_tex, 1)
        dump()
        log(f'--- texture {name} done ({rec["seconds"]} s)')


def run_n2(name, kaps, nstep):
    eng = C.engine48()
    fd = C.family_data(name)
    F, D = fd.pop('F'), fd.pop('D')
    d = C.tdir(name)
    rec = OUT['textures'].setdefault(name, dict(family=fd, flows={}))
    Y0 = C.yukawa48(F, D)
    lam_spec = C.lam_spec_of(eng, Y0)
    lam_X_H = np.load(d / 'X_H.npy')
    cp = C.cfg('R')
    t_end = cp['t']
    qD5 = C.MODEL.q_of_H(EC.named_points()['D5'])
    qC4 = C.MODEL.q_of_H(EC.named_points()['C4_decuplet'])
    for kap in kaps:
        t1 = time.time()
        lam = C.lam0_full(lam_spec, lam_X_H, kap)
        Y, g = Y0.copy(), G3.copy()
        m = np.array([1.0, 1.0, 0.0])
        h = t_end/nstep
        for s in range(nstep):
            accL = np.zeros_like(lam)
            accY = np.zeros_like(Y)
            accg = np.zeros_like(g)
            accm = np.zeros(3)
            lam_s, Y_s, g_s, m_s = lam, Y, g, m
            for wgt, fac in ((1, 0.5), (2, 0.5), (2, 1.0), (1, None)):
                dl, dY, dg = eng.beta(lam_s, Y_s, g_s)
                Bm, _ = RC.mass_beta_matrix(eng, C.MODEL, lam_s, Y_s, g_s)
                dm = Bm @ m_s
                accL += wgt*dl
                accY += wgt*dY
                accg += wgt*dg
                accm += wgt*dm
                if fac is not None:
                    lam_s = lam + fac*h*dl/C.P16
                    Y_s = Y + fac*h*dY/C.P16
                    g_s = g + fac*h*dg/C.P16
                    m_s = m + fac*h*dm/C.P16
                del dl
            lam = lam + h*accL/(6*C.P16)
            Y = Y + h*accY/(6*C.P16)
            g = g + h*accg/(6*C.P16)
            m = m + h*accm/(6*C.P16)
            del accL, lam_s
        YM, resid = C.majorana_family_matrix(Y)
        yhat_w = np.linalg.svd(YM, compute_uv=False)
        tag = f'k{kap:.4f}_n{nstep}'
        np.save(d / f'N2_{tag}_H.npy', C.H_block(lam))
        np.save(d / f'N2_{tag}_portal.npy', C.portal_block(lam))
        fl = dict(kappa=kap, nstep=nstep, u=m.tolist(), g_w=g.tolist(), yhat_w=yhat_w.tolist(), YM_w=YM.tolist(),
                  factorisation_residual=resid, Q_D5=RC.quartic_value(lam, qD5), Q_C4=RC.quartic_value(lam, qC4),
                  seconds=round(time.time() - t1, 1))
        rec['flows'][tag] = fl
        del lam, Y
        dump()
        log(f'{name} k={kap} n_RK4={nstep}: Q_D5 {fl["Q_D5"]:+.6f} Q_C4 {fl["Q_C4"]:+.6f} u {np.round(m, 5).tolist()} '
            f'g(w) {np.round(g, 5).tolist()} yhat(w) {np.round(yhat_w, 5).tolist()} (yhat0 {np.round(fd["yhat"], 5).tolist()}) '
            f'factorisation residual {resid:.1e} ({fl["seconds"]} s)')
        check(f'{name} k={kap} n_RK4={nstep}: Y_M(w) factorisation residual < 1e-10', resid < 1e-10, f'{resid:.2e}')


if MODE == 'n1':
    run_n1(sys.argv[3:])
elif MODE == 'n2':
    run_n2(sys.argv[3], [float(x) for x in sys.argv[4].split(',')], int(sys.argv[5]))
else:
    raise SystemExit('mode n1 or n2')
log('done')
dump()
