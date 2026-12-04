"""E3F validation Q1f-Q1i (E3F_FROZEN.txt).

  python e3f_q1.py <run_id> n1     Q1f, Q1g, Q1h (after e3f_engine.py n1)
  python e3f_q1.py <run_id> n2     Q1i (after the N2 flows of P-H with n_RK4 = 4 and 2, and of P-U with 4 and 2)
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
import e2e_common as EC  # noqa: E402

T0 = time.time()
RUN, MODE = sys.argv[1], sys.argv[2]
JS = HERE / f'e3f_q1_{MODE}_run{RUN}.json'
OUT = dict(protocol_sha256=C.protocol_sha(), mode=MODE, checks=[], data={})
REF = HERE.parents[1] / 'vacuum_e2e_2026-10' / 'working' / 'referee_checks'
ENG = json.loads((HERE / 'e3f_engine_n1_run1.json').read_text(encoding='utf-8'))['textures']
RNG = np.random.default_rng(20261019)


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def dump():
    C.jdump(JS, OUT)


def check(name, ok, detail=''):
    OUT['checks'].append(dict(name=name, ok=bool(ok), detail=str(detail)))
    log(('[PASS] ' if ok else '[FAIL] ') + name + ' | ' + str(detail))
    dump()


def n1_pot(name, kap, cfgname='R'):
    cp = C.cfg(cfgname)
    d = C.tdir(name)
    t = cp['t']
    LH = (np.load(d / 'spec_H.npy') + kap*np.load(d / 'X_H.npy')
          + t*(np.load(d / 'P_H.npy') + kap*np.load(d / 'Q_H.npy') + kap*kap*np.load(d / 'R_H.npy'))/C.P16)
    e = ENG[name]
    u = (np.eye(3) + t*(np.array(e['B0']) + kap*np.array(e['dB']))/C.P16) @ np.array([1.0, 1.0, 0.0])
    u[2] = 0.0             # E3F F6, N1: the bidoublet's mass at w is m_phi^2 = a = 0 (as r6); only u10, u6 run
    fd = C.family_data(name)
    yh = np.array(fd['yhat'])
    pot = C.NLLPot(LH, u, np.load(d / 'portal.npy'), C.G_COUP, C.G_COUP, yh, yh, cp['w']**2, cp['mu2'])
    r_w = cp['w']/(np.sqrt(8)*C.G_COUP) if name == 'X3' else cp['w']/fd['yhat_max']
    return pot, r_w, cp, fd


def fd_dir(f, q, dv, h):
    return (f(q + h*dv) - f(q - h*dv))/(2*h)


if MODE == 'n1':
    # ---------------- Q1f: P-H pieces = e2e_common pieces
    pot, r_w, cp, fd = n1_pot('P-H', 1.07)
    w2, mu02 = cp['w']**2, cp['mu2']
    worst = dict(ferm=0.0, phi=0.0, wall=0.0)
    for i in range(5):
        q = RNG.normal(size=72)
        q *= r_w*np.sqrt(2)*[0.5, 0.9, 1.3, 2.0, 7.0][i]/np.linalg.norm(q)      # the last one beyond the wall
        V, g, Vp, gp = pot.V_and_grad(q, 0.0, parts=True)
        for k, (v_e, g_e) in dict(ferm=EC.ferm_part(q, w2), phi=EC.phi_part(q, w2, 0.0), wall=EC.wall_part(q, mu02)).items():
            if abs(v_e) < 1e-300 and np.max(np.abs(g_e)) < 1e-300:
                dv = abs(Vp[k]) + float(np.max(np.abs(gp[k])))
            else:
                dv = max(abs(Vp[k] - v_e)/max(abs(v_e), 1e-300),
                         float(np.max(np.abs(gp[k] - g_e))/max(np.max(np.abs(g_e)), 1e-300)))
            worst[k] = max(worst[k], dv)
    check('Q1f P-H: fermion, bidoublet (mu = w, a = 0) and wall pieces and gradients = e2e_common (5 q, one beyond the wall)',
          max(worst.values()) < 1e-12, {k: f'{v:.1e}' for k, v in worst.items()})
    # ---------------- Q1g: portal of P-H; gradients; rays
    worst = 0.0
    for _ in range(5):
        q = RNG.normal(size=72)*0.2
        H = EC.H_of(q)
        G = H @ H.conj().T
        ref = np.sort(np.repeat(np.linalg.eigvalsh(EC.Bc_of(G))/(2*EC.B), 4))
        qq = np.kron(q, q)
        mine = np.sort(np.linalg.eigvalsh((pot.Pf @ qq).reshape(8, 8)/2))
        worst = max(worst, float(np.max(np.abs(mine - ref))/np.max(np.abs(ref))))
    check('Q1g P-H: the portal masses = eig(B_c)/(2b), each x4 (5 random q)', worst < 1e-12, f'max rel {worst:.1e}')
    del pot
    for name in ('P-U', 'T2(0)'):
        pot, r_w, cp, fd = n1_pot(name, 1.07)
        for variant in ('N1', 'N2-like'):
            if variant == 'N2-like':     # the N2 code paths: running u with u_phi != 0, g4 != gR, run yhat
                pot = C.NLLPot(pot.LH, [0.757, 0.688, -0.342], pot.portal, 0.549, 0.529, 0.925*np.array(fd['yhat']),
                               np.array(fd['yhat']), cp['w']**2, cp['mu2'])
            tu = C.tune_D5(pot, r_w)
            m0 = tu['m0sq'] if tu else -2e-3
            worst = {}
            for i in range(5):
                q = RNG.normal(size=72)
                q *= r_w*np.sqrt(2)*[0.6, 1.0, 1.4, 2.2, 6.0][i]/np.linalg.norm(q)
                V, g, Vp, gp = pot.V_and_grad(q, m0, parts=True)
                for _ in range(3):
                    dv = RNG.normal(size=72)
                    dv /= np.linalg.norm(dv)
                    h = 1e-6*np.linalg.norm(q)
                    for k in Vp:
                        fk = (lambda x, k=k: pot.V_and_grad(x, m0, parts=True)[2][k])
                        num = fd_dir(fk, q, dv, h)
                        an = float(gp[k] @ dv)
                        sc = max(float(np.linalg.norm(gp[k])), 1e-14*float(np.linalg.norm(g)) + 1e-300)
                        worst[k] = max(worst.get(k, 0.0), abs(num - an)/sc)
            check(f'Q1g {name} ({variant}): analytic gradients of every piece = central differences (5 points x 3 dirs)',
                  max(worst.values()) < 1e-6, {k: f'{v:.1e}' for k, v in worst.items()})
            # rays = full arena
            named = EC.named_points()
            wv = 0.0
            wd1 = 0.0
            wd2 = 0.0
            for nm in ['D5'] + C.RAY_NAMES:
                ray = C.Ray(pot, named[nm])
                for rr in (0.5, 1.0, 1.5, 2.5):
                    r = rr*r_w
                    Vr, d1, d2 = ray.derivs(m0, r)
                    qx = r*ray.qhat
                    Vf, gf = pot.V_and_grad(qx, m0)
                    wv = max(wv, abs(Vr - Vf)/abs(Vf))
                    wd1 = max(wd1, abs(d1 - float(gf @ ray.qhat))/(abs(Vf)/r))      # force scale |V|/r (dV/dr = 0 at tuned D5)
                    hh = 1e-5*r
                    d2f = (float(pot.V_and_grad((r + hh)*ray.qhat, m0)[1] @ ray.qhat)
                           - float(pot.V_and_grad((r - hh)*ray.qhat, m0)[1] @ ray.qhat))/(2*hh)
                    wd2 = max(wd2, abs(d2 - d2f)/max(abs(d2f), 1e-3*abs(Vf)/r_w**2))
            check(f'Q1g {name} ({variant}): ray V = full-arena V on 8 directions x 4 radii (relative 1e-10)', wv < 1e-10,
                  f'V {wv:.1e}; dV/dr {wd1:.1e}; d2V/dr2 vs FD of the full force {wd2:.1e}')
        del pot
    # ---------------- Q1h: N1 for P-H reproduces r6
    r6 = json.loads((REF / 'r6_nll_multistart_run1.json').read_text(encoding='utf-8'))
    for k in (1.06, 1.07):
        pot, r_w, cp, fd = n1_pot('P-H', k)
        tu = C.tune_D5(pot, r_w)
        m0 = tu['m0sq']
        qd = r_w*EC.QD5
        VD = pot.V_and_grad(qd, m0)[0]
        h = 1e-5*r_w
        d2fd = (float(pot.V_and_grad((r_w + h)*EC.QD5, m0)[1] @ EC.QD5)
                - float(pot.V_and_grad((r_w - h)*EC.QD5, m0)[1] @ EC.QD5))/(2*h)
        ref = r6[str(k)]
        dev = dict(m0sq=abs(m0 - ref['m0sq'])/abs(ref['m0sq']), d2_ray=abs(tu['d2'] - ref['d2'])/abs(ref['d2']),
                   d2_fd=abs(d2fd - ref['d2'])/abs(ref['d2']), V_D5=abs(VD - ref['V_D5'])/abs(ref['V_D5']),
                   u10=abs(pot.u[0] - ref['u10'])/ref['u10'], u6=abs(pot.u[1] - ref['u6'])/ref['u6'])
        OUT['data'][f'Q1h_{k}'] = dict(m0sq=m0, d2=tu['d2'], d2_fd=d2fd, V_D5=VD, ref=ref, dev=dev)
        check(f'Q1h P-H N1 at kappa = {k} reproduces r6 (m0^2, d2, V_D5, u)', max(dev.values()) < 1e-6,
              {a: f'{b:.1e}' for a, b in dev.items()} | dict(m0sq=f'{m0:+.10e}', ref=f"{ref['m0sq']:+.10e}"))
        del pot
elif MODE == 'n2':
    from scipy.optimize import minimize_scalar
    r7 = json.loads((REF / 'r7_resummed_nll_run1.json').read_text(encoding='utf-8'))['1.07']
    flows = {}
    for p in sorted(HERE.glob('e3f_engine_n2_run*.json')):
        dd = json.loads(p.read_text(encoding='utf-8'))
        for nm, rec in dd['textures'].items():
            flows.setdefault(nm, {}).update(rec['flows'])

    def n2_pot(name, key):
        fl = flows[name][key]
        d = C.tdir(name)
        cp = C.cfg('R')
        fdd = C.family_data(name)
        pot = C.NLLPot(np.load(d / f'N2_{key}_H.npy'), fl['u'], np.load(d / f'N2_{key}_portal.npy'), fl['g_w'][0],
                       fl['g_w'][2], fl['yhat_w'], fdd['yhat'], cp['w']**2, cp['mu2'])
        return pot, cp['w']/fdd['yhat_max'], fl
    pot, r_w, fl = n2_pot('P-H', 'k1.0700_n4')
    tu = C.tune_D5(pot, r_w)
    rayC = C.Ray(pot, EC.named_points()['C4_decuplet'])
    rc = minimize_scalar(lambda rr: rayC.V(tu['m0sq'], rr), bounds=(0.2*r_w, 3*r_w), method='bounded',
                         options=dict(xatol=1e-12))
    mine = dict(Q_D5=fl['Q_D5'], Q_C4=fl['Q_C4'], u10=fl['u'][0], u6=fl['u'][1], uphi=fl['u'][2], g4=fl['g_w'][0],
                gL=fl['g_w'][1], gR=fl['g_w'][2], yM_w=fl['yhat_w'][0], m0=tu['m0sq'], d2=tu['d2'], V_D5=tu['V_D5'])
    ref = dict(Q_D5=r7['Q_D5'], Q_C4=r7['Q_C4'], u10=r7['u'][0], u6=r7['u'][1], uphi=r7['u'][2], g4=r7['g_w'][0],
               gL=r7['g_w'][1], gR=r7['g_w'][2], yM_w=r7['yM_w'], m0=r7['m0_NLL'], d2=r7['NLL_d2'], V_D5=r7['V_D5'])
    dev = {k: abs(mine[k] - ref[k])/abs(ref[k]) for k in mine}
    OUT['data']['Q1i'] = dict(mine=mine, ref=ref, dev=dev, V_C4=float(rc.fun), V_C4_ref=r7['V_C4'])
    check('Q1i P-H N2 (n_RK4 = 4) at 1.07 reproduces r7 (Q_D5, Q_C4, u, g(w), yM(w), m0^2, d2, V_D5)',
          max(dev.values()) < 1e-6, {k: f'{v:.1e}' for k, v in dev.items()})
    dC = abs(rc.fun - r7['V_C4'])/abs(r7['V_C4'])
    check('Q1i P-H N2: V_C4 on its ray reproduces r7 (relative 1e-4)', dC < 1e-4, f'{dC:.1e} ({rc.fun:+.6e} vs {r7["V_C4"]:+.6e})')
    for name in ('P-H', 'P-U'):
        a, b = flows[name]['k1.0700_n2'], flows[name]['k1.0700_n4']
        dq = abs(a['Q_D5'] - b['Q_D5'])
        check(f'Q1i {name}: n_RK4 = 2 against 4 at 1.07, |Delta Q_D5| < 1e-4', dq < 1e-4,
              f"{dq:.2e} (Q_D5 {a['Q_D5']:+.6f} / {b['Q_D5']:+.6f}; Q_C4 {a['Q_C4']:+.6f} / {b['Q_C4']:+.6f})")
log('done')
dump()
