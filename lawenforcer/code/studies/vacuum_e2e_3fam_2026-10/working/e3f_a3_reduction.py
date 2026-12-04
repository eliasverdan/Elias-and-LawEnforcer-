"""E3F addition A3 (reported, not deciding): the (rho_M, c) reduction of N1 and Test BAU's strict-pass textures.

  python e3f_a3_reduction.py <run_id> basis    solve the basis tensors from P-H, B(0), A(1), A(0.5); check the reduction
                                               against every other engine texture (ray contractions on the 8 named
                                               directions and random bilinear forms), and the mass factors u
  python e3f_a3_reduction.py <run_id> scan     N1 ray bands at R for Test BAU's 31 strict passes (A2 run 2), with the
                                               multi-start task at kappa_ref where RC holds; also checks the reduced
                                               ray criteria of T2(0), A(0.25), P-U at kappa_ref against bands run 6
Reduction (E3F A3): P = rho^2 A0 + c^2 Bp + V + rho C0, Q = rho^2 A1 + rho C1, R = rho^2 A2; spec_H, X_H = rho x P-H's;
portal = c x P-H's; B_rs(kappa) for r, s in (10, 6) = rho Xrs(kappa) + Yrs.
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
JS = HERE / f'e3f_a3_reduction_{MODE}_run{RUN}.json'
OUT = dict(protocol_sha256=C.protocol_sha(), mode=MODE, checks=[], textures={})
BD = C.SCRATCH / 'A3_basis'
BD.mkdir(parents=True, exist_ok=True)
BASIS_TEX = ['P-H', 'B(0)', 'A(1)', 'A(0.5)']
CHECK_TEX = ['P-U', 'A(0.1)', 'A(0.25)', 'B(0.5)', 'T2(0)', 'T2(0.023)']
DIRS = ['D5'] + C.RAY_NAMES
NAMED = EC.named_points()
ENG = {}
for p in sorted([x for x in HERE.glob('e3f_engine_n1_run*.json') if x.stem.split('run')[1].isdigit()],
                key=lambda x: int(x.stem.split('run')[1])):          # FAILED runs skipped
    for k, v in json.loads(p.read_text(encoding='utf-8'))['textures'].items():
        if 'B0' in v:
            ENG[k] = v


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def dump():
    C.jdump(JS, OUT)


def check(name, ok, detail=''):
    OUT['checks'].append(dict(name=name, ok=bool(ok), detail=str(detail)))
    log(('[PASS] ' if ok else '[FAIL] ') + name + ' | ' + str(detail))
    dump()


def rc_of(name):
    fd = C.family_data(name)
    return fd['rho_M'], fd['c']


def qk_all(A):
    return {nm: C.QK_of(A, NAMED[nm]) for nm in DIRS}


RNG = np.random.default_rng(20261019)
XY = [(RNG.normal(size=5184), RNG.normal(size=5184)) for _ in range(3)]


def bil(A):
    return [float(x @ (A @ y)) for x, y in XY]


if MODE == 'basis':
    rc = {n: rc_of(n) for n in BASIS_TEX}
    M = np.array([[rc[n][0]**2, rc[n][1]**2, 1.0, rc[n][0]] for n in BASIS_TEX])
    Minv = np.linalg.inv(M)
    log(f'basis (rho, c): {rc}; cond(M) = {np.linalg.cond(M):.2f}')
    names = ['A0', 'Bp', 'V', 'C0']
    acc = [np.zeros((5184, 5184)) for _ in names]
    for k, n in enumerate(BASIS_TEX):
        P = np.load(C.tdir(n) / 'P_H.npy')
        for i in range(4):
            acc[i] += Minv[i, k]*P
        del P
    for nm, A in zip(names, acc):
        np.save(BD / f'{nm}.npy', A)
    del acc
    # Q = rho^2 A1 + rho C1 from P-H (rho 1) and A(1) (rho 1/3); R = rho^2 A2 from P-H
    r1, r3 = rc['P-H'][0], rc['A(1)'][0]
    M2 = np.array([[r1**2, r1], [r3**2, r3]])
    M2i = np.linalg.inv(M2)
    Q1, Q3 = np.load(C.tdir('P-H') / 'Q_H.npy'), np.load(C.tdir('A(1)') / 'Q_H.npy')
    np.save(BD / 'A1.npy', M2i[0, 0]*Q1 + M2i[0, 1]*Q3)
    np.save(BD / 'C1.npy', M2i[1, 0]*Q1 + M2i[1, 1]*Q3)
    del Q1, Q3
    np.save(BD / 'A2.npy', np.load(C.tdir('P-H') / 'R_H.npy')/r1**2)
    np.save(BD / 'S1.npy', np.load(C.tdir('P-H') / 'spec_H.npy'))
    np.save(BD / 'X1.npy', np.load(C.tdir('P-H') / 'X_H.npy'))
    np.save(BD / 'portal1.npy', np.load(C.tdir('P-H') / 'portal.npy'))
    log('basis tensors saved')
    # ray contractions and bilinear forms of the basis
    QKB, BLB = {}, {}
    for nm in ('A0', 'Bp', 'V', 'C0', 'A1', 'C1', 'A2', 'S1', 'X1'):
        A = np.load(BD / f'{nm}.npy')
        QKB[nm] = qk_all(A)
        BLB[nm] = bil(A)
        del A
    np.save(BD / 'QK_basis.npy', np.array([QKB], dtype=object), allow_pickle=True)

    def pred_coef(rho, c):
        return dict(P=dict(A0=rho**2, Bp=c**2, V=1.0, C0=rho), Q=dict(A1=rho**2, C1=rho), R=dict(A2=rho**2),
                    spec=dict(S1=rho), X=dict(X1=rho))
    # the reduction against every engine texture (including the basis ones as a consistency check)
    files = dict(P='P_H.npy', Q='Q_H.npy', R='R_H.npy', spec='spec_H.npy', X='X_H.npy')
    for n in BASIS_TEX + CHECK_TEX:
        rho, c = rc_of(n)
        co = pred_coef(rho, c)
        worst = 0.0
        for key, fn in files.items():
            A = np.load(C.tdir(n) / fn)
            q_eng = qk_all(A)
            b_eng = bil(A)
            nA = float(np.linalg.norm(A))
            del A
            qs = max(abs(q_eng[nm][0]) for nm in DIRS)             # scales: the largest contraction over the rays
            Ks = max(float(np.max(np.abs(q_eng[nm][1]))) for nm in DIRS)
            for nm in DIRS:
                qp = sum(w*QKB[b][nm][0] for b, w in co[key].items())
                Kp = sum(w*QKB[b][nm][1] for b, w in co[key].items())
                worst = max(worst, abs(qp - q_eng[nm][0])/qs, float(np.max(np.abs(Kp - q_eng[nm][1])))/Ks)
            bp = [sum(w*BLB[b][i] for b, w in co[key].items()) for i in range(3)]
            worst = max(worst, max(abs(a - e)/(nA*np.linalg.norm(x)*np.linalg.norm(y)) for a, e, (x, y) in zip(bp, b_eng, XY)))
        pt = np.load(C.tdir(n) / 'portal.npy')
        p1 = np.load(BD / 'portal1.npy')
        wp = float(np.max(np.abs(pt - c*p1))/np.max(np.abs(pt)))
        OUT['textures'][n] = dict(rho_M=rho, c=c, tensor_dev=worst, portal_dev=wp)
        check(f'A3 reduction reproduces the engine tensors of {n} (rho {rho:.4f}, c {c:.4f}): P, Q, R, spec, X on 8 rays '
              f'and 3 bilinear forms; portal = c x P-H', max(worst, wp) < 1e-10, f'tensors {worst:.1e}; portal {wp:.1e}')
    # mass factors: B_rs (r, s in 10, 6) = rho X_rs + Y_rs at kappa = 0 and the slope dB likewise
    B0 = {n: np.array(ENG[n]['B0']) for n in ENG}
    dB = {n: np.array(ENG[n]['dB']) for n in ENG}
    r1, r3 = rc_of('P-H')[0], rc_of('A(1)')[0]
    Xb = (B0['P-H'][:2, :2] - B0['A(1)'][:2, :2])/(r1 - r3)
    Yb = B0['P-H'][:2, :2] - r1*Xb
    Xd = (dB['P-H'][:2, :2] - dB['A(1)'][:2, :2])/(r1 - r3)
    Yd = dB['P-H'][:2, :2] - r1*Xd
    np.save(BD / 'Bfit.npy', np.array([Xb, Yb, Xd, Yd]))
    worst = 0.0
    for n in ENG:
        if n == 'X3':
            continue
        rho = rc_of(n)[0]
        worst = max(worst, float(np.max(np.abs(rho*Xb + Yb - B0[n][:2, :2]))), float(np.max(np.abs(rho*Xd + Yd - dB[n][:2, :2]))))
    check('A3: the H-block mass-beta entries B_rs (r, s in 10, 6) are linear in rho_M (every engine texture)', worst < 1e-10,
          f'max abs {worst:.1e}')
elif MODE == 'scan':
    QKB = np.load(BD / 'QK_basis.npy', allow_pickle=True)[0]
    Xb, Yb, Xd, Yd = np.load(BD / 'Bfit.npy')
    portal1 = np.load(BD / 'portal1.npy')
    cp = C.cfg('R')
    t = cp['t']
    GRID = [round(0.98 + 0.005*i, 6) for i in range(45)]

    class RS:
        def __init__(self, rho, c, fhat):
            self.rho, self.c = rho, c
            self.fhat = np.asarray(fhat, float)
            self.yhat = np.sqrt(8)*C.G_COUP*self.fhat
            self.r_w = cp['w']/self.yhat.max()
            self.portal = c*portal1

        def coefs(self, k):
            r, c = self.rho, self.c
            s = t/C.P16
            return dict(S1=r, X1=k*r, A0=s*r*r, Bp=s*c*c, V=s, C0=s*r, A1=s*k*r*r, C1=s*k*r, A2=s*k*k*r*r)

        def pot(self, k):
            B = np.zeros((3, 3))
            B[:2, :2] = (self.rho*Xb + Yb) + k*(self.rho*Xd + Yd)
            u = (np.eye(3) + t*B/C.P16) @ np.array([1.0, 1.0, 0.0])
            u[2] = 0.0
            return C.NLLPot(None, u, self.portal, C.G_COUP, C.G_COUP, self.yhat, self.yhat, cp['w']**2, cp['mu2'])

        def rc(self, k):
            pot = self.pot(k)
            co = self.coefs(k)
            rays = {}
            for nm in DIRS:
                Q = sum(w*QKB[b][nm][0] for b, w in co.items())
                K = sum(w*QKB[b][nm][1] for b, w in co.items())
                rays[nm] = C.Ray(pot, NAMED[nm], QK=(Q, K))
            r = C.ray_criteria(pot, self.r_w, rays)
            r['kappa'] = k
            return r

        def LH(self, k):
            out = np.zeros((5184, 5184))
            for b, w in self.coefs(k).items():
                out += w*np.load(BD / f'{b}.npy')
            return out

    # consistency with bands run 6 at kappa_ref
    b6 = json.loads((HERE / 'e3f_bands_N1_R_run6.json').read_text(encoding='utf-8'))['textures']
    for n in ('T2(0)', 'A(0.25)', 'P-U'):
        fd = C.family_data(n)
        r = RS(fd['rho_M'], fd['c'], fd['fhat']).rc(C.KAP_REF)
        ref = b6[n]['points'][f'{C.KAP_REF:.7f}']
        pairs = [('m0sq', r['tune']['m0sq'], ref['tune']['m0sq']), ('d2', r['tune']['d2'], ref['tune']['d2']),
                 ('V_D5', r['tune']['V_D5'], ref['tune']['V_D5']), ('V0', r['V0'], ref['V0'])]
        pairs += [(x, r['ray_mins'][x]['V'], ref['ray_mins'][x]['V']) for x in C.RAY_NAMES]
        dev = max(abs(p - q)/max(abs(q), 1e-300) for _, p, q in pairs)
        check(f'A3: reduced ray criteria of {n} at kappa_ref = bands run 6', dev < 1e-8 and r['RC'] == ref['RC'],
              f'max rel {dev:.1e}; RC {r["RC"]}')
    a2 = json.loads((HERE / 'e3f_a2_bau_textures_run2.json').read_text(encoding='utf-8'))['cards']
    tasks = []
    for card in ('T0-P(real)|H1', 'T0-P(real)|H2'):
        strict = [x for x in a2[card] if x['strict']]
        for i, x in enumerate(strict):
            name = f"BAU-{card.split('|')[1]}-{i + 1}"
            M = np.array([x['M1_over_M3'], x['M2_over_M3'], 1.0])
            fhat = M/np.linalg.norm(M)
            rho = float(np.sum(fhat**4))
            S = RS(rho, x['c'], fhat)
            assert abs(rho - x['rho_M']) < 1e-9
            res = {}
            for k in GRID:
                res[k] = S.rc(k)
            for rnd in range(12):
                ks = sorted(res)
                pend = [round((ks[j] + ks[j + 1])/2, 7) for j in range(len(ks) - 1)
                        if res[ks[j]]['RC'] != res[ks[j + 1]]['RC'] and ks[j + 1] - ks[j] > 5e-4]
                if not pend:
                    break
                for k in pend:
                    res[k] = S.rc(k)
            ks = sorted(res)
            isl = []
            j = 0
            while j < len(ks):
                if res[ks[j]]['RC']:
                    m = j
                    while m + 1 < len(ks) and res[ks[m + 1]]['RC']:
                        m += 1
                    isl.append([ks[j], ks[m]])
                    j = m + 1
                else:
                    j += 1
            band = max(isl, key=lambda b: b[1] - b[0]) if isl else None
            rk = S.rc(C.KAP_REF)
            OUT['textures'][name] = dict(card=card, rho_M=rho, c=x['c'], fhat=fhat.tolist(), m1=x['ml'], islands=isl,
                                         ray_band=band, RC_kref=rk['RC'], fail_kref=rk.get('fail'),
                                         kref=dict(m0sq=rk['tune']['m0sq'], d2=rk['tune']['d2'], dV0=rk['dV0']) if rk['tuned'] else None)
            log(f"{name}: rho_M {rho:.4f} c {x['c']:.4f} M2/M3 {x['M2_over_M3']:.3e}: ray band {band} "
                f"(islands {isl}); RC(1.07) {rk['RC']} {rk.get('fail') or ''}")
            if rk['RC']:
                LH = S.LH(C.KAP_REF)
                f = BD / f'MS_A3_{name}_H.npy'
                np.save(f, LH)
                del LH
                pot = S.pot(C.KAP_REF)
                fp = BD / f'MS_A3_{name}_portal.npy'
                np.save(fp, S.portal)
                tasks.append(dict(texture=name, treatment='N1', config='R', label='kref', kappa=C.KAP_REF, LH=str(f),
                                  portal=str(fp), u=pot.u.tolist(), g4=C.G_COUP, gR=C.G_COUP, yhat=S.yhat.tolist(),
                                  yhat0=S.yhat.tolist(), mu2=cp['w']**2, mu02=cp['mu2'], r_w=S.r_w,
                                  yhat_max=float(S.yhat.max())))
            dump()
    (HERE / f'e3f_a3_tasks_run{RUN}.json').write_text(json.dumps(tasks, indent=1), encoding='utf-8')
    n_adm = sum(1 for v in OUT['textures'].values() if v.get('RC_kref'))
    log(f'BAU strict passes: {len(OUT["textures"])}; RC(1.07) holds for {n_adm}; multi-start tasks written: {len(tasks)}')
log('done')
dump()
