"""E3F ray bands (E3F_FROZEN.txt F7; Q2-Q4, Q6-Q8; Q1j for N2).

  python e3f_bands.py <run_id> N1 <config> <texture> [<texture> ...] [--alt-scale]
  python e3f_bands.py <run_id> N2 R <texture> [<texture> ...] [--kref-only]

For each texture: the ray criteria RC on the grid kappa = 0.980 ... 1.200 (step 0.005), every transition bisected to
5e-4; the ray band(s); the LL-only edges (Q7); the multi-start task list (kappa_ref if RC holds there, kappa_lo + 0.003,
kappa_hi - 0.003, the midpoint), with the H-block tensor at each task kappa written to the scratchpad.
N1 components: LH(kappa) = A0 + kappa A1 + kappa^2 A2, A0 = spec + t P/16pi^2, A1 = X + t Q/16pi^2, A2 = t R/16pi^2;
u(kappa) = (1 + t (B0 + kappa dB)/16pi^2)(1, 1, 0); portal = lam_spec's. N2: degree-4 Lagrange interpolation through
the flow nodes {0.99, 1.03, 1.07, 1.11, 1.15} (n_RK4 = 2) of the H block, the portal block and u.
--alt-scale (Q8): r_w = w/(sqrt8 g) instead of w/yhat_max.
--kref-only (N2, Q3): only the direct flow at kappa_ref = 1.07 (n_RK4 = 2); RC there and its multi-start task.
--run-scale (N2, A7): r_w = w/max yhat(w), the heaviest run heavy neutrino at w; reported, no multi-start files.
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
RUN = sys.argv[1]
TREAT = sys.argv[2]
CFG = sys.argv[3]
ALT = '--alt-scale' in sys.argv
KREF_ONLY = '--kref-only' in sys.argv
RUN_SCALE = '--run-scale' in sys.argv
DIRECT = [float(x) for a in sys.argv if a.startswith('--direct=') for x in a.split('=', 1)[1].split(',')]
NAMES = [a for a in sys.argv[4:] if not a.startswith('--')]
TAG = (f'{TREAT}_{CFG}' + ('_alt' if ALT else '') + ('_kref' if KREF_ONLY else '') + ('_direct' if DIRECT else '')
       + ('_runscale' if RUN_SCALE else ''))
assert not (RUN_SCALE and (ALT or TREAT != 'N2')), '--run-scale is an N2 reading of F5 (A7)'
JS = HERE / f'e3f_bands_{TAG}_run{RUN}.json'
OUT = dict(protocol_sha256=C.protocol_sha(), treatment=TREAT, config=CFG, alt_scale=ALT, kref_only=KREF_ONLY,
           run_scale=RUN_SCALE,
           argv=sys.argv[1:],
           checks=[], textures={})
NODES = [0.99, 1.03, 1.07, 1.11, 1.15]
GRID = [round(0.98 + 0.005*i, 6) for i in range(45)]
TOL = 5e-4
N2_JSONS = sorted(HERE.glob('e3f_engine_n2_run*.json'))


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def dump():
    C.jdump(JS, OUT)


def check(name, ok, detail=''):
    OUT['checks'].append(dict(name=name, ok=bool(ok), detail=str(detail)))
    log(('[PASS] ' if ok else '[FAIL] ') + name + ' | ' + str(detail))
    dump()


def lagrange(k):
    w = []
    for i, ki in enumerate(NODES):
        p = 1.0
        for j, kj in enumerate(NODES):
            if j != i:
                p *= (k - kj)/(ki - kj)
        w.append(p)
    return np.array(w)


def n2_flows(name):
    flows = {}
    for p in N2_JSONS:
        d = json.loads(p.read_text(encoding='utf-8'))
        if name in d.get('textures', {}):
            flows.update(d['textures'][name]['flows'])
    return flows


def engine_rec(name):
    """The texture's N1 engine record (B0, dB), from the latest e3f_engine_n1_run*.json that has it."""
    rec = None
    runs = [x for x in HERE.glob('e3f_engine_n1_run*.json') if x.stem.split('run')[1].isdigit()]   # FAILED runs skipped
    for p in sorted(runs, key=lambda x: int(x.stem.split('run')[1])):
        d = json.loads(p.read_text(encoding='utf-8'))
        if 'B0' in d.get('textures', {}).get(name, {}):
            rec = d['textures'][name]
    if rec is None:
        raise SystemExit(f'no N1 engine record for {name}')
    return rec


class Setup:
    """Everything kappa-independent for one texture, treatment and configuration. Tensors are read one at a time;
    only their ray contractions (Q, K) are kept in memory."""

    def __init__(self, name, nodes=None):
        self.name = name
        self.cp = C.cfg(CFG)
        fd = C.family_data(name)
        fd.pop('F'), fd.pop('D')
        self.fd = fd
        self.yhat0 = np.array(fd['yhat'])
        if name == 'X3' or ALT:
            self.r_w = self.cp['w']/(np.sqrt(8)*C.G_COUP)
        else:
            self.r_w = self.cp['w']/fd['yhat_max']
        self.d = C.tdir(name)
        self.named = EC.named_points()
        self.dirs = ['D5'] + C.RAY_NAMES
        t = self.cp['t']
        if TREAT == 'N1':
            eng = engine_rec(name)
            self.B0, self.dB = np.array(eng['B0']), np.array(eng['dB'])
            # LH(kappa) = sum over files of weight * coef[component] * tensor, coef = (1, kappa, kappa^2)
            self.files = [('spec_H.npy', 1.0, 0), ('P_H.npy', t/C.P16, 0), ('X_H.npy', 1.0, 1), ('Q_H.npy', t/C.P16, 1),
                          ('R_H.npy', t/C.P16, 2)]
            self.ncomp = 3
            self.portal = np.load(self.d / 'portal.npy')
            self.g4 = self.gR = C.G_COUP
            self.yhat = self.yhat0
        else:
            assert CFG == 'R'
            fl = n2_flows(name)
            self.flows = fl
            self.nodes = nodes if nodes is not None else ([C.KAP_REF] if KREF_ONLY else (DIRECT or NODES))
            keys = [f'k{k:.4f}_n2' for k in self.nodes]
            missing = [k for k in keys if k not in fl]
            if missing:
                raise SystemExit(f'N2 nodes missing for {name}: {missing}')
            self.files = [(f'N2_{k}_H.npy', 1.0, i) for i, k in enumerate(keys)]
            self.ncomp = len(keys)
            self.portals = [np.load(self.d / f'N2_{k}_portal.npy') for k in keys]
            self.us = [np.array(fl[k]['u']) for k in keys]
            gws = np.array([fl[k]['g_w'] for k in keys])
            yws = np.array([fl[k]['yhat_w'] for k in keys])
            self.g4, self.gR = float(gws[0, 0]), float(gws[0, 2])
            self.yhat = yws[0]
            if RUN_SCALE:                          # A7: the heaviest run heavy neutrino at w
                self.r_w = self.cp['w']/float(np.max(self.yhat))
            spread = float(max(np.max(np.abs(gws - gws[0])), np.max(np.abs(yws - yws[0]))))
            check(f'N2 {name}: g(w) and yhat(w) the same at every node (kappa-independent at one loop)', spread < 1e-12,
                  f'max spread {spread:.1e}; g(w) {gws[0].tolist()}; yhat(w) {yws[0].tolist()}')
        self.QK = {nm: [[0.0, np.zeros((72, 72))] for _ in range(self.ncomp)] for nm in self.dirs}
        for fn, wt, ci in self.files:
            A = np.load(self.d / fn)
            for nm in self.dirs:
                q_, K_ = C.QK_of(A, self.named[nm])
                self.QK[nm][ci][0] += wt*q_
                self.QK[nm][ci][1] = self.QK[nm][ci][1] + wt*K_
            del A
        log(f'{name} {TREAT} {CFG}: set up (r_w = {self.r_w:.6e}, r_w/r_w(one family) = '
            f'{self.r_w/(self.cp["w"]*np.sqrt(C.B1)):.5f})')

    def coef(self, k):
        if TREAT == 'N1':
            return np.array([1.0, k, k*k])
        if self.nodes != NODES:                       # kappa_ref-only or direct flows: no interpolation
            v = np.array([1.0 if abs(kk - k) < 1e-12 else 0.0 for kk in self.nodes])
            assert v.sum() == 1.0, (k, self.nodes)
            return v
        return lagrange(k)

    def pot(self, k, LH=None):
        c = self.coef(k)
        if TREAT == 'N1':
            u = (np.eye(3) + self.cp['t']*(self.B0 + k*self.dB)/C.P16) @ np.array([1.0, 1.0, 0.0])
            u[2] = 0.0             # E3F F6, N1: the bidoublet's mass at w is m_phi^2 = a = 0 (as r6); only u10, u6 run
            portal = self.portal
        else:
            u = sum(ci*ui for ci, ui in zip(c, self.us))
            portal = sum(ci*pi for ci, pi in zip(c, self.portals))
        return C.NLLPot(LH, u, portal, self.g4, self.gR, self.yhat, self.yhat0, self.cp['w']**2, self.cp['mu2'])

    def LH(self, k):
        c = self.coef(k)
        out = np.zeros((5184, 5184))
        for fn, wt, ci in self.files:
            out += (wt*c[ci])*np.load(self.d / fn)
        return out

    def rays(self, pot, k):
        c = self.coef(k)
        out = {}
        for nm in self.dirs:
            Q = sum(ci*qk[0] for ci, qk in zip(c, self.QK[nm]))
            K = sum(ci*qk[1] for ci, qk in zip(c, self.QK[nm]))
            out[nm] = C.Ray(pot, self.named[nm], QK=(Q, K))
        return out

    def rc(self, k):
        pot = self.pot(k)
        r = C.ray_criteria(pot, self.r_w, self.rays(pot, k))
        r['kappa'] = k
        r['u'] = pot.u.tolist()
        return r

    def QD5_QC4(self, k):
        c = self.coef(k)
        return (float(sum(ci*qk[0] for ci, qk in zip(c, self.QK['D5']))),
                float(sum(ci*qk[0] for ci, qk in zip(c, self.QK['C4_decuplet']))))


def summary(r):
    if not r['tuned']:
        return f"k={r['kappa']:.5f}: RC False (no tuning root)"
    tu = r['tune']
    worst = min(r['ray_mins'].items(), key=lambda kv: kv[1]['dV'])
    return (f"k={r['kappa']:.5f}: RC {r['RC']} m0^2 {tu['m0sq']:+.4e} d2 {tu['d2']:+.3e} V_D5 {tu['V_D5']:+.5e} "
            f"V_D5-V(0) {r['dV0']:+.3e} lowest ray {worst[0]} dV {worst[1]['dV']:+.3e} at {worst[1]['r']:.3f} r_w"
            + (f" | fails: {r['fail']}" if not r['RC'] else ''))


def islands(res):
    ks = sorted(res)
    out = []
    i = 0
    while i < len(ks):
        if res[ks[i]]['RC']:
            j = i
            while j + 1 < len(ks) and res[ks[j + 1]]['RC']:
                j += 1
            out.append(dict(low=ks[i], high=ks[j], width=ks[j] - ks[i],
                            fail_below=(ks[i - 1] if i > 0 else None), fail_above=(ks[j + 1] if j + 1 < len(ks) else None),
                            why_below=(res[ks[i - 1]].get('fail') if i > 0 else None),
                            why_above=(res[ks[j + 1]].get('fail') if j + 1 < len(ks) else None)))
            i = j + 1
        else:
            i += 1
    return out


def run_kref(name):
    S = Setup(name)
    rec = dict(family=S.fd, r_w=S.r_w, points={})
    OUT['textures'][name] = rec
    r = S.rc(C.KAP_REF)
    rec['points'] = {f'{C.KAP_REF:.7f}': r}
    rec['RC_at_kref'] = r['RC']
    qd, qc = S.QD5_QC4(C.KAP_REF)
    rec['Q_at_kref'] = dict(Q_D5=qd, Q_C4=qc)
    log(f'{name} {TAG} ' + summary(r) + f' | Q_D5 {qd:+.5f} Q_C4 {qc:+.5f}')
    tasks = []
    if r['RC'] and not ALT and not RUN_SCALE:    # A5(b), A7: these readings are not multi-started
        LH = S.LH(C.KAP_REF)
        f = S.d / f'MS_{TREAT}_{CFG}_{C.KAP_REF:.7f}_H.npy'
        np.save(f, LH)
        del LH
        pot = S.pot(C.KAP_REF)
        fp = S.d / f'MS_{TREAT}_{CFG}_{C.KAP_REF:.7f}_portal.npy'
        np.save(fp, pot.portal)
        tasks.append(dict(texture=name, treatment=TREAT, config=CFG, label='kref', kappa=C.KAP_REF, LH=str(f),
                          portal=str(fp), u=pot.u.tolist(), g4=S.g4, gR=S.gR, yhat=S.yhat.tolist(),
                          yhat0=S.yhat0.tolist(), mu2=S.cp['w']**2, mu02=S.cp['mu2'], r_w=S.r_w,
                          yhat_max=float(S.yhat0.max())))
    rec['multistart_tasks'] = tasks
    dump()


def run_direct(name):
    S = Setup(name)
    rec = dict(family=S.fd, r_w=S.r_w, points={}, interpolated={})
    OUT['textures'][name] = rec
    Si = None
    if all((S.d / f'N2_k{k:.4f}_n2_H.npy').exists() for k in NODES):
        Si = Setup(name, nodes=NODES)
    for k in DIRECT:
        r = S.rc(k)
        rec['points'][f'{k:.7f}'] = r
        line = f'{name} {TAG} direct ' + summary(r)
        if Si is not None:
            ri = Si.rc(k)
            rec['interpolated'][f'{k:.7f}'] = ri
            line += f" | interpolated: RC {ri['RC']}, V_D5-V(0) {ri.get('dV0', float('nan')):+.3e}"
        log(line)
        dump()


def run(name):
    if KREF_ONLY:
        return run_kref(name)
    if DIRECT:
        return run_direct(name)
    S = Setup(name)
    rec = dict(family=S.fd, r_w=S.r_w, points={})
    OUT['textures'][name] = rec
    if TREAT == 'N2':
        # Q1j: direct flows at 1.05 and 1.09 against the interpolation
        for kv in (1.05, 1.09):
            key = f'k{kv:.4f}_n2'
            if key not in S.flows:
                check(f'Q1j {name}: direct flow at {kv} present', False, 'missing')
                continue
            Hd = np.load(S.d / f'N2_{key}_H.npy')
            Hi = S.LH(kv)
            eH = float(np.linalg.norm(Hi - Hd)/np.linalg.norm(Hd))
            del Hd, Hi
            pd = np.load(S.d / f'N2_{key}_portal.npy')
            pi = S.pot(kv).portal
            eP = float(np.linalg.norm(pi - pd)/np.linalg.norm(pd))
            ud = np.array(S.flows[key]['u'])
            eu = float(np.max(np.abs(S.pot(kv).u - ud)/np.abs(ud)))
            check(f'Q1j {name}: interpolation at kappa = {kv} (H block, portal, u)', max(eH, eP, eu) < 1e-6,
                  f'rel Frobenius H {eH:.2e}, portal {eP:.2e}; u {eu:.2e}')
    res = {}
    for k in GRID:
        res[k] = S.rc(k)
        log(f'{name} {TAG} ' + summary(res[k]))
    for rnd in range(12):
        ks = sorted(res)
        pend = [round((ks[i] + ks[i + 1])/2, 7) for i in range(len(ks) - 1)
                if res[ks[i]]['RC'] != res[ks[i + 1]]['RC'] and ks[i + 1] - ks[i] > TOL]
        if not pend:
            break
        for k in pend:
            res[k] = S.rc(k)
            log(f'{name} {TAG} [bisect {rnd + 1}] ' + summary(res[k]))
    isl = islands(res)
    rec['points'] = {f'{k:.7f}': v for k, v in sorted(res.items())}
    rec['islands'] = isl
    band = max(isl, key=lambda x: x['width']) if isl else None
    rec['ray_band'] = band
    # LL-only edges (Q7)
    from scipy.optimize import brentq
    ll = {}
    try:
        ll['high'] = brentq(lambda k: S.QD5_QC4(k)[0], 1.0, 1.3, xtol=1e-12)
    except ValueError:
        ll['high'] = None
    try:
        ll['low'] = brentq(lambda k: S.QD5_QC4(k)[0] - S.QD5_QC4(k)[1], 0.9, 1.2, xtol=1e-12)
    except ValueError:
        ll['low'] = None
    rec['LL_only_edges'] = ll
    qd, qc = S.QD5_QC4(C.KAP_REF)
    rec['Q_at_kref'] = dict(Q_D5=qd, Q_C4=qc)
    log(f'{name} {TAG}: ray islands ' + ('; '.join(f"[{x['low']:.5f}, {x['high']:.5f}] (width {x['width']:.5f}; "
                                                    f"below: {x['why_below']}; above: {x['why_above']})" for x in isl)
                                         if isl else 'none')
        + f" | LL-only edges [{ll['low']}, {ll['high']}]; Q_D5(1.07) {qd:+.5f}, Q_C4(1.07) {qc:+.5f}")
    # multi-start tasks (R only)
    tasks = []
    if CFG == 'R' and not ALT:
        kref_rc = S.rc(C.KAP_REF)
        rec['RC_at_kref'] = kref_rc['RC']
        ks = []
        if kref_rc['RC']:
            ks.append(('kref', C.KAP_REF))
        if band is not None:
            lo, hi = band['low'], band['high']
            if hi - lo > 0.006:
                ks += [('lo+0.003', round(lo + 0.003, 7)), ('hi-0.003', round(hi - 0.003, 7))]
            ks.append(('mid', round((lo + hi)/2, 7)))
        for lab, k in ks:
            LH = S.LH(k)
            f = S.d / f'MS_{TREAT}_{CFG}_{k:.7f}_H.npy'
            np.save(f, LH)
            del LH
            pot = S.pot(k)
            fp = S.d / f'MS_{TREAT}_{CFG}_{k:.7f}_portal.npy'
            np.save(fp, pot.portal)
            tasks.append(dict(texture=name, treatment=TREAT, config=CFG, label=lab, kappa=k, LH=str(f), portal=str(fp),
                              u=pot.u.tolist(), g4=S.g4, gR=S.gR, yhat=S.yhat.tolist(), yhat0=S.yhat0.tolist(),
                              mu2=S.cp['w']**2, mu02=S.cp['mu2'], r_w=S.r_w, yhat_max=float(S.yhat0.max())))
    rec['multistart_tasks'] = tasks
    dump()
    del S


for nm in NAMES:
    run(nm)
log('done')
dump()
