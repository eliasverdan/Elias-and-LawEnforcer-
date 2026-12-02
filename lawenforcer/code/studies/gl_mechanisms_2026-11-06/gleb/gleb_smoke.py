"""GL-EB smoke test (pre-freeze machinery only; not decisive). Runs the code paths of gleb_e1/e2/e3/e4 at GL-HS's
non-evaluation point NE (Lambda_b 3e15 GeV, case (0.2, H): outside every GL-W window and the case list), lambda_N 1e4,
branch +, tan b 0.97. Prints only stages, timings and pass/fail of the code paths (as GL-HS's smoke test); the records
are kept unread in prefreeze_smoke.jsonl.
Usage: python gleb_smoke.py"""
import sys, math, json, time, pathlib, traceback
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gleb_lib as EB
G = EB.G
log = EB.log
st = G.Setting(0.2, 'H', label='NE'); Lb = 3e15; sig = +1; tb = 0.97; lN = EB.LN
fout = open(HERE / 'prefreeze_smoke.jsonl', 'w', encoding='utf-8')
t0 = time.time()


def stage(nm, fn):
    ta = time.time()
    try:
        r = fn(); ok = True
    except Exception:
        r = traceback.format_exc(); ok = False
    log(f'stage {nm}: {"ran" if ok else "FAILED"} ({time.time() - ta:.0f} s)')
    if not ok:
        print(r, flush=True)
    fout.write(json.dumps(EB.clean(dict(stage=nm, ok=ok, out=r if not ok else None))) + '\n'); fout.flush()
    return r if ok else None


DEC = stage('Declared()', EB.Declared)


def find_root():
    us = np.geomspace(0.05, 50, 14)
    vals = []
    for u in us:
        y, s = G.yt_s_of_u(sig, tb, np.array([u]), st.yb, st.ytau)
        c, r = G.exact_cond(DEC.ev, st, Lb, EB.B1, float(y[0]), float(s[0]), sig, lN)
        vals.append(None if c is None else c['RG'])
    for i in range(len(us) - 1):
        if vals[i] is not None and vals[i + 1] is not None and vals[i] * vals[i + 1] < 0:
            return DEC.root(st, Lb, sig, tb, us[i], us[i + 1])
    return None


root = stage('E-1 root scan + refine_G', find_root)
if root is None:
    root = (0.6, 0.01)
    log('  (no model-G root at NE; the controlled path uses (y, s) = (0.6, 0.01))')
dec = stage('E-1 declared chain', lambda: DEC.chain(st, Lb, sig, root[0], root[1], ignore_S2=True))
fout.write(json.dumps(EB.clean(dict(stage='E1rec', rec=dec))) + '\n')
CT = stage('Controlled()', EB.Controlled)
dirn = stage('E-2 target_direction', lambda: EB.target_direction(CT, st, Lb, lN, sig, root[0], root[1]))
if dirn is not None:
    rec = stage('E-2 solve_direction + full_record (no ORDER)',
                lambda: EB.solve_direction(CT, st, Lb, lN, dirn['bhat'], sig, root[0], root[1], do_order=False))
    fout.write(json.dumps(EB.clean(dict(stage='E2rec', rec=rec))) + '\n')


def att():
    n = EB.NN; out = []
    for i in (0, 1, 50):
        b = np.zeros(EB.KTOT - n); b[i] = EB.EPSJ
        Ei, _ = CT.E_of_b(st, Lb, lN, root[0], root[1], b); out.append(Ei)
    v = np.random.default_rng(1).normal(size=EB.KTOT - n); v /= np.linalg.norm(v)
    Ei, _ = CT.E_of_b(st, Lb, 1e5, root[0], root[1], EB.EPSJ * v); out.append(Ei)
    return out


stage('E-3 ATT path (3 singles, 1 random at 1e5)', att)


def one():
    rsp = CT.response(st, Lb, lN, root[0], root[1], CT.JSET[:1], eps=EB.EPSJ, full_dc=True)
    cm0 = np.asarray(rsp['r0']['c_m']); out = []
    for a in np.geomspace(0.05, 20, 5):
        c = cm0 + a * rsp['D'][:, 0]
        Mu, Md, Em, _ = EB.VE.M4_parts(CT.R, c)
        out.append(EB.light_fit(Mu, Md, Em, sig, st.yt, st.yb, st.ytau)['RG'])
    return out


stage('E-3 ONE screen path', one)
if dirn is not None and isinstance(rec, dict) and rec.get('a') is not None:
    def pq():
        b = rec['a'] * dirn['bhat']; b[84 - EB.NN] += 0.01 * np.abs(b).max()
        return EB.solve_direction(CT, st, Lb, lN, b, sig, rec['y'], rec['s'], a_center=1.0, do_order=False, do_iv=False)
    r4 = stage('E-4 pq path (no ORDER, no iv)', pq)
    fout.write(json.dumps(EB.clean(dict(stage='E4rec', rec=r4))) + '\n')
else:
    log('  E-4 pq path skipped: no amplitude at NE')


def wide():
    mp = np.load(EB.GLMF / 'glhs' / 'maps' / '0.5D_mR_B1.npz', allow_pickle=True)
    ip = G.InterpLocal(mp, 0)
    return len(G.roots_G(ip, sig, 0.5, float(mp['combos'][0][0]), near=2e-3))


stage('E-4 WIDE map path (bracket count only, at a grid tan b 0.5)', wide)
stage('primary_points / corner_points', lambda: (len(EB.primary_points()), len(EB.corner_points())))
log(f'smoke total {time.time() - t0:.0f} s')
