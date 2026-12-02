"""Scoping XI, task 4: the light doublet's effective curvature coupling as a function of per-multiplet xi_i at H_b, x = 1,
on Check VC's subspace X (convention H), by linear response. Engine: rider INF's inf_rc (H_b) standing in for
ri_common, Check IH's ih_x and Check LD's ld_x imported read-only; Hessian bilinears from a copy of the rider's cache
(working/cache/H_b).

For any curvature term R * W(y) (linear in R), the light level's shift at the (s, s_L) minimum is
  xi_W = u^T d^2W u  -  sum_{k,k' in (s, s_L)} (d_k m_h^2) (H_ss^-1)_{kk'} d_k' W
(u the lowest doublet eigenvector at y0, m_h^2 that eigenvalue of V's doublet Hessian, H_ss V's (s, s_L) Hessian).
Terms:
  tree, per block b:  W_b = (1/2) sum_{a in b} y_a^2 (b = R: y_0, L: y_1, P and S: the doublet coordinates)
  vector+fermion threshold: Check IH's dVR at R = 1 (xi-independent)            [control: rider's -0.008644]
  heavy-scalar threshold, per block i: g_i = 2 K64 sum_n (v_n^T Pi_i v_n) w_n (ln|w_n|/mu^2 - 1), Pi_i = Qs^T P_i Qs,
     entering as (xi_i - 1/6) g_i (zero at xi = 1/6, the record's case).
Controls: uniform tree xi = 1/6 against the rider's xi_dir -0.034157; the vector threshold against -0.008644; and a
non-uniform tree check by the direct method (Check IH's procedure with per-block H^2 terms).
Output: out/xi_resp.json"""
import json, math, os, pathlib, sys, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
INFW = NOTES / 'benchmark_sextet_riders_2026-11-26' / 'working' / 'inflation'
os.environ['INF_POINT'] = 'H_b'
os.environ['VC_CACHE'] = str(HERE / 'cache' / 'H_b')
t0 = time.time()
sys.path.insert(0, str(INFW))
import inf_rc   # noqa: E402
sys.modules['ri_common'] = inf_rc
IHW = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
sys.path.insert(1, str(IHW))
import ih_common as IC   # noqa: E402
import ih_x as IX   # noqa: E402
import numpy as np   # noqa: E402
VC = IX.VC
assert VC.RC is inf_rc
C = VC.C; N = VC.N; DIM = VC.DIM; K64 = VC.K64
BL = [nm for nm, _ in C.fields]
MASK = {nm: np.asarray(C.mask(nm), bool) for nm in BL}
DOUB = list(VC.DOUB)
XBLOCK = ['R', 'L'] + [[nm for nm in BL if MASK[nm][i]][0] for i in DOUB]
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
fn = OUT / 'xi_resp.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save(o):
    IC.save(fn, o)


out = dict(XBLOCK=XBLOCK)
s_j, mt2_j = IC.ld_joint(1.0)
sub = IX.IHSub(1.0, s_j, mt2_j, log=log)
r1, hist = IX.align(sub, log=log)
kb = IX.k2b(sub, 'H')
y0 = sub.y_fv.copy()
out['vacuum'] = dict(s0=float(y0[0]), sL0=float(y0[1]), mt2=float(sub.mt2), K2B=kb['K2B'], B=kb['B'], K=kb['K'])
log(f'aligned: s0 {y0[0]:.10f}, s_L0 {y0[1]:.3e}, K/2B {kb["K2B"]:.6f} (rider 1.204925)')
save(out)

fV = lambda y: sub.V_and_grad(y, 'H')
Hd = sub.doublet_hessian('H')
wd, Ud = np.linalg.eigh(Hd)
u = Ud[:, 0]
U18 = np.zeros(DIM); U18[2:] = u
wts = {b: float(sum(u[k] ** 2 for k in range(len(DOUB)) if XBLOCK[2 + k] == b)) for b in ('P', 'S')}
out['light'] = dict(levels=wd[:5].tolist(), weights=wts)
log(f'light doublet: level {wd[0]:+.3e} (next {wd[4]:.4f}); weights {wts}')

# d_k m_h^2 and H_ss
HSTEP = 1e-3


def mh2_at(y):
    f = lambda z: sub.V_and_grad(z, 'H')
    H = IX.hess(f, y, idx=IX.DBL)
    return float(np.linalg.eigvalsh(H)[0])


dm = np.zeros(2)
for k in range(2):
    e = np.zeros(DIM); e[k] = HSTEP
    dm[k] = (mh2_at(y0 + e) - mh2_at(y0 - e)) / (2 * HSTEP)
Hss = IX.hess(fV, y0, idx=[0, 1])
resp = np.linalg.solve(Hss, dm)        # (H_ss^-1) d m_h^2  (H_ss symmetric)
out['response'] = dict(dmh2=dm.tolist(), Hss=Hss.tolist(), resp=resp.tolist(),
                       K2B_from_resp=float(resp[0] * y0[0]))
log(f'd m_h^2/d(s, s_L) {dm}; H_ss {Hss.tolist()}; s0 * resp_s = {resp[0] * y0[0]:.6f} (= K/2B if s_L decouples)')
save(out)


def xi_of(Wfun, hs=(0.02, 0.01), hk=1e-3):
    """linear-response xi for the R-coefficient function W (value only)."""
    w0 = Wfun(y0)
    d2 = []
    for h in hs:
        d2.append((Wfun(y0 + h * U18) + Wfun(y0 - h * U18) - 2 * w0) / h ** 2)
    d2r = (4 * d2[1] - d2[0]) / 3          # Richardson
    g = np.zeros(2)
    for k in range(2):
        e = np.zeros(DIM); e[k] = hk
        g[k] = (Wfun(y0 + e) - Wfun(y0 - e)) / (2 * hk)
    return dict(xi=float(d2r - resp @ g), d2=[float(x) for x in d2], d2_rich=float(d2r), dW=g.tolist(),
                vev_part=float(-resp @ g))


# tree per block
tree = {}
for b in BL:
    m = np.array([1.0 if XBLOCK[a] == b else 0.0 for a in range(DIM)])
    if m.sum() == 0:
        tree[b] = dict(xi=0.0, note='no component on X')
        continue
    tree[b] = xi_of(lambda y, m=m: 0.5 * float(m @ (y * y)))
out['tree_coef'] = tree
unif = sum(tree[b]['xi'] for b in BL) / 6
log('tree coefficients: ' + ', '.join(f'{b} {tree[b]["xi"]:+.6f}' for b in BL) +
    f'; uniform 1/6: {unif:+.7f} (rider xi_dir -0.0341572)')
out['C_tree_uniform'] = dict(value=unif, rider=-0.03415716)
save(out)

# vector + fermion threshold (control)
vf = xi_of(lambda y: sub.dVR_and_grad(y, 'H', 1.0)[0])
out['thr_vf'] = vf
log(f'vector+fermion threshold by response: {vf["xi"]:+.7f} (rider delta_thr -0.0086442); d2 {vf["d2"]}')
save(out)

# heavy-scalar threshold per block
Pblk = {b: np.diag(MASK[b].astype(float)) for b in BL}
PiQ = {b: sub.Qs.T @ Pblk[b] @ sub.Qs for b in BL}


def gfun(b):
    def g(y):
        sp = sub._spectra(y, 'H', True)
        ws, Vs = sp['ws'], sp['Vs']
        wt = np.einsum('an,ab,bn->n', Vs, PiQ[b], Vs)
        k = np.abs(ws) > 1e-30
        return 2 * K64 * float(np.sum(wt[k] * ws[k] * (np.log(np.abs(ws[k]) / sub.mu2) - 1.0)))
    return g


thr_s = {}
for b in BL:
    thr_s[b] = xi_of(gfun(b))
    thr_s[b]['xi_h_small'] = xi_of(gfun(b), hs=(0.01, 0.005))['xi']
    log(f'scalar threshold coefficient tau_{b}: {thr_s[b]["xi"]:+.7f} (h halved: {thr_s[b]["xi_h_small"]:+.7f}); '
        f'vev part {thr_s[b]["vev_part"]:+.3e}')
    save(out | dict(thr_scalar=thr_s))
out['thr_scalar'] = thr_s
# smallest |w| in the projected spectrum along u
sp0 = sub._spectra(y0, 'H', False)
out['min_abs_ws'] = float(np.min(np.abs(sp0['ws'])))
log(f'min |m^2| in projected scalar spectrum at y0: {out["min_abs_ws"]:.3e}')
save(out)

# direct check of a non-uniform tree assignment (Check IH's procedure, own fH)
XI_T = dict(R=0.10, L=0.10, P=0.20, S=0.05, X=0.0)
xi_vec = np.array([XI_T[XBLOCK[a]] for a in range(DIM)])


def fH_xi(H):
    def f(y):
        v, g = sub.V_and_grad(y, 'H')
        v += 6 * H * H * float(xi_vec @ (y * y)); g = g + 12 * H * H * xi_vec * y
        return v, g
    return f


rows = []
for H in IC.H_PROBE:
    f = fH_xi(H)
    y, info = IX.sym_min(f, y0)
    m2, lv = IX.light_level(f, y)
    rows.append(dict(H=H, xi=m2 / (12 * H * H)))
    log(f'  direct non-uniform H {H}: xi {m2 / (12 * H * H):+.7f}')
X_ = np.array([[1.0, r['H'] ** 2] for r in rows]); yv = np.array([r['xi'] for r in rows])
co, *_ = np.linalg.lstsq(X_, yv, rcond=None)
lin = sum(XI_T[b] * tree[b]['xi'] for b in BL)
out['C_tree_nonuniform'] = dict(xi_assign=XI_T, direct=float(co[0]), linear=float(lin), rows=rows)
log(f'non-uniform tree: direct {co[0]:+.7f} vs linear {lin:+.7f}')
out['sec'] = round(time.time() - t0, 1)
save(out)
log('done')
