"""GL-T controls (before the freeze; machinery only, nothing decisive). Output: glt_controls_output.json and stdout.
Points used:
  NE  = (Lambda_b 3e15 GeV, case (0.2, H), B1, lambda_N 1e4, matching at m_R): outside every GL-T scan point (the scan
        lies below 1.75e15 GeV) and outside the case list;
  R1  = GL-HS's robust record solution ((1e-5, H) LO, Lambda_b 1.540770e15, branch +, model G, tan b 0.8; W1's GW
        convention; glhs/out/B1_w0.jsonl) - for the GW-limit reproduction only (GW mode, mu2 = 0);
  R2  = GL-HS's record solution at (1e-5, H) Lambda_b^sc (1.297893e15, matching at mu_m = m_R(own), GL-W's rematch;
        extended convention; glhs/out/B1_w1.jsonl) - GW mode only.
No P1-mode quantity (mu2 from the P1 vacuum condition) is computed at a scan setting: the P1-mode tests use NE and a
synthetic coefficient vector (c_NE + x c_N with lam_D5 = 0.02, not a model point)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import minimize_scalar
import glt_lib as T
G, L, W, gr = T.G, T.L, T.W, T.gr
OUT = {}
T0 = time.time()


def rep(key, **kw):
    OUT[key] = kw
    print(f'{key}: ' + ', '.join(f'{k} {v}' for k, v in kw.items()), flush=True)


# ------------------------------------------------------------------------------------------------ K1 imports
h_orig = T.sha256_file(T.GLMF / 'glh' / 'glh_lib.py'); h_copy = T.sha256_file(HERE / 'glh_lib_copy.py')
rep('K1_imports', glh_lib_copy_equal=bool(h_orig == h_copy), sha256=h_copy, glh_lib_module=pathlib.Path(L.__file__).name,
    glh_on_path=any('glh' == pathlib.Path(p).name for p in sys.path), glhs_lib_sha256=T.sha256_file(T.GLMF / 'glhs' / 'glhs_lib.py'))

hs = G.HS(); S = hs.S; H = hs.H
ev = G.Evaluator(hs)
B1 = (1.0, 1.0); LN = 1e4

# ------------------------------------------------------------------------------------------------ K2 batched down-run
stNE = G.Setting(0.2, 'H', label='m_R'); LbNE = 3e15
nodes = [(0.35, 0.025), (0.65, 0.2), (0.95, 0.9), (1.4, 0.006), (0.5, 1.35), (1.1, 0.5)]
sus = [hs.run_up(stNE.fm, stNE.pat, y, s, 3e16, g0=stNE.g0, mR=stNE.mend) for y, s in nodes]
worst_c = 0.0; worst_bl = 0.0
for Lb in (LbNE, 2.5e15):
    t0 = time.time()
    Cb, inf = T.batched_down(hs, sus, hs.c0(LN, 1.0, 1.0), Lb, stNE.mend)
    tb = time.time() - t0
    for (y, s), cb in zip(nodes, Cb):
        r = ev.at(stNE, Lb, B1, y, s, want_gw=False, lN=LN)
        worst_c = max(worst_c, float(np.abs(cb - r['c_m']).max() / np.abs(r['c_m']).max()))
        bl = hs.blocks(cb)
        e1 = np.array([bl['Mu'][0, 0].real, bl['Mu'][1, 1].real, bl['Mu'][0, 1].real, bl['Md'][0, 0].real,
                       bl['Md'][1, 1].real, bl['Md'][0, 1].real])
        e2 = np.array(list(r['Mu']) + list(r['Md']))
        worst_bl = max(worst_bl, float(np.abs(e1 - e2).max()))
rep('K2_batched_down', nodes=len(nodes), max_rel_c=worst_c, max_abs_block=worst_bl, batch_time_s=round(tb, 2),
    nfev=inf['nfev'])

# ------------------------------------------------------------------------------------------------ K3 bilinear Hessian
rNE = ev.at(stNE, LbNE, B1, 0.65, 0.2, want_gw=False, lN=LN)
cNE = rNE['c_m']
rng = np.random.default_rng(3)
rr = np.zeros(hs.C.n); rr[H.DOUB] = rng.normal(size=len(H.DOUB)); rr /= np.linalg.norm(rr)
t0 = time.time(); pl = T.Plane(hs, cNE, rr); tpl = time.time() - t0
worst = 0.0
for a, b in ((1.0, 0.0), (1.03, 0.02), (0.7, 0.4), (1.0, -0.3)):
    Hd = np.tensordot(cNE, np.array(S.M.B.hess(a * S.nD5 + b * rr)), axes=1)
    worst = max(worst, float(np.abs(pl.hess(a, b) - Hd).max() / np.abs(Hd).max()))
e = np.zeros(hs.C.n); e[hs.C.off['S'] + 7] = 1.0
bi = T.Bilin(hs, cNE, e)
Hd = np.tensordot(cNE, np.array(S.M.B.hess(2.5 * S.nD5 + 0.07 * e)), axes=1)
worst_b = float(np.abs(bi.hess(2.5, 0.07) - Hd).max() / np.abs(Hd).max())
rep('K3_bilinear_hessian', plane_max_rel=worst, bilin_max_rel=worst_b, plane_build_s=round(tpl, 2))


# ------------------------------------------------------------------------------------------------ GW-mode reproduction
def record(fn, setting, point, tb, sig):
    for line in open(T.GLMF / 'glhs' / fn):
        r = json.loads(line)
        if (r.get('kind') == 'solution' and r['setting'] == setting and r['point'] == point and r.get('tb_grid') == tb
                and r['sig'] == sig and r.get('self_consistent')):
            return r
    raise KeyError(setting)


def sc_setting(case):
    for k in range(3):
        d = json.load(open(T.GLMF / 'glw' / 'glw_thr_out' / f'worker{k}.json'))
        for c in d['combos']:
            if c['fit'] == 'F:0.8' and c.get('sc') and tuple(c['case']) == case:
                sc = c['sc']
                return G.Setting(case[0], case[1], mend=sc['mu_m'], g0={'4': sc['g4_match'], 'L': sc['gL_match'],
                                 'R': sc['gL_match']}, yt=sc['yt_match'], label='mu_m')
    raise KeyError(case)


def gw_mode(st, rec, tag):
    """GL-HS's chain at a record solution, rebuilt with GL-T's code in the GW mode (mu2 = 0): the Ray's B against GL-HS's
    gw['B'], tree_multifield_P1 and Wplane against dl_mf and dl_1loop, iv_P1 against iv_at, and the full lambda."""
    t0 = time.time()
    y, s, sig, Lb = rec['y'], rec['s'], rec['sig'], rec['Lb']
    r = ev.at(st, Lb, B1, y, s, want_gw=True, lN=LN)
    Mu = tuple(np.array([x]) for x in r['Mu']); Md = tuple(np.array([x]) for x in r['Md'])
    c = {k: (float(v[0]) if isinstance(v, np.ndarray) else v) for k, v in
         G.conditions(Mu, Md, np.array([y]), np.array([s]), sig, st.yt, st.yb, st.ytau).items()}
    beta = math.atan(c['tb']); d = np.array([c['cd'], c['sd']])
    LS, u0 = G.light_from(hs, r['bl'], d, beta, y, s)
    h = LS['h']; rdir = H.real_dir(h); E = LS['M4'][:2, 2:]; c_m = r['c_m']; gw = r['gw']
    g_e, fam_e = gw['g'], gw['fam']
    ray = T.Ray(hs, gw['c_e'], g_e, fam_e, gw['mu_e'])
    vac = ray.vacuum(gw['v'], mu2=0.0)
    (lD, Kp, Lh), _ = H.plane(c_m, rdir)
    hbd = float(np.real(h.conj() @ np.block([[r['bl']['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), r['bl']['Md']]]) @ h))
    K = Kp + (LS['lam'] - hbd) / 2
    pl = T.Plane(hs, c_m, rdir)
    Eh = hs.E_hess(E)
    dl_mf, mfmin, _ = T.tree_multifield_P1(hs, pl, c_m, rdir, LS['lam'], Eh, 0.0)
    g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
    Wf = T.Wplane(hs, pl, g_m, fam_m, gw['v'], 0.0, LS['lam'], E, st.mend, rdir)
    w2, w4, sp = T.b_coefs(Wf, 1.0)
    dl1 = 4 * w4 / gw['v'] ** 4
    V1g, _ = G.V1_heavy_E(hs, c_m, g_m, fam_m, gw['v'], rdir, LS['lam'], st.mend, E)
    pts = (0.013, 0.031)
    wcmp = max(abs(Wf(1.0, t) - V1g(t * gw['v'])) / max(abs(V1g(t * gw['v'])), 1e-300) for t in pts)
    two = 4 * (Lh - K * K / (4 * gw['B']))
    two_ray = 4 * (Lh - K * K / (4 * vac['B_rad']))
    lam = two + dl_mf + dl1
    iv = T.iv_P1(hs, gw['c_e'], g_e, fam_e, gw['v'], gw['mu_e'], 0.0, E)
    dK1, dK1sp = T.cubic_1loop(Wf, gw['v'])
    m = rec['match']
    rep(f'{tag}_gw_mode', conv=gw['conv'],
        B_ray_mu2_0=vac['B_rad'], B_record=rec['GW']['B'], B_rel_diff=abs(vac['B_rad'] / rec['GW']['B'] - 1),
        dV_at_vGW_over_v3=vac['dV_at_v'], hG_minus_4lam=vac['hG_minus_4lam'],
        Lam_h=Lh, Lam_h_record=m['Lam_h'], K=K, K_record=m['K'],
        two_field=two, two_field_record=m['two_field'], two_field_with_ray_B=two_ray,
        dl_mf=dl_mf, dl_mf_record=m['dl_mf'], dl_1loop=dl1, dl_1loop_record=m['dl_1loop'], Wplane_vs_V1heavyE=wcmp,
        lam=lam, lam_record=m['lam_mR'], lam_diff=lam - m['lam_mR'],
        iv_CW=iv['Delta_iv_CW'], iv_CW_record=rec['iv']['Delta_iv_CW'], iv_tree=iv['Delta_iv_tree'],
        iv_tree_record=rec['iv']['Delta_iv_tree'],
        reading_dK1_GW=dK1, reading_dK1_spread=dK1sp,
        reading_dl_cubic_GW=-(2 * K * dK1 + dK1 * dK1) / gw['B'], sec=round(time.time() - t0, 1))
    return dict(c_m=c_m, g_m=g_m, fam_m=fam_m, rdir=rdir, E=E, lam_h=LS['lam'], K=K, Lh=Lh, gw=gw, r=r)


rec1 = record('out/B1_w0.jsonl', '1e-05H_mR', 'LO', 0.8, 1)
st1 = G.Setting(1e-05, 'H', label='m_R')
R1 = gw_mode(st1, rec1, 'K4_R1')
rec2 = record('out/B1_w1.jsonl', '1e-05H_sc', 'SC', 0.8, 1)
st2 = sc_setting((1e-05, 'H'))
R2 = gw_mode(st2, rec2, 'K5_R2')

# ------------------------------------------------------------------------------------------------ K6 P1 mode, synthetic
# c_syn = c_NE + x c_N (x such that lam_D5 = 0.02): a test potential (not a model point) with lam_D5 > 0 and D5 a local minimum on the sphere.
lamNE = float(cNE @ S.vD5)
c_syn = cNE + 4.0 * (0.02 - lamNE) * S.cN          # lam_D5(c_syn) = 0.02 (cN . vD5 = 1/4)
g_NE, fam_NE = hs.unpack(rNE['su'].sol(math.log(stNE.mend)))
v_syn = T.v_of_MWR(hs, g_NE, T.MR)
ray = T.Ray(hs, c_syn, g_NE, fam_NE, stNE.mend)
vac = ray.vacuum(v_syn)
assert vac['ok'], vac
# tree limit: the same Ray with every loop term removed
ray0 = T.Ray(hs, c_syn, g_NE, fam_NE, stNE.mend)
ray0.h_s = np.zeros(0); ray0.m_V = np.zeros(0); ray0.m_F = np.zeros(0)
vac0 = ray0.vacuum(v_syn)
# finite differences of the ray potential
hfd = 1e-3 * v_syn
fd1 = (ray.V(v_syn + hfd, vac['mu2']) - ray.V(v_syn - hfd, vac['mu2'])) / (2 * hfd)
fd2 = (ray.V(v_syn + hfd, vac['mu2']) - 2 * ray.V(v_syn, vac['mu2']) + ray.V(v_syn - hfd, vac['mu2'])) / hfd ** 2
# tree masses at the P1 vacuum from the full Hessian: Goldstones massless, radial 8 lam v^2
Vpp = np.tensordot(c_syn, S.H_D5, axes=1) - (2 * vac0['mu2'] / v_syn ** 2) * np.eye(hs.C.n)
QG = T.goldstone_basis(hs)
mG = float(np.abs(QG.T @ Vpp @ QG).max()); mrad = float(S.nD5 @ Vpp @ S.nD5)
rep('K6_P1_ray_synthetic', lam_D5=ray.lam, tree_B_rad_minus_lam=vac0['B_rad'] - vac0['lam'],
    tree_mu2_over_2lamv2=vac0['mu2'] / (2 * vac0['lam'] * v_syn ** 2), one_loop_B_rad=vac['B_rad'],
    one_loop_dmu2_rel=vac['dmu2_rel'], dV_check=vac['dV_at_v'], fd_dV_rel=abs(fd1 - ray.dV(v_syn, vac['mu2'])) / v_syn ** 3,
    fd_d2V_rel=abs(fd2 / ray.d2V(v_syn, vac['mu2']) - 1), goldstone_tree_mass_max=mG, radial_tree_mass_over_8lam=mrad / (8 * ray.lam),
    min_abs_x=vac['min_abs_x'])

# ------------------------------------------------------------------------------------------------ K7 the exchange formula
# two-field potential with the ray part: V(a, b) = V_ray(a v)/v^4 + K a^2 b^2 + Lh b^4 - K b^2 (b tuned massless at a = 1)
Ksyn, Lsyn = 0.045, 0.03
def Vab(a, b):
    return ray.V(a * v_syn, vac['mu2']) / v_syn ** 4 + Ksyn * a * a * b * b + Lsyn * b ** 4 - Ksyn * b * b
vals = []
for b in (0.004, 0.006, 0.008):
    rmin = minimize_scalar(lambda a: Vab(a, b), bracket=(0.97, 1.0, 1.03), tol=1e-14)
    vals.append((b, rmin.fun - Vab(1.0, 0.0)))
X = np.array([[b ** 4, b ** 6] for b, _ in vals]); yv = np.array([v for _, v in vals])
co, *_ = np.linalg.lstsq(X, yv, rcond=None)
pred = Lsyn - Ksyn ** 2 / (4 * vac['B_rad'])
rep('K7_exchange', numeric_b4=float(co[0]), formula=pred, rel=abs(float(co[0]) / pred - 1))

# ------------------------------------------------------------------------------------------------ K8 singlet channel
t0 = time.time(); tau = T.sphere_trace_vector(hs); ttau = time.time() - t0
a0N = T.a0_singlet(S.cN, tau)
fv = gr.FastVS(S, cNE)
X = rng.normal(size=(4000, hs.C.n)); X /= np.linalg.norm(X, axis=1, keepdims=True)
vv = np.concatenate([fv.val_grad(X[i:i + 500])[0] for i in range(0, 4000, 500)])
del fv
mc = float(vv.mean()); mc_err = float(vv.std() / math.sqrt(len(vv)))
exact = float(cNE @ tau / (4 * 248 * 250))
rep('K8_singlet', a0_cN=a0N, a0_cN_expected=250 / (16 * math.pi), sphere_avg_exact=exact, sphere_avg_MC=mc,
    MC_err=mc_err, a0_NE=T.a0_singlet(cNE, tau), tau_time_s=round(ttau, 1))

# ------------------------------------------------------------------------------------------------ K9 SM side
Mh, lMt = G.Mh_of_at(-0.0086, T.MR)
st_ = G.stability_at(lMt, T.MR)
Mh2, _ = G.Mh_of_at(-0.0515, T.MR)
rep('K9_SM_side', Mh_at_lam_m0p0086=Mh, lam_Mt=lMt, long_lived=st_['long_lived'], margin=st_['margin_min'],
    Mh_at_lam_m0p0515=Mh2)

# ------------------------------------------------------------------------------------------------ K10 timing of the map
t0 = time.time()
mp = T.build_map_P1(hs, stNE, [LbNE], yg=(0.35, 0.5, 0.65, 0.8, 0.95, 1.1), sg=(0.006, 0.012, 0.05, 0.1, 0.35, 0.5, 0.9, 1.1))
rep('K10_map_timing', nodes=48, n_Lb=1, sec=round(time.time() - t0, 1), adm=int(mp['adm'].sum()))

json.dump(G.clean(OUT), open(HERE / 'glt_controls_output.json', 'w'), indent=1)
print(f'done {time.time() - T0:.0f} s', flush=True)
