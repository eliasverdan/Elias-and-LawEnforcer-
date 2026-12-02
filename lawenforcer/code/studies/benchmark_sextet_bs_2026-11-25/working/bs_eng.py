"""Test BS engine side (machinery). The record's chain (gljn4_eng -> GL-JN2 -> GL-JN -> GL-HE -> GL-HR/HS/H/S/W),
imported read-only, with the model replaced in this process only (module attributes patched, as GL-HE patched
gls_rg.HERE): gls_model.build -> bs_model.build, gls_rg.HERE -> the fit folder, glhe_lib.c0_L1 -> c0_L1_x (record PQ
entries = a b, PQ-charged sextet entries = 0), and HR's A expansions -> with X inside A (BS1).
Modes: 'record'     the record's engine, untouched (control C0);
       'patched191' the patched path with the record's 191 basis and fit on the fg_fields content without X (C0');
       'bsx'        the extended content R, L, P, S, X with basis_bsx.pkl and m_x/ fit; A includes |X|^2 (BS1);
       'bsx_noA'    as bsx but X NOT in A (sextet couplings zero at Lambda_b; information only)."""
import sys, os, math, json, time, pathlib, hashlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
J1 = NOTES / 'gl_joint_nt_2026-11-10'
J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J4 = NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          NOTES / 'gl_joint_nt3_2026-11-11' / 'working' / 'referee_gljn3', GLMF / 'glhe', J4):
    sys.path.insert(0, str(p))
import numpy as np                       # noqa: E402
import glhe_lib as HE                    # noqa: E402 (read-only)
import gljn4_eng as E4                   # noqa: E402 (read-only)
import gljn4_common as C4                # noqa: E402 (read-only)
sys.path.insert(0, str(HERE))
import bs_model as bm                    # noqa: E402
EN = E4.EN; E2 = E4.E2; G = HE.G; gr = HE.gr; gm = HE.gm; RL = HE.RL
NN = HE.NN; MR = HE.MR
K1_FILE = J4 / 'out' / 'S2_c1_it1.json'
K1_MWR = 1.1444790739863542
_c0_orig = HE.c0_L1
IXQ = []                                   # PQ-charged sextet indices (set by make_R)
IXX = []


def c0_L1_x(R, p, b=None):
    c = np.array(R.c0_L1(HE.LN, p['pF'], p['q'] * p['pF'], p['sAF'], p['sAS'], p['sFS']), float)
    c[NN:HE.KTOT] = 0.0 if b is None else np.asarray(b, float)
    if IXQ:
        c[IXQ] = 0.0
    return c


def make_R(mode):
    global IXQ, IXX
    t0 = time.time()
    if mode == 'record':
        HE.c0_L1 = _c0_orig
        R = HE.make_HR('191')
        R.mode = mode; R.load_sec = time.time() - t0; R.Aexp_res = None
        return R
    lib = bm
    if mode == 'patched191':
        names = ('R', 'L', 'P', 'S'); bf = bm.BASIS_191; fitdir = HE.M191
    elif mode in ('bsx', 'bsx_noA'):
        names = bm.NAMES; bf = bm.BASIS_X; fitdir = bm.MX
    elif mode == 'bs2':
        import bs2_model as lib
        names = lib.NAMES; bf = lib.BASIS_X; fitdir = lib.MX
    else:
        raise ValueError(mode)
    oldH, oldbuild = gr.HERE, gm.build
    try:
        gr.HERE = fitdir
        gm.build = lambda with_sigma=True, basis_file=None: lib.build(names=names, basis_file=bf)
        R = RL.HR()
    finally:
        gr.HERE, gm.build = oldH, oldbuild
    R.mode = mode
    terms = R.S.M.B.terms
    IXX, IXQ = lib.sextet_indices(terms)
    HE.c0_L1 = c0_L1_x
    R.Aexp_res = None
    if mode in ('bsx', 'bs2'):
        S = R.S; C = R.C
        rng = np.random.default_rng(13)
        pts = [rng.normal(size=C.n) for _ in range(2 * S.K + 20)]
        V = np.array([S.M.B.val(p) for p in pts])
        mA = C.mask('R') | C.mask('L') | (C.mask('X') if mode == 'bsx' else (C.mask('Y') | C.mask('Z')))
        mF = C.mask('P'); mS = C.mask('S')
        q = lambda p, m: p[m] @ p[m]
        res = []

        def ex(fn):
            yv = np.array([fn(p) for p in pts]); c, *_ = np.linalg.lstsq(V, yv, rcond=None)
            res.append(float(np.linalg.norm(V @ c - yv) / np.linalg.norm(yv))); return c
        R.A2 = ex(lambda p: q(p, mA) ** 2 / 4)
        R.AF = ex(lambda p: q(p, mA) * q(p, mF) / 4)
        R.AS = ex(lambda p: q(p, mA) * q(p, mS) / 4)
        R.Aexp_res = max(res)
    R.load_sec = time.time() - t0
    return R


def k1_boundary():
    d = json.loads(K1_FILE.read_text(encoding='utf-8'))
    return E4._base_of(d['final_boundary']), [float(x) for x in d['f_in']], d


def setting(R, f_in, Lb):
    A = EN.point_A(R); sig = A['sig']
    EN.restore_setting(); EN.set_majorana(f_in); HE.LB = float(Lb)
    return sig


def parity_check(R, c, npts=60, seed=41184131):
    C = R.S.C; B = R.S.M.B
    rng = np.random.default_rng(seed)
    pts = rng.normal(size=(npts, C.n)); pts /= np.linalg.norm(pts, axis=1, keepdims=True)
    v0 = np.array([B.val(p) for p in pts]) @ c; v1 = np.array([B.val(C.parity(p)) for p in pts]) @ c
    return dict(dV=float(np.abs(v1 - v0).max()), Vmax=float(np.abs(v0).max()))


def sph_hess_full(R, ce, n):
    """spherical Hessian at the unit vector n with the coefficients ce: all eigenvalues, with per-block weights."""
    S = R.S; C = S.C; ce = np.asarray(ce)
    Vpp = np.tensordot(ce, np.array(S.M.B.hess(n)), axes=1); g = ce @ np.array(S.M.B.grad(n))
    P = np.eye(C.n) - np.outer(n, n)
    Hs = P @ (0.5 * (Vpp + Vpp.T) - (g @ n) * np.eye(C.n)) @ P
    w, U = np.linalg.eigh(0.5 * (Hs + Hs.T))
    blocks = {nm: C.mask(nm) if hasattr(C, 'mask') else None for nm, _ in C.fields}
    if blocks.get('R') is None:
        blocks = {}
        for nm, nc in C.fields:
            m = np.zeros(C.n, bool); m[C.off[nm]:C.off[nm] + 2 * nc] = True; blocks[nm] = m
    wt = {nm: (U[m, :] ** 2).sum(axis=0) for nm, m in blocks.items()}
    return w, wt, U


def clusters(w, tol=1e-6):
    out = []
    for x in sorted(w):
        if out and abs(x - out[-1][0]) <= tol * max(1.0, abs(x)):
            out[-1][1] += 1
        else:
            out.append([float(x), 1])
    return out


def spectrum(R, gw, ce=None):
    """the full scalar spectrum at D5 (tree, quartic at the GW coefficients): per block, masses in M_WR units."""
    ce = gw['c_e'] if ce is None else ce
    w, wt, U = sph_hess_full(R, ce, R.S.nD5)
    vm = gw['v'] / gw['MWR']
    out = dict(n_neg=int((w < -1e-9).sum()), min=float(w.min()), nzero=int((np.abs(w) < 1e-9).sum()))
    for nm in wt:
        sel = (wt[nm] > 0.5) & (np.abs(w) > 1e-9)
        cl = clusters(w[sel])
        out[nm] = [dict(eig=a, mult=k, M_over_MWR=(math.sqrt(a) * vm if a > 0 else -math.sqrt(-a) * vm)) for a, k in cl]
    out['scalon_M_over_MWR'] = math.sqrt(8 * gw['B']) * vm if gw['B'] > 0 else None
    return out


def record_bs(R, fb, sig, f_in, Lb, log=print, CTX=None, do_t2=False):
    """record3 equivalent: GL-JN2's record2 + parity (own map) + mirror Hessian + second doublet + spectra."""
    sig = setting(R, f_in, Lb)
    t0 = time.time()
    c0 = E4.c0_of(R, fb)
    rec = E2.record2(R, c0, sig, fb['y'], fb['s'], log=log, do_t2=do_t2)
    rec['mode'] = R.mode; rec['Lb'] = float(Lb)
    if not rec.get('adm'):
        return rec, None
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    rec['parity_Lb'] = parity_check(R, c0)
    rec['parity_mR'] = parity_check(R, r['c_m'])
    rec['lowE'] = E4.low_energy(r, sig)
    m4 = rec['base'].get('M4_eig')
    if m4:
        gap = float(m4[1] - m4[0])
        rec['second_doublet'] = dict(M4_eig=[float(x) for x in m4], gap=gap,
                                     M_over_mR=(math.sqrt(gap) * r['gw']['v'] / MR if gap > 0 and r['gw']['v'] else None))
    if rec.get('gw_ok'):
        gw = r['gw']
        rec['hess_mirror'] = E4.hess_at(R, gw['c_e'], R.S.sp['D5_L'])
        rec['spectrum_mu_e'] = spectrum(R, gw)
        rec['spectrum_mR'] = spectrum(R, gw, ce=r['c_m'])
        rec['tuning'] = dict(lam_h=float(rec['lowE']['lam_h']), lam_h_v2=float(rec['lowE']['lam_h']) * gw['v'] ** 2)
        if IXX:
            ce = np.asarray(gw['c_e']); cm = np.asarray(r['c_m'])
            rec['sextet_coefs'] = dict(at_Lb={str(k): float(c0[k]) for k in IXX if abs(c0[k]) > 0},
                                       at_mu_e={str(k): float(ce[k]) for k in IXX},
                                       at_mR_PQcharged={str(k): float(cm[k]) for k in IXQ})
    rec['sec_bs'] = round(time.time() - t0, 1)
    return rec, r


def mwr_at(R, fb, sig, Lb):
    HE.LB = float(Lb)
    c0 = E4.c0_of(R, fb)
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    if not r['adm']:
        return None, r
    gw = r['gw']
    return (gw['MWR'] / MR if gw['MWR'] else None), r


def brief(rec):
    if not rec.get('adm'):
        return 'INADMISSIBLE'
    b = rec['base']; gw = b['GW']; yk = rec['yuk']; ivf = rec.get('iv_full') or {}; h = rec.get('hess') or {}
    sd = rec.get('second_doublet') or {}
    return (f"[{rec['mode']}] Lb {rec['Lb']:.6e} conv {rec['conv']} M_WR/m_R {rec['MWR_over_mR']:.8f} mu_e "
            f"{gw['mu_e']:.6e} v {gw['v']:.6e} B {gw['B']:.6e} A {gw['A']:.6e} | tb {yk['tb']:.6f} |E| {yk['Enorm']:.6f} "
            f"lam_h {yk['lam_h']:.6f} RG {yk['RG']:+.2e} dy {yk['dy']:+.2e} ds {yk['ds']:+.2e} | iv tree "
            f"{ivf.get('tree')} CW {ivf.get('CW')} | 2nd doublet gap {sd.get('gap')} M/m_R {sd.get('M_over_mR')} | "
            f"Hessian nzero {h.get('nzero')} rank {h.get('rankT')} neg {h.get('n_neg')} low {h.get('lowest_nonzero')} "
            f"ok {h.get('ok')} | Lh_min {b.get('Lh_min')} | Mh(fixed boundary, info) {rec.get('Mh_dK1')}")


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def code_hashes():
    return {f: sha(HERE / f) for f in ('bs_model.py', 'bs_eng.py', 'bs_run.py', 'bs_order.py', 'basis_bsx.pkl')
            if (HERE / f).exists()}
