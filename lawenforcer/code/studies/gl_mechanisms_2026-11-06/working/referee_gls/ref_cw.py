"""Referee (GL-S), item 4: do the finite one-loop (Coleman-Weinberg) parts at the GW vacuum change the sign of
Delta_iv (and Delta_ii)? Own code, ESTIMATE-level (one-loop effective potential in the GW reading, Landau gauge,
MS-bar constants 3/2 and 5/6, all 248 scalars, vectors and Weyl fermions, evaluated at mu = mu* with c(mu*)).
Mass matrix at phi0 = v n_D5:  M^2 = v^2 V_4''(n; c*) + d^2 V_1(phi; mu*) at phi0,
the second derivatives of V_1 taken by finite differences (step h v, Richardson h, 2h) along real directions built
from the complex sector eigenvectors: the lowest coloured state (lightest coloured sector), and the 2x2 (phi, sigma)
blocks of the up and down colour-singlet doublets (one SU(2)_L component). Check: the radial tadpole of
V_4 + V_1 at v (zero by the GW construction).
Usage: python ref_cw.py -> ref_cw_output.txt"""
import sys, math, time, json, pathlib
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_lib as rl

M = rl.Model(with_sigma=True, beta_cache=HERE / 'ref_beta_sigma.pkl', verbose=False)
M.setup_sectors()
C = M.C; inv = M.inv
K64 = 1 / (64 * math.pi ** 2)

def V1(phi, c, g, fam, mu=1.0):
    H = np.tensordot(c, inv.hess(phi), axes=1)
    ms = np.linalg.eigvalsh(H)
    mv = np.linalg.eigvalsh(C.mass2(phi, g))
    mf = []
    for cp in fam:
        MF = sum(cp[s] * M.fe.M(s, phi) for s in M.fnames)
        mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
    mf = np.array(mf)
    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]
        return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))
    return K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2))

def real_dir(z):
    e = np.zeros(C.n)
    for k in range(len(M.xi)):
        e[M.xi[k]] = np.sqrt(2) * z[k].real; e[M.yi[k]] = np.sqrt(2) * z[k].imag
    return e / np.linalg.norm(e)

def d2(fun, phi0, e, h):
    f0 = fun(phi0)
    def sd(hh):
        return (fun(phi0 + hh * e) - 2 * f0 + fun(phi0 - hh * e)) / hh ** 2
    a, b = sd(h), sd(2 * h)
    return (4 * a - b) / 3, a, b

def block2(fun, phi0, b1, b2, h):
    d11 = d2(fun, phi0, real_dir(b1), h)[0]; d22 = d2(fun, phi0, real_dir(b2), h)[0]
    pp = d2(fun, phi0, real_dir((b1 + b2) / np.sqrt(2)), h)[0]; pm = d2(fun, phi0, real_dir((b1 - b2) / np.sqrt(2)), h)[0]
    ip = d2(fun, phi0, real_dir((b1 + 1j * b2) / np.sqrt(2)), h)[0]; im = d2(fun, phi0, real_dir((b1 - 1j * b2) / np.sqrt(2)), h)[0]
    d12 = (pp - pm) / 2 + 1j * (im - ip) / 2
    return np.array([[d11, d12], [np.conj(d12), d22]])

# SU(2)_L weight basis inside a doublet sector: eigenvectors of one su(2)_L generator, weight +1/2
T3 = None
def l3_basis(Q):
    gvec = M.s2L[0] / np.linalg.norm(M.s2L[0])
    Tg = np.tensordot(gvec, C.t, axes=1)
    Txx = Tg[np.ix_(M.xi, M.xi)]; Tyx = Tg[np.ix_(M.yi, M.xi)]
    Qc = -1j * (Txx + 1j * Tyx)
    w, U = np.linalg.eigh(Q.conj().T @ Qc @ Q)
    B = Q @ U[:, w > 0]
    return B                                   # 2 complex vectors (weight +1/2): one with Phi support, one with Sigma

def phi_sigma_split(B):
    nP = C.nc['P']
    # rotate the 2-dim space so that b1 lies in Phi, b2 in Sigma
    Pp = np.zeros((64, 64)); Pp[:nP, :nP] = np.eye(nP)
    w, U = np.linalg.eigh(B.conj().T @ Pp @ B)
    b2 = B @ U[:, 0]; b1 = B @ U[:, 1]                # b1: Phi (eigenvalue 1), b2: Sigma (eigenvalue 0)
    return b1, b2, w

jobs = [(1e16, 0.6219327719, 0.5681, 'D', rl.fit_general(0.5, 0.5), 'F(0.5)'),
        (1e16, 0.6219327719, 0.5681, 'D', rl.fit_general(0.7, 0.7), 'F(0.7)'),
        (1e16, 1.0, 0.5681, 'S', rl.fit_general(0.7, 0.7), 'F(0.7)'),
        (1e16, 0.6219327719, 0.5681, 'D', rl.fit_general(0.0, 0.5), "F'(0.5)")]
res = []
t0 = time.time()
for Lb, lN, fm, pat, fit, lab in jobs:
    t1 = time.time()
    fam0 = [{'f': fm * rl.PATS[pat][i], 'y': (fit['y'] if i == 2 else 0.0), 's': (fit['s'] if i == 2 else 0.0)} for i in range(3)]
    su = M.run_up(fam0, Lb); sd = M.run_down(su, lN * M.cN, Lb); G = M.gw(sd, su, Lb)
    cs, g, fam = G['cs'], G['g'], G['fam']
    vr = G['v'] / G['mustar']                         # v in units of mu*
    phi0 = vr * M.nD5
    fun = lambda p: cs @ inv.val(p) + V1(p, cs, g, fam, 1.0)
    # tadpole check along n
    hr = 1e-3 * vr
    tad = (fun(phi0 + hr * M.nD5) - fun(phi0 - hr * M.nD5)) / (2 * hr)
    scale_tad = abs(V1(phi0, cs, g, fam)) / vr
    Mh, _, _ = M.herm_block(cs)
    kup = [k for k in M.secs if abs(k[1]) < 1e-6 and abs(k[0] - M.Yup) < 1e-6][0]
    kdn = [k for k in M.secs if abs(k[1]) < 1e-6 and abs(k[0] + M.Yup) < 1e-6][0]
    colkeys = [k for k in M.secs if abs(k[1]) > 1e-6]
    lowest = {k: np.linalg.eigh(M.secs[k].conj().T @ Mh @ M.secs[k]) for k in colkeys}
    kc = min(colkeys, key=lambda k: lowest[k][0][0])
    ucol = M.secs[kc] @ lowest[kc][1][:, 0]
    h = 0.02 * vr
    v1fun = lambda p: V1(p, cs, g, fam, 1.0)
    dcol, a1, a2 = d2(v1fun, phi0, real_dir(ucol), h)
    lam_col_tree = float(np.real(ucol.conj() @ Mh @ ucol))
    out = dict(label=lab, point=(Lb, lN, fm, pat), mustar=G['mustar'], v_over_mustar=vr, tadpole_rel=float(abs(tad) / scale_tad),
               col_sector=kc, lam_col_tree=lam_col_tree, dcol_over_v2=float(dcol / vr ** 2),
               dcol_h_2h=(float(a1 / vr ** 2), float(a2 / vr ** 2)))
    for nm, kk in (('up', kup), ('dn', kdn)):
        B = l3_basis(M.secs[kk])
        b1, b2, wsplit = phi_sigma_split(B)
        T2 = np.array([[b1.conj() @ Mh @ b1, b1.conj() @ Mh @ b2], [b2.conj() @ Mh @ b1, b2.conj() @ Mh @ b2]])
        D2 = block2(v1fun, phi0, b1, b2, h) / vr ** 2
        out[nm] = dict(tree=np.linalg.eigvalsh(T2).tolist(), one_loop=np.linalg.eigvalsh(T2 + D2).tolist(),
                       D=[[float(D2[0, 0].real), complex(D2[0, 1])], [None, float(D2[1, 1].real)]], split=wsplit.tolist())
    lt = min(out['up']['tree'][0], out['dn']['tree'][0]); l1 = min(out['up']['one_loop'][0], out['dn']['one_loop'][0])
    out['Delta_iv_tree'] = lam_col_tree - lt
    out['Delta_iv_one_loop'] = lam_col_tree + dcol / vr ** 2 - l1
    out['Delta_ii_tree'] = out['up']['tree'][0] - out['dn']['tree'][0]
    out['Delta_ii_one_loop'] = out['up']['one_loop'][0] - out['dn']['one_loop'][0]
    out['sec'] = round(time.time() - t1, 1)
    res.append(out)
    print(f"{lab} at ({fm},{pat}, lN {lN}): v/mu* {vr:.3f}; radial tadpole / scale {out['tadpole_rel']:.1e}; lightest coloured {kc}: "
          f"tree {lam_col_tree:.5f} + one-loop {dcol / vr ** 2:+.5f} (h, 2h: {a1 / vr ** 2:+.5f}, {a2 / vr ** 2:+.5f})", flush=True)
    for nm in ('up', 'dn'):
        print(f"   {nm}: tree eigenvalues {np.round(out[nm]['tree'], 5).tolist()}, with one loop {np.round(out[nm]['one_loop'], 5).tolist()}; "
              f"D (phi,phi) {out[nm]['D'][0][0]:+.5f} (sig,sig) {out[nm]['D'][1][1]:+.5f} (phi,sig) {out[nm]['D'][0][1]:.2e}", flush=True)
    print(f"   Delta_iv: tree {out['Delta_iv_tree']:+.5f} -> one-loop {out['Delta_iv_one_loop']:+.5f};  Delta_ii: tree "
          f"{out['Delta_ii_tree']:+.3e} -> one-loop {out['Delta_ii_one_loop']:+.3e}   ({out['sec']} s)", flush=True)
json.dump(res, open(HERE / 'ref_cw.json', 'w'), indent=1, default=lambda o: str(o))
print(f'done in {time.time() - t0:.0f} s')
