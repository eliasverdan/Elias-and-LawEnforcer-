"""a_iv.py -- EXPLORATORY (below the marker of REPORT_A; not part of the frozen M1-M5): how a declared (iv)-type term
interacts with the three-family light pair. Tree level, same machinery as a_run.py.
Add to the box a PS-invariant mass shift of the (15,2,2): Q = B + delta G15, G15(K) = Hilbert-Schmidt norm of the
su(4)-traceless colour part of K (on the colour singlets: its T15 component). Solve the generalised eigenproblem against
G on the neutral colour-singlet doublets and on the octet and |Y| = 7/6 leptoquark sectors, for delta / lam_max from
1e-8 to 1e2. Report: the two lowest neutral colour-singlet levels, their splitting, the top and bottom couplings of
each, and the lowest octet / leptoquark levels.
Expectation [I]: the light pair P_q (x) W' is 25 % (15,2,2) by K-norm, so delta lifts both members equally at first
order (no split); the split appears at second order through the admixture of 1_4 (x) W', whose top-coupled member
carries the nu_R coupling (Y_u - Y_nu) - i.e. the record's sign returns, suppressed by delta/lam_max.
"""
import sys
sys.dont_write_bytecode = True
import pathlib, json, math
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import a_lib as L

src = (HERE / 'a_run.py').read_text(encoding='utf-8')
defs = src.split('# ===================================================================================== M2 checks')[0]
ns = {'__file__': str(HERE / 'a_run.py'), '__name__': 'a_run_defs'}
exec(compile(defs, 'a_run_defs', 'exec'), ns)          # data, textures, F cases and helpers of a_run.py (no runs)
NF = 3
G_R = ns['G_R']
YT = ns['YT']
OUT = {}


def show(k, v):
    OUT[k] = v
    print(k, '=', v, flush=True)


def g15_form(Ks):
    """Gram matrix of the su(4)-traceless colour part: Re Tr(P15(K_i)^dag P15(K_j)), P15 removes the colour trace."""
    def p15(K):
        B = L.colour_blocks(K, NF).copy()
        tr = sum(B[c, c] for c in range(4)) / 4.0
        for c in range(4):
            B[c, c] = B[c, c] - tr
        return L.from_colour_blocks(B, NF)
    P = np.array([p15(k) for k in Ks]).reshape(len(Ks), -1)
    return np.real(P.conj() @ P.T)


def tb(K):
    up = 2 * G_R * ns['blocks_of'](K)[0]
    dn = 2 * G_R * ns['blocks_of'](K)[1]
    dmass = ns['VCKM'].conj().T @ dn @ ns['VCKM']
    return float(abs(up[2, 2])), float(abs(dmass[2, 2]))


Yu0, Yd0, Ye0 = ns['Yu0'], ns['Yd0'], ns['Ye0']
F = ns['FS'][0][1]
cases = [(t, y) for t, y in ns['TEX'] if t in ('T0 (Y_nu = Y_u)', 'r = 0.3', 'Y_nu random ~ Y_e #1', 'Y_nu = 0')]
res = {}
for tname, Ynu in cases:
    ts = ns['TextureSpace'](Yu0, Yd0, Ynu, Ye0)
    G, B, _ = L.quad_form_closed(ts.Vcs0, NF, F, 0.1, 'heat', 'exact')
    Gall, Ball, _ = L.quad_form_closed(ts.Vcs, NF, F, 0.1, 'heat', 'exact')
    lmax = float(L.gen_eig(Ball, Gall)[0].max())
    G15 = g15_form(ts.Vcs0)
    Go, Bo, _ = L.quad_form_closed(ts.Voc, NF, F, 0.1, 'heat', 'exact')
    Go15 = g15_form(ts.Voc)
    Gq, Bq, _ = L.quad_form_closed(ts.Vlq7, NF, F, 0.1, 'heat', 'exact')
    Gq15 = g15_form(ts.Vlq7)
    rows = []
    for d in (0.0, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0):
        delta = d * lmax
        lam, Z = L.gen_eig(B + delta * G15, G)
        # neutral colour-singlet levels come in real pairs (hypercharge phase): take the pairs
        lev = lam / lmax
        v1 = np.tensordot(Z[:, 0], ts.Vcs0, axes=1)
        v2 = np.tensordot(Z[:, 2], ts.Vcs0, axes=1)
        t1, b1 = tb(v1)
        t2, b2 = tb(v2)
        lo = L.gen_eig(Bo + delta * Go15, Go)[0].min() / lmax
        lq = L.gen_eig(Bq + delta * Gq15, Gq)[0].min() / lmax
        # the top-coupled state: the eigenvector with the largest |y_tt| among the levels that are not degenerate
        # with the lowest (to avoid arbitrary bases at delta = 0), and its level
        tops = []
        for j in range(Z.shape[1]):
            kj = np.tensordot(Z[:, j], ts.Vcs0, axes=1)
            tops.append(tb(kj)[0])
        jt = int(np.argmax(tops))
        rows.append(dict(delta_over_lammax=d, levels_over_lammax=[float('%.6g' % x) for x in lev],
                         top_state_level_over_lammax=float('%.6g' % lev[jt]), top_state_y_tt=round(tops[jt], 6),
                         split_lowest_pair_over_lammax=float('%.4g' % (lev[2] - lev[0])),
                         lowest=dict(y_tt=round(t1, 6), y_bb=round(b1, 6)),
                         second=dict(y_tt=round(t2, 6), y_bb=round(b2, 6)),
                         octet_lowest_over_lammax=float('%.6g' % lo), lq76_lowest_over_lammax=float('%.6g' % lq)))
    res[tname] = rows
    show('(iv)-deformation ' + tname, rows)
(HERE / 'a_iv.json').write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
print('DONE')
