"""Referee job 4.6 (N4): (iv) at C1 with own code. Coloured block = every real coordinate of Sigma except the eight
of the colour-singlet doublets (112 coordinates), taken directly from the coordinate layout (no sector bases); light =
lowest state on the eight neutral coordinates; one-loop parts = second derivatives of the full one-loop potential
(all scalars, vectors, fermions; MS-bar, Landau gauge, mu = mu_e) along the two eigenvectors at v n_D5."""
import importlib, math
import ref_lib as RL_
importlib.reload(RL_)

d = RL_.stored(1, 1); fb = d['final_boundary']; fin = d['final']
st = RL_.my_setting(d['f_in'])
c0 = RL_.boundary(R, fb)
out = {}
try:
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    gw = r['gw']; ce = np.asarray(gw['c_e']); S = R.S; C = S.C; n = S.nD5; B = S.M.B
    Vpp = np.tensordot(ce, S.H_D5, axes=1); Vpp = 0.5 * (Vpp + Vpp.T)
    oS = C.off['S']
    sing = set([oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)])
    col = [i for i in range(oS, oS + 120) if i not in sing]
    wc, Uc = np.linalg.eigh(Vpp[np.ix_(col, col)])
    ecol = np.zeros(C.n); ecol[col] = Uc[:, 0]
    # is the coloured block decoupled from the rest at D5 (so that its restricted spectrum is a spectrum)?
    rest = [i for i in range(C.n) if i not in set(col)]
    cross = float(np.abs(Vpp[np.ix_(col, rest)]).max())
    ol = RL_.own_light(R, ce)
    elight = np.zeros(C.n); elight[ol['idx']] = ol['U8'][:, 0]
    lam_col, lam_light = float(wc[0]), float(ol['w8'][0])
    gg = {0: gw['g']['4'], 1: gw['g']['L'], 2: gw['g']['R']}
    v = gw['v']; mu = gw['mu_e']

    def V1(phi):
        Hs = np.tensordot(ce, np.array(B.hess(phi)), axes=1); ms = np.linalg.eigvalsh(0.5 * (Hs + Hs.T))
        mv = np.linalg.eigvalsh(C.mass2(phi, gg))
        mf = []
        for cp in gw['fam']:
            MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)

        def part(m2, cst, mult):
            m2 = np.asarray(m2); m2 = m2[np.abs(m2) > 1e-30 * v * v]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))
        return RL_.K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2))

    def d2(e, h):
        f0 = V1(v * n)
        sd = lambda hh: (V1(v * (n + hh * e)) - 2 * f0 + V1(v * (n - hh * e))) / hh ** 2
        return (4 * sd(h) - sd(2 * h)) / 3 / v ** 4, sd(h) / v ** 4
    dcol, dcol_h = d2(ecol, 0.02)
    dlight, dlight_h = d2(elight, 0.02)
    iv_tree = lam_col - lam_light
    iv_cw = (lam_col + dcol) - (lam_light + dlight)
    log(f"own (iv): coloured block decoupling {cross:.2e}; lam_col {lam_col:.8f} (next {wc[1]:.8f}) lam_light {lam_light:.8f} "
        f"tree {iv_tree:+.6f}; CW parts col {dcol:+.6f} (h only {dcol_h:+.6f}) light {dlight:+.6f} ({dlight_h:+.6f}); "
        f"(iv) with CW {iv_cw:+.6f}")
    log(f"stored: lam_col_full {fin['iv_full']['lam_col_full']:.8f} tree {fin['iv_full']['tree']:+.6f} dcol "
        f"{fin['iv_full']['dcol']:+.6f} dlight {fin['base']['iv']['dlight']:+.6f} CW {fin['iv_full']['CW']:+.6f}")
    out = dict(cross=cross, lam_col=lam_col, lam_light=lam_light, tree=iv_tree, dcol=dcol, dlight=dlight, CW=iv_cw,
               stored=dict(fin['iv_full']), col_low=wc[:6].tolist())
finally:
    RL_.restore()
RL_.dump(OUT / f'j046_iv_c1_run{RUN}.json', out)
