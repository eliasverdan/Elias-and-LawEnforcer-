"""Test GL-H decisive run (protocol ../working/GLH_PROTOCOL.txt; asserts the frozen prefix hash).
Usage: python glh_run.py k m   -> glh_run_w<k>.jsonl (configurations j with j % m == k)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glh_lib as L
FROZEN = open(HERE.parent / 'working' / 'GLH_FREEZE_WITNESS.txt').read().split('sha256 ')[1].split()[0]
assert L.proto_hash(HERE.parent / 'working' / 'GLH_PROTOCOL.txt') == FROZEN, 'protocol prefix changed'
gr = L.gr
K_, M_ = int(sys.argv[1]), int(sys.argv[2])
H = L.GLH('sigma'); S = H.S; C = H.C

POINTS = [(1e15, 0.3, 0.4, 'D'), (1.5e15, 0.3, 0.4, 'D'), (1.5e15, 0.3, 0.5681, 'D'), (1.5e15, 1.0, 0.4, 'D'),
          (1.5e15, 1.0, 0.5681, 'D'), (1.5e15, 3.0, 0.4, 'D'), (2e15, 1.0, 0.5681, 'D'), (2e15, 3.0, 0.4, 'D'),
          (2e15, 3.0, 0.5681, 'D')]
CONFIGS = [(p, rho, sb) for p in POINTS for rho in (0.3, 1.0) for sb in (0.5, 1.0)]
MODELS = [('P', None), ('G', 1.5), ('G', 3.0)]
FLAT = {}

def V1_full(phi, c, g, fam, mu):
    Hs = np.tensordot(c, np.array(S.M.B.hess(phi)), axes=1); ms = np.linalg.eigvalsh(Hs)
    mv = np.linalg.eigvalsh(C.mass2(phi, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); mf += list(np.linalg.svd(MF, compute_uv=False)**2)
    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]; return mult * np.sum(m2**2 * (np.log(np.abs(m2) / mu**2) - cst))
    return L.K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(np.array(mf), 1.5, -2))

def d2(fun, phi0, e, h):
    f0 = fun(phi0)
    sd_ = lambda hh: (fun(phi0 + hh * e) - 2 * f0 + fun(phi0 - hh * e)) / hh**2
    a, b = sd_(h), sd_(2 * h)
    return (4 * a - b) / 3

def iv_at(cs, g, fam, G, E_M4_offdiag, r):
    Mh, _ = H.Mh(cs)
    bl = H.blocks(cs)
    M4 = np.block([[bl['Mu'], E_M4_offdiag], [E_M4_offdiag.conj().T, bl['Md']]])
    w4, U4 = np.linalg.eigh(M4)
    col = {}
    for nm in ('LQ1_a0', 'LQ1_a1', 'LQ2_a0', 'LQ2_a1', 'oct_a0', 'oct_a1'):
        Q = S.sec[nm]; w, U = np.linalg.eigh(Q.conj().T @ Mh @ Q); col[nm] = (float(w[0]), Q @ U[:, 0])
    kc = min(col, key=lambda k: col[k][0]); lam_col, ucol = col[kc]
    lam_light = float(w4[0])
    vr = G['v'] / G['mustar']; phi0 = vr * H.n; hh = 0.02 * vr
    fun = lambda p: V1_full(p, cs, g, fam, 1.0)
    dcol = d2(fun, phi0, H.zdir(ucol), hh) / vr**2
    # light state at mu*: lowest eigenvector of M4(mu*) mapped to its real direction
    rl = H.real_dir(U4[:, 0])
    dl = d2(fun, phi0, rl, hh) / vr**2
    return dict(lam_col=lam_col, col_sector=kc, lam_light=lam_light, M4_eig=w4.tolist(), Delta_iv_tree=lam_col - lam_light,
                dcol=dcol, dlight=dl, Delta_iv_CW=(lam_col + dcol) - (lam_light + dl),
                light_overlap_with_mR_h=float(abs(U4[:, 0].conj() @ (r if r is not None else U4[:, 0]))))

def solve(cfg, model):
    (Lb, lN, fm, pat), rho, sb = cfg; lP = rho * lN; kind, tanb = model
    F = gr.fit_F(0.5); y, s = F['y'], F['s']
    rec = dict(Lb=Lb, lambdaN=lN, fmax=fm, pattern=pat, lP=lP, rho=rho, s_b=sb, model=kind, tanb_fixed=tanb, iters=[])
    conv = False; fit = None
    for it in range(8):
        info, su, sd, G = H.run(Lb, lN, lP, sb, fm, pat, y, s)
        if not info['admissible']:
            rec['iters'].append(dict(y=y, s=s, admissible=False, maxcoupling=info['maxcoupling'])); rec['fail'] = 'S4'
            return rec
        cR = sd.sol(math.log(gr.MR)); bl = H.blocks(cR)
        fit = H.fit_primary(bl['u0'], bl['d0']) if kind == 'P' else H.fit_variant(bl['u0'], tanb)
        it_rec = dict(y=y, s=s, u0=bl['u0'].real.tolist(), d0=bl['d0'].real.tolist(), wu=bl['wu'].tolist(), wd=bl['wd'].tolist(),
                      imag=bl['imag'])
        if fit is None:
            rec['iters'].append(it_rec); rec['fail'] = 'S3-nofit'; return rec
        it_rec.update(new_y=fit['y'], new_s=fit['s'], tanb=fit['tanb'])
        rec['iters'].append(it_rec)
        if abs(fit['y'] - y) + abs(fit['s'] - s) < 1e-5:
            conv = True; break
        y, s = fit['y'], fit['s']
        if max(abs(y), abs(s)) > math.sqrt(4 * math.pi):
            rec['fail'] = 'S4'; return rec
    if not conv:
        rec['fail'] = 'S3-noconv'; return rec
    LS = H.light_state(bl['Mu'], bl['Md'], bl['u0'], fit['d'], fit['beta'])
    rec.update(y=y, s=s, beta=fit['beta'], tanb=fit['tanb'], d=fit['d'].tolist(), lam_h=LS['lam'], Enorm=LS['Enorm'],
               M4_eig=LS['eig'], h_lowest=LS['lowest'], ls_resid=LS['resid'])
    S1, S2 = LS['lowest'], LS['Enorm'] <= 0.01
    rec['S1'], rec['S2'] = S1, S2
    rec['self_consistent'] = bool(S1 and S2)
    # GW / band (at the self-consistent (y, s): the last run)
    rec['GW'] = None if G is None else dict(mustar=G['mustar'], B=G['B'], v=G.get('v'), MWR=G.get('MWR'))
    gw_ok = G is not None and G['B'] > 0 and 'MWR' in G
    rec['band'] = bool(gw_ok and gr.BAND[0] <= G['MWR'] <= gr.BAND[1])
    if not rec['self_consistent']:
        rec['fail'] = 'S1' if not S1 else 'S2'
        return rec
    h = LS['h']; r = H.real_dir(h)
    # ORDER
    if gw_ok:
        ts = np.linspace(math.log(G['mustar']), math.log(Lb), 40)
        Lh_min = min(float(sd.sol(t) @ S.M.B.val(r)) for t in ts)
        key = cfg
        if key not in FLAT:
            ff, _ = gr.flat_first(S, G['cs'], nrand=6); FLAT[key] = dict(minV=ff['minV'], isD5=ff['isD5'], model=model)
        ff = FLAT[key]; rec['multistart_from'] = ff['model']
        rec['ORDER'] = dict(Lh_min=Lh_min, minV=ff['minV'], isD5=ff['isD5'],
                            ok=bool(ff['isD5'] and ff['minV'] >= -1e-9 and Lh_min > 0))
    else:
        rec['ORDER'] = None
    # matching at m_R
    (lD, K, Lh), pres = H.plane(cR, r)
    g, fam = S.unpack(su.sol(math.log(gr.MR)))
    out = dict(Lam_h=Lh, K=K, lam_D5=lD, plane_res=pres)
    if gw_ok:
        out['two_field'] = 4 * (Lh - K * K / (4 * G['B']))
        out['dl_mf'], out['mf_heavy_min'], out['J_radial'] = H.tree_multifield(cR, r, LS['lam'])
        V1, hmin = H.V1_heavy_fn(cR, g, fam, G['v'], r, LS['lam'], gr.MR)
        a4, sp = L.GLH.quartic_coef(V1, G['v'])
        out['dl_1loop'] = 4 * a4; out['dl_1loop_spread'] = 4 * sp; out['heavy_min'] = hmin
        lam = out['two_field'] + out['dl_mf'] + out['dl_1loop']
        out['lam_mR'] = lam
        Mh, lMt = L.Mh_of(lam)
        out['Mh'] = Mh; out['lam_Mt'] = lMt
        out['Mh_two_field_only'] = L.Mh_of(out['two_field'])[0]
        out['Mh_tree_only'] = L.Mh_of(out['two_field'] + out['dl_mf'])[0]
        if Mh is not None:
            out['stability'] = L.stability(lMt)
        rec['match'] = out
        # (iv) at mu*
        cs = G['cs']; gs, fams = S.unpack(su.sol(math.log(G['mustar'])))
        E = LS['M4'][:2, 2:]
        rec['iv'] = iv_at(cs, gs, fams, G, E, h)
    ev = rec.get('match', {})
    st = ev.get('stability')
    rec['admissible'] = bool(rec['self_consistent'] and rec['ORDER'] and rec['ORDER']['ok'] and rec['band'] and
                             ev.get('Mh') is not None and st is not None and (st['stable'] or st['long_lived']))
    return rec

fout = open(HERE / f'glh_run_w{K_}.jsonl', 'a', encoding='utf-8')
T0 = time.time()
for j, cfg in enumerate(CONFIGS):
    if j % M_ != K_:
        continue
    for model in MODELS:
        t1 = time.time()
        try:
            rec = solve(cfg, model)
        except Exception as ex:      # recorded, not hidden
            rec = dict(cfg=str(cfg), model=model, error=repr(ex))
        rec['j'] = j; rec['sec'] = round(time.time() - t1, 1)
        fout.write(json.dumps(L.clean(rec)) + '\n'); fout.flush()
        m = rec.get('match', {}); iv = rec.get('iv', {})
        print(f"j {j} {cfg} {model}: fail {rec.get('fail')} SC {rec.get('self_consistent')} y {rec.get('y', float('nan')):.4f} "
              f"s {rec.get('s', float('nan')):.4f} tanb {rec.get('tanb', float('nan')):.3f} |E| {rec.get('Enorm', float('nan')):.2e} "
              f"band {rec.get('band')} ORDER {(rec.get('ORDER') or {}).get('ok')} lam_mR {m.get('lam_mR', float('nan')):+.5f} "
              f"Mh {m.get('Mh')} Div_CW {iv.get('Delta_iv_CW', float('nan')):+.5f} adm {rec.get('admissible')} ({rec['sec']} s)", flush=True)
print(f'done {time.time() - T0:.0f} s')
