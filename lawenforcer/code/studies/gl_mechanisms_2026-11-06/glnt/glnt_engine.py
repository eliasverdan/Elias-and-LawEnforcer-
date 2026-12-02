"""glnt_engine.py -- Test GL-NT: the H3 evaluator (non-thermal producer N_p from inflaton decay at T_RH), built on the
record's engine (bau_common: stage solver, decoherent sequential scheme, overlap envelope, DL2, HIERARCHICAL).

H3 at one exact point, producer p and reheating temperature T_RH (protocol s.4.3):
- THERMAL part = the record's H2 machinery with T_RH in place of 1e12 GeV: T_starts = (T_RH,), T_c = T_RH, zero initial
  abundance; staged iff M_i/T_RH <= 30; the record's regimes (by mass, bands), M_Delta bracket (the frame's), phantom
  and flavour-coupling switches, overlap envelope and heavier-state rule, tail rule (z_start > 3 or M_i > TAIL_M).
  The loop is the record's exact_from_mhat loop with every configuration kept (bit-identical calls).
- NON-THERMAL part: N_p is created at T_RH with abundance BR x N1, N1 = (3/2)(T_RH/m_phi)/Y1 (engine units).  It is the
  solution of the producer's own stage with Delta(z_p) = 1 and no source (stage_multi_g), z_p = M_p/T_RH, when
  z_p <= 30 (its decays and its own inverse-decay washout); for z_p > 30 the decay is instantaneous and unwashed
  (kappa = 1).  Its production regime is the record's band rule applied to T_RH; the asymmetry then passes, in time
  order, through every other staged state's washout (t = 1: it exists before their washout starts), each in its
  record regime or, if that is less decohered, in the producer's (decoherence is irreversible).  Linear in BR.
- Bracket: per (M_Delta, phantom, coupling): lo = min over thermal regime assignments of the thermal lo + BR N1 x
  min over non-thermal assignments of the unit response (hi: max, max); R_lo(BR) = min over configurations, etc.
  The non-thermal part counts as core (primary; reading 'nt_tail' counts it as tail when M_p > M_WR/3).
- Central configuration at BR (T_c = T_RH, regimes by mass for the thermal run, regime_of(T_RH) for the non-thermal
  production, M_Delta central, options OFF): contributions (the producer's includes BR N1 x its non-thermal response),
  washout sensitivities, RELEVANT, producing, HIERARCHICAL (the record's rule; the producer is checked whether staged
  or not), the Delta L = 2 integrals (the record's formula with T_c = T_RH) and the factor exp(-I) on R_lo, R_core_lo.
- BR_req: the smallest BR in [0, 1] with R_lo(BR) >= R_thr (DL2 factor applied, as the record's R_lo); BR_adm: the
  smallest BR in [0, 1] at which the point is admitted (R_lo >= R_thr, R_core_lo >= R_thr/2, not DL2, HIERARCHICAL,
  Delta <= 10, PROMPT).  Grid [0] + logspace(-8, 0, 161), then 50 bisection steps at the first passing grid point.
"""
import math
import itertools
import numpy as np

import glnt_lib as L

B, S = L.B, L.S
ORDER = {'U': 0, '2F': 1, '3F': 2}
BR_GRID = np.concatenate([[0.0], np.logspace(-8.0, 0.0, 161)])
N_BISECT = 50
PROMPT_MIN = 1.0                 # validity: K_p z_p^2 >= 1 (Gamma_N >= H(T_RH): the producer decays at once)


# ======================================================================================================================
# stage solver with a general initial excess and a source switch (copy of bau_common.stage_multi; two lines differ)
# ======================================================================================================================
def stage_multi_g(Ki, z0, y00, src_on, zend, P0u=(), blocks=()):
    """bau_common.stage_multi with Delta(z0) = y00 and the source z^2 K1/2 multiplied by src_on (0 or 1).
    y00 = -N_eq(z0), src_on = 1 is the record's zero-initial stage; y00 = 1, src_on = 0 is the unit non-thermal excess."""
    P0u = np.asarray(P0u, float)
    nu = len(P0u)
    blk = [(np.asarray(p, float), np.asarray(C, float)) for p, C in blocks]
    Ms = [np.diag(p) @ C for p, C in blk]
    ns = [len(p) for p, _ in blk]
    nb = sum(n * n for n in ns)
    ntot = 1 + 2 * nu + 2 * nb
    Kw = Ki * B.omega(z0, zend)
    if z0 >= zend or Ki <= 0:
        z = np.zeros(nu)
        zc = [np.zeros((n, n)) for n in ns]
        return dict(kap=z, kap_p=z.copy(), kap_n=z.copy(), Kc=zc, Kc_p=[m.copy() for m in zc],
                    Kc_n=[m.copy() for m in zc], Kw=Kw)
    eyes = [np.eye(n).ravel() for n in ns]
    krons = [np.kron(Mb, np.eye(n)) for Mb, n in zip(Ms, ns)]
    iu_p, iu_n = slice(1, 1 + nu), slice(1 + nu, 1 + 2 * nu)
    so = float(src_on)

    def rhs(z, y):
        D, W, src = B._coef(z, Ki)
        out = np.empty_like(y)
        out[0] = -D * y[0] + so * src
        dd = D * y[0]
        dp, dn = max(dd, 0.0), min(dd, 0.0)
        out[iu_p] = dp - P0u * W * y[iu_p]
        out[iu_n] = dn - P0u * W * y[iu_n]
        k = 1 + 2 * nu
        for n, kr, e in zip(ns, krons, eyes):
            out[k:k + n * n] = dp * e - W * (kr @ y[k:k + n * n])
            out[k + n * n:k + 2 * n * n] = dn * e - W * (kr @ y[k + n * n:k + 2 * n * n])
            k += 2 * n * n
        return out

    def jac(z, y):
        D, W, _ = B._coef(z, Ki)
        J = np.zeros((ntot, ntot))
        J[0, 0] = -D
        pos = y[0] >= 0
        J[iu_p, 0] = D if pos else 0.0
        J[iu_n, 0] = 0.0 if pos else D
        J[np.arange(1, 1 + 2 * nu), np.arange(1, 1 + 2 * nu)] = -np.concatenate([P0u, P0u]) * W
        k = 1 + 2 * nu
        for n, kr, e in zip(ns, krons, eyes):
            J[k:k + n * n, 0] = D * e if pos else 0.0
            J[k + n * n:k + 2 * n * n, 0] = 0.0 if pos else D * e
            J[k:k + n * n, k:k + n * n] = -W * kr
            J[k + n * n:k + 2 * n * n, k + n * n:k + 2 * n * n] = -W * kr
            k += 2 * n * n
        return J

    y0 = np.zeros(ntot)
    y0[0] = float(y00)
    sol = B.solve_ivp(rhs, (z0, zend), y0, method='Radau', jac=jac, rtol=1e-8, atol=1e-16)
    if not sol.success:
        raise RuntimeError('stage ODE (general) failed (K_i %.6e, z0 %.6e, y00 %.3e): %s' % (Ki, z0, y00, sol.message))
    yf = sol.y[:, -1]
    kp, kn = yf[iu_p], yf[iu_n]
    k = 1 + 2 * nu
    Kc, Kcp, Kcn = [], [], []
    for n in ns:
        a = yf[k:k + n * n].reshape(n, n)
        b = yf[k + n * n:k + 2 * n * n].reshape(n, n)
        Kcp.append(a)
        Kcn.append(b)
        Kc.append(a + b)
        k += 2 * n * n
    return dict(kap=kp + kn, kap_p=kp, kap_n=kn, Kc=Kc, Kc_p=Kcp, Kc_n=Kcn, Kw=Kw)


def stage_solutions_g(K, i, r, z0, zend, y00, src_on):
    """bau_common.stage_solutions with stage_multi_g (same fields, same flavour bookkeeping)."""
    Ka = K[i]
    Ki = float(Ka.sum())
    if Ki <= 0:
        return None
    if r == 'U':
        s = stage_multi_g(Ki, z0, y00, src_on, zend, P0u=[1.0, 0.5])
        out = dict(wU=math.exp(-s['Kw']))
        for suf, key in (('', 'kap'), ('_p', 'kap_p'), ('_n', 'kap_n')):
            out['kU' + suf], out['kUph' + suf] = float(s[key][0]), float(s[key][1])
        return out
    if r == '2F':
        Kt, Kp = float(Ka[2]), float(Ka[0] + Ka[1])
        s = stage_multi_g(Ki, z0, y00, src_on, zend, P0u=[Kt / Ki, Kp / Ki, 0.5 * Kp / Ki],
                          blocks=[(np.array([Kp / Ki, Kt / Ki]), B.C2)])
        om = s['Kw'] / Ki
        G2 = -om * np.diag([Kp, Kt]) @ B.C2
        out = dict(w2=(math.exp(-Kt * om), math.exp(-Kp * om)), W2c=B.expm(G2), G2c=G2)
        for suf, key, kc in (('', 'kap', 'Kc'), ('_p', 'kap_p', 'Kc_p'), ('_n', 'kap_n', 'Kc_n')):
            out['k2' + suf] = (float(s[key][0]), float(s[key][1]))
            out['k2ph' + suf] = float(s[key][2])
            out['K2c' + suf] = s[kc][0]
        return out
    s = stage_multi_g(Ki, z0, y00, src_on, zend, P0u=Ka / Ki, blocks=[(Ka / Ki, B.C3)])
    om = s['Kw'] / Ki
    G3 = -om * np.diag(Ka) @ B.C3
    out = dict(w3=np.exp(-Ka * om), W3c=B.expm(G3), G3c=G3)
    for suf, key, kc in (('', 'kap', 'Kc'), ('_p', 'kap_p', 'Kc_p'), ('_n', 'kap_n', 'Kc_n')):
        out['k3' + suf] = np.array(s[key])
        out['K3c' + suf] = s[kc][0]
    return out


def unit_nt_solution(r):
    """Instantaneous, unwashed decay of a unit non-thermal excess (producer not staged, z_p > 30): every kappa 1, the
    coupled responses the identity, no washout of anything."""
    if r == 'U':
        return dict(wU=1.0, kU=1.0, kUph=1.0, kU_p=1.0, kUph_p=1.0, kU_n=0.0, kUph_n=0.0)
    if r == '2F':
        I2 = np.eye(2)
        return dict(w2=(1.0, 1.0), W2c=I2.copy(), G2c=np.zeros((2, 2)), k2=(1.0, 1.0), k2_p=(1.0, 1.0),
                    k2_n=(0.0, 0.0), k2ph=1.0, k2ph_p=1.0, k2ph_n=0.0, K2c=I2.copy(), K2c_p=I2.copy(),
                    K2c_n=np.zeros((2, 2)))
    I3 = np.eye(3)
    return dict(w3=np.ones(3), W3c=I3.copy(), G3c=np.zeros((3, 3)), k3=np.ones(3), k3_p=np.ones(3), k3_n=np.zeros(3),
                K3c=I3.copy(), K3c_p=I3.copy(), K3c_n=np.zeros((3, 3)))


def more_decohered(r, r0):
    return r if ORDER[r] >= ORDER[r0] else r0


# ======================================================================================================================
# the point: reconstruction and heavy basis (once), as bau_common.exact_from_mhat
# ======================================================================================================================
def prepare(mh, V, Dd, spec, bits, typeII=True, apply_cap=True):
    G, ok, vt, cm = B.reconstruct_mp(mh, V, Dd, spec, B.IN['w'], bits)
    P = dict(bits=list(bits), exists=bool(ok), vt=vt, c_k=list(cm), Delta=float(max(cm)), typeII=typeII)
    if not ok:
        P['accepted'] = False
        return P
    M, mDp, Gd = B.heavy_basis_mp(G, V, Dd, B.IN['w'])
    P.update(accepted=bool(M[2] <= B.IN['cap']) if apply_cap else True, M=M, mDp=mDp, Gd=Gd,
             f_top=float(M[2] / B.IN['w']))
    h = mDp / B.V_EW
    K = B.K_batch(mDp[None], M[None])[0]
    mII = vt * Gd.conj() if typeII else None
    e1, e2 = B.eps_parts(h[None], M[None], None if mII is None else mII[None])
    e1, e2 = e1[0], e2[0]
    dil = B.gauge_dilution(h[None], M[None])[0]
    MDs = B.M_DELTA if typeII else (None,)
    eps_by = {MD: B.eps_total(e1[None], e2[None], M[None], dil[None], MD)[0] for MD in MDs}
    MDc = B.IN['mR'] if typeII else None
    tot = eps_by[MDc]
    eI_c = dil[:, None] * e1
    P.update(h=h, K=K, mII=mII, e1=e1, e2=e2, dil=dil, MDs=tuple(MDs), MDc=MDc, eps_by=eps_by,
             eps_cancel_count=int(np.sum(np.abs(eI_c) + np.abs(tot - eI_c) > 1e6 * np.abs(tot) + 1e-300)))
    return P


def prepare_from_record(e):
    """prepare() at a recorded physical point (fixed vt route: the vt stored in e, at the CURRENT frame)."""
    mh, V, U, m = GL_light(e)
    vt = e['sgn'] * e['avt'] if ('sgn' in e and 'avt' in e) else float(np.real(complex(e['vt'])))
    bits = tuple(e['bits']) if 'bits' in e else L.GL.bits_of(e['cls'])
    return prepare(mh, V, B.IN['MD'], ('fixed', vt), bits)


def GL_light(e):
    return L.GL.light_inputs(e)


# ======================================================================================================================
# the thermal part: the record's exact_from_mhat loop with every configuration kept
# ======================================================================================================================
def thermal_part(P, T_RH, options=True, bands=True):
    M, K, h = P['M'], P['K'], P['h']
    hist = dict(T_starts=(T_RH,), T_c=T_RH, init='zero')
    T_c = hist['T_c']
    tail = {i for i in range(3) if M[i] / T_c > B.TAIL_Z or M[i] > B.TAIL_M}
    T_list = hist['T_starts'] if options else (T_c,)
    sol_cache = {}

    def sols_for(T, staged):
        sols = {}
        for i in staged:
            z0 = max(1e-4, M[i] / T)
            ze = B.z_end_of(float(K[i].sum()), M[i])
            for r in (B.regime_options(M[i], K[i].sum()) if bands else [B.regime_of(M[i])]):
                key = (i, r, 'c') if all(M[i] / Tx < 0.01 for Tx in hist['T_starts']) else (i, r, T)
                if key not in sol_cache:
                    zz = max(1e-4, M[i] / T_c) if key[2] == 'c' else z0
                    sol_cache[key] = B.stage_solutions(K, i, r, zz, hist['init'], ze)
                sols[(i, r)] = sol_cache[key]
        return sols

    configs = []
    env_dev, env_fb, n_heavy = 0.0, 0, 0
    zero_init = True
    staged = None
    sols = None
    for T in T_list:
        staged = B.staged_of(M, T)
        sols = sols_for(T, staged)
        combos = B.assignments(M, K, staged, bands)
        for regs in combos:
            for MD in (P['MDs'] if options else (P['MDc'],)):
                eps = P['eps_by'][MD]
                for ph in ((False, True) if options else (False,)):
                    for co in ((False, True) if options else (False,)):
                        lo = hi = clo = chi = nsum = csum = 0.0
                        for i in staged:
                            sq = B.scheme_run(h, K, eps, staged, regs, sols, ph, co, prod_on={i})
                            if any(M[j] < M[i] for j in staged) or (zero_init and any(M[j] > M[i] for j in staged)):
                                a, b, nfb, dv, nh = B.stage_envelope(h, K, eps, staged, regs, sols, ph, co, i, M,
                                                                     zero_init)
                                a, b = min(a, sq), max(b, sq)
                                env_fb += nfb
                                env_dev = max(env_dev, dv)
                                n_heavy += nh
                            else:
                                a = b = sq
                            nsum += sq
                            lo += a
                            hi += b
                            if i not in tail:
                                clo += a
                                chi += b
                                csum += sq
                        configs.append(dict(regs=dict(regs), MD=MD, ph=ph, co=co, lo=lo, hi=hi, clo=clo, chi=chi,
                                            nsum=nsum, csum=csum))
    # central configuration (as the record): staged at T_c, regimes by mass, M_Delta central, options OFF
    staged_c = B.staged_of(M, T_c)
    sols_c = sols_for(T_c, staged_c)
    regs_c = {i: B.regime_of(M[i]) for i in staged_c}
    eps_c = P['eps_by'][P['MDc']]
    Nc = B.scheme_run(h, K, eps_c, staged_c, regs_c, sols_c)
    contrib = {i: B.scheme_run(h, K, eps_c, staged_c, regs_c, sols_c, prod_on={i}) for i in staged_c}
    nowash = {i: B.scheme_run(h, K, eps_c, staged_c, regs_c, sols_c, nowash={i}) for i in staged_c}
    return dict(T_RH=T_RH, tail=tail, staged=list(staged), sols=sols, sol_cache=sol_cache, configs=configs,
                env_dev=env_dev, env_fb=env_fb, n_heavy=n_heavy, staged_c=list(staged_c), sols_c=sols_c,
                regs_c=regs_c, Nc=Nc, contrib=contrib, nowash=nowash)


# ======================================================================================================================
# the non-thermal part
# ======================================================================================================================
def nt_part(P, T_RH, p, th, options=True, bands=True):
    M, K, h = P['M'], P['K'], P['h']
    z_p = M[p] / T_RH
    p_staged = bool(M[p] / T_RH <= B.ZMAX_STAGE)
    Kp = float(K[p].sum())
    ze_p = B.z_end_of(Kp, M[p])
    staged = th['staged']
    others = [j for j in staged if j != p]                 # decreasing mass (staged_of order)
    r_opts = B.regime_options(T_RH, Kp) if bands else [B.regime_of(T_RH)]
    sol_nt = {}
    for r in set(r_opts) | {B.regime_of(T_RH)}:
        sol_nt[r] = stage_solutions_g(K, p, r, max(1e-4, z_p), ze_p, 1.0, 0.0) if p_staged else unit_nt_solution(r)
    extra = {}

    def sol_other(j, r):
        if (j, r) in th['sols']:
            return th['sols'][(j, r)]
        if (j, r) not in extra:
            extra[(j, r)] = B.stage_solutions(K, j, r, max(1e-4, M[j] / T_RH), 'zero', B.z_end_of(float(K[j].sum()),
                                                                                                     M[j]))
        return extra[(j, r)]

    combos = []
    seen = set()
    base = B.assignments(M, K, others, bands) if others else [dict()]
    for r_nt in r_opts:
        for regs_o in base:
            regs = {p: r_nt}
            for j in others:
                regs[j] = more_decohered(regs_o[j], r_nt)
            key = tuple(sorted(regs.items()))
            if key in seen:
                continue
            seen.add(key)
            combos.append(regs)
    seq = [p] + others
    resp = []
    for regs in combos:
        sols = {(p, regs[p]): sol_nt[regs[p]]}
        for j in others:
            sols[(j, regs[j])] = sol_other(j, regs[j])
        for MD in (P['MDs'] if options else (P['MDc'],)):
            eps = P['eps_by'][MD]
            for ph in ((False, True) if options else (False,)):
                for co in ((False, True) if options else (False,)):
                    v = B.scheme_run(h, K, eps, seq, regs, sols, ph, co, prod_on={p})
                    resp.append(dict(regs=dict(regs), MD=MD, ph=ph, co=co, v=v))
    # central
    r_c = B.regime_of(T_RH)
    regs_c = {p: r_c}
    for j in others:
        regs_c[j] = more_decohered(B.regime_of(M[j]), r_c)
    sols_c = {(p, r_c): sol_nt[r_c]}
    for j in others:
        sols_c[(j, regs_c[j])] = sol_other(j, regs_c[j])
    eps_c = P['eps_by'][P['MDc']]
    Vc = B.scheme_run(h, K, eps_c, seq, regs_c, sols_c, prod_on={p})
    Vc_nowash = {j: B.scheme_run(h, K, eps_c, seq, regs_c, sols_c, prod_on={p}, nowash={j}) for j in others}
    kap_nt = {r: (s.get('kU') if r == 'U' else (s.get('k2') if r == '2F' else s.get('k3'))) for r, s in sol_nt.items()}
    return dict(p=p, z_p=z_p, p_staged=p_staged, K_p=Kp, r_opts=list(r_opts), regs_c=regs_c, resp=resp, Vc=Vc,
                Vc_nowash=Vc_nowash, kap_nt={r: (np.asarray(v).tolist() if v is not None else None)
                                             for r, v in kap_nt.items()}, others=others)


# ======================================================================================================================
# combination as a function of BR
# ======================================================================================================================
def _keff_norm(P, i):
    M, h = P['M'], P['h']
    keff = (P['mII'] if P['typeII'] else np.zeros((3, 3), complex)) + sum(
        B.V_EW ** 2 * np.outer(h[:, j], h[:, j]) / M[j] for j in range(3) if M[j] > M[i])
    return float(np.linalg.norm(keff) * 1e9)


def combine(P, th, nt, N1, nt_core=True):
    """Bracket and central quantities as functions of BR.  Returns a callable state(BR) -> dict, and the arrays."""
    M = P['M']
    T_RH = th['T_RH']
    CV, EO = B.CONV, B.ETA_OBS              # R = CONV N / ETA_OBS, in the record's order of operations
    keys = sorted({(c['MD'], c['ph'], c['co']) for c in th['configs']}, key=lambda x: (x[0] or 0.0, x[1], x[2]))
    Lth = np.array([min(c['lo'] for c in th['configs'] if (c['MD'], c['ph'], c['co']) == k) for k in keys])
    Hth = np.array([max(c['hi'] for c in th['configs'] if (c['MD'], c['ph'], c['co']) == k) for k in keys])
    CLth = np.array([min(c['clo'] for c in th['configs'] if (c['MD'], c['ph'], c['co']) == k) for k in keys])
    CHth = np.array([max(c['chi'] for c in th['configs'] if (c['MD'], c['ph'], c['co']) == k) for k in keys])
    SLth = np.array([min(c['nsum'] for c in th['configs'] if (c['MD'], c['ph'], c['co']) == k) for k in keys])
    SHth = np.array([max(c['nsum'] for c in th['configs'] if (c['MD'], c['ph'], c['co']) == k) for k in keys])
    Vlo = np.array([min(r['v'] for r in nt['resp'] if (r['MD'], r['ph'], r['co']) == k) for k in keys])
    Vhi = np.array([max(r['v'] for r in nt['resp'] if (r['MD'], r['ph'], r['co']) == k) for k in keys])
    p = nt['p']
    staged_c = th['staged_c']
    mwr3 = B.M_WR / 3.0
    nt_is_core = nt_core or not (M[p] > mwr3)
    keffn = {i: _keff_norm(P, i) for i in range(3)}

    def state(BR):
        x = BR * N1
        r_lo = CV * float(np.min(Lth + x * Vlo)) / EO
        r_hi = CV * float(np.max(Hth + x * Vhi)) / EO
        if nt_is_core:
            rc_lo = CV * float(np.min(CLth + x * Vlo)) / EO
            rc_hi = CV * float(np.max(CHth + x * Vhi)) / EO
        else:
            rc_lo = CV * float(np.min(CLth)) / EO
            rc_hi = CV * float(np.max(CHth)) / EO
        rs_lo = CV * float(np.min(SLth + x * Vlo)) / EO
        rs_hi = CV * float(np.max(SHth + x * Vhi)) / EO
        # central configuration
        contrib = {i: th['contrib'][i] for i in staged_c}
        contrib[p] = contrib.get(p, 0.0) + x * nt['Vc']
        Nc = th['Nc'] + x * nt['Vc']
        sens = {}
        for i in staged_c:
            nwi = th['nowash'][i] + x * (nt['Vc_nowash'][i] if i in nt['Vc_nowash'] else nt['Vc'])
            sens[i] = abs(Nc - nwi) / abs(Nc) if Nc != 0 else 0.0
        cand = sorted(set(staged_c) | {p}, reverse=True)
        tot_abs = sum(abs(contrib.get(i, 0.0)) for i in cand)
        relevant = [i for i in cand if (tot_abs > 0 and abs(contrib.get(i, 0.0)) / tot_abs >= B.REL_FRAC)
                    or sens.get(i, 0.0) >= B.REL_FRAC]
        producing = [i for i in cand if tot_abs > 0 and abs(contrib.get(i, 0.0)) / tot_abs >= B.REL_FRAC]

        def hier(thr):
            return all(max(M[i], M[j]) / min(M[i], M[j]) >= (max(thr, B.HIER_HEAVY) if (M[j] > M[i] and j in staged_c)
                                                             else thr)
                       for i in relevant for j in range(3) if j != i)
        dl2 = {i: 0.186 * (M[i] / 1e10) * keffn[i] ** 2 / max(M[i] / T_RH, 1.0) for i in producing}
        I = max(dl2.values()) if dl2 else 0.0
        fac = math.exp(-I) if I > 0 else 1.0
        if r_lo > 0:
            r_lo *= fac
        if rc_lo > 0:
            rc_lo *= fac
        if rs_lo > 0:
            rs_lo *= fac
        if r_hi < 0:
            r_hi *= fac
        if rc_hi < 0:
            rc_hi *= fac
        if rs_hi < 0:
            rs_hi *= fac
        return dict(BR=BR, R_lo=r_lo, R_hi=r_hi, R_core_lo=rc_lo, R_core_hi=rc_hi, R_seq_lo=rs_lo, R_seq_hi=rs_hi,
                    R_c=CV * Nc / EO, contrib={int(i): CV * v / EO for i, v in contrib.items()},
                    sens={int(i): v for i, v in sens.items()}, relevant=relevant, producing=producing,
                    hierarchical=hier(B.HIER), hierarchical_alt=hier(B.HIER_ALT), DL2_max=I, DL2=bool(I > B.DL2_MAX),
                    dl2={int(i): v for i, v in dl2.items()})
    return state, dict(keys=[(float(k[0]) if k[0] is not None else None, k[1], k[2]) for k in keys],
                       Lth=Lth.tolist(), Vlo=Vlo.tolist(), Vhi=Vhi.tolist(), CLth=CLth.tolist(), nt_is_core=nt_is_core)


def admitted_at(st, P, prompt_ok):
    return bool(P['accepted'] and st['R_lo'] >= B.R_THR and st['R_core_lo'] >= B.R_THR / 2 and not st['DL2']
                and st['hierarchical'] and P['Delta'] <= B.TUNE and prompt_ok)


def first_br(cond, state):
    """The smallest BR in [0, 1] with cond(state(BR)) (grid, then bisection at the first passing grid point)."""
    prev = None
    for b in BR_GRID:
        st = state(float(b))
        if cond(st):
            if prev is None:
                return float(b), st
            lo, hi, sh = prev, float(b), st
            for _ in range(N_BISECT):
                mid = math.sqrt(lo * hi) if lo > 0 else 0.5 * hi
                sm = state(mid)
                if cond(sm):
                    hi, sh = mid, sm
                else:
                    lo = mid
                if hi - lo <= 1e-12 * hi:
                    break
            return hi, sh
        prev = float(b)
    return math.inf, None


# ======================================================================================================================
# one H3 evaluation
# ======================================================================================================================
def h3_eval(P, p, T_RH, m_phi=None, options=True, bands=True, nt_core=True, th=None):
    """H3 at a prepared point P, producer index p (0, 1, 2 by ascending mass), T_RH.  m_phi defaults to
    PHI_THRESH x 2 M_p.  Returns the record (constraints, bracket at BR = 0 and 1, BR_req, BR_adm, flags)."""
    M = P['M']
    if m_phi is None:
        m_phi = L.PHI_THRESH * 2.0 * M[p]
    z_p = M[p] / T_RH
    cons = dict(z_ge_3=bool(z_p >= 3.0 - 1e-12), T_le_Tg=bool(T_RH <= B.T_G * (1 + 1e-12)), T_lt_mR=bool(T_RH < L.MR0),
                T_ge_min=bool(T_RH >= L.T_RH_MIN * (1 - 1e-12)), kin=bool(m_phi > 2.0 * M[p]),
                mphi_le_max=bool(m_phi <= L.M_PHI_MAX * (1 + 1e-12)))
    cons_ok = all(cons.values())
    if th is None:
        th = thermal_part(P, T_RH, options, bands)
    nt = nt_part(P, T_RH, p, th, options, bands)
    N1 = L.n1_per_br(T_RH, m_phi)
    state, arr = combine(P, th, nt, N1, nt_core)
    Kp = float(P['K'][p].sum())
    prompt = Kp * z_p ** 2
    prompt_ok = bool(prompt >= PROMPT_MIN)
    s0 = state(0.0)
    s1 = state(1.0)
    br_req, st_req = first_br(lambda st: st['R_lo'] >= B.R_THR, state)
    br_adm, st_adm = first_br(lambda st: admitted_at(st, P, prompt_ok), state)
    # reading 'nt_tail': the non-thermal contribution counted as tail when M_p > M_WR/3
    if arr['nt_is_core'] and M[p] > B.M_WR / 3.0 and nt_core:
        state_t, _ = combine(P, th, nt, N1, nt_core=False)
        br_adm_t, _ = first_br(lambda st: admitted_at(st, P, prompt_ok), state_t)
    else:
        br_adm_t = br_adm
    # inflaton coupling needed at BR_adm (or at BR = 1): Gamma(phi -> N N) = lambda^2 m_phi beta^3/(16 pi) = BR H(T_RH)
    gstar = 106.75
    H_RH = math.sqrt(math.pi ** 2 * gstar / 90.0) * T_RH ** 2 / 2.435e18
    beta = math.sqrt(max(0.0, 1.0 - 4.0 * M[p] ** 2 / m_phi ** 2))
    brx = br_adm if math.isfinite(br_adm) else 1.0
    lam_eff = math.sqrt(16 * math.pi * brx * H_RH / (m_phi * beta ** 3)) if beta > 0 else math.inf
    v_R = B.IN['w'] / math.sqrt(2.0)          # M_N = f v_R (M_N = f M_WR/g_R)
    Lambda5 = v_R / lam_eff if lam_eff > 0 else math.inf     # y_phi = 1 at the cut-off
    rec = dict(p=int(p), M_p=float(M[p]), T_RH=float(T_RH), z_p=float(z_p), m_phi=float(m_phi), N1=float(N1),
               constraints=cons, constraints_ok=cons_ok, K_p=Kp, prompt=prompt, prompt_ok=prompt_ok,
               p_staged=nt['p_staged'], staged=[int(i) for i in th['staged']], tail=sorted(int(i) for i in th['tail']),
               r_opts=nt['r_opts'], kap_nt=nt['kap_nt'], Vc=float(nt['Vc']), Nc_th=float(th['Nc']),
               R_nt_unit_c=float(B.CONV / B.ETA_OBS * N1 * nt['Vc']),
               n_th_configs=len(th['configs']), n_nt_resp=len(nt['resp']), env_dev=th['env_dev'],
               env_fb=th['env_fb'], n_heavy=th['n_heavy'], nt_is_core=arr['nt_is_core'],
               at0=_slim(s0), at1=_slim(s1), BR_req=br_req, at_req=_slim(st_req) if st_req else None,
               BR_adm=br_adm, at_adm=_slim(st_adm) if st_adm else None, BR_adm_nt_tail=br_adm_t,
               admitted=bool(cons_ok and math.isfinite(br_adm) and br_adm <= 1.0),
               lam_eff=lam_eff, Lambda5_over_mphi=Lambda5 / m_phi, H_RH=H_RH)
    return rec


def _slim(st):
    if st is None:
        return None
    return {k: st[k] for k in ('BR', 'R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_c',
                               'relevant', 'producing', 'hierarchical', 'hierarchical_alt', 'DL2_max', 'DL2', 'dl2',
                               'contrib')}


# ======================================================================================================================
# the exact z grid for one point and producer
# ======================================================================================================================
Z_EXACT = (3.0, 3.25, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 30.5, 40.0, 60.0, 100.0,
           300.0, 1e3, 1e4)


def t_rh_list(M_p, z_list=Z_EXACT):
    """T_RH values for producer mass M_p: M_p/z for z in the grid, kept if they meet T_RH <= T_g and T_RH >= T_RH_MIN;
    if T_g binds (T_g < M_p/3), the value T_RH = T_g is added (z = M_p/T_g)."""
    out = []
    for z in z_list:
        T = M_p / z
        if T <= B.T_G * (1 + 1e-12) and T >= L.T_RH_MIN:
            out.append(T)
    if B.T_G < M_p / 3.0 and B.T_G >= L.T_RH_MIN:
        out.append(B.T_G)
    return sorted(set(out), reverse=True)


def h3_point(P, producers=(0, 1, 2), z_list=Z_EXACT, options=True, bands=True, nt_core=True, log=None):
    """Every (producer, T_RH) of one prepared point on the z grid (T_RH <= T_g, >= T_RH_MIN).  A producer with
    m_phi = 1.001 x 2 M_p > M_PHI_MAX is still evaluated (for the reading without the cap) but its rows carry
    constraints_ok = False.  The thermal part is computed once per T_RH and shared by the producers."""
    M = P['M']
    rows = []
    th_cache = {}
    for p in producers:
        m_phi = L.PHI_THRESH * 2.0 * M[p]
        for T in t_rh_list(M[p], z_list):
            key = float(T)
            if key not in th_cache:
                th_cache[key] = thermal_part(P, T, options, bands)
            r = h3_eval(P, p, T, m_phi, options, bands, nt_core, th=th_cache[key])
            rows.append(r)
            if log:
                log('      p=%d M_p %.3e z %.3g T_RH %.3e: BR_req %.3e BR_adm %.3e R_lo(1) %.3e R_core_lo(1) %.3e '
                    'hier(1) %s DL2(1) %.2f prompt %.2e' % (p, M[p], r['z_p'], T, r['BR_req'], r['BR_adm'],
                                                            r['at1']['R_lo'], r['at1']['R_core_lo'],
                                                            r['at1']['hierarchical'], r['at1']['DL2_max'], r['prompt']))
    return rows
