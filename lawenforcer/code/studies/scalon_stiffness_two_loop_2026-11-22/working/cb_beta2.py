"""Computation CB, treatment (b) of PROTOCOL_CB.txt s.1.6: the two-loop running of V0's plane coefficients, from the
two-loop RG relation at mu_m, applied at first order in ln(mu/mu_m). Deviation D2 (DEVIATIONS_CB.txt) fixes how.

Stage 1 (extraction, at mu_m, with the couplings of point k):
   R(phi) = - mu d_mu V2|explicit - beta1.d_c V1 + gamma1 phi.d_phi V1 = beta2.d_c V0 - gamma2 phi.d_phi V0,
 with V1 and V2 the FULL one- and two-loop potentials (no light subtraction), m_t^2 = 0 and E = 0, at tachyon-free
 plane points phi = s n + h r. Then R is a homogeneous quartic, R(s, h) = s^4 (a + a1 t + b t^2 + a3 t^3 + c t^4) with
 t = h/s. It is fitted from six values of t. The fit residual is a control: every single-logarithm term must cancel
 between the three pieces. a1 and a3 must vanish (no term odd in the doublet). The gamma2 term stays absorbed, as the
 protocol states.
 Pieces:
 - mu d_mu V2|explicit: central difference in ln Q by dimensional rescaling of the fields (exact: V2 is quadratic in
   ln Q at fixed couplings);
 - beta1.d_c V1: the full V1 at couplings moved along the record's one-loop flow (cb_beta2.flow);
 - gamma1 phi.d_phi V1: the full V1 along Gamma phi (gamma per field group, FastBeta's (Y2 - 3 C2)/16 pi^2).
Stage 2 (if out/cb_<k>.json holds all three scales): with K, B and lambda^(2) from treatment (a) at mu,
       Delta(lambda) = 4 [Dc - 2 K Db/(4 B) + K^2 Da/(4 B^2)],  D = (a, b, c) ln(mu/mu_m),
 and lambda_b = lambda^(2)_(a) + Delta(lambda).

EXPECTED OUTCOME (written before the first run): the quartic fit residual is below 1e-6 of max |R| (stage 1); |a1|, |a3|
below 1e-8 of |a|. Treatment (b) changes the two-loop spread by an amount comparable to the difference between the
one-loop and two-loop spreads; the sign is not predicted.
RUN 3 RESULT (cb_beta2_<k>_run3_output.txt; grid t = 0 ... 0.5): at points 0 and 1 the residual passes (3e-11), and so
 does a1 (-4e-12 and -6e-12, ~1e-8 of |a|); a3 fails the stated bound (-6.5e-10 and -6.9e-10, 1.3e-6 of |a|; my bound
 ignored the fit's conditioning for the t^3 term). Points 3 and 5 fail (residual 1e-3, 7e-4): t = 0.4 and 0.5 are
 tachyonic there (min m^2 -2e-3 to -7e-3), which deviation D2 excludes but run 3 did not enforce.
RUN 4: the grid t = 0, 0.05, ..., 0.3 (seven points), tachyon-free at all four points in run 3's checks.
 EXPECTED OUTCOME (written before it): the same criteria at all four points.

Usage: py -3.11 cb_beta2.py <k>    Output: out/cb_beta2_<k>.json; stdout to cb_beta2_<k>_run<N>_output.txt.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cb_run as RUN   # noqa: E402  (asserts PROTOCOL_CB's frozen prefix; builds the engine)
import cb_lib as L   # noqa: E402

G = RUN.G; hs = RUN.hs; S = RUN.S; C = RUN.C; cp = RUN.cp; ev = RUN.ev
K16 = L.K16


def flow(c, v):
    """one-loop d/dt of (c, v), v = [g4, gL, gR, fam couplings], as the record's run_down / run_up."""
    dc = hs.FB.beta(c, v)
    g = v[:3]; bv = np.array([hs.b['4'], hs.b['L'], hs.b['R']])
    dg = -bv * g ** 3 / K16
    fams = v[3:].reshape(3, -1)
    dy = (hs.PY.beta16(fams, g * g) / K16).reshape(-1)
    return dc, np.concatenate([dg, dy])


def gammas(v):
    g2 = v[:3] ** 2
    Y = v[3:].reshape(3, hs.FB.ns)
    gam = hs.FB.Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (hs.FB.C2m @ g2)
    return dict(zip(S.groups, gam / K16))


def gamma_vector(v):
    assert list(S.groups) == [f for f, _ in C.fields]
    gam = gammas(v)
    Gam = np.zeros(C.n)
    for name, _ in C.fields:
        Gam[C.off[name]:C.off[name] + 2 * C.nc[name]] = gam[name]
    return Gam, gam


def V1_full(c, g, fam, phi):
    """the full one-loop potential (every state; m_t^2 = 0, E = 0), units of mu (Q = 1)."""
    Hs = np.tensordot(c, np.array(S.M.B.hess(phi)), axes=1)
    ms = np.linalg.eigvalsh(Hs)
    mv = np.linalg.eigvalsh(C.mass2(phi, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cpf in fam:
        MF = sum(cpf[k] * S.M.ys[k](phi) for k in S.names)
        mf += list(np.linalg.eigvalsh(MF @ MF.conj().T))
    mf = np.array(mf)

    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]
        return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)) if len(m2) else 0.0
    return (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2)) / (4 * K16)


T_GRID = (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3)          # run 4 (run 3: 0 ... 0.5, tachyonic at 0.4, 0.5 for k = 3, 5)


def stage1(k):
    t0 = time.time()
    sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
    rr = ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    tt = math.log(st.mend)
    v = np.array(rr['su'].sol(tt), float)
    c = np.array(rr['sd'].sol(tt), float); g, fam = hs.unpack(v)
    LS, r, E = RUN.light_at(c, rec)
    P = L.PlanePotential(cp, c, g, fam, r, np.zeros_like(E), 0.0, two_loop=True)
    dc, dv = flow(c, v)
    Gam, gam = gamma_vector(v)
    print(f'CB (b) stage 1, point {k}, mu_m {st.mend:.6e}: plane built ({time.time() - t0:.0f} s); gamma1 '
          + json.dumps({kk: round(float(x), 6) for kk, x in gam.items()}), flush=True)
    s = 1.0
    rows = []
    eps = 0.05
    for t in T_GRID:
        h = t * s
        w = np.linalg.eigvalsh(P.Ms(s, h))
        tach = float(w.min())
        vq = []
        for sg in (+1, -1):
            Q2 = math.exp(2 * sg * eps)
            vq.append(P.V2(s / math.sqrt(Q2), h / math.sqrt(Q2), full=True) * Q2 ** 2)
        mudV2 = (vq[0] - vq[1]) / (2 * eps)
        phi = s * P.n + h * P.r
        e = 1e-3
        b1dV1 = (V1_full(c + e * dc, *hs.unpack(v + e * dv), phi) - V1_full(c - e * dc, *hs.unpack(v - e * dv), phi)) / (2 * e)
        de = 1e-4
        gdV1 = (V1_full(c, g, fam, phi + de * Gam * phi) - V1_full(c, g, fam, phi - de * Gam * phi)) / (2 * de)
        R = -mudV2 - b1dV1 + gdV1
        rows.append(dict(t=t, s=s, h=h, min_mS2=tach, mudV2=mudV2, b1dV1=b1dV1, gdV1=gdV1, R=R))
        print(f'  t = {t}: min m_S^2 {tach:+.3e}; mu dV2 {mudV2:+.8e}  beta1.dV1 {b1dV1:+.8e}  gamma1.phi dV1 {gdV1:+.8e}'
              f'  R {R:+.8e}  ({time.time() - t0:.0f} s)', flush=True)
    ok = all(r_['min_mS2'] >= -1e-12 for r_ in rows)
    X = np.array([[1.0, r_['t'], r_['t'] ** 2, r_['t'] ** 3, r_['t'] ** 4] for r_ in rows])
    y = np.array([r_['R'] / r_['s'] ** 4 for r_ in rows])
    co, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = float(np.max(np.abs(X @ co - y)) / np.max(np.abs(y)))
    out = dict(k=k, mu_m=st.mend, tachyon_free=ok, beta2_plane=dict(s4=float(co[0]), s3h=float(co[1]), s2h2=float(co[2]),
               sh3=float(co[3]), h4=float(co[4])), fit_resid_rel=resid, points=rows, gamma1=gam)
    print(f'  fit R/s^4 = a + a1 t + b t^2 + a3 t^3 + c t^4: a {co[0]:+.6e}  a1 {co[1]:+.2e}  b {co[2]:+.6e}  a3 {co[3]:+.2e}'
          f'  c {co[4]:+.6e};  residual {resid:.1e} of max |R|; tachyon-free {ok}  ({time.time() - t0:.0f} s)', flush=True)
    return out


def stage2(out):
    k = out['k']
    fn = HERE / 'out' / f'cb_{k}.json'
    if not fn.exists():
        print('  stage 2 skipped: no out/cb_<k>.json yet', flush=True)
        return out
    res = json.loads(fn.read_text(encoding='utf-8'))
    if len(res['scales']) < 3 or 'spread_one' not in res:
        print('  stage 2 skipped: cb_<k>.json incomplete', flush=True)
        return out
    a_, b_, c_ = out['beta2_plane']['s4'], out['beta2_plane']['s2h2'], out['beta2_plane']['h4']
    out['treatment_b'] = []
    for row in res['scales']:
        Lg = math.log(row['fac'])
        if row['two'].get('lam') is None:                  # no two-loop vacuum at this scale (cb_run run 3)
            out['treatment_b'].append(dict(fac=row['fac'], lam_a=None, dlam=None, lam_b=None, Mh_b=None,
                                           B_one=row['one']['B_eff'], B_two=None, vacuum=False))
            print(f'  mu {row["fac"]:g} mend: no two-loop vacuum; treatment (b) undefined there', flush=True)
            continue
        Kt, Bt = row['two']['K_eff'], row['two']['B_eff']
        dlam = 4 * (c_ * Lg - 2 * Kt * b_ * Lg / (4 * Bt) + Kt * Kt * a_ * Lg / (4 * Bt * Bt))
        lam_b = row['two']['lam'] + dlam
        Mh, _ = G.Mh_of_at(lam_b, row['mu'])
        out['treatment_b'].append(dict(fac=row['fac'], lam_a=row['two']['lam'], dlam=dlam, lam_b=lam_b, Mh_b=Mh,
                                       B_one=row['one']['B_eff'], B_two=row['two']['B_eff']))
    lb = [t['lam_b'] for t in out['treatment_b'] if t['lam_b'] is not None]
    out['vacuum_at_every_scale'] = bool(len(lb) == len(out['treatment_b']))
    out['spread_b'] = float(max(lb) - min(lb)) if len(lb) > 1 else None
    for t in out['treatment_b']:
        if t['lam_b'] is None:
            continue
        print(f'  mu {t["fac"]:g} mend: lambda (a) {t["lam_a"]:+.6f}  shift {t["dlam"]:+.6f}  lambda (b) {t["lam_b"]:+.6f}'
              f' (M_h {t["Mh_b"]})', flush=True)
    print(f'  spread under (b) over the scales with a vacuum: {out["spread_b"]}; vacuum at every scale:'
          f' {out["vacuum_at_every_scale"]}', flush=True)
    return out


if __name__ == '__main__':
    kk = int(sys.argv[1])
    o = stage1(kk)
    o = stage2(o)
    (HERE / 'out' / f'cb_beta2_{kk}.json').write_text(json.dumps(G.clean(o), indent=1), encoding='utf-8')
