"""Computation CB, control V3 (PROTOCOL_CB.txt s.1.7): the full model's double-log relation
    (mu d_mu)^2 V2 = beta1.d_c[STr M^4/(32 pi^2)] - gamma1 phi.d_phi[STr M^4/(32 pi^2)]
(from mu d_mu V1 = -STr M^4/(32 pi^2) and the order-hbar^2 RG relation; beta1, gamma1 are the record's one-loop flow,
cb_beta2.flow and cb_beta2.gammas). V2 is the full two-loop potential, with no light subtraction (cb_lib V2 full=True),
since the RG relation holds for the full V.
 - m_t^2 = 0 and E = 0: the declared doublet mass and the E term have no running in the record's beta functions, so
   they are switched off for this control. The relation is an identity in the couplings, so the record's couplings at
   any scale serve.
 - Only plane points with no tachyonic tree mass are used; cb_lib clips negative m^2 to 0, which the relation does not
   survive.
 - (mu d_mu)^2 V2 by the exact second difference in ln Q (V2 is quadratic in ln Q at fixed couplings), through
   dimensional rescaling of the fields.

EXPECTED OUTCOME (written before the first run): the relation holds to 1e-4 relative at each point tested; if not, the
per-term breakdown of (mu d_mu)^2 V2 is printed for diagnosis.

Usage: py -3.11 cb_v3.py    Output: cb_v3_run<N>_output.txt (stdout) and out/cb_v3.json.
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
import cb_beta2 as B2   # noqa: E402  (imports cb_run: asserts the protocol prefix, builds the engine)

RUN = B2.RUN; L = B2.L; hs = RUN.hs; S = RUN.S; C = RUN.C; cp = RUN.cp; ev = RUN.ev; G = RUN.G
K16 = L.K16
t0 = time.time()
assert list(S.groups) == [f for f, _ in C.fields], (S.groups, C.fields)


def strM4(c, g, fam, phi):
    Hs = np.tensordot(c, np.array(S.M.B.hess(phi)), axes=1)
    gg = {0: g['4'], 1: g['L'], 2: g['R']}
    Mv = C.mass2(phi, gg)
    tot = float(np.sum(Hs * Hs)) + 3.0 * float(np.sum(Mv * Mv))
    for cpf in fam:
        MF = sum(cpf[k] * S.M.ys[k](phi) for k in S.names)
        A = MF @ MF.conj().T
        tot -= 2.0 * float(np.real(np.trace(A @ A)))
    return tot


def gamma_vector(v):
    gam = B2.gammas(v)
    Gam = np.zeros(C.n)
    for name, _ in C.fields:
        Gam[C.off[name]:C.off[name] + 2 * C.nc[name]] = gam[name]
    return Gam, gam


k = 1
sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
rr = ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
CANDS = [(1.0, 0.0), (1.0, 0.2), (1.0, 0.5), (0.6, 0.8), (0.3, 1.0), (0.0, 1.0)]
chosen = []
print(f'CB control V3 at the couplings of point {k} (mend {st.mend:.6e})', flush=True)
for fac in (1.0, 2.0, 4.0):
    tt = math.log(st.mend * fac)
    v = np.array(rr['su'].sol(tt), float)
    c = np.array(rr['sd'].sol(tt), float); g, fam = hs.unpack(v)
    LS, r, E = RUN.light_at(c, rec)
    P0 = L.PlanePotential(cp, c, g, fam, r, np.zeros_like(E), 0.0, two_loop=False)
    for (s, h) in CANDS:
        w = np.linalg.eigvalsh(P0.Ms(s, h))
        ok = w.min() >= -1e-12 * abs(w).max()
        print(f'  mu {fac:g} mend, (s, h) = ({s}, {h}): min m_S^2 {w.min():+.3e} (max {w.max():.3e}) {"usable" if ok else "tachyonic"}',
              flush=True)
        if ok:
            chosen.append((fac, s, h))
if not chosen:
    print('no tachyon-free plane point among the candidates; control V3 not run', flush=True)
    sys.exit(0)
by_fac = {}
for fac, s, h in chosen:
    by_fac.setdefault(fac, []).append((s, h))
fac = max(by_fac, key=lambda f: len(by_fac[f]))
pts = by_fac[fac][:2]
tt = math.log(st.mend * fac)
v = np.array(rr['su'].sol(tt), float)
c = np.array(rr['sd'].sol(tt), float); g, fam = hs.unpack(v)
LS, r, E = RUN.light_at(c, rec)
P = L.PlanePotential(cp, c, g, fam, r, np.zeros_like(E), 0.0, two_loop=True)
print(f'two-loop plane potential at mu = {fac:g} mend built ({time.time() - t0:.0f} s); points {pts}', flush=True)
dc, dv = B2.flow(c, v)
Gam, gam = gamma_vector(v)
print(f'  gamma1 per field group: {json.dumps({kk: float(x) for kk, x in gam.items()})}', flush=True)
res_all = []
eps = 0.05
for (s, h) in pts:
    phi = s * P.n + h * P.r
    # consistency of the plane matrices with the general-phi ones
    Hs = np.tensordot(c, np.array(S.M.B.hess(phi)), axes=1)
    dH = float(np.abs(P.Ms(s, h) - Hs).max() / np.abs(Hs).max())
    vals = []; parts = []
    for j in (-1, 0, 1):
        Q2 = math.exp(2 * eps * j)
        val, rs = P.V2(s / math.sqrt(Q2), h / math.sqrt(Q2), parts=True, full=True)
        vals.append(val * Q2 ** 2)
        parts.append({kk: vv * Q2 ** 2 / K16 ** 2 for kk, vv in rs.items() if kk in ('SSS', 'SS', 'VS', 'SSV', 'VVS', 'gauge',
                                                                                    'FFS', 'FFbarS', 'FFV', 'FFbarV')})
        tach = rs['tachyon_min_m2']
        print(f'  (s, h) = ({s}, {h}), Q2 = {Q2:.4f}: V2 {val:+.10e}  tachyon_min_m2 {tach:+.2e}  ({time.time() - t0:.0f} s)', flush=True)
    D2 = (vals[2] - 2 * vals[1] + vals[0]) / eps ** 2
    D2p = {kk: (parts[2][kk] - 2 * parts[1][kk] + parts[0][kk]) / eps ** 2 for kk in parts[0]}
    e = 1e-3
    up = strM4(c + e * dc, *hs.unpack(v + e * dv), phi); dn = strM4(c - e * dc, *hs.unpack(v - e * dv), phi)
    b1 = (up - dn) / (2 * e)
    de = 1e-4
    g1 = (strM4(c, g, fam, phi + de * Gam * phi) - strM4(c, g, fam, phi - de * Gam * phi)) / (2 * de)
    rhs = (b1 - g1) / (32 * math.pi ** 2)
    rel = abs(D2 - rhs) / abs(rhs)
    row = dict(fac=fac, s=s, h=h, D2V2=D2, rhs=rhs, beta_part=b1 / (32 * math.pi ** 2), gamma_part=-g1 / (32 * math.pi ** 2),
               rel=rel, D2_parts=D2p, plane_hessian_check=dH)
    res_all.append(row)
    print(f'  (s, h) = ({s}, {h}): (mu d_mu)^2 V2 = {D2:+.10e};  RHS = {rhs:+.10e} (beta part {b1 / (32 * math.pi ** 2):+.6e},'
          f' gamma part {-g1 / (32 * math.pi ** 2):+.6e});  rel dev {rel:.2e};  plane Hessian check {dH:.1e}', flush=True)
    print('    (mu d_mu)^2 per term: ' + '  '.join(f'{kk} {vv:+.4e}' for kk, vv in D2p.items()), flush=True)
(HERE / 'out' / 'cb_v3.json').write_text(json.dumps(G.clean(dict(k=k, rows=res_all)), indent=1), encoding='utf-8')
print(f'done ({time.time() - t0:.0f} s)', flush=True)
