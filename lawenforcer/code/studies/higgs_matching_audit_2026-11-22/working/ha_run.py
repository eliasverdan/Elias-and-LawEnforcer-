"""Audit HA. Protocol: ../PROTOCOL_HA.txt, frozen 2026-11-22T09:15:37Z, prefix sha256 d7b6c912...a3a8
(FREEZE_WITNESS_HA.txt). This script asserts that prefix and GL-HS's own. Read-only on the record.

HA1: the record's light-Higgs matching against a direct one-loop computation on the (n_D5, r_h) plane.
 - Units of mu. V(s,h) = V_4(s n + h r) + (1/2) s^2 h^2 (r.E1.r) + (1/2) m_t^2 h^2 + V1(s,h), with V1 the full MS-bar
   Landau-gauge one-loop potential (every mode).
 - m_t^2 is tuned at one loop (d^2V/dh^2 = 0 at the vacuum).
 - The valley V_val(h) = min_s V(s,h) is fitted; lambda_val = 4 a4 + dl_mf.
 - Compared with (a), the record's formula recomputed at the same point, and with (b), 4[Lam_eff - K_eff^2/(4 B_eff)] +
   dl_mf from V at the vacuum.
 - Done at mu = mend, 2 mend and 4 mend.
HA2: modes of the tuned light block within 1e-6 (dropped by heavy_basis), their trilinear coupling to h^2, and dl_mf
 with the cut at 1e-12.
HA3: the composition floor, K >= (w_min - |E|)/2.

EXPECTED OUTCOME (written before the first run; the protocol's R1-R5):
 - HA1: MATCHING-SHIFTS (lambda_val below (a) by more than 0.01 at most points, since dK1 > 0 in the GW reading), with
   no verdict changing. lambda_val STABLE across mu to 0.01, while (a) varies by more than 0.03. Method control
   ((b) vs lambda_val within 0.003; |a2| small) passes. (a) at mend reproduces the stored lam_mR.
 - HA2: PARTNER-INERT. Near-degenerate partners exist at some f = 1e-5 points, but their J is about zero.
 - HA3: FLOOR-HOLDS at all 46, with (w_min - |E|)/2 about 0.044-0.050.

Usage (py -3.11, from this folder):  ha_run.py ha1 <k>   (k = 0..5)   |   ha_run.py ha23
Records: out/ha1_<k>.json, out/ha23.json; stdout to ha_*_run<N>_output.txt.
"""
import hashlib
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import minimize_scalar

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
GLHS_DIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glhs'
HSM_OUT = NOTES / 'higgs_meeting_point_2026-11-21' / 'working' / 'out'
sys.path.insert(0, str(GLHS_DIR))
import glhs_lib as G   # noqa: E402

MARK = b'----- marker: everything above this line is frozen -----'
OWN_PREFIX = 'd7b6c9129d9a3fa456b6c65a21433634a823b706ae99c0a2e0ece6c7d637a3a8'


def assert_own_frozen():
    b = (HERE.parent / 'PROTOCOL_HA.txt').read_bytes()
    assert hashlib.sha256(b[:b.index(MARK)]).hexdigest() == OWN_PREFIX, 'PROTOCOL_HA prefix changed'
    assert OWN_PREFIX in (HERE / 'FREEZE_WITNESS_HA.txt').read_text(encoding='utf-8')
    return OWN_PREFIX


OWN = assert_own_frozen()
GLHS_FROZEN = G.assert_frozen()
(HERE / 'out').mkdir(exist_ok=True)
hs = G.HS(); S = hs.S; H = hs.H; C = hs.C; B = S.M.B
ev = G.Evaluator(hs)
n = np.array(S.nD5, float); n /= np.linalg.norm(n)
K64 = 1.0 / (64 * math.pi ** 2)
PD = np.zeros(C.n); PD[H.DOUB] = 1.0


# ----------------------------------------------------------------------------------------------- solutions
def load(fn, src):
    setting = None; out = []
    for line in open(fn, encoding='utf-8'):
        r = json.loads(line)
        if r.get('kind') == 'setting':
            setting = r
        elif r.get('kind') == 'solution' and r.get('self_consistent'):
            out.append(dict(src=src, rec=r, setting=setting))
    return out


def all_solutions():
    return (load(HSM_OUT / '1e-05H_mpsc_t0.jsonl', 'HSM_t0') + load(HSM_OUT / '1e-05H_mpsc_t1.jsonl', 'HSM_t1')
            + load(GLHS_DIR / 'out' / 'B1_w0.jsonl', 'GLHS_B1_w0') + load(GLHS_DIR / 'out' / 'B1_w1.jsonl', 'GLHS_B1_w1'))


HA1_PTS = [('HSM_t0', 0.2, 1), ('HSM_t0', 0.8, -1), ('HSM_t1', 0.1, -1), ('HSM_t1', 0.8, -1), ('GLHS_B1_w0', None, None),
           ('GLHS_B1_w1', 0.5, 1)]


def pick(sols, src, tb, sig):
    for s in sols:
        if s['src'] == src and (tb is None or (abs(s['rec']['tanb'] - tb) < 1e-6 and s['rec']['sig'] == sig)):
            return s
    raise RuntimeError(f'not found: {src} {tb} {sig}')


def setting_of(sol):
    if sol['src'].startswith('HSM'):
        st_ = sol['setting']
        return G.Setting(st_['case'][0], st_['case'][1], mend=st_['mend'], g0=st_['g0'], yt=st_['yt'], yb=st_['yb'],
                         ytau=st_['ytau'], label=st_['setting']), float(sol['rec'].get('lN', st_['lN']))
    return G.Setting(1e-5, 'H', label='m_R'), 1e4


def recompute(sol):
    rec = sol['rec']; st, lN = setting_of(sol)
    rr = ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    assert rr['adm']
    return rec, st, lN, rr


def light_at(c, rec):
    bl = hs.blocks(c)
    LS, u0 = G.light_from(hs, bl, np.array(rec['d'], float), rec['beta'], rec['y'], rec['s'])
    h = LS['h']; r = H.real_dir(h); E = LS['M4'][:2, 2:]
    hbd = float(np.real(h.conj() @ np.block([[bl['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bl['Md']]]) @ h))
    return bl, LS, h, r, E, hbd


# ----------------------------------------------------------------------------------------------- the plane potential
PTS7 = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2)]


class PlaneV:
    """V(s, h) on the plane s n + h r at scale mu (units of mu), for coefficient vector c, couplings g, fam."""

    def __init__(self, c, g, fam, r, E):
        self.c = c; self.r = r
        Bv = np.array([B.val(a * n + b * r) for a, b in PTS7])
        M = np.array([[a ** 4, a ** 3 * b, a * a * b * b, a * b ** 3, b ** 4] for a, b in PTS7], float)
        coef, *_ = np.linalg.lstsq(M, Bv @ c, rcond=None)
        self.v4 = coef; self.v4_res = float(np.linalg.norm(M @ coef - Bv @ c))
        self.Hn = np.tensordot(c, S.H_D5, axes=1)
        self.Hr = np.tensordot(c, np.array(B.hess(r)), axes=1)
        Hs = np.tensordot(c, np.array(B.hess(n + r)), axes=1)
        self.Hx = 0.5 * (Hs - self.Hn - self.Hr)
        self.E1 = hs.E_hess(E)
        self.eE = float(r @ self.E1 @ r)
        gg = {0: g['4'], 1: g['L'], 2: g['R']}
        Vn = C.mass2(n, gg); Vr = C.mass2(r, gg); Vs = C.mass2(n + r, gg)
        self.Vn, self.Vr, self.Vx = Vn, Vr, 0.5 * (Vs - Vn - Vr)
        self.Fn = []; self.Fr = []
        for cp in fam:
            self.Fn.append(sum(cp[k] * S.M.ys[k](n) for k in S.names))
            self.Fr.append(sum(cp[k] * S.M.ys[k](r) for k in S.names))
        self.mt2 = 0.0

    def tree(self, s, h):
        a = self.v4
        return (a[0] * s ** 4 + a[1] * s ** 3 * h + a[2] * s * s * h * h + a[3] * s * h ** 3 + a[4] * h ** 4
                + 0.5 * s * s * h * h * self.eE + 0.5 * self.mt2 * h * h)

    def V1(self, s, h):
        Ms = s * s * self.Hn + h * h * self.Hr + 2 * s * h * self.Hx + s * s * self.E1
        Ms[np.diag_indices_from(Ms)] += self.mt2 * PD
        ms = np.linalg.eigvalsh(Ms)
        mv = np.linalg.eigvalsh(s * s * self.Vn + h * h * self.Vr + 2 * s * h * self.Vx)
        mf = []
        for Fn, Fr in zip(self.Fn, self.Fr):
            mf += list(np.linalg.svd(s * Fn + h * Fr, compute_uv=False) ** 2)
        mf = np.array(mf)

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
        return K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2))

    def V(self, s, h):
        return self.tree(s, h) + self.V1(s, h)

    def smin(self, h, s_guess):
        res = minimize_scalar(lambda s: self.V(s, h), bracket=(0.97 * s_guess, 1.03 * s_guess), method='brent',
                              tol=1e-13, options=dict(maxiter=500))
        return float(res.x), float(res.fun)

    def d2h(self, s, dh):
        f0 = self.V(s, 0.0)

        def sd(e):
            return (self.V(s, e) - 2 * f0 + self.V(s, -e)) / (e * e)
        return (4 * sd(dh) - sd(2 * dh)) / 3


def vacuum_and_tuning(P, s_guess, log):
    """iterate: s0 = argmin V(s,0); m_t^2 -> m_t^2 - d2V/dh2(s0, 0); stop when |d2V/dh2| < 1e-10 s0^2."""
    a = P.v4
    s0 = s_guess
    P.mt2 = -(2 * a[2] + P.eE) * s0 * s0                       # tree tuning as the start
    hist = []
    for it in range(30):
        s0, V0 = P.smin(0.0, s0)
        d2 = P.d2h(s0, 1e-3 * s0)
        hist.append((it, s0, P.mt2, d2))
        if abs(d2) < 1e-10 * s0 * s0:
            break
        P.mt2 -= d2
    log(f'    vacuum s0 = {s0:.10f} (mu units); m_t^2 = {P.mt2:+.6e} (tree start {-(2 * a[2] + P.eE) * s0 * s0:+.6e});'
        f' residual d2V/dh2 = {d2:.2e}; iterations {len(hist)}')
    return s0, hist


EPS = (0.02, 0.03, 0.04, 0.05, 0.06, 0.08)


def valley(P, s0):
    s_prev = s0; vals = []
    _, V00 = P.smin(0.0, s0)
    for e in EPS:
        h = e * s0
        sv, Vv = P.smin(h, s_prev); s_prev = sv
        vals.append((h, Vv - V00, sv))
    hh = np.array([v[0] for v in vals]); yy = np.array([v[1] for v in vals])
    X = np.vstack([hh ** 2, hh ** 4, hh ** 6, hh ** 8]).T
    co, *_ = np.linalg.lstsq(X, yy, rcond=None)
    co5, *_ = np.linalg.lstsq(X[:-1], yy[:-1], rcond=None)
    return dict(a2=float(co[0]), a4=float(co[1]), a6=float(co[2]), a8=float(co[3]), a4_drop_last=float(co5[1]),
                points=[dict(h=float(h), dV=float(dv), s=float(sv)) for h, dv, sv in vals])


def formula_b(P, s0):
    x0 = s0 * s0; dx = 2e-3 * x0

    def Vx(x):
        return P.V(math.sqrt(x), 0.0)

    def m2h(x):
        return P.d2h(math.sqrt(x), 1e-3 * s0)
    B_eff = 0.5 * (Vx(x0 + dx) - 2 * Vx(x0) + Vx(x0 - dx)) / (dx * dx)
    K_eff = 0.5 * (m2h(x0 + dx) - m2h(x0 - dx)) / (2 * dx)
    ts = np.array([0.01, 0.015, 0.02, 0.025, 0.03, 0.035]) * s0
    f0 = P.V(s0, 0.0)
    yy = np.array([P.V(s0, t) - f0 for t in ts])
    X = np.vstack([ts ** 2, ts ** 4, ts ** 6]).T
    co, *_ = np.linalg.lstsq(X, yy, rcond=None)
    K_tree = P.v4[2] + 0.5 * P.eE
    return dict(B_eff=float(B_eff), K_eff=float(K_eff), K_tree=float(K_tree), dK1=float(K_eff - K_tree),
                Lam_eff=float(co[1]), Lam_tree=float(P.v4[4]), a2_fixed_s=float(co[0]),
                two_field_b=float(4 * (co[1] - K_eff * K_eff / (4 * B_eff))))


# ----------------------------------------------------------------------------------------------- the record's formula (a)
def formula_a(c, g, fam, rec, mu, B_rec=None, v_rec=None):
    """hsm_run.chain's matching at scale mu: two_field + dl_mf + dl_1loop. B_rec, v_rec: the record's GW values (used
    at mend to reproduce the stored record); otherwise B and v from the extended convention at mu."""
    bl, LS, h, r, E, hbd = light_at(c, rec)
    (lD, Kp, Lh), _ = H.plane(c, r)
    Kf = Kp + (LS['lam'] - hbd) / 2
    if B_rec is None:
        A_, B_, _ = S.cw_AB(c, g, fam)
        lamD = float(c @ S.vD5)
        v = mu * math.exp(-(lamD + A_) / (2 * B_) - 0.25)
    else:
        B_, v = B_rec, v_rec
    two = 4 * (Lh - Kf * Kf / (4 * B_))
    dl_mf, mfmin, _ = G.tree_multifield_E(hs, c, r, LS['lam'], hs.E_hess(E))
    V1h, hmin = G.V1_heavy_E(hs, c, g, fam, v, r, LS['lam'], mu, E)
    a4, sp = G.L.GLH.quartic_coef(V1h, v)
    lam = two + dl_mf + 4 * a4
    return dict(Lam_h=Lh, K_plane=Kp, K=Kf, B=B_, v=v, two_field=two, dl_mf=dl_mf, dl_1loop=4 * a4, lam=lam,
                lam_h=LS['lam'], Enorm=LS['Enorm']), (r, E, LS, dl_mf)


# ----------------------------------------------------------------------------------------------- HA1
def ha1(k):
    t0 = time.time()
    lines = []

    def log(s):
        print(s, flush=True); lines.append(s)
    sols = all_solutions()
    sol = pick(sols, *HA1_PTS[k])
    rec, st, lN, rr = recompute(sol)
    gw = rr['gw']
    log(f'HA1 point {k}: {sol["src"]} tb {rec["tanb"]:.3g} sig {rec["sig"]:+d}; conv {gw["conv"]}; mend {st.mend:.4e};'
        f' v {gw["v"]:.4e}; B {gw["B"]:.5f}; own prefix {OWN[:12]}..., GL-HS {GLHS_FROZEN[:12]}...')
    out = dict(k=k, src=sol['src'], tanb=rec['tanb'], sig=rec['sig'], conv=gw['conv'], mend=st.mend,
               stored=dict(lam_mR=(rec.get('match') or {}).get('lam_mR'), two_field=(rec.get('match') or {}).get('two_field'),
                           dl_mf=(rec.get('match') or {}).get('dl_mf'), dl_1loop=(rec.get('match') or {}).get('dl_1loop')),
               scales=[])
    for fac in (1.0, 2.0, 4.0):
        mu = st.mend * fac; tt = math.log(mu)
        c = np.array(rr['sd'].sol(tt), float)
        g, fam = hs.unpack(rr['su'].sol(tt))
        if fac == 1.0:
            fa, (r, E, LS, dl_mf) = formula_a(c, g, fam, rec, mu, B_rec=gw['B'], v_rec=gw['v'])
            fa_ext, _ = formula_a(c, g, fam, rec, mu)
        else:
            fa, (r, E, LS, dl_mf) = formula_a(c, g, fam, rec, mu)
            fa_ext = None
        P = PlaneV(c, g, fam, r, E)
        s_guess = fa['v'] / mu
        log(f'  mu = {fac:g} mend: plane fit residual {P.v4_res:.1e}; odd coefficients {P.v4[1]:+.1e} {P.v4[3]:+.1e};'
            f' (a) lam = {fa["lam"]:+.5f} [two {fa["two_field"]:+.5f}, mf {fa["dl_mf"]:+.5f}, 1loop {fa["dl_1loop"]:+.5f}]')
        s0, hist = vacuum_and_tuning(P, s_guess, log)
        val = valley(P, s0)
        fb = formula_b(P, s0)
        lam_val = 4 * val['a4'] + dl_mf
        lam_b = fb['two_field_b'] + dl_mf
        Mh_val, _ = G.Mh_of_at(lam_val, mu)
        Mh_a, _ = G.Mh_of_at(fa['lam'], mu)
        row = dict(fac=fac, mu=mu, s0=s0, v_GeV=s0 * mu, mt2=P.mt2, mt2_tree_start=hist[0][2], a=fa, a_ext=fa_ext,
                   valley=val, b=fb, lam_val=lam_val, lam_b=lam_b, Mh_val=Mh_val, Mh_a=Mh_a,
                   control_b_vs_val=abs(lam_b - lam_val), control_a2_rel=abs(val['a2']) / max(abs(val['a4']), 1e-30))
        out['scales'].append(row)
        log(f'    valley: a2 {val["a2"]:+.2e} a4 {val["a4"]:+.6f} (drop-last {val["a4_drop_last"]:+.6f}) -> lam_val '
            f'{lam_val:+.5f} (M_h {Mh_val}); (b) {lam_b:+.5f} [B_eff {fb["B_eff"]:.5f} K_eff {fb["K_eff"]:+.5f} '
            f'K_tree {fb["K_tree"]:+.5f} dK1 {fb["dK1"]:+.5f} Lam_eff {fb["Lam_eff"]:+.5f} Lam_tree {fb["Lam_tree"]:+.5f}]'
            f'  ({round(time.time() - t0)} s)')
    lv = [r_['lam_val'] for r_ in out['scales']]; la = [r_['a']['lam'] for r_ in out['scales']]
    out['spread_val'] = float(max(lv) - min(lv)); out['spread_a'] = float(max(la) - min(la))
    out['shift_at_mend'] = float(out['scales'][0]['lam_val'] - out['scales'][0]['a']['lam'])
    out['sec'] = round(time.time() - t0, 1)
    log(f'  summary: shift at mend {out["shift_at_mend"]:+.5f}; spread lam_val {out["spread_val"]:.5f}; spread (a) '
        f'{out["spread_a"]:.5f}; stored lam_mR {out["stored"]["lam_mR"]}')
    (HERE / 'out' / f'ha1_{k}.json').write_text(json.dumps(G.clean(out), indent=1), encoding='utf-8')


# ----------------------------------------------------------------------------------------------- HA2 + HA3
def dlmf_cut(c, r, lam_h, Ehess, tol):
    Bb = S.M.B; eps = 1e-4
    Hp = np.tensordot(c, np.array(Bb.hess(n + eps * r)), axes=1); Hm = np.tensordot(c, np.array(Bb.hess(n - eps * r)), axes=1)
    J = ((Hp - Hm) / (2 * eps)) @ r
    Hh_ = np.tensordot(c, S.H_D5, axes=1).copy() + Ehess
    for i in H.DOUB:
        Hh_[i, i] -= lam_h
    Q = H.heavy_basis(Hh_, r, tol=tol)
    Hh = Q.T @ Hh_ @ Q; Jh = Q.T @ J
    return float(-0.5 * Jh @ np.linalg.solve(Hh, Jh)), J, Hh_


def ha23():
    t0 = time.time()
    sols = all_solutions()
    print(f'HA2/HA3 at {len(sols)} solutions', flush=True)
    rows = []
    for i, sol in enumerate(sols):
        rec, st, lN, rr = recompute(sol)
        c = np.array(rr['c_m'], float)
        bl, LS, h, r, E, hbd = light_at(c, rec)
        Eh = hs.E_hess(E)
        w4 = np.array(LS['eig']); lam = LS['lam']
        wt = w4 - lam
        M4 = LS['M4']; wv, U = np.linalg.eigh(M4)
        dl6, J, Hh_ = dlmf_cut(c, r, lam, Eh, 1e-6)
        dl12, _, _ = dlmf_cut(c, r, lam, Eh, 1e-12)
        partners = []
        for j in range(4):
            gap = float(wv[j] - lam)
            if abs(np.vdot(U[:, j], h)) > 0.999:
                continue
            if 0 < gap < 1e-6 or abs(gap) < 1e-6:
                rp = H.real_dir(U[:, j])
                Jp = float(rp @ J)
                partners.append(dict(gap=gap, J=Jp, omitted=(-0.5 * Jp * Jp / gap) if gap > 0 else None))
        wu = np.linalg.eigvalsh(np.real(bl['Mu'])); wd = np.linalg.eigvalsh(np.real(bl['Md']))
        wmin = float(min(wu[0], wd[0])); En = float(LS['Enorm'])
        (lD, Kp, Lh), _ = H.plane(c, r)
        K = Kp + (lam - hbd) / 2
        floor = (wmin - En) / 2
        row = dict(i=i, src=sol['src'], tanb=rec['tanb'], sig=rec['sig'], M4_tuned=wt.tolist(), partners=partners,
                   dl_mf_cut6=dl6, dl_mf_cut12=dl12, dl_mf_record=(rec.get('match') or {}).get('dl_mf'),
                   w_min=wmin, Enorm=En, K=K, floor=floor, floor_holds=bool(K >= floor - 1e-6), K_rec=(rec.get('match') or {}).get('K'))
        rows.append(row)
        print(f'{i:2d} {sol["src"]:10s} tb {rec["tanb"]:.3g} sig {rec["sig"]:+d}  tuned M4 {np.array2string(wt, precision=2)}'
              f'  partners {[(round(p["gap"], 9), round(p["J"], 6)) for p in partners]}  dl_mf {dl6:+.2e} / cut12 {dl12:+.2e}'
              f'  K {K:.5f} floor {floor:.5f} {"ok" if row["floor_holds"] else "FAIL"}  ({round(time.time() - t0)} s)', flush=True)
    res = dict(rows=rows, n=len(rows), floor_all=all(r_['floor_holds'] for r_ in rows),
               max_omitted=max([abs(p['omitted']) for r_ in rows for p in r_['partners'] if p['omitted'] is not None], default=0.0),
               max_dlmf_diff=max(abs(r_['dl_mf_cut12'] - r_['dl_mf_cut6']) for r_ in rows),
               floor_range=[min(r_['floor'] for r_ in rows), max(r_['floor'] for r_ in rows)],
               K_range=[min(r_['K'] for r_ in rows), max(r_['K'] for r_ in rows)], sec=round(time.time() - t0, 1))
    print('summary:', json.dumps(G.clean({k: v for k, v in res.items() if k != 'rows'})), flush=True)
    (HERE / 'out' / 'ha23.json').write_text(json.dumps(G.clean(res), indent=1), encoding='utf-8')


if __name__ == '__main__':
    if sys.argv[1] == 'ha1':
        ha1(int(sys.argv[2]))
    elif sys.argv[1] == 'ha23':
        ha23()
