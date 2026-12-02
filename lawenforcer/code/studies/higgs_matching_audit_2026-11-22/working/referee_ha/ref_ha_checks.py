"""Referee checks for audit HA (written by the referee, 22 Nov 2026). Read-only on the record and on the audit:
imports ../ha_run.py as a module (its import builds glhs_lib.HS and asserts the frozen prefixes; it writes nothing).
Writes only into this folder: ref_ha_checks.json (+ stdout captured to ref_ha_checks_run<N>_output.txt).

EXPECTED OUTCOME (written before the first run):
 C1 V1 spot-check: PlaneV.V1(s, h) with E = 0, m_t^2 = 0 equals glhs_lib.V1_full(s n + h r) to ~1e-10 relative, and
    PlaneV.tree equals c.B.val to ~1e-12; with E and m_t^2 on, PlaneV.V1 equals a direct Hessian build to ~1e-10.
    Normalisation: light vector masses at (s0, h small) are g_L^2 h^2/4 (W) and (g_L^2 + g_Y^2) h^2/4 (Z), and the top
    singular value is y_t h / sqrt2, so r is a canonically normalised real field and lambda = 4 a4 is the SM lambda.
 C2 RG consistency: (FastBeta.beta - its gamma term).B.val(phi) = STr M^4(phi)/(32 pi^2) to < 1e-6 relative at random
    phi and at n_D5 (there it is 2B of cw_AB). So the record's running is CS-consistent with V1 at one loop.
 C3 The extended-convention v(mu) rises by ~2x between mend and 4 mend; its rate is carried by the running of the
    one-loop coefficients A and B (a two-loop effect), not by a mismatch of beta(lambda_D5) and 2B; the gamma term
    is < 10 % of it. B is dominated by heavy scalars.
 C4 Light (SM-side) loops in the valley: dropping the 12 lightest vectors and all fermions (no heavy fermions exist at
    f = 1e-5) lowers lambda_val at point 1 (mu = mend) by 0.002-0.008 (top-dominated), enough to remove point 1's
    'gained vacuum' (threshold about -0.1219). Dropping also the light scalars (D5 Goldstones, radial, light doublet
    multiplet) moves it by a further ~0.001-0.004.
 C5 Point 5 with GL-HS's own _sc setting (mu_m, matched g and y_t) reproduces the stored lam_mR to < 1e-4; the audit's
    point-5 numbers were computed at the m_R setting.
 C6 SM running of lambda from mend to 4 mend is +0.003 to +0.006 at lambda ~ -0.12 to -0.18: a small part of the
    0.11-0.16 spread.
Usage: py -3.11 ref_ha_checks.py
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
sys.path.insert(0, str(WORK))
T0 = time.time()
import ha_run as HA   # noqa: E402  (builds HS; asserts HA's and GL-HS's frozen prefixes)
G = HA.G; hs = HA.hs; S = HA.S; H = HA.H; C = HA.C; B = HA.B; n = HA.n
K16 = 16 * math.pi ** 2
OUT = {}


def log(*a):
    print(*a, flush=True)


log(f'HS built and HA imported ({time.time() - T0:.0f} s); |n| = {np.linalg.norm(S.nD5):.15f}')
sols = HA.all_solutions()


def setup(k, sol=None, st_override=None):
    sol = sol or HA.pick(sols, *HA.HA1_PTS[k])
    rec = sol['rec']
    if st_override is None:
        rec, st, lN, rr = HA.recompute(sol)
    else:
        st, lN = st_override, 1e4
        rr = HA.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
        assert rr['adm']
    return sol, rec, st, lN, rr


def couplings(rr, mu):
    tt = math.log(mu)
    c = np.array(rr['sd'].sol(tt), float); v = np.array(rr['su'].sol(tt), float)
    g, fam = hs.unpack(v)
    return c, v, g, fam


def stv1(P, s, h, Ms_direct):
    """V1 with a directly built scalar mass matrix (vectors and fermions as PlaneV)."""
    ms = np.linalg.eigvalsh(Ms_direct)
    mv = np.linalg.eigvalsh(s * s * P.Vn + h * h * P.Vr + 2 * s * h * P.Vx)
    mf = []
    for Fn, Fr in zip(P.Fn, P.Fr):
        mf += list(np.linalg.svd(s * Fn + h * Fr, compute_uv=False) ** 2)
    mf = np.array(mf)

    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]
        return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    return HA.K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2))


# =============================================================================================== C1
log('\n=== C1: V1 spot-check and normalisation (point 1, mu = mend)')
sol1, rec1, st1, lN1, rr1 = setup(1)
mu1 = st1.mend
c, v, g, fam = couplings(rr1, mu1)
bl, LS, hvec, r, E, hbd = HA.light_at(c, rec1)
P0 = HA.PlaneV(c, g, fam, r, np.zeros((2, 2)))
P0.mt2 = 0.0
c1 = []
for s_, h_ in [(2.0, 0.1), (2.18, 0.0), (1.3, 0.4), (0.7, 1.1)]:
    phi = s_ * n + h_ * r
    a1 = P0.V1(s_, h_); b1 = G.V1_full(hs, phi, c, g, fam, 1.0)
    a0 = P0.tree(s_, h_); b0 = float(c @ B.val(phi))
    c1.append(dict(s=s_, h=h_, V1_plane=a1, V1_full=b1, rel=abs(a1 - b1) / abs(b1), tree_plane=a0, tree_direct=b0,
                   tree_rel=abs(a0 - b0) / max(abs(b0), 1e-300)))
    log(f'  (s, h) = ({s_}, {h_}): PlaneV.V1 {a1:+.12e}  V1_full {b1:+.12e}  rel {abs(a1 - b1) / abs(b1):.1e};'
        f'  tree {a0:+.12e} vs {b0:+.12e}')
# with E and mt2 on: direct Hessian
P1 = HA.PlaneV(c, g, fam, r, E)
P1.mt2 = -0.31
E1 = hs.E_hess(E)
c1E = []
for s_, h_ in [(2.18, 0.05), (1.5, 0.3)]:
    phi = s_ * n + h_ * r
    Hd = np.tensordot(c, np.array(B.hess(phi)), axes=1) + s_ * s_ * E1
    Hd[np.diag_indices_from(Hd)] += P1.mt2 * HA.PD
    a1 = P1.V1(s_, h_); b1 = stv1(P1, s_, h_, Hd)
    c1E.append(dict(s=s_, h=h_, V1_plane=a1, V1_direct=b1, rel=abs(a1 - b1) / abs(b1)))
    log(f'  E, m_t^2 on, (s, h) = ({s_}, {h_}): PlaneV.V1 {a1:+.12e} direct {b1:+.12e} rel {abs(a1 - b1) / abs(b1):.1e}')
log(f'  r in DOUB: |r outside DOUB| = {np.abs(np.delete(r, H.DOUB)).max():.1e}; |r| = {np.linalg.norm(r):.12f};'
    f' |E| = {LS["Enorm"]:.3e}; r.E1.r = {float(r @ E1 @ r):+.3e}; n in Rblock: {np.abs(np.delete(n, hs.Rblock)).max():.1e}')
# normalisation: light vectors and the top at small h
s_ = 2.18; h_ = 1e-3
gg = {0: g['4'], 1: g['L'], 2: g['R']}
mv = np.sort(np.linalg.eigvalsh(C.mass2(s_ * n + h_ * r, gg)))
light_v = mv[:14] / h_ ** 2
gY2 = 1.0 / (1.0 / g['R'] ** 2 + (2.0 / 3.0) / g['4'] ** 2)
sv = []
for Fn, Fr in zip(P0.Fn, P0.Fr):
    sv += list(np.linalg.svd(s_ * Fn + h_ * Fr, compute_uv=False))
sv = np.sort(np.array(sv))[::-1]
log(f'  lightest 14 vector m^2/h^2: {np.array2string(light_v, precision=5)}')
log(f'  expected W g_L^2/4 = {g["L"] ** 2 / 4:.5f}, Z (g_L^2 + g_Y^2)/4 = {(g["L"] ** 2 + gY2) / 4:.5f} (g_Y^2 from'
    f' 1/g_R^2 + (2/3)/g_4^2: {gY2:.5f})')
log(f'  largest 8 fermion singular values / h: {np.array2string(sv[:8] / h_, precision=5)}; y_t/sqrt2 = '
    f'{st1.yt / math.sqrt(2):.5f} (setting y_t {st1.yt:.5f}); heaviest Majorana-type at h=0: '
    f'{max(np.linalg.svd(s_ * Fn, compute_uv=False).max() for Fn in P0.Fn):.2e}')
OUT['C1'] = dict(points=c1, with_E=c1E, light_vec_over_h2=light_v.tolist(), W_exp=g['L'] ** 2 / 4,
                 Z_exp=(g['L'] ** 2 + gY2) / 4, top_sv_over_h=(sv[:8] / h_).tolist(), yt_over_sqrt2=st1.yt / math.sqrt(2))

# =============================================================================================== C2 + C3
log('\n=== C2/C3: RG consistency and the vacuum drift (point 1)')
FB = hs.FB
groups = S.groups


def beta_parts(c, v):
    bt = FB.beta(c, v)
    g2 = v[:3] ** 2; Y = v[3:3 + 3 * FB.ns].reshape(3, FB.ns)
    gam = FB.Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (FB.C2m @ g2)
    bgam = (FB.deg @ gam) * c / K16
    return bt, bgam, gam / K16


def strM4(c, g, fam, phi):
    Hs = np.tensordot(c, np.array(B.hess(phi)), axes=1)
    MV = C.mass2(phi, {0: g['4'], 1: g['L'], 2: g['R']})
    tf = 0.0
    for cp in fam:
        MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names)
        A2 = MF @ MF.conj().T
        tf += float(np.real(np.trace(A2 @ A2)))
    return float(np.trace(Hs @ Hs)), float(3 * np.trace(MV @ MV)), -2 * tf


rng = np.random.default_rng(2026)
c2 = []
for fac in (1.0, 4.0):
    c_, v_, g_, fam_ = couplings(rr1, mu1 * fac)
    bt, bgam, gam = beta_parts(c_, v_)
    for lab, phi in [('n_D5', S.nD5), ('n+0.4r', S.nD5 + 0.4 * r), ('rand1', rng.normal(size=C.n)),
                     ('rand2', rng.normal(size=C.n))]:
        phi = np.asarray(phi, float); phi = phi / np.linalg.norm(phi)
        lhs = float((bt - bgam) @ B.val(phi))
        ps = strM4(c_, g_, fam_, phi)
        rhs = sum(ps) / (32 * math.pi ** 2)
        c2.append(dict(fac=fac, phi=lab, lhs=lhs, rhs=rhs, rel=abs(lhs - rhs) / abs(rhs), parts=ps))
        log(f'  mu = {fac:g} mend, phi = {lab:7s}: (beta - gamma term).B(phi) {lhs:+.10e}  STr M^4/(32 pi^2) {rhs:+.10e}'
            f'  rel {abs(lhs - rhs) / abs(rhs):.1e}  [S {ps[0]:+.4e} V {ps[1]:+.4e} F {ps[2]:+.4e}]')
    log(f'  groups {groups}; gamma (per e-fold) {np.array2string(gam, precision=5)}')
OUT['C2'] = c2

iR = [i for i, gname in enumerate(groups) if gname == 'R']
tg = np.linspace(math.log(mu1), math.log(4 * mu1), 9)
rows = []
for t in tg:
    c_, v_, g_, fam_ = couplings(rr1, math.exp(t))
    bt, bgam, gam = beta_parts(c_, v_)
    lamD = float(c_ @ S.vD5)
    A_, B_, parts = S.cw_AB(c_, g_, fam_)
    lnv = t - (lamD + A_) / (2 * B_) - 0.25
    rows.append(dict(t=t, mu_over_mend=math.exp(t) / mu1, lamD=lamD, A=A_, B=B_, beta_lamD=float(bt @ S.vD5),
                     gamma_term=float(bgam @ S.vD5), gammaR=float(gam[iR[0]]) if iR else None, lnv=lnv,
                     v=math.exp(lnv), Bparts=parts, cmax=float(np.abs(c_).max())))
for i, rw in enumerate(rows):
    log(f'  mu/mend {rw["mu_over_mend"]:.3f}: lamD {rw["lamD"]:+.6f} A {rw["A"]:+.6f} B {rw["B"]:.6f} '
        f'[S {rw["Bparts"]["B_scalar"]:.5f} V {rw["Bparts"]["B_vector"]:.5f} F {rw["Bparts"]["B_fermion"]:+.1e}]'
        f'  beta(lamD) {rw["beta_lamD"]:+.6f} vs 2B + gamma term {2 * rw["B"] + rw["gamma_term"]:+.6f}'
        f' (gamma term {rw["gamma_term"]:+.2e}, gamma_R {rw["gammaR"]:+.4f})  v_EXT {rw["v"]:.4e}  max|c| {rw["cmax"]:.3f}')
# decomposition of d ln v / dt at interior grid points (central differences)
dec = []
for i in range(1, len(rows) - 1):
    a, b, m = rows[i - 1], rows[i + 1], rows[i]
    dt = b['t'] - a['t']
    dlnv = (b['lnv'] - a['lnv']) / dt
    Ap = (b['A'] - a['A']) / dt; Bp = (b['B'] - a['B']) / dt
    res = m['beta_lamD'] - 2 * m['B'] - m['gamma_term']
    terms = dict(gamma=-m['gamma_term'] / (2 * m['B']), mismatch=-res / (2 * m['B']), Aprime=-Ap / (2 * m['B']),
                 Bprime=(m['lamD'] + m['A']) * Bp / (2 * m['B'] ** 2))
    dec.append(dict(mu_over_mend=m['mu_over_mend'], dlnv_dt=dlnv, sum_terms=sum(terms.values()), dlnB_dt=Bp / m['B'],
                    **terms))
    log(f'  d ln v/dt at {m["mu_over_mend"]:.3f} mend: observed {dlnv:+.4f}; terms: gamma {terms["gamma"]:+.4f}, '
        f'beta-2B mismatch {terms["mismatch"]:+.2e}, A\' {terms["Aprime"]:+.4f}, B\' {terms["Bprime"]:+.4f} '
        f'(sum {sum(terms.values()):+.4f}); d ln B/dt {Bp / m["B"]:+.3f}')
OUT['C3'] = dict(rows=rows, decomposition=dec, Lb=rec1['Lb'], Lb_over_mend=rec1['Lb'] / mu1)
log(f'  Lb / mend = {rec1["Lb"] / mu1:.2f} (Lb {rec1["Lb"]:.4e})')


# =============================================================================================== C4
class PlaneVX(HA.PlaneV):
    """HA's PlaneV with optional removal of light modes: the drop_v lightest vectors, all fermions, and/or the scalar
    subspace L (projected out with a fixed complement basis Qs, as the record's V1_heavy_E does)."""

    def __init__(self, base, drop_v=0, drop_f=False, Qs=None):
        self.__dict__.update(base.__dict__)
        self.drop_v = drop_v; self.drop_f = drop_f; self.Qs = Qs

    def V1(self, s, h):
        Ms = s * s * self.Hn + h * h * self.Hr + 2 * s * h * self.Hx + s * s * self.E1
        Ms[np.diag_indices_from(Ms)] += self.mt2 * HA.PD
        if self.Qs is not None:
            Ms = self.Qs.T @ Ms @ self.Qs
        ms = np.linalg.eigvalsh(Ms)
        mv = np.sort(np.linalg.eigvalsh(s * s * self.Vn + h * h * self.Vr + 2 * s * h * self.Vx))[self.drop_v:]
        mf = []
        if not self.drop_f:
            for Fn, Fr in zip(self.Fn, self.Fr):
                mf += list(np.linalg.svd(s * Fn + h * Fr, compute_uv=False) ** 2)
        mf = np.array(mf)

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)) if len(m2) else 0.0
        return HA.K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2))


def light_scalar_basis(r):
    """complement of span{T^a n (D5 Goldstones), n, r, T_u r (u: generators that leave n invariant)}."""
    Tn = C.t @ n                                    # (ngen, N)
    U, sv, _ = np.linalg.svd(Tn, full_matrices=True)
    rank = int((sv > 1e-9 * sv.max()).sum())
    null = U[:, rank:]                              # unbroken combinations
    Tu = np.einsum('ga,gij->aij', null, C.t)
    ew = np.array([Tu[a] @ r for a in range(Tu.shape[0])])
    L = np.concatenate([Tn.T, n[:, None], r[:, None], ew.T], axis=1)
    UL, sL, _ = np.linalg.svd(L, full_matrices=False)
    UL = UL[:, sL > 1e-9 * sL.max()]
    Pp = np.eye(C.n) - UL @ UL.T
    w, V = np.linalg.eigh(Pp)
    return V[:, w > 0.5], UL.shape[1], rank, null.shape[1]


def lam_fixed_s(P, s0, ts=(0.01, 0.015, 0.02, 0.025, 0.03, 0.035)):
    ts = np.array(ts) * s0
    f0 = P.V(s0, 0.0)
    yy = np.array([P.V(s0, t) - f0 for t in ts])
    X = np.vstack([ts ** 2, ts ** 4, ts ** 6]).T
    co, *_ = np.linalg.lstsq(X, yy, rcond=None)
    return float(co[1]), float(co[0])


def run_variant(P, s_guess, dl_mf, mu, tag):
    lines = []
    s0, hist = HA.vacuum_and_tuning(P, s_guess, lambda s: lines.append(s))
    val = HA.valley(P, s0); fb = HA.formula_b(P, s0)
    lam_val = 4 * val['a4'] + dl_mf; lam_b = fb['two_field_b'] + dl_mf
    Mh, _ = G.Mh_of_at(lam_val, mu)
    return dict(tag=tag, s0=s0, mt2=P.mt2, lam_val=lam_val, lam_b=lam_b, a2=val['a2'], a4_drop_last=val['a4_drop_last'],
                B_eff=fb['B_eff'], K_eff=fb['K_eff'], Lam_eff=fb['Lam_eff'], Mh=Mh)


def c4_point(k, sol=None, st_override=None, facs=(1.0,)):
    sol, rec, st, lN, rr = setup(k, sol, st_override)
    res = dict(k=k, src=sol['src'], tanb=rec['tanb'], sig=rec['sig'], mend=st.mend,
               stored=(rec.get('match') or {}).get('lam_mR'), scales=[])
    for fac in facs:
        mu = st.mend * fac
        c_, v_, g_, fam_ = couplings(rr, mu)
        if fac == 1.0:
            fa, (r_, E_, LS_, dl_mf) = HA.formula_a(c_, g_, fam_, rec, mu, B_rec=rr['gw']['B'], v_rec=rr['gw']['v'])
        else:
            fa, (r_, E_, LS_, dl_mf) = HA.formula_a(c_, g_, fam_, rec, mu)
        base = HA.PlaneV(c_, g_, fam_, r_, E_)
        s_guess = fa['v'] / mu
        row = dict(fac=fac, a_lam=fa['lam'], thr=G.lam_at(1e-4, mu))
        full = run_variant(PlaneVX(base), s_guess, dl_mf, mu, 'full')
        # per-class Lambda at fixed s0, with the full tuning
        Pf = PlaneVX(base); Pf.mt2 = full['mt2']
        Lf, a2f = lam_fixed_s(Pf, full['s0'])
        Pv = PlaneVX(base, drop_v=12); Pv.mt2 = full['mt2']
        Lv, a2v = lam_fixed_s(Pv, full['s0'])
        Pfe = PlaneVX(base, drop_f=True); Pfe.mt2 = full['mt2']
        Lfe, a2fe = lam_fixed_s(Pfe, full['s0'])
        fmax = max(float(np.linalg.svd(full['s0'] * Fn, compute_uv=False).max()) for Fn in base.Fn)
        vf = run_variant(PlaneVX(base, drop_v=12, drop_f=True), s_guess, dl_mf, mu, 'no light V,F')
        Qs, dimL, rankG, nun = light_scalar_basis(r_)
        vfs = run_variant(PlaneVX(base, drop_v=12, drop_f=True, Qs=Qs), s_guess, dl_mf, mu, 'no light V,F,S')
        row.update(full=full, noVF=vf, noVFS=vfs, dLam_vectors=Lf - Lv, dLam_fermions=Lf - Lfe,
                   dlam_vectors=4 * (Lf - Lv), dlam_fermions=4 * (Lf - Lfe), a2_shift_check=(a2f, a2v, a2fe),
                   fermion_max_mass_at_h0=fmax, dimL=dimL, rank_Goldstone=rankG, n_unbroken=nun)
        res['scales'].append(row)
        log(f'  point {k} ({sol["src"]} tb {rec["tanb"]:.3g} sig {rec["sig"]:+d}) mu = {fac:g} mend: (a) {fa["lam"]:+.5f};'
            f' vacuum threshold {row["thr"]:+.5f}')
        for vv in (full, vf, vfs):
            log(f'    {vv["tag"]:15s}: s0 {vv["s0"]:.6f} m_t^2 {vv["mt2"]:+.6f} lam_val {vv["lam_val"]:+.5f} (b) {vv["lam_b"]:+.5f}'
                f' a2 {vv["a2"]:+.1e} B_eff {vv["B_eff"]:.5f} K_eff {vv["K_eff"]:+.5f} Lam_eff {vv["Lam_eff"]:+.5f}  M_h {vv["Mh"]}')
        log(f'    fixed-s split: 4 dLam(light vectors) {4 * (Lf - Lv):+.5f}, 4 dLam(fermions) {4 * (Lf - Lfe):+.5f};'
            f' a2 at fixed s (full, -V, -F) {a2f:+.1e} {a2v:+.1e} {a2fe:+.1e}; max fermion mass at h = 0 {fmax:.1e};'
            f' dim L {dimL} (Goldstone rank {rankG}, unbroken {nun})  ({time.time() - T0:.0f} s)')
    return res


log('\n=== C4: light (SM-side) loops in the valley')
c4 = [c4_point(1)]
for k in (0, 2, 3, 4):
    c4.append(c4_point(k))
OUT['C4'] = c4
json.dump(G.clean(OUT), open(HERE / 'ref_ha_checks.json', 'w', encoding='utf-8'), indent=1)

# =============================================================================================== C5
log('\n=== C5: point 5 with GL-HS\'s own _sc setting')
GLM = HA.NOTES / 'gl_mechanisms_2026-11-06'
SC = None
for kk in range(3):
    d = json.load(open(GLM / 'glw' / 'glw_thr_out' / f'worker{kk}.json', encoding='utf-8'))
    for cc in d['combos']:
        if cc['fit'] == 'F:0.8' and cc.get('sc') and tuple(cc['case']) == (1e-05, 'H'):
            SC = cc['sc']
st5 = G.Setting(1e-05, 'H', mend=SC['mu_m'], g0={'4': SC['g4_match'], 'L': SC['gL_match'], 'R': SC['gL_match']},
                yt=SC['yt_match'], label='mu_m')
sol5 = HA.pick(sols, *HA.HA1_PTS[5])
log(f'  record setting tag {sol5["rec"].get("setting")}; mu_m {SC["mu_m"]:.6e} (audit used {G.MR:.6e}); g4 {SC["g4_match"]:.6f}'
    f' gL {SC["gL_match"]:.6f} yt {SC["yt_match"]:.6f}')
c5 = c4_point(5, sol=sol5, st_override=st5, facs=(1.0, 2.0, 4.0))
c5['a_vs_stored'] = c5['scales'][0]['a_lam'] - c5['stored']
log(f'  (a) at mu_m with the _sc setting {c5["scales"][0]["a_lam"]:+.7f} vs stored {c5["stored"]:+.7f}:'
    f' diff {c5["a_vs_stored"]:+.1e}')
OUT['C5'] = c5
json.dump(G.clean(OUT), open(HERE / 'ref_ha_checks.json', 'w', encoding='utf-8'), indent=1)

# =============================================================================================== C6
log('\n=== C6: SM running of lambda between mend and 4 mend')
c6 = []
for k in range(6):
    d = json.loads((WORK / 'out' / f'ha1_{k}.json').read_text(encoding='utf-8'))
    mend = d['mend']; l1 = d['scales'][0]['lam_val']; l4 = d['scales'][2]['lam_val']
    f = lambda x: G.L.sm_run(x, mu1=mend).y[4, -1] - l1
    x = brentq(f, -0.3, 0.4, xtol=1e-12)
    l4sm = float(G.L.sm_run(x, mu1=4 * mend).y[4, -1])
    c6.append(dict(k=k, lam_mend=l1, lam_4mend=l4, lam_sm_4mend=l4sm, sm_shift=l4sm - l1, net_spread=l4 - l4sm))
    log(f'  point {k}: lam_val(mend) {l1:+.5f} -> SM-run to 4 mend {l4sm:+.5f} (SM shift {l4sm - l1:+.5f});'
        f' lam_val(4 mend) {l4:+.5f}; net {l4 - l4sm:+.5f}')
OUT['C6'] = c6
OUT['sec'] = round(time.time() - T0, 1)
json.dump(G.clean(OUT), open(HERE / 'ref_ha_checks.json', 'w', encoding='utf-8'), indent=1)
log(f'\ndone ({time.time() - T0:.0f} s)')
