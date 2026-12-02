"""Referee scale check for audit HA (written by the referee, 22 Nov 2026). Read-only; imports ../ha_run.py.
Writes only ref_ha_scale.json in this folder (+ stdout to ref_ha_scale_run<N>_output.txt).

Question: does the scale instability survive when the light modes (12 lightest vectors, all fermions, and the scalar
subspace of the D5 Goldstones, the radial mode and the light doublet multiplet) are removed from V1, i.e. with the
record's heavy-only convention inside the direct valley?
EXPECTED OUTCOME (written before the first run): yes. With the light modes removed, lambda_val still rises by
0.09-0.16 between mend and 4 mend at points 1, 4 and 0 (UNSTABLE); the light-mode removal changes each spread by
less than 0.03 (largest at point 4, where lambda_D5(mend) ~ 0 makes the D5 Goldstones nearly massless at mend).
Usage: py -3.11 ref_ha_scale.py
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
WORK = HERE.parent
sys.path.insert(0, str(WORK))
T0 = time.time()
import ha_run as HA   # noqa: E402
G = HA.G; hs = HA.hs; S = HA.S; H = HA.H; C = HA.C; n = HA.n


def log(*a):
    print(*a, flush=True)


class PlaneVX(HA.PlaneV):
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
    Tn = C.t @ n
    U, sv, _ = np.linalg.svd(Tn, full_matrices=True)
    rank = int((sv > 1e-9 * sv.max()).sum())
    null = U[:, rank:]
    Tu = np.einsum('ga,gij->aij', null, C.t)
    ew = np.array([Tu[a] @ r for a in range(Tu.shape[0])])
    L = np.concatenate([Tn.T, n[:, None], r[:, None], ew.T], axis=1)
    UL, sL, _ = np.linalg.svd(L, full_matrices=False)
    UL = UL[:, sL > 1e-9 * sL.max()]
    w, V = np.linalg.eigh(np.eye(C.n) - UL @ UL.T)
    return V[:, w > 0.5]


def run_variant(P, s_guess, dl_mf, mu):
    s0, hist = HA.vacuum_and_tuning(P, s_guess, lambda s: None)
    val = HA.valley(P, s0); fb = HA.formula_b(P, s0)
    lam_val = 4 * val['a4'] + dl_mf
    Mh, _ = G.Mh_of_at(lam_val, mu)
    return dict(s0=s0, v_GeV=s0 * mu, mt2=P.mt2, lam_val=lam_val, lam_b=fb['two_field_b'] + dl_mf, a2=val['a2'],
                B_eff=fb['B_eff'], K_eff=fb['K_eff'], Lam_eff=fb['Lam_eff'], Mh=Mh)


sols = HA.all_solutions()
OUT = []
for k in (4, 1, 0):
    sol = HA.pick(sols, *HA.HA1_PTS[k])
    rec, st, lN, rr = HA.recompute(sol)
    d = json.loads((WORK / 'out' / f'ha1_{k}.json').read_text(encoding='utf-8'))
    res = dict(k=k, src=sol['src'], scales=[])
    for fac in (1.0, 2.0, 4.0):
        mu = st.mend * fac; tt = math.log(mu)
        c = np.array(rr['sd'].sol(tt), float); g, fam = hs.unpack(rr['su'].sol(tt))
        if fac == 1.0:
            fa, (r, E, LS, dl_mf) = HA.formula_a(c, g, fam, rec, mu, B_rec=rr['gw']['B'], v_rec=rr['gw']['v'])
        else:
            fa, (r, E, LS, dl_mf) = HA.formula_a(c, g, fam, rec, mu)
        base = HA.PlaneV(c, g, fam, r, E)
        vv = run_variant(PlaneVX(base, drop_v=12, drop_f=True, Qs=light_scalar_basis(r)), fa['v'] / mu, dl_mf, mu)
        full = d['scales'][[1.0, 2.0, 4.0].index(fac)]
        res['scales'].append(dict(fac=fac, heavy=vv, full_lam_val=full['lam_val'], a_lam=fa['lam'],
                                  lamD=float(c @ S.vD5)))
        log(f'point {k} mu = {fac:g} mend: heavy-only valley lam {vv["lam_val"]:+.5f} (b) {vv["lam_b"]:+.5f} a2 {vv["a2"]:+.1e}'
            f' B_eff {vv["B_eff"]:.5f} K_eff {vv["K_eff"]:+.5f} Lam_eff {vv["Lam_eff"]:+.5f} s0 {vv["s0"]:.4f} M_h {vv["Mh"]};'
            f' full-V1 (audit) {full["lam_val"]:+.5f}; (a) {fa["lam"]:+.5f}; lamD {float(c @ S.vD5):+.5f}'
            f'  ({time.time() - T0:.0f} s)')
    lh = [x['heavy']['lam_val'] for x in res['scales']]
    res['spread_heavy'] = max(lh) - min(lh); res['spread_full'] = d['spread_val']
    log(f'  point {k}: spread heavy-only {res["spread_heavy"]:.5f} vs full-V1 {res["spread_full"]:.5f}')
    OUT.append(res)
    json.dump(G.clean(OUT), open(HERE / 'ref_ha_scale.json', 'w', encoding='utf-8'), indent=1)
log(f'done ({time.time() - T0:.0f} s)')
