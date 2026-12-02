"""Referee check for audit HA (written by the referee, 22 Nov 2026): point 3 (HSM t0*, tan b 0.8, sig -1) with the
light modes removed from V1 (as ref_ha_scale.py), at mend, 2 mend and 4 mend. Read-only; imports ../ha_run.py and
./ref_ha_scale.py's helpers are re-declared here (that script runs on import).
EXPECTED OUTCOME (written before the run): at 4 mend lambda_val drops from the audit's -0.0124 (124.2 GeV) by
0.005-0.010, to about -0.018 to -0.022, i.e. at or just below the lower edge of the window (M_h ~ 121-123 GeV).
Writes ref_ha_pt3.json (+ stdout to ref_ha_pt3_run<N>_output.txt).
Usage: py -3.11 ref_ha_pt3.py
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
G = HA.G; hs = HA.hs; S = HA.S; C = HA.C; n = HA.n


class PlaneVX(HA.PlaneV):
    def __init__(self, base, Qs):
        self.__dict__.update(base.__dict__)
        self.Qs = Qs

    def V1(self, s, h):
        Ms = s * s * self.Hn + h * h * self.Hr + 2 * s * h * self.Hx + s * s * self.E1
        Ms[np.diag_indices_from(Ms)] += self.mt2 * HA.PD
        ms = np.linalg.eigvalsh(self.Qs.T @ Ms @ self.Qs)
        mv = np.sort(np.linalg.eigvalsh(s * s * self.Vn + h * h * self.Vr + 2 * s * h * self.Vx))[12:]

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)) if len(m2) else 0.0
        return HA.K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3))


def light_scalar_basis(r):
    Tn = C.t @ n
    U, sv, _ = np.linalg.svd(Tn, full_matrices=True)
    rank = int((sv > 1e-9 * sv.max()).sum())
    Tu = np.einsum('ga,gij->aij', U[:, rank:], C.t)
    ew = np.array([Tu[a] @ r for a in range(Tu.shape[0])])
    L = np.concatenate([Tn.T, n[:, None], r[:, None], ew.T], axis=1)
    UL, sL, _ = np.linalg.svd(L, full_matrices=False)
    UL = UL[:, sL > 1e-9 * sL.max()]
    w, V = np.linalg.eigh(np.eye(C.n) - UL @ UL.T)
    return V[:, w > 0.5]


sols = HA.all_solutions()
sol = HA.pick(sols, *HA.HA1_PTS[3])
rec, st, lN, rr = HA.recompute(sol)
out = []
for fac in (1.0, 2.0, 4.0):
    mu = st.mend * fac; tt = math.log(mu)
    c = np.array(rr['sd'].sol(tt), float); g, fam = hs.unpack(rr['su'].sol(tt))
    if fac == 1.0:
        fa, (r, E, LS, dl_mf) = HA.formula_a(c, g, fam, rec, mu, B_rec=rr['gw']['B'], v_rec=rr['gw']['v'])
    else:
        fa, (r, E, LS, dl_mf) = HA.formula_a(c, g, fam, rec, mu)
    P = PlaneVX(HA.PlaneV(c, g, fam, r, E), light_scalar_basis(r))
    s0, _ = HA.vacuum_and_tuning(P, fa['v'] / mu, lambda s: None)
    val = HA.valley(P, s0); fb = HA.formula_b(P, s0)
    lam = 4 * val['a4'] + dl_mf
    Mh, _ = G.Mh_of_at(lam, mu)
    lo, _ = G.Mh_of_at(-0.0179, mu) if fac == 1.0 else (None, None)
    out.append(dict(fac=fac, lam_val=lam, lam_b=fb['two_field_b'] + dl_mf, Mh=Mh, B_eff=fb['B_eff'], K_eff=fb['K_eff'],
                    Lam_eff=fb['Lam_eff'], s0=s0))
    print(f'point 3 mu = {fac:g} mend: heavy-only lam {lam:+.5f} (b) {fb["two_field_b"] + dl_mf:+.5f} M_h {Mh}; B_eff '
          f'{fb["B_eff"]:.5f} K_eff {fb["K_eff"]:+.5f} Lam_eff {fb["Lam_eff"]:+.5f}  ({time.time() - T0:.0f} s)', flush=True)
json.dump(G.clean(out), open(HERE / 'ref_ha_pt3.json', 'w', encoding='utf-8'), indent=1)
