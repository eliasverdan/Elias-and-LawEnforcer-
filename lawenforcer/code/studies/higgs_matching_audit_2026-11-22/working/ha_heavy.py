"""Audit HA, post-referee rerun (deviation D1 in ../DEVIATIONS_HA.txt; REFEREE_HA M1-M3). Main-session confirmation of the
referee's heavy-only valley numbers at points 1, 3 and 5, with point 5 at its own '_sc' setting.

Changes against ha_run.py's HA1:
 - V1 keeps only the modes massive at the vacuum (s0, 0), as the record's glhs_lib.V1_heavy_E does:
   - scalars: the complement of the D5 Goldstones (T n), n, r and the tuned zero modes (glh_lib heavy_basis at (s0, 0)
     with the one-loop-tuned mass);
   - vectors and fermions: the subspaces massive at (s0, 0).
   The SM-side loops (top, light nu_R / nu_tau, W, Z, photon, gluons, the light doublet) are left out.
 - GL-HS records whose setting ends in '_sc' get glhs_run's _sc Setting (mu_m and matched couplings from
   glw/glw_thr_out).
 - The composition overlap |r(mu).r(mu_m)| is reported at each scale.

EXPECTED OUTCOME (written before the first run): it reproduces the referee's heavy-only lambda_val (REFEREE_HA E):
 - pt 1: -0.1288 / -0.0462 / +0.0066;
 - pt 3: -0.1735 / -0.0825 / -0.0226;
 - pt 5: -0.1906 / -0.1191 / -0.0601;
 to about 0.002. The stored lam_mR is reproduced at point 5 with the _sc setting.

Usage: py -3.11 ha_heavy.py <k>   (k in 1, 3, 5). Output: out/ha_heavy_<k>.json; stdout to ha_heavy_<k>_run1_output.txt.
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
import ha_run as HA   # noqa: E402  (asserts PROTOCOL_HA's prefix and GL-HS's)

G = HA.G; hs = HA.hs; S = HA.S; H = HA.H; C = HA.C; n = HA.n
GLHS_DIR = HA.GLHS_DIR
SC = {}
for k in range(3):
    d = json.load(open(GLHS_DIR.parent / 'glw' / 'glw_thr_out' / f'worker{k}.json'))
    for c in d['combos']:
        if c['fit'] == 'F:0.8' and c.get('sc'):
            SC[tuple(c['case'])] = c['sc']


def setting_of(sol):
    rec = sol['rec']
    if sol['src'].startswith('GLHS') and str(rec.get('setting', '')).endswith('_sc'):
        sc = SC[(1e-05, 'H')]
        return G.Setting(1e-05, 'H', mend=sc['mu_m'], g0={'4': sc['g4_match'], 'L': sc['gL_match'], 'R': sc['gL_match']},
                         yt=sc['yt_match'], label='mu_m'), 1e4
    return HA.setting_of(sol)


class PlaneH(HA.PlaneV):
    """HA.PlaneV with the heavy-only one-loop potential (subspaces fixed at the vacuum)."""

    def set_heavy(self, s0):
        # light scalars: the D5 Goldstones T n, the radial n, r and the electroweak partners T_u r of r
        # (T_u: generators unbroken at D5). With the one-loop tuning the h multiplet is not a tree zero mode, so it is
        # removed explicitly; the rest of the 248 is kept as heavy.
        Tn = C.t @ n
        U, sv, _ = np.linalg.svd(Tn, full_matrices=True)
        rank = int((sv > 1e-9 * sv.max()).sum())
        unbroken = U[:, rank:]
        Tu = np.einsum('ga,gij->aij', unbroken, C.t)
        ew = np.array([Tu[a] @ self.r for a in range(Tu.shape[0])])
        L = np.concatenate([Tn.T, n[:, None], self.r[:, None], ew.T], axis=1)
        UL, sL, _ = np.linalg.svd(L, full_matrices=False)
        UL = UL[:, sL > 1e-9 * sL.max()]
        w, V = np.linalg.eigh(np.eye(C.n) - UL @ UL.T)
        self.Qs = V[:, w > 0.5]
        Mv = s0 * s0 * self.Vn
        wv, Vv = np.linalg.eigh(Mv); self.Qv = Vv[:, wv > 1e-8 * s0 * s0]
        self.Qf = []
        for Fn in self.Fn:
            A = (s0 * Fn) @ (s0 * Fn).conj().T
            w, U = np.linalg.eigh(A); self.Qf.append(U[:, w > 1e-8 * s0 * s0])
        return self.Qs.shape[1], self.Qv.shape[1], sum(q.shape[1] for q in self.Qf)

    def V1(self, s, h):
        if not hasattr(self, 'Qs'):
            return super().V1(s, h)
        Ms = s * s * self.Hn + h * h * self.Hr + 2 * s * h * self.Hx + s * s * self.E1
        Ms[np.diag_indices_from(Ms)] += self.mt2 * HA.PD
        ms = np.linalg.eigvalsh(self.Qs.T @ Ms @ self.Qs)
        mv = np.linalg.eigvalsh(self.Qv.T @ (s * s * self.Vn + h * h * self.Vr + 2 * s * h * self.Vx) @ self.Qv)
        mf = []
        for Fn, Fr, Q in zip(self.Fn, self.Fr, self.Qf):
            if Q.shape[1]:
                MF = s * Fn + h * Fr
                mf += list(np.linalg.eigvalsh(Q.conj().T @ (MF @ MF.conj().T) @ Q))
        mf = np.array(mf)

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)) if len(m2) else 0.0
        return HA.K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2))


def run(k):
    t0 = time.time()
    sols = HA.all_solutions()
    sol = HA.pick(sols, *HA.HA1_PTS[k])
    rec = sol['rec']; st, lN = setting_of(sol)
    rr = HA.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    gw = rr['gw']
    print(f'point {k}: {sol["src"]} setting {rec.get("setting")} mend {st.mend:.6e} conv {gw["conv"]}', flush=True)
    out = dict(k=k, src=sol['src'], setting=rec.get('setting'), mend=st.mend, stored=(rec.get('match') or {}).get('lam_mR'),
               scales=[])
    r0 = None
    for fac in (1.0, 2.0, 4.0):
        mu = st.mend * fac; tt = math.log(mu)
        c = np.array(rr['sd'].sol(tt), float); g, fam = hs.unpack(rr['su'].sol(tt))
        if fac == 1.0:
            fa, (r, E, LS, dl_mf) = HA.formula_a(c, g, fam, rec, mu, B_rec=gw['B'], v_rec=gw['v'])
            r0 = r
        else:
            fa, (r, E, LS, dl_mf) = HA.formula_a(c, g, fam, rec, mu)
        P = PlaneH(c, g, fam, r, E)
        s0, _ = HA.vacuum_and_tuning(P, fa['v'] / mu, lambda s: None)        # full-V1 vacuum and tuning first
        for it in range(6):                                                   # then heavy-only, re-tuned
            nh = P.set_heavy(s0)
            s0, _ = HA.vacuum_and_tuning(P, s0, lambda s: None)
        val = HA.valley(P, s0); fb = HA.formula_b(P, s0)
        lam_val = 4 * val['a4'] + dl_mf
        Mh, _ = G.Mh_of_at(lam_val, mu)
        row = dict(fac=fac, a_lam=fa['lam'], lam_val=lam_val, lam_b=fb['two_field_b'] + dl_mf, a2=val['a2'], Mh=Mh,
                   B_eff=fb['B_eff'], K_eff=fb['K_eff'], Lam_eff=fb['Lam_eff'], v_GeV=s0 * mu, heavy_dims=nh,
                   overlap_r_mu_m=float(abs(r @ r0)))
        out['scales'].append(row)
        print(f'  mu {fac:g} mend: (a) {fa["lam"]:+.5f}  heavy-only valley {lam_val:+.5f} (M_h {Mh})  (b) {row["lam_b"]:+.5f}'
              f'  a2 {val["a2"]:+.1e}  B_eff {fb["B_eff"]:.5f} K_eff {fb["K_eff"]:.5f} Lam_eff {fb["Lam_eff"]:.5f}'
              f'  heavy dims {nh}  |r.r0| {row["overlap_r_mu_m"]:.4f}  ({round(time.time() - t0)} s)', flush=True)
    (HERE / 'out' / f'ha_heavy_{k}.json').write_text(json.dumps(G.clean(out), indent=1), encoding='utf-8')


if __name__ == '__main__':
    run(int(sys.argv[1]))
