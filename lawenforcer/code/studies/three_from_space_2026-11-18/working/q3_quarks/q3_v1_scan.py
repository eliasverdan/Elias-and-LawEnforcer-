# Q3 (19 Nov 2026): V1 with real parameters, tolerance-free form. Masses held EXACTLY; then each sector is one of the
# finitely many real ring textures (closed form, as in the TFS referee's ref_fit.py), and the misaligned down flag is the
# one angle phi (rotation R(phi) of the positive plane of g; q3_algebra.py). V = O_u^T R(phi)^T O_d: three moduli from ONE angle.
# PRE-REGISTERED before the first run: no phi brings the three moduli within 3 tolerances together; the reason I expect is
# that a rotation of the positive plane feeds the 1-2 and 2-3 mixings at first order in phi and 1-3 only at second order.
# Run: py -3.11 q3_v1_scan.py > q3_v1_scan_output.txt
import itertools, numpy as np
from q3_engine import sets, rel, Rphi
def real_solutions(m):
    out = []
    for s in itertools.product([1, -1], repeat=3):
        if s[2] < 0: continue                      # overall sign
        lam = np.array(s) * np.array(m); e1 = lam.sum(); e2 = lam[0] * lam[1] + lam[0] * lam[2] + lam[1] * lam[2]; e3 = lam.prod()
        y0 = -np.cbrt(e3); y2 = e1 - y0; q = y0 * y2 - y0 ** 2 - e2
        if q < 0: continue
        for sg in (1, -1):
            Y = np.array([[y2, sg * np.sqrt(q), y0], [sg * np.sqrt(q), y0, 0], [y0, 0, 0]]); w, U = np.linalg.eigh(Y); o = np.argsort(abs(w))
            out.append((s, sg, U[:, o]))
    return out
phis = np.linspace(-np.pi, np.pi, 200001)
for name, d in sets.items():
    Vt = np.array(d['V']); best = None; su_, sd_ = real_solutions(d['m'][:3]), real_solutions(d['m'][3:])
    print(f'{name}: real ring textures with the masses exact: {len(su_)} up, {len(sd_)} down (signs of a1 included)')
    floor_ub = None
    for (s1, g1, Ou), (s2, g2, Od) in itertools.product(su_, sd_):
        # V(phi) = Ou^T R(phi)^T Od with R = 1 + sin(phi) G + (1 - cos(phi)) G^2 : vectorised
        from q3_engine import G
        A0 = Ou.T @ Od; A1 = Ou.T @ G.T @ Od; A2 = Ou.T @ (G @ G).T @ Od
        V = np.abs(A0[None] + np.sin(phis)[:, None, None] * A1[None] + (1 - np.cos(phis))[:, None, None] * A2[None])
        mod = np.stack([V[:, 0, 1], V[:, 1, 2], V[:, 0, 2]], axis=1)
        chi = ((np.log(np.maximum(mod, 1e-300) / Vt) / rel['V']) ** 2).sum(axis=1); i = np.argmin(chi)
        if best is None or chi[i] < best[0]: best = (chi[i], phis[i], mod[i], s1, g1, s2, g2)
        ok = (abs(np.log(mod[:, 0] / Vt[0])) < 3 * rel['V'][0]) & (abs(np.log(mod[:, 1] / Vt[1])) < 3 * rel['V'][1])
        if ok.any():
            f = mod[ok, 2].min(); floor_ub = f if floor_ub is None else min(floor_ub, f)
    c, ph, mod, s1, g1, s2, g2 = best
    print(f'   best chi^2 of the three moduli over phi and all branches: {c:.1f} at phi = {ph:+.4f} rad: |V_us| {mod[0]:.4f} |V_cb| {mod[1]:.4f} |V_ub| {mod[2]:.5f}   (targets {d["V"]})')
    print(f'   smallest |V_ub| with |V_us| and |V_cb| both within 3 tolerances: {floor_ub if floor_ub is not None else "no phi has both within 3 tolerances"}')
    # phi = 0 reference
    r0 = min(((np.log(np.abs([ (Ou.T @ Od)[0, 1], (Ou.T @ Od)[1, 2], (Ou.T @ Od)[0, 2]]) / Vt) / rel['V']) ** 2).sum() for (_, _, Ou), (_, _, Od) in itertools.product(su_, sd_))
    print(f'   for reference, phi = 0 (the base real texture), best chi^2 of the moduli: {r0:.1f}')
