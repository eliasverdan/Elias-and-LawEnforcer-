"""Referee r2: diagnosis of the fixed order on R's D5 ray (independent code, r0_indep only).
 (a) H-loop radial curvature at the tree m0^2: massive modes (exact mode sum, finite) vs the 15 massless modes
     (IR-log divergent; their finite-difference value depends on the step h).  Tests NOTE l.38 / l.148-149 ("only about
     2% ... is the IR logarithm").
 (b) Split of the fixed-order loop: V_1(mu0) = V_1(mu = w) + (t/32pi^2) STr M^4 exactly (t = ln(w/mu0)).  The second
     term is what one RG step from mu0 to w moves into the tree couplings; V_1(w) is what the one-step leading-log
     potential DROPS.  Radial curvature of each part at D5.
 (c) Tuning feedback: first-order m0^2 shift (loops at the tree m0^2) vs the self-consistent root used by the record.
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import r0_indep as I  # noqa: E402

c = I.cfg('R')
r = c['r_w']
t = c['t']
w2 = c['w']**2
OUT = {}
print(f"R: r_w = {r:.8f}, w = {c['w']:.8f}, t = ln(w/mu0) = {t:.6f}, 2t = {2*t:.4f}", flush=True)

# (a) massive vs massless H modes at the tree m0^2
for kap in (1.07, 1.03):
    sp = I.ray_spectrum(I.D5, kap)
    mt = -2*sp['Qtree']*r*r
    x = mt + sp['k']*r*r
    massless = np.abs(x) < 1e-12
    k_m, k_0 = sp['k'][~massless], sp['k'][massless]
    xm = mt + k_m*r*r
    d2_massive = float(np.sum(I.d2(xm, c['mu2'], 1.5, 1.0)*(2*k_m*r)**2 + I.d1(xm, c['mu2'], 1.5, 1.0)*2*k_m))
    rows = []
    for hr in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        h = hr*r
        f = lambda rr: float(np.sum(I.fs(mt + k_0*rr*rr, c['mu2'])))
        fm = lambda rr: float(np.sum(I.fs(mt + k_m*rr*rr, c['mu2'])))
        d0 = (f(r + h) - 2*f(r) + f(r - h))/h**2
        dmfd = (fm(r + h) - 2*fm(r) + fm(r - h))/h**2
        rows.append(dict(h_over_r=hr, massless_fd=d0, massive_fd=dmfd, total=d0 + dmfd, massless_share=d0/(d0 + dmfd)))
        print(f"(a) k={kap} tree m0^2={mt:+.4e}: h/r={hr:.0e}: massless (n={int(massless.sum())}) {d0:+.5e}, massive FD {dmfd:+.5e} "
              f"(exact {d2_massive:+.5e}), total {d0 + dmfd:+.5e}, massless share {100*d0/(d0 + dmfd):.1f}%", flush=True)
    # analytic IR coefficient: d2(massless) = 2 sum (2 k r)^2 (ln(2 k r h) - 3/2 + ...)/64pi^2 -> slope per decade
    slope = 2*np.sum((2*k_0*r)**2)*np.log(10)/I.P64
    print(f"    analytic massless slope per decade of h: {-slope:+.4e} (A2b: -3.7e-4 per decade)", flush=True)
    OUT[f'a|{kap}'] = dict(m_tree=mt, d2_massive_exact=d2_massive, n_massless=int(massless.sum()), rows=rows,
                           slope_per_decade=-slope)

# (b) log part vs V_1(w), at the record's tuned m0^2 and at the tree m0^2
for kap in (1.07, 1.05, 1.04, 1.03, 1.02):
    sp = I.ray_spectrum(I.D5, kap)
    m_fo, p_fo, V_fo, d2_fo = I.tune_ray(sp, c, kap)
    mt = -2*sp['Qtree']*r*r
    for label, m0 in (('tuned', m_fo), ('tree', mt)):
        p0 = I.ray_pieces(sp, r, m0, c, mu2=c['mu2'])
        pw = I.ray_pieces(sp, r, m0, c, mu2=w2)
        loops = ('vec', 'ferm', 'phi', 'hloop')
        d2_mu0 = sum(p0[k][2] for k in loops)
        d2_w = sum(pw[k][2] for k in loops)
        d1_mu0 = sum(p0[k][1] for k in loops)
        d1_w = sum(pw[k][1] for k in loops)
        logpart2 = d2_mu0 - d2_w           # = curvature of (t/32pi^2) STr M^4
        logpart1 = d1_mu0 - d1_w
        row = dict(m0sq=m0, tree_d2=p0['tree'][2], loops_d2_mu0=d2_mu0, log_part_d2=logpart2, V1w_d2=d2_w,
                   loops_d1_mu0=d1_mu0, log_part_d1=logpart1, V1w_d1=d1_w,
                   V1w_d2_by_piece={k: pw[k][2] for k in loops}, V1w_d1_by_piece={k: pw[k][1] for k in loops})
        OUT[f'b|{kap}|{label}'] = row
        print(f"(b) k={kap} m0^2 {label} = {m0:+.4e}: tree d2 {p0['tree'][2]:+.4e}; loops(mu0) d2 {d2_mu0:+.4e} = "
              f"log part {logpart2:+.4e} + V1(w) {d2_w:+.4e}  [V1(w) by piece: "
              + ', '.join(f"{k} {pw[k][2]:+.2e}" for k in loops) + f"]; d1: loops {d1_mu0:+.3e} = log {logpart1:+.3e} + V1(w) {d1_w:+.3e}",
              flush=True)
    print(f"    fixed-order tuned curvature {d2_fo:+.4e} (record A2: -3.43e-3 at 1.07, +1.29e-3 at 1.03)", flush=True)

# (c) tuning feedback at kappa = 1.07 and 1.03
for kap in (1.07, 1.03):
    sp = I.ray_spectrum(I.D5, kap)
    mt = -2*sp['Qtree']*r*r
    p = I.ray_pieces(sp, r, mt, c)
    F = sum(p[k][1] for k in ('vec', 'ferm', 'phi', 'hloop'))
    dm1 = -F/(2*r)
    m1 = mt + dm1
    # curvature with the first-order mass (loops kept at the tree m0^2: consistent one-loop order)
    d2_first = (2*m1 + 12*sp['Qtree']*r*r) + sum(p[k][2] for k in ('vec', 'ferm', 'phi')) + float(
        np.sum(I.d2(mt + sp['k'][np.abs(mt + sp['k']*r*r) > 1e-12]*r*r, c['mu2'], 1.5, 1.0)
               * (2*sp['k'][np.abs(mt + sp['k']*r*r) > 1e-12]*r)**2
               + I.d1(mt + sp['k'][np.abs(mt + sp['k']*r*r) > 1e-12]*r*r, c['mu2'], 1.5, 1.0)*2*sp['k'][np.abs(mt + sp['k']*r*r) > 1e-12]))
    m_sc, p_sc, V_sc, d2_sc = I.tune_ray(sp, c, kap)
    # loop curvature evaluated at the first-order mass (no massless modes there)
    p1 = I.ray_pieces(sp, r, m1, c)
    d2_at_m1 = sum(v[2] for v in p1.values())
    dF = sum(p_sc[k][1] for k in ('hloop',)) - p['hloop'][1]
    print(f"(c) k={kap}: tree m0^2 {mt:+.4e}; loop force {F:+.4e}; first-order shift {dm1:+.4e}; self-consistent shift "
          f"{m_sc - mt:+.4e} (ratio {(m_sc - mt)/dm1:.2f}); H-loop force change over the shift {dF:+.3e} "
          f"(d F_h/d m0^2 ~ {dF/(m_sc - mt):+.3f} vs tree 2r = {2*r:.3f})", flush=True)
    print(f"    radial curvature: first-order mass, loops at tree m0^2 (massive modes only) {d2_first:+.4e}; "
          f"first-order mass, loops at that mass {d2_at_m1:+.4e} (force there {sum(v[1] for v in p1.values()):+.3e}); "
          f"self-consistent {d2_sc:+.4e}", flush=True)
    OUT[f'c|{kap}'] = dict(m_tree=mt, loop_force=F, dm_first=dm1, dm_selfconsistent=m_sc - mt, d2_first_massive=d2_first,
                           d2_at_first_order_mass=d2_at_m1, d2_selfconsistent=d2_sc)
(HERE/'r2_d5_ray_diagnosis_run1.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
