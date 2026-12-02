"""Scoping XI, task 2: one-loop induced gravity with per-multiplet xi_i (heat-kernel a_1, sharp proper-time cutoff
convention of Scoping TD): Mbar^2 = Lambda^2 N_eff / (96 pi^2),
  N_eff = sum_i n_i (1 - 6 xi_i) + N_Weyl - 4 N_V   (real scalars, Weyl fermions, vectors with ghosts; graviton omitted).
Content of the adopted point H_b (engine 'bsx'): Delta_R 60, Delta_L 60, Phi 8, Sigma 120, sextet 12 real; 48 Weyl;
21 vectors. Output: out/xi_ig.json and printed tables."""
import json, math, pathlib
HERE = pathlib.Path(__file__).resolve().parent
MBAR = 2.435e18
n = dict(R=60, L=60, P=8, S=120, X=12)
NW, NV = 48, 21
FV = NW - 4 * NV          # -36


def neff(xi):
    return sum(n[i] * (1 - 6 * xi[i]) for i in n) + FV


def mstar(ne):
    return MBAR * math.sqrt(96 * math.pi ** 2 / ne) if ne > 0 else None


out = dict(n=n, NW=NW, NV=NV, fermion_vector=FV)
rows = []
for lab, xi in [('all 0', dict.fromkeys(n, 0.0)), ('all 1e-3', dict.fromkeys(n, 1e-3)),
                ('all 1/6', dict.fromkeys(n, 1 / 6)),
                ('Sigma 0, rest 1/6', dict(R=1 / 6, L=1 / 6, P=1 / 6, S=0.0, X=1 / 6)),
                ('Delta 0, rest 1/6', dict(R=0.0, L=0.0, P=1 / 6, S=1 / 6, X=1 / 6)),
                ('Phi 0, rest 1/6', dict(R=1 / 6, L=1 / 6, P=0.0, S=1 / 6, X=1 / 6)),
                ('X 0, rest 1/6', dict(R=1 / 6, L=1 / 6, P=1 / 6, S=1 / 6, X=0.0)),
                ('no Sigma, no X, all 0', None)]:
    if xi is None:
        ne = 128 + FV
    else:
        ne = neff(xi)
    rows.append(dict(case=lab, N_eff=ne, M_star=mstar(ne), M_star_over_Mbar=(mstar(ne) / MBAR if mstar(ne) else None)))
    print(f'{lab:28s} N_eff {ne:8.2f}  M_* {mstar(ne) if mstar(ne) else float("nan"):.3e}  '
          f'({(mstar(ne) / MBAR) if mstar(ne) else float("nan"):.2f} Mbar)')
out['cases'] = rows
# common xi threshold and M_* vs common xi
N0 = sum(n.values())
out['xi_c_common'] = (1 + FV / N0) / 6
out['xi_c_common_248'] = (1 + FV / 248) / 6
print(f'common xi threshold: {(1 + FV / N0) / 6:.5f} (260), {(1 + FV / 248) / 6:.5f} (248)')
tab = []
for x in (0, 0.02, 0.05, 0.08, 0.1, 0.12, 0.13, 0.14):
    ne = neff(dict.fromkeys(n, x))
    tab.append(dict(xi=x, N_eff=ne, M_star_over_Mbar=mstar(ne) / MBAR if ne > 0 else None))
    print(f'  common xi {x:.3f}: N_eff {ne:7.2f}, M_*/Mbar {mstar(ne) / MBAR if ne > 0 else float("nan"):.2f}')
out['common_table'] = tab
# M_* in [2, 3] Mbar  <=>  N_eff in [96 pi^2/9, 96 pi^2/4]
lo, hi = 96 * math.pi ** 2 / 9, 96 * math.pi ** 2 / 4
out['Neff_for_Mstar_2to3'] = [lo, hi]
print(f'M_* = 2-3 Mbar needs N_eff in [{lo:.1f}, {hi:.1f}]; common xi in '
      f'[{(1 - (hi - FV) / N0) / 6:.4f}, {(1 - (lo - FV) / N0) / 6:.4f}]')
out['common_xi_for_Mstar_2to3'] = [(1 - (hi - FV) / N0) / 6, (1 - (lo - FV) / N0) / 6]
# weights: d N_eff / d xi_i
out['dNeff_dxi'] = {i: -6 * n[i] for i in n}
# s.2 scheme dependence (TD referee SF-TD-2): other species weightings in a uniform cutoff
sch = []
for lab, wf, wv in (('heat kernel with ghosts (TD)', 1, -4), ('vectors without ghosts', 1, -2),
                    ('two physical polarisations as minimal scalars', 1, 2), ('Dirac-like fermion count, ghosts', 2, -4)):
    fv = NW * wf + NV * wv
    ne16 = fv
    xc = (1 + fv / N0) / 6
    ne0 = N0 + fv
    sch.append(dict(scheme=lab, w_weyl=wf, w_vec=wv, N_eff_at_1_6=ne16, xi_c=xc, Mstar0_over_Mbar=mstar(ne0) / MBAR))
    print(f'{lab:46s} N_eff(1/6) {ne16:+5d}  xi_c {xc:.4f}  M_*(xi=0) {mstar(ne0) / MBAR:.3f} Mbar')
out['schemes'] = sch
(HERE / 'out').mkdir(exist_ok=True)
(HERE / 'out' / 'xi_ig.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
