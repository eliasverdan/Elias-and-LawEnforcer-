"""Referee (GL-S), item 5: own general Yukawa beta function (ref_lib.yukawa_beta), checks.
(a) gauge parts per unit coupling against the hand formulas
    beta_y, beta_s: -(45/4 g4^2 + 9/4 gL^2 + 9/4 gR^2);  beta_f (psi^c psi^c Delta_R): -(45/4 g4^2 + 9/2 gR^2);
(b) projection residual and the projected betas at the F(0.5) fit, f = 0.5681 (pattern D), couplings at m_R;
(c) the closed-form fits F, F' (own solver) and the opposite-sign branch (m_b m_tau < 0), for reference.
Usage: python ref_yukawa_check.py"""
import sys, time, pathlib
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ref_lib as rl

M = rl.Model(True, beta_cache=pathlib.Path(__file__).resolve().parent / 'ref_beta_sigma.pkl', verbose=False)
g = rl.G0
z = {'f': 0.0, 'y': 0.0, 's': 0.0}
exp_d = -(45 / 4 * g['4'] ** 2 + 9 / 4 * g['L'] ** 2 + 9 / 4 * g['R'] ** 2)
exp_f = -(45 / 4 * g['4'] ** 2 + 9 / 2 * g['R'] ** 2)
for s, fam_i, expv in (('y', 2, exp_d), ('s', 2, exp_d), ('f', 0, exp_f)):
    fam = [dict(z), dict(z), dict(z)]; fam[fam_i][s] = 1e-6
    b, res = rl.yukawa_beta(M.fe, fam, g)
    print(f'(a) gauge part of 16pi^2 beta_{s} per unit {s}: {b[fam_i][s] / 1e-6:+.12f}; hand formula {expv:+.12f}')
fit = rl.fit_general(0.5, 0.5)
fam = [{'f': 0.5681, 'y': 0.0, 's': 0.0}, {'f': 0.5681, 'y': 0.0, 's': 0.0}, {'f': 0.5681, 'y': fit['y'], 's': fit['s']}]
t = time.time(); b, res = rl.yukawa_beta(M.fe, fam, g)
print(f'(b) F(0.5), D 0.5681, couplings at m_R: projection residual {res:.1e} ({time.time() - t:.3f} s); 16pi^2 beta (family 3): '
      + ', '.join(f'{k} {v:+.6f}' for k, v in b[2].items()))
print('(c) fits (y, s, tan b, residual):')
for s2 in (0.1, 0.3, 0.5, 0.7, 0.75, 0.8, 0.85, 0.88, 0.9):
    d = rl.fit_general(s2, s2)
    print(f'    F({s2}): y {d["y"]:.5f} s {d["s"]:+.5f} tanb {d["tanb"]:.5f} res {d["res"]:.1e}')
for s2 in (0.1, 0.5, 0.9):
    d = rl.fit_general(0.0, s2)
    print(f"    F'({s2}): y {d['y']:.5f} s {d['s']:+.5f} tanb {d['tanb']:.5f} res {d['res']:.1e}")
for s2 in (0.3, 0.5, 0.7):
    d = rl.fit_general(s2, s2, branch=-1)
    print(f'    opposite-sign branch F({s2}): y {d["y"]:.5f} s {d["s"]:+.5f} s/y {d["s"] / d["y"]:+.3f} tanb {d["tanb"]:.5f} res {d["res"]:.1e}')
