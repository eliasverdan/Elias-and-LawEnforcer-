"""NOTE.md's tables, printed from su16_check_run1.json, plus two facts the NOTE uses (written after run 1; not in the
freeze hash file): (1) Tr M^dag M as a quadratic form on the 80 coordinates (t16 against a multiple of the identity);
(2) the unbroken gauge algebra (21 generators) at D5 and at the doublet-only vacuum, split by factor.
Usage: python su16_note_tables.py > su16_note_tables_output.txt
"""
import json
import pathlib
import su16_check as SC  # before numpy: the record's gw_deps guard
import numpy as np  # noqa: E402

BC, FD = SC.BC, SC.FD
HERE = pathlib.Path(__file__).resolve().parent
o = json.loads((HERE/'su16_check_run1.json').read_bytes())
B = o['b']

print('TABLE W (window): kappa | R(D5) | R(E) | R(spread) | eta_eff_tree | sphere min | label')
for w in o['window']:
    print(f"  {w['kappa']:.3f} | {w['R_D5']:.6e} | {w['R_E']:.6e} | {w['R_spread']:.6e} | {w['eta_eff_tree']:+.1e} | "
          f"{w['Rmin']:.6e} | {w['label']}")
print('TABLE P (portals, quartics, radial): kappa | 8b k_u | 8b k_d | light | d_one | d_unitary | Q | ratio | '
      'ratio - 1 closed | d_eff | V(D5) | V(doublet) | radial | orbit')
for r in o['grid']:
    k = r['kappa']
    rm1 = 4*(k - 1)*(8 - 3*k)/((16 - 15*k)*(4 - 2*k))
    pl = r['plane_light']['points']
    print(f"  {k:.3f} | {r['k_u_8b']:.6f} | {r['k_d_8b']:.6f} | {r['light']} | {r['d_u']:.8f} | {r['d_unitary']:.8f} | "
          f"{r['Q']:.6e} | {r['ratio']:.6f} | {rm1:+.6f} (numeric {r['ratio'] - 1:+.6f}) | {r['d_eff']:+.4e} | "
          f"{pl['D5']['V']:.6e} | {pl['doublet']['V']:.6e} | {r['radial']} | {r['orbit_stable']}")
print('  down-type mass at D5, (k_d - k_u) rho*^2 against (kappa - 1) rho*^2/(2b):')
for r in o['grid']:
    k = r['kappa']
    print(f"    {k:.3f}: eigenvalue {max(r['phi_mass_at_D5']):.6e}; closed {(k - 1)*o['rho_tree']**2/(2*B):.6e}")
print('TABLE M (multi-start): kappa | starts | global V | from | D5 V | doublet V | label | |phi| | Phi sv')
for m in o['multistart']:
    print(f"  {m['kappa']:.3f} | {m['n_starts']} | {m['best_V']:.6e} | {m['best_start']} | {m['D5_V']:.6e} | "
          f"{m['doublet_V']:.6e} | {m['label']} | {m['best_cls']['norm']:.6f} | {np.round(m['phi_sv'], 6).tolist()}")

E = BC.setup()
Y0 = E['Y0']
del E
S = FD.sym_blocks(Y0)
t16 = np.real(np.einsum('abii->ab', S))
del S
c = float(np.mean(np.diag(t16)))
print(f'FACT 1: Tr M^dag M = x.t16.x; mean diagonal {c:.12f}; max |t16 - c 1|/c = '
      f'{float(np.max(np.abs(t16 - c*np.eye(80))))/c:.2e}; c against 8 g^2 = {8*SC.EC.GSQ:.12f}')

GROUPS = {0: 'su(4)', 1: 'su(2)_L', 2: 'su(2)_R'}


def unbroken(x, tol=1e-9):
    A = np.array([np.asarray(BC.THETA[X], float) @ x for X in range(len(BC.GRP))]).T     # 80 x 21
    s = np.linalg.svd(A, compute_uv=False)
    rank = int(np.sum(s > tol*s[0]))
    _, sv, Vt = np.linalg.svd(A)
    N = Vt[rank:].T                                                                         # 21 x (21 - rank)
    per = {GROUPS[g]: int(round(np.linalg.matrix_rank(N[BC.GRP == g], tol=1e-8))) for g in GROUPS}
    return 21 - rank, per


k = 1.03
g3 = [r for r in o['grid'] if abs(r['kappa'] - k) < 1e-12][0]
P = g3['plane_light']['points']['doublet']['P']
for name, x in (('D5', SC.RHO*SC.XD5), ('doublet-only vacuum (kappa = 1.03)', np.sqrt(P)*SC.E_U)):
    dim, per = unbroken(x)
    print(f'FACT 2: unbroken algebra at {name}: dimension {dim}; rank of its projection on each factor {per}')
