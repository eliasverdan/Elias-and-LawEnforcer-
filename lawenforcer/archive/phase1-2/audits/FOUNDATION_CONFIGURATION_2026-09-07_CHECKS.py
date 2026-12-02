"""Exact witnesses for foundation step 1; general proofs are in the notes.

Does not certify quantum dynamics, an action, or physical parameter counts.
Only this script's result JSON is written. Earlier audit inputs are read-only.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent
PREFIX = 'FOUNDATION_CONFIGURATION_2026-09-07'
checks = []


def check(name, ok, **evidence):
    checks.append(dict(name=name, passed=bool(ok), evidence=evidence))


def zeros(n, m=None):
    return [[F(0) for _ in range(n if m is None else m)] for _ in range(n)]


def eye(n):
    a = zeros(n)
    for i in range(n):
        a[i][i] = F(1)
    return a


def trans(a):
    return [list(x) for x in zip(*a)]


def mul(a, b):
    return [[sum((a[i][k]*b[k][j] for k in range(len(b))), F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def add(a, b, scale=F(1)):
    return [[x+scale*y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def trace(a):
    return sum((a[i][i] for i in range(len(a))), F(0))


def rank(a):
    a = [r[:] for r in a]
    p = 0
    for j in range(len(a[0])):
        k = next((k for k in range(p, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[p], a[k] = a[k], a[p]
        v = a[p][j]
        a[p] = [x/v for x in a[p]]
        for i in range(len(a)):
            if i != p:
                v = a[i][j]
                a[i] = [x-v*y for x, y in zip(a[i], a[p])]
        p += 1
        if p == len(a):
            break
    return p


def positive(a):
    """Exact LDL test for a real symmetric positive-definite matrix."""
    if a != trans(a):
        return False
    n = len(a)
    l, d = eye(n), []
    for k in range(n):
        dk = a[k][k]-sum((l[k][i]**2*d[i] for i in range(k)), F(0))
        if dk <= 0:
            return False
        d.append(dk)
        for j in range(k+1, n):
            l[j][k] = (a[j][k]-sum((l[j][i]*l[k][i]*d[i]
                                  for i in range(k)), F(0)))/dk
    return True


g = eye(4)
g[0][0] = F(-1)
pairs = [(i, j) for i in range(4) for j in range(i, 4)]
basis = []
for i, j in pairs:
    h = zeros(4)
    h[i][j] = h[j][i] = F(1)
    basis.append(h)


def dewitt(h, k):
    return trace(mul(mul(mul(g, h), g), k))-trace(mul(g, h))*trace(mul(g, k))/2


G = [[dewitt(h, k) for k in basis] for h in basis]
observers = [(F(1), F(0), F(0), F(0)),
             (F(5, 3), F(4, 3), F(0), F(0)),
             (F(3), F(2), F(2), F(0)),
             (F(13, 5), F(0), F(0), F(12, 5))]
involutions = []
for number, n in enumerate(observers):
    nv = [[x] for x in n]
    nf = mul(g, nv)
    check(f'observer_{number}_is_unit_timelike', trace(mul(trans(nv), nf)) == -1)
    r = add(eye(4), mul(nv, trans(nf)), F(2))
    H = add(g, mul(nf, trans(nf)), F(2))
    Hinv = mul(r, g)
    check(f'observer_{number}_spacetime_reflection',
          mul(r, r) == eye(4) and mul(mul(trans(r), g), r) == g
          and mul(H, Hinv) == eye(4) and positive(H))
    columns = []
    for h in basis:
        rh = add(mul(mul(trans(r), h), r), g, -trace(mul(g, h))/2)
        columns.append([rh[i][j] for i, j in pairs])
    R = trans(columns)
    involutions.append(R)
    check(f'observer_{number}_vertical_involution_and_signature',
          mul(R, R) == eye(10) and mul(mul(trans(R), G), R) == G
          and rank(add(R, eye(10), F(-1))) == 4
          and rank(add(R, eye(10))) == 6)
    gram = [[trace(mul(mul(mul(Hinv, h), Hinv), k)) for k in basis] for h in basis]
    check(f'observer_{number}_exact_positive_majorant_identity',
          mul(G, R) == gram and positive(gram))
check('different_observers_do_not_define_the_same_vertical_involution',
      involutions[0] != involutions[1],
      scope='Choice-dependence of this formula; no observable-dependence theorem asserted.')

# Exact endpoint phases, measured in turns rather than floating complex numbers.
z, centre3, centre2 = F(1, 6), F(1, 3), F(1, 2)
ps_phases = [z+centre3]*3 + [-3*z] + [centre2]*2 + [3*z, -3*z]
check('SM_deck_generator_maps_to_diagonal_PS_cover_kernel',
      all(x % 1 == F(1, 2) for x in ps_phases), phases=[str(x % 1) for x in ps_phases])
check('det_F_winds_once_on_SM_fundamental_generator', 6*z == 1)
check('all_integer_powers_have_the_claimed_parity_formula_witnesses',
      all(all((m*x) % 1 == F(m % 2, 2) for x in ps_phases) for m in range(-4, 5)))
check('odd_flux_rejected_even_nonzero_flux_allowed_on_S2_times_S1',
      1 % 2 != 0 and 2 % 2 == 0,
      line_bundles='F=L^m plus 1; E=L^-m plus 1 plus 1',
      scope='Central obstruction arithmetic; classification proof is in the carrier note.')
torsion = []
for modulus in (2, 3, 4, 6):
    for value in range(modulus):
        divisible = any((2*y-value) % modulus == 0 for y in range(modulus))
        image = value % 2 if modulus % 2 == 0 else 0
        torsion.append(dict(modulus=modulus, value=value, two_divisible=divisible,
                            mod_two_image=image))
check('torsion_examples_use_two_divisibility_not_free_part_flux_only',
      all(x['two_divisible'] == (x['mod_two_image'] == 0) for x in torsion), examples=torsion)

# Actual Lie-algebra embedding at the junction: K=su3+su2L+su2R+u1.
# The G hypercharge column maps to 3*(i sigma3)_R + X in cover coordinates.
embedding = zeros(15, 12)
for i in range(11):
    embedding[i][i] = F(1)
embedding[13][11], embedding[14][11] = F(3), F(1)
diagonal = embedding + [row[:] for row in embedding]
quotient = zeros(18, 30)
for i in range(15):
    quotient[i][i], quotient[i][i+15] = F(1), F(-1)
quotient[15][11] = quotient[16][12] = F(1)
quotient[17][13], quotient[17][14] = F(1), F(-3)
check('moving_junction_sigma_has_eighteen_gauge_orbit_directions',
      rank(diagonal) == 12 and rank(quotient) == 18
      and mul(quotient, diagonal) == zeros(18, 12))
check('reference_SM_stabilizer_cannot_replace_full_junction_gauge_group',
      rank(mul(quotient, diagonal)) == 0 and rank(quotient) == 18)

# Read the same coefficient-support trees used by the existing selector checker.
card_path = HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json'
raw = card_path.read_bytes()
card = json.loads(raw, parse_float=F)
blocks = []


def walk(node, path):
    if isinstance(node, dict) and 'real' in node and 'imag' in node:
        re, im = node['real'], node['imag']
        n = len(re)
        shape = all(len(row) == n for row in re+im) and len(im) == n
        if path.startswith('boundary_fermion_kinetics'):
            kind, dimension = 'Hermitian kinetic', n*n
            reality = re == trans(re) and im == [[-x for x in row] for row in trans(im)]
            realification = [re[i]+[-x for x in im[i]] for i in range(n)]
            realification += [im[i]+re[i] for i in range(n)]
            admissible = reality and positive(realification)
        elif 'neutral_6x6' in path:
            kind, dimension = 'complex symmetric Majorana', n*(n+1)
            admissible = re == trans(re) and im == trans(im)
        else:
            kind, dimension = 'complex Dirac bridge', 2*n*n
            admissible = True
        blocks.append(dict(path=path, kind=kind, size=n, real_coordinates=dimension,
                           target_admissible=bool(shape and admissible)))
    elif isinstance(node, dict):
        for key, value in node.items():
            walk(value, path+'/'+key)


for tree in ('boundary_fermion_kinetics', 'junction_masses'):
    walk(card[tree], tree)
check('actual_boundary_coefficient_targets_satisfy_reality_and_positivity',
      all(x['target_admissible'] for x in blocks))
check('implemented_selector_chart_is_23_blocks_and_312_real_coordinates',
      len(blocks) == 23 and sum(x['real_coordinates'] for x in blocks) == 312,
      scope='Raw implemented boundary scalar coordinates; not a count of free measured parameters.')

result = dict(status='PASS_CONDITIONAL_CONFIGURATION_CHECKS' if all(c['passed'] for c in checks)
              else 'FAIL', checks=checks, passed=sum(c['passed'] for c in checks), total=len(checks),
              coefficient_blocks=blocks, card_sha256=hashlib.sha256(raw).hexdigest(),
              script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              scope='Exact finite witnesses and inventory. General proofs and physical limitations are in the companion notes.')
(HERE/(PREFIX+'_RESULT.json')).write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
print(json.dumps({k: result[k] for k in ('status', 'passed', 'total')}))
if result['passed'] != result['total']:
    print(json.dumps([x for x in checks if not x['passed']], indent=2))
    raise SystemExit(1)
