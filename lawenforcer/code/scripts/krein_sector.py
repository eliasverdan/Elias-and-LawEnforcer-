"""Stage G: the Krein (rho-adjoint) sector of the full-grading twist: constructive semigroup test and a2/a4 action."""
import sys, pathlib, json, hashlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'_deps'))
import sympy as s
import numpy as np
from correlated_model import DE, composite, EX, QB, alg, hat, clean, zero, EC, EL, ER, X0, D0, apply, dagger, T
from dynamics_model_III import CH
O = HERE.parent/'results'
checks = {}; record = {}
def dump():
    O.joinpath('krein_sector.json').write_text(json.dumps(dict(record, checks=checks), indent=2, default=str), encoding='utf-8')
def check(name, ok):
    checks[name] = bool(ok); print(name, 'PASS' if ok else 'FAIL', flush=True); dump()
    if not ok: raise AssertionError(name)
def show(name, val):
    record[name] = val; print(name, '=', val, flush=True); dump()
proto = (HERE.parent/'RESULTS_2026-09-22_krein_sector.md').read_bytes()
marker = b'(Results follow below; nothing above this line was edited after the run.)'
show('frozen_prefix_sha256', hashlib.sha256(proto[:proto.index(marker)+len(marker)]).hexdigest())
show('source_sha256', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())

# ---------------- twisted machinery (as in twisted_extension.py) ----------------
I32 = s.eye(32)
project = {(sign, spin): (I32 + sign*spin*CH)/2 for sign in (1, -1) for spin in (1, -1)}
def represented(terms, spin): return [(project[sa, spin]*a, project[sb, spin]*b) for sa, a, sb, b in terms]
def twisted_normalization(terms, spin): return clean(sum((project[sa, spin]*a*project[-sb, spin]*b for sa, a, sb, b in terms), s.zeros(32)))
def outputs(terms): return {spin: apply(represented(terms, spin), spin*D0) for spin in (1, -1)}
def qn(X):
    out = []
    for j, q in enumerate((QB[0], -QB[2])):
        n = s.zeros(4)
        for i in range(4): n[3, i] = X[i, j]
        out.append((q, n))
    return out
def T1(sgn, X): return [(sgn, alg(r=q), -sgn, alg(m=n)) for q, n in qn(X)]
def T2(sgn, X, flip=True):
    out = []
    for q, n in qn(X):
        a, b = alg(r=q), alg(m=n)
        out.append((-sgn, dagger(b), sgn, dagger(a)) if flip else (sgn, dagger(b), -sgn, dagger(a)))
    return out
base = [(sign, e, -sign, e) for sign in (1, -1) for e in (EC, EL, ER)]
xp = s.Matrix([[1, s.I], [0, 2], [1-s.I, 0], [2, 1+s.I]])
xm = s.Matrix([[0, 1], [2*s.I, 1], [3, -1], [1-s.I, s.I]])
families = {
    'F_H':  base + T1(-1, xp) + T2(-1, xp, True) + T1(1, xm) + T2(1, xm, True),
    'F_K1': base + T1(-1, xp) + T2(-1, xp, False) + T1(1, xm) + T2(1, xm, False),
    'F_K2': base + T1(-1, xp) + T2(-1, xm, True) + T1(1, xm) + T2(1, xp, True),
    'F_K3': base + T1(-1, xp) + T2(-1, xm, False) + T1(1, xm) + T2(1, xp, False),
}
def mixed(X, Y): return s.SparseMatrix(8, 8, lambda i, j: X[j//2, i % 2]*Y[i//2, j % 2])
def blocks(M): return s.Matrix(T.T*M[:16, 16:]*T), s.Matrix(T.T*M[16:, :16]*T)
refs = {'H(X+)': s.Matrix(composite(xp)), 'H(X-)': s.Matrix(composite(xm)), 'M(X+,X-)': s.Matrix(mixed(xp, xm)), 'M(X-,X+)': s.Matrix(mixed(xm, xp))}
def identify(blk):
    hits = []
    for name, R in refs.items():
        for lab, cand in (('', R), ('^dagger', dagger(R)), ('^T', R.T), ('-', -R), ('-^dagger', -dagger(R))):
            if zero(blk - cand): hits.append(lab + name if lab in ('', '-') else name + lab if lab == '^dagger' or lab == '^T' else '-' + name + '^dagger')
    return hits if hits else ['none of the references']
results = {}
for name, terms in families.items():
    norm_ok = all(zero(twisted_normalization(terms, spin) - I32) for spin in (1, -1))
    out = outputs(terms); A, B = out[1], out[-1]
    upA, loA = blocks(A); upB, loB = blocks(B)
    info = dict(normalization=norm_ok, n_terms=len(terms),
                A_hermitian=zero(A - dagger(A)), B_hermitian=zero(B - dagger(B)),
                krein_B_equals_minus_Adagger=zero(B + dagger(A)), untwisted_B_equals_minus_A=zero(B + A),
                A_Jreal=zero(hat(A) - A), B_Jreal=zero(hat(B) - B), A_odd=zero(CH*A + A*CH), B_odd=zero(CH*B + B*CH),
                A_dirac_block_zero=zero(A[:16, :16]) and zero(A[16:, 16:]), A_upper=identify(upA), A_lower=identify(loA),
                B_upper=identify(upB), B_lower=identify(loB), A_upper_symmetric=zero(upA - upA.T), A_lower_symmetric=zero(loA - loA.T))
    results[name] = dict(info); results[name]['_A'] = A; results[name]['_B'] = B
    show('G1_' + name, info)
check('G0_twisted_normalization_all_families', all(r['normalization'] for r in results.values()))
check('G0_control_F_H_hermitian_independent', results['F_H']['A_hermitian'] and results['F_H']['B_hermitian'] and 'H(X+)' in results['F_H']['A_upper'] and '-H(X-)' in results['F_H']['B_upper'])  # run-2 repair: symmetric H also matches its transpose
krein_families = [n for n, r in results.items() if r['krein_B_equals_minus_Adagger'] and not r['A_hermitian']]
show('G1_families_with_krein_relation_and_nonhermitian_A', krein_families)

# ---------------- a2/a4 action for a general (A, B): explicit 128x128 ----------------
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex); I2 = np.eye(2)
gam = [np.kron(sx, I2)] + [np.kron(sy, t) for t in (sx, sy, sz)]; g5 = np.kron(sz, I2); I4 = np.eye(4); I32n = np.eye(32)
Pp = (I4 + g5)/2; Pm = (I4 - g5)/2
def tonp(M): return np.array([[complex(v) for v in row] for row in s.Matrix(M).tolist()])
def action_terms(A, B):
    Ad, Bd = A.conj().T, B.conj().T
    Xi = np.kron(Pp, A + Bd) + np.kron(Pm, Ad + B)
    om = [0.5j*np.kron(gam[m], I32n)@Xi for m in range(4)]
    E = -np.kron(Pp, Ad@A) - np.kron(Pm, Bd@B) - sum(o@o for o in om)
    Om2 = sum(np.trace((om[m]@om[n] - om[n]@om[m])@(om[m]@om[n] - om[n]@om[m])) for m in range(4) for n in range(4))
    return np.real(np.trace(E)), np.real(np.trace(E@E)/2 + Om2/12), Xi
def potential(A, B, c2, c4):
    a2, a4, _ = action_terms(A, B); return c2/4*a2 + c4/2*a4
def kinetic_form(A, B, VA, VB, c4=1.0):
    """a4 two-derivative density for dA = k VA, dB = k VB with k = e_0 (per unit k^2), normalized to c4 tr(dD_F)^2."""
    Xi_of = lambda a, b: np.kron(Pp, a + b.conj().T) + np.kron(Pm, a.conj().T + b)
    dXi = Xi_of(VA, VB); Wm = VA - VA.conj().T/2 - VB/2; Wp = VB - VA/2 - VB.conj().T/2
    Ed = 1j*np.kron(gam[0], I32n)@(np.kron(Pm, Wm) + np.kron(Pp, Wp))
    # Omega_deriv_{mu nu} = (i/2)(gamma_nu k_mu - gamma_mu k_nu) dXi with k = e_0
    Omd = {}
    for m in range(4):
        for n in range(4):
            Omd[m, n] = 0.5j*(np.kron(gam[n], I32n)*(1 if m == 0 else 0) - np.kron(gam[m], I32n)*(1 if n == 0 else 0))@dXi
    val = np.trace(Ed@Ed)/2 + sum(np.trace(Omd[m, n]@Omd[m, n]) for m in range(4) for n in range(4))/12
    return float(np.real(c4/2*val))

# controls
Xt = s.Matrix([[1, 0], [0, 1], [1, 0], [0, 0]]); DF = tonp(DE(s.zeros(2), composite(Xt)))
c2v, c4v = 2.0, 1.0
V_untw = potential(DF, -DF, c2v, c4v); V_ref = c4v*np.real(np.trace(DF@DF@DF@DF)) - c2v*np.real(np.trace(DF@DF))
check('G0_untwisted_slice_reproduced', abs(V_untw - V_ref) < 1e-9*max(1, abs(V_ref)))
AH, BH = tonp(results['F_H']['_A']), tonp(results['F_H']['_B'])
V_H = potential(AH, BH, c2v, c4v); V_H_ref = np.real(c2v/2*np.trace(AH@AH + BH@BH + 4*AH@BH) + c4v*np.trace(AH@BH@AH@BH))
check('G0_hermitian_sector_formula_reproduced', abs(V_H - V_H_ref) < 1e-9*max(1, abs(V_H_ref)))
_, _, XiH = action_terms(AH, BH); SH = (AH + BH)/2
check('G0_hermitian_sector_omega_is_i_gamma_S', np.max(np.abs(XiH - np.kron(I4, 2*SH))) < 1e-9)
V_rand = np.random.default_rng(3).normal(size=(32, 32)); V_rand = (V_rand + V_rand.T)/2
Vd = DE(s.zeros(2), composite(Xt)); Vn = tonp(Vd)
check('G0_untwisted_kinetic_normalisation', abs(kinetic_form(DF, -DF, Vn, -Vn) - np.real(np.trace(Vn@Vn))) < 1e-9)
check('G0_hermitian_relative_direction_negative', kinetic_form(AH, BH, Vn, Vn) < 0 and abs(kinetic_form(AH, BH, Vn, Vn) + np.real(np.trace(Vn@Vn))) < 1e-9)

# ---------------- G2/G3: the Krein families ----------------
def cone_fit(Vfun):
    pts = [(1, 0), (1, 1), (2, 1), (1, 2), (3, 1), (2, 3)]
    Amat = np.array([[(x*x+y*y)**4, (x*x+y*y)**2*x*x*y*y, (x*x*y*y)**2] for x, y in pts], float)
    vals = np.array([Vfun(x, y) for x, y in pts]); c = np.linalg.lstsq(Amat, vals, rcond=None)[0]
    return [float(v) for v in c], float(np.max(np.abs(Amat@c - vals))/max(1.0, np.max(np.abs(vals))))
for name in krein_families:
    A = tonp(results[name]['_A']); B = tonp(results[name]['_B'])
    a2, a4, Xi = action_terms(A, B)
    check(f'G2_{name}_first_order_term_vanishes', np.max(np.abs(Xi)) < 1e-12)
    V_val = potential(A, B, c2v, c4v); V_pred = -c2v*np.real(np.trace(A.conj().T@A)) + c4v*np.real(np.trace((A.conj().T@A)@(A.conj().T@A)))
    check(f'G2_{name}_potential_is_minus_c2_trAdA_plus_c4_trAdA_squared', abs(V_val - V_pred) < 1e-9*max(1, abs(V_pred)))
    # kinetic form on random directions within the sector (dB = -dA^dagger): common (Hermitian dA) and relative (anti-Hermitian dA)
    rng = np.random.default_rng(1); kin = []
    for _ in range(20):
        M = rng.normal(size=(32, 32)) + 1j*rng.normal(size=(32, 32)); VA = M if rng.random() < 0.5 else (M + M.conj().T)/2
        kin.append((kinetic_form(A, B, VA, -VA.conj().T), float(np.real(np.trace(VA.conj().T@VA)))))
    check(f'G2_{name}_kinetic_form_positive_and_equals_c4_tr_dAdag_dA', all(k > 0 and abs(k - n) < 1e-9*max(1, n) for k, n in kin))
    # shape coefficient on the composite slice X+ = X- = X(x, y): rebuild A(x, y) through the same family
    def build_A(x, y, fam=name):
        X = x*EX(3, 0) + y*EX(0, 1)
        fam_terms = {'F_K1': base + T1(-1, X) + T2(-1, X, False) + T1(1, X) + T2(1, X, False),
                     'F_K2': base + T1(-1, X) + T2(-1, X, True) + T1(1, X) + T2(1, X, True),
                     'F_K3': base + T1(-1, X) + T2(-1, X, False) + T1(1, X) + T2(1, X, False)}[fam]
        o = outputs(fam_terms); return tonp(o[1]), tonp(o[-1])
    def V4(x, y):
        Ax, Bx = build_A(x, y); return potential(Ax, Bx, 0.0, 1.0)
    coeffs, res = cone_fit(V4)
    show(f'G3_{name}_diagonal_slice_quartic_alpha_eta_kappa', coeffs); show(f'G3_{name}_fit_residual', res)
    show(f'G3_{name}_eta_over_alpha', coeffs[1]/coeffs[0] if coeffs[0] else None)
    # off-diagonal structure: X+ != X-: potential as a function of both composites
    Ao = A; AdA = Ao.conj().T@Ao
    zp, zm = float(np.real((xp.conjugate().T*xp).trace())), float(np.real((xm.conjugate().T*xm).trace()))
    p2p = float(np.real(((xp.conjugate().T*xp)**2).trace())); p2m = float(np.real(((xm.conjugate().T*xm)**2).trace()))
    show(f'G3_{name}_offdiagonal_trAdA_vs_products', dict(trAdA=float(np.real(np.trace(AdA))), zp_zm_x2=2*zp*zm, zp2_plus_zm2=zp**2 + zm**2,
                                                      trAdA2=float(np.real(np.trace(AdA@AdA))), p2p_p2m_x2=2*p2p*p2m, p2p2_plus_p2m2=p2p**2 + p2m**2))
    upA, loA = blocks(results[name]['_A'])
    rel = s.Matrix(upA - upA.T); show(f'G3_{name}_relative_field_is_antisymmetric_part_norm', float(sum(abs(complex(v))**2 for v in rel)))
verdict = 'FAIL: no family produces the Krein relation with a nonzero relative field' if not krein_families else None
if krein_families:
    ratios = [record[f'G3_{n}_eta_over_alpha'] for n in krein_families]
    if all(abs(r + 4) < 1e-6 for r in ratios): verdict = 'FAIL: Krein relation realised (%s) with positive kinetic signs, but eta/alpha = -4 on the composite slice, unchanged' % ','.join(krein_families)
    elif any(r >= 0 for r in ratios): verdict = 'PASS (decisive): eta >= 0 in ' + str(ratios)
    else: verdict = 'PASS (partial): eta/alpha > -4 in ' + str(ratios)
checks['G3_physical_krein_sector_changes_shape_sign'] = verdict.startswith('PASS'); dump()
show('G3_verdict', verdict)
show('G4_structural_statement', 'For any Laplace-type D^dagger D the a_4 coefficient is a single trace over spin x finite space '
     '(tr E^2/2 + tr Omega^2/12 + total derivatives); its restriction to the composite slice is a single-trace quartic in H, '
     'hence eta(Lambda) = -4 alpha(Lambda) for every reality sector, pairing or twist within the spectral action principle.')
print('STAGE G DONE', flush=True)
