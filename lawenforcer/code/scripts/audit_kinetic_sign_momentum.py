"""Stage B: momentum-space second-order check of the twisted kinetic signs (heat-kernel independent)."""
import sys, pathlib, json, hashlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'_deps'))
import sympy as sp
O = HERE.parent/'results'
checks = {}; record = {}
def dump():
    O.joinpath('audit_kinetic_sign_momentum.json').write_text(json.dumps(dict(record, checks=checks), indent=2, default=str), encoding='utf-8')
def check(name, ok):
    checks[name] = bool(ok); print(name, 'PASS' if ok else 'FAIL', flush=True); dump()
    if not ok: raise AssertionError(name)
def show(name, val):
    record[name] = val; print(name, '=', val, flush=True); dump()
proto = (HERE.parent/'RESULTS_2026-09-22_independent_audit.md').read_bytes()
marker = b'(Results follow below; nothing above this line was edited after the run.)'
show('frozen_prefix_sha256', hashlib.sha256(proto[:proto.index(marker)+len(marker)]).hexdigest())
show('source_sha256', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())

I2 = sp.eye(2); sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -sp.I], [sp.I, 0]]); sz = sp.diag(1, -1)
kron = lambda a, b: sp.Matrix(sp.kronecker_product(a, b))
gam = [kron(sx, I2)] + [kron(sy, t) for t in (sx, sy, sz)]; g5 = kron(sz, I2); I4 = sp.eye(4)
check('B0_euclidean_clifford_hermitian_gammas',
      all((gam[i]*gam[j]+gam[j]*gam[i]-2*int(i == j)*I4).is_zero_matrix for i in range(4) for j in range(4))
      and all((g-g.H).is_zero_matrix for g in gam) and all((g*g5+g5*g).is_zero_matrix for g in gam))
q = sp.symbols('q0:4', real=True); kappa, tau = sp.symbols('kappa tau', real=True)
kvec = [kappa, 0, 0, 0]
pvec = [q[m] - tau*kvec[m] for m in range(4)]
pk = [q[m] + (1-tau)*kvec[m] for m in range(4)]
K = lambda vec: sum((gam[m]*vec[m] for m in range(4)), sp.zeros(4))
sq = lambda vec: sum(c**2 for c in vec)
check('B0_completed_square', sp.expand(tau*sq(pk) + (1-tau)*sq(pvec) - sq(q) - tau*(1-tau)*kappa**2) == 0)

def gaussian(expr):
    """int d^4q exp(-q^2) expr(q) for a polynomial of degree <= 2 in q."""
    P = sp.Poly(sp.expand(expr), *q); out = 0
    for mon, c in P.terms():
        deg = sum(mon)
        if deg == 0: out += c*sp.pi**2
        elif deg == 2 and max(mon) == 2: out += c*sp.pi**2/2
        elif deg > 2: raise ValueError('unexpected degree')
    return sp.expand(out)

# D = K + eps M with M = m sigma(x), sigma = cos(k x). The second-order Dyson term of
# Tr exp(-D^dagger D) per unit volume is eps^2 int_0^1 dtau int d^4p/(2pi)^4
# tr[<p|B1|p+k> e^{-tau (p+k)^2} <p+k|B1|p> e^{-(1-tau) p^2}], B1 = K M + M^dagger K,
# with both +-k channels already summed; minus the k-independent piece Tr(M^dagger M e^{-K^2}).
predictions = {'P_type': (g5, 1, -2), 'S_type': (I4, -1, 6), 'Sigma_type': (sp.I*I4, 1, -2)}
for name, (m, k2_expected, k0_expected) in predictions.items():
    fwd = (K(pk)*m + m.H*K(pvec))/2
    bwd = (K(pvec)*m + m.H*K(pk))/2
    T = sp.expand((bwd*fwd).trace())
    G = gaussian(T)
    series = sp.expand(sp.integrate(sp.expand(G*(1 - tau*(1-tau)*kappa**2)), (tau, 0, 1))/(16*sp.pi**4))  # run-2 repair: expand after dividing so coeff() reads the k^2 term
    coeff16 = sp.simplify(series.coeff(kappa, 2)*16*sp.pi**2)
    show(f'B_{name}_epsilon2_k2_coefficient_times_16pi2', coeff16)
    check(f'B_{name}_k2_sign_and_normalisation', sp.simplify(coeff16 - k2_expected) == 0)
    mass_term = -sp.Rational(1, 2)*(m.H*m).trace()*sp.pi**2/(16*sp.pi**4)
    k0 = sp.simplify((series.coeff(kappa, 0) + mass_term)*16*sp.pi**2)
    show(f'B_{name}_epsilon2_k0_coefficient_times_16pi2', k0)
    check(f'B_{name}_k0_matches_a2_prediction', sp.simplify(k0 - k0_expected) == 0)
    if name == 'S_type':
        vals = [float(sp.Integral((sp.exp(-tau*(1-tau)*kappa**2)*G/sp.pi**2).subs(kappa, kk), (tau, 0, 1)).evalf()) for kk in (0, 1, 3, 10)]  # run-3 repair: substitute kappa before evaluating
        show('B4_S_type_exact_form_factor_times_16pi2_at_k_0_1_3_10', vals)
        check('B4_S_type_form_factor_bounded_and_decreasing', all(vals[i] > vals[i+1] for i in range(3)) and vals[-1] > 0)
show('B_reading', 'P: +1, S: -1, Sigma: +1 (units 1/(16 pi^2) per eps^2 k^2). The negative S kinetic sign of the '
     'twist note is confirmed by an independent momentum-space computation; the sign is fixed by the reality '
     'prescription of S under Tr f(D^dagger D), so it is a property of the tested Hermitian slice.')
print('ALL', len(checks), 'STAGE B CHECKS PASS', flush=True)
