"""Stage A: exact flat homogeneous spectral action versus its a2/a4 truncation."""
import sys, pathlib, json, hashlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'_deps'))
import sympy as sp
import numpy as np
from correlated_model import DE, composite, quat, EX, X0
O = HERE.parent/'results'
checks = {}; record = {}
def dump():
    O.joinpath('audit_exact_cutoff.json').write_text(json.dumps(dict(record, checks=checks), indent=2, default=str), encoding='utf-8')
def check(name, ok):
    checks[name] = bool(ok); print(name, 'PASS' if ok else 'FAIL', flush=True); dump()
    if not ok: raise AssertionError(name)
def show(name, val):
    record[name] = val; print(name, '=', val, flush=True); dump()
proto = (HERE.parent/'RESULTS_2026-09-22_independent_audit.md').read_bytes()
marker = b'(Results follow below; nothing above this line was edited after the run.)'
show('frozen_prefix_sha256', hashlib.sha256(proto[:proto.index(marker)+len(marker)]).hexdigest())
show('source_sha256', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())

v, s_ = sp.symbols('v s', nonnegative=True)
lam = sp.symbols('lambda', positive=True)
def Fof(f): return sp.integrate((v-s_)*f, (v, s_, sp.oo))
def numeq(a, b, pts=(sp.Rational(3, 10), 1, 3)):
    return all(abs(complex((a-b).subs(s_, p).evalf())) < 1e-10 for p in pts)

# A1: F' = -tail integral of f (<= 0), F'' = f.
for n in range(4):
    f = v**n*sp.exp(-v); F = Fof(f)
    ok = numeq(sp.diff(F, s_), -sp.integrate(f, (v, s_, sp.oo))) and numeq(sp.diff(F, s_, 2), f.subs(v, s_))
    neg = all(sp.diff(F, s_).subs(s_, p).evalf() < 0 for p in (0, sp.Rational(3, 10), 1, 3))
    check(f'A1_F_prime_is_minus_tail_and_negative_n{n}', ok and neg)
Fsharp = (1-s_)**2/2
check('A1_sharp_cutoff_F_prime', sp.simplify(sp.diff(Fsharp, s_) + sp.integrate(1, (v, s_, 1))) == 0)
p, L = sp.symbols('p Lambda', positive=True)
mom = sp.integrate(2*sp.pi**2*p**3*sp.exp(-(p**2+lam)/L**2), (p, 0, sp.oo))
check('A1_momentum_integral_is_pi2_Lambda4_F', sp.simplify(mom - sp.pi**2*L**4*sp.exp(-lam/L**2)) == 0)

# A2: truncation data and the location of its stationary point.
f2s, f0s = sp.symbols('f2 f0', positive=True)
c2 = 4*f2s*L**2/(16*sp.pi**2); c4 = 2*f0s/(16*sp.pi**2)
check('A2_c2_over_2c4_equals_f2_over_f0_Lambda2', sp.simplify(c2/(2*c4) - f2s*L**2/f0s) == 0)
fam = {'exp': sp.exp(-v), 'gauss': sp.exp(-v**2), 'rational': (1+v)**-3}
for name, f in fam.items():
    F = Fof(f)
    f4 = sp.integrate(v*f, (v, 0, sp.oo)); f2 = sp.integrate(f, (v, 0, sp.oo)); f0 = f.subs(v, 0)
    T0 = F.subs(s_, 0); T1 = sp.diff(F, s_).subs(s_, 0); T2 = sp.diff(F, s_, 2).subs(s_, 0)
    ok = all(abs(complex((a-b).evalf())) < 1e-10 for a, b in [(T0, f4), (T1, -f2), (T2, f0)])
    check(f'A2_taylor_data_{name}', ok)
    sstar = f2/f0; trunc = f4 - f2*s_ + f0*s_**2/2
    show(f'A2_truncation_stationary_s_star_{name}', float(sstar))
    show(f'A2_exact_vs_truncated_at_s_star_{name}', (float(F.subs(s_, sstar)), float(trunc.subs(s_, sstar))))
    show(f'A2_exact_vs_truncated_at_2s_star_{name}', (float(F.subs(s_, 2*sstar)), float(trunc.subs(s_, 2*sstar))))
    show(f'A2_exact_slope_at_s_star_{name}', float(sp.diff(F, s_).subs(s_, sstar)))
    check(f'A2_exact_still_decreasing_at_truncation_minimum_{name}', float(sp.diff(F, s_).subs(s_, sstar)) < 0)

# A3/A4: rays of the 32x32 correlated-image operator, f = exp(-v).
samples = {'rank_one': (sp.zeros(2), X0),
           'rank_two': (sp.zeros(2), EX(3, 0)+EX(0, 1)),
           'higgs_and_majorana': (quat([1, 2, -1, 1]), sp.Matrix([[1, sp.I], [2-sp.I, 0], [0, 1+sp.I], [2, 1]]))}
ts = np.linspace(0, 3, 601)
for name, (phi, X) in samples.items():
    D = np.array([[complex(e) for e in row] for row in DE(phi, composite(X)).tolist()])
    check(f'A3_hermitian_{name}', np.max(np.abs(D-D.conj().T)) < 1e-12)
    lamv = np.linalg.eigvalsh(D)**2
    Vex = np.array([np.sum(np.exp(-t*t*lamv)) for t in ts])
    Vtr = np.array([np.sum(1 - t*t*lamv + t**4*lamv**2/2) for t in ts])
    check(f'A3_exact_ray_strictly_decreasing_{name}', bool(np.all(np.diff(Vex) < 0)))
    i = int(np.argmin(Vtr)); tmin = ts[i]
    check(f'A4_truncation_has_interior_minimum_{name}', 0 < i < len(ts)-1)
    show(f'A4_truncation_minimum_t2_times_lambda_max_{name}', float(tmin**2*lamv.max()))
    show(f'A4_exact_slope_at_truncation_minimum_{name}', float(np.sum(-2*tmin*lamv*np.exp(-tmin**2*lamv))))
    show(f'A4_exact_minus_truncated_relative_at_minimum_{name}', float((Vex[i]-Vtr[i])/abs(Vtr[i])))
    show(f'A4_exact_and_truncated_at_t_equal_3_{name}', (float(Vex[-1]), float(Vtr[-1])))

# A5: eigenvalues of H(X)^dagger H(X) and the fixed-z shape slope.
x, y = sp.symbols('x y', positive=True)
Xs = x*EX(3, 0) + y*EX(0, 1)
H = sp.Matrix(composite(Xs)); HH = H.conjugate().T*H
evs = HH.eigenvals()
show('A5_HdaggerH_eigenvalues', {str(k): int(m) for k, m in evs.items()})
check('A5_eigenvalues_x4_x2y2_twice_y4_and_four_zeros',
      evs.get(x**4, 0) == 1 and evs.get(x**2*y**2, 0) == 2 and evs.get(y**4, 0) == 1 and evs.get(sp.Integer(0), 0) == 4)
z, q = sp.symbols('z q', positive=True)
for fname, Fexpr, fexpr in [('exp', sp.exp(-s_), sp.exp(-v)), ('sharp', (1-s_)**2/2, sp.Integer(1))]:
    Vq = 2*(Fexpr.subs(s_, lam*(z-q)**2) + 2*Fexpr.subs(s_, lam*(z-q)*q) + Fexpr.subs(s_, lam*q**2))
    slope = sp.diff(Vq, q).subs(q, 0)
    pred = -4*z*lam*sp.integrate(fexpr, (v, 0, lam*z**2))
    check(f'A5_shape_slope_identity_{fname}', sp.simplify(slope - pred) == 0)
    check(f'A5_shape_slope_negative_{fname}',
          all(slope.subs({z: zz, lam: ll}).evalf() < 0 for zz, ll in [(1, 1), (sp.Rational(1, 2), 2), (2, sp.Rational(1, 10))]))
show('A_reading', 'Exact flat homogeneous action: no nonzero stationary point along any ray; '
     'the a2/a4 stationary points sit at D_F^2 ~ (f2/f0) Lambda^2 where the exact density is still decreasing. '
     'Shape-slope theorem confirmed, but z is not held fixed by the exact action.')
print('ALL', len(checks), 'STAGE A CHECKS PASS', flush=True)
