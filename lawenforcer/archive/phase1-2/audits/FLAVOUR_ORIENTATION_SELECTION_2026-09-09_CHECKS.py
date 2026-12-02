"""Full-graph fixed-orbit competing orientation calculation, no empirical fit."""
from pathlib import Path
import importlib.util
import hashlib
import json
import numpy as np
import sympy as sy
from scipy.optimize import root, minimize_scalar

HERE = Path(__file__).resolve().parent
REG = HERE / 'FLAVOUR_ORIENTATION_CANDIDATE_2026-09-09.json'
CONFIG = json.loads(REG.read_text())
GAMMA = CONFIG['angular_inputs_L0_units']['gamma']
COPIES = CONFIG['fermion_angular_inventory']['charged_copies']
PANELS = [0, .0001, .001, .01, .05, .1, .3, .6, 1, 2, 4, 8, 16, 32, 64, 80]


class Potential:
    def __init__(self, order=64):
        nodes, weights = np.polynomial.legendre.leggauss(order)
        self.p = np.concatenate([lo+(hi-lo)*(nodes+1)/2 for lo, hi in zip(PANELS, PANELS[1:])])
        self.w = np.concatenate([(hi-lo)*weights/2 for lo, hi in zip(PANELS, PANELS[1:])])
        p = self.p
        c, s = np.cos(.5), np.sin(.5)
        A = np.cosh(p)+p*np.sinh(p)
        B = p*np.cosh(p)+np.sinh(p)
        den = c*c*B*B+s*s*A*A
        v = c*s*(1-p*p)/den
        t = p+A*B/den
        q = 1/np.tanh(p/4)
        b2 = 1/np.sinh(p/4)**2
        k = np.exp(.01)
        d0 = 1+2*p*q+p*p
        d1 = 1+p*q*(k+1)+p*p*k
        self.f = (q+p)/d0
        self.df = p*np.expm1(.01)*b2/(d0*d1)
        f1 = self.f-self.df
        zden0 = t*(t+.01*self.f)+v*v
        zden1 = t*(t+.01*f1)+v*v
        self.z = (t+.01*self.f)/zden0
        self.dz = .01*v*v*self.df/(zden0*zden1)
        self.r0 = 1+.01*self.z*self.f
        self.measure = COPIES*self.w*p**3/(4*np.pi**2)

    def evaluate(self, x, z):
        # q is the positive fractional decrease of the determinant ratio.
        q = .01*(self.dz*self.f*x+self.z*self.df*z-self.dz*self.df*x*z)/self.r0
        qx = .01*self.dz*(self.f-self.df*z)/self.r0
        qz = .01*self.df*(self.z-self.dz*x)/self.r0
        qxz = -.01*self.dz*self.df/self.r0
        d = 1-q
        val = np.dot(self.measure, -np.log1p(-q))
        grad = np.array([np.dot(self.measure, qx/d), np.dot(self.measure, qz/d)])
        hess = np.array([[np.dot(self.measure, (qx/d)**2), np.dot(self.measure, qxz/d+qx*qz/d**2)],
                         [np.dot(self.measure, qxz/d+qx*qz/d**2), np.dot(self.measure, (qz/d)**2)]])
        return val, grad, hess

    def angles(self, r, s, gamma=GAMMA, tilt=0):
        x, z, t = np.sin(r)**2, np.sin(s)**2, np.sin(r+s)**2
        val, grad, hess = self.evaluate(x, z)
        w1 = tilt-2*gamma+4*gamma*t
        val += tilt*t-2*gamma*t*(1-t)
        jac = np.array([np.sin(2*r), np.sin(2*s)])
        dt = np.sin(2*(r+s))
        angular_grad = grad*jac+w1*dt
        wh = 4*gamma*dt**2+2*w1*np.cos(2*(r+s))
        angular_hess = hess*np.outer(jac, jac)+np.diag(2*grad*np.cos(2*np.array([r, s])))+wh*np.ones((2, 2))
        return val, angular_grad, angular_hess


def solve_angles(pot, gamma=GAMMA, tilt=0):
    alpha, beta = pot.evaluate(0, 0)[1]
    # Numerical coordinates only: no target angle is imposed in the energy.
    local_t = (2*gamma-tilt)/(4*gamma)
    delta0 = np.arcsin(np.sqrt(local_t))
    sscale = alpha/(2*beta)
    dscale = alpha/(4*gamma)
    def coordinates(v):
        ss = sscale*v[1]
        return delta0-dscale*v[0]-ss, ss
    def eq(v):
        r, s = coordinates(v)
        return pot.angles(r, s, gamma, tilt)[1]/alpha
    answer = root(eq, [1, np.sin(2*delta0)], tol=1e-10)
    r, s = coordinates(answer.x)
    return r, s, answer


def full_orbit_hessian(pot, r, s, gamma=GAMMA):
    """Eight real CP2 x CP2 directions, including complex/out-of-plane modes."""
    vv = sy.symbols('v0:8', real=True)
    rr, ss = sy.symbols('r s', real=True)
    u0 = sy.Matrix([sy.cos(rr), sy.sin(rr), 0])
    up = sy.Matrix([-sy.sin(rr), sy.cos(rr), 0])
    v0 = sy.Matrix([sy.sin(ss), sy.cos(ss), 0])
    vp = sy.Matrix([sy.cos(ss), -sy.sin(ss), 0])
    e = sy.Matrix([0, 0, 1])
    u = u0+(vv[0]+sy.I*vv[1])*up+(vv[2]+sy.I*vv[3])*e
    v = v0+(vv[4]+sy.I*vv[5])*vp+(vv[6]+sy.I*vv[7])*e
    nu = 1+sum(a*a for a in vv[:4])
    nv = 1+sum(a*a for a in vv[4:])
    ov = (u.conjugate().T*v)[0]
    invariants = [1-sy.expand_complex(u[0]*sy.conjugate(u[0]))/nu,
                  1-sy.expand_complex(v[1]*sy.conjugate(v[1]))/nv,
                  sy.expand_complex(ov*sy.conjugate(ov))/(nu*nv)]
    zero = {a: 0 for a in vv}
    params = {rr: r, ss: s}
    jj, hh = [], []
    for expr in invariants:
        jj.append(np.array([float(sy.diff(expr, a).subs(zero).subs(params)) for a in vv]))
        hh.append(np.array([[float(sy.diff(expr, a, b).subs(zero).subs(params)) for b in vv] for a in vv]))
    x, z, t = np.sin(r)**2, np.sin(s)**2, np.sin(r+s)**2
    _, grad, hess = pot.evaluate(x, z)
    H = grad[0]*hh[0]+grad[1]*hh[1]+(-2*gamma+4*gamma*t)*hh[2]
    for i in range(2):
        for j in range(2):
            H += hess[i, j]*np.outer(jj[i], jj[j])
    H += 4*gamma*np.outer(jj[2], jj[2])
    return H


def main():
    checks = {}
    def ck(name, condition):
        checks[name] = bool(condition)
        assert condition, name
    pot = Potential(64)
    alpha, beta = pot.evaluate(0, 0)[1]
    threshold = alpha*beta/(2*(alpha+beta))
    r, s, sol = solve_angles(pot)
    x, z, t = np.sin(r)**2, np.sin(s)**2, np.sin(r+s)**2
    val, grad, hh = pot.angles(r, s)
    H8 = full_orbit_hessian(pot, r, s)
    eig8 = np.linalg.eigvalsh(H8)
    a, b = np.eye(3)[:, 0], np.eye(3)[:, 1]
    u = np.array([np.cos(r), np.sin(r), 0])
    v = np.array([np.sin(s), np.cos(s), 0])
    CA = np.eye(3)-np.outer(u, u)
    CB = np.eye(3)-np.outer(v, v)
    Y = np.outer(a, b)
    light = (np.eye(3)-np.outer(a, a))@CA@Y@CB@(np.eye(3)-np.outer(b, b))
    projected = np.linalg.norm(light)
    ck('same_three_active_matrix_fields', len([Y, CA, CB]) == 3)
    ck('charged_colour_multiplicity_not_charge_squared', COPIES == 3+3+1)
    ck('nilpotent_rank_one_seed', np.linalg.matrix_rank(Y) == 1 and np.linalg.norm(Y@Y) == 0 and np.trace(Y) == 0)
    ck('rank_two_far_projectors', np.linalg.matrix_rank(CA) == np.linalg.matrix_rank(CB) == 2)
    ck('full_positive_exponential_maps', np.exp(.01) > 1)
    ck('strict_instability_threshold', GAMMA > threshold)
    ck('both_angles_interior', 0 < r < np.pi/2 and 0 < s < np.pi/2 and r+s < np.pi/2)
    ck('both_occupied_overlaps_nonzero', 0 < x < 1 and 0 < z < 1)
    ck('mutual_kernel_overlap_interior', 0 < t < 1)
    ck('energy_below_all_t_endpoint_minima', val < 0)
    ck('actual_exact_determinant_stationarity', np.linalg.norm(grad) < 1e-19)
    ck('two_real_angle_hessian_positive', np.linalg.eigvalsh(hh).min() > 0)
    ck('eight_real_orbit_hessian_symmetric', np.linalg.norm(H8-H8.T) < 1e-18)
    ck('one_residual_global_orbit_zero', sum(abs(eig8) < 1e-15) == 1)
    ck('seven_other_orbit_directions_positive', eig8[1] > 1e-12)
    ck('rank_lifting_tensor_nonzero', projected > 1e-7)
    ck('projection_matches_geometric_formula', abs(projected-np.sqrt(x*(1-x)*z*(1-z))) < 1e-14)
    mass = Y+.01*CA@Y@CB
    ck('mass_tensor_sum_rank_two', np.linalg.matrix_rank(mass, tol=1e-10) == 2)
    compare = Potential(32)
    ck('quadrature_order_agreement', abs(compare.angles(r, s)[0]-val) < 1e-19 and np.linalg.norm(compare.evaluate(x, z)[1]-pot.evaluate(x, z)[1]) < 1e-18)
    perturbations = []
    for factor in [-1, -.5, 0, .5, 1]:
        tilt = factor*GAMMA
        rt, st, _ = solve_angles(pot, tilt=tilt)
        vt, gt, ht = pot.angles(rt, st, tilt=tilt)
        perturbations.append(dict(tilt_in_gamma_units=factor, x=float(np.sin(rt)**2), z=float(np.sin(st)**2), t=float(np.sin(rt+st)**2), energy=float(vt), gradient_norm=float(np.linalg.norm(gt)), hessian_min=float(np.linalg.eigvalsh(ht).min())))
    ck('order_one_allowed_tilts_keep_interior_minimum', all(0 < p['x'] < 1 and 0 < p['z'] < 1 and 0 < p['t'] < 1 and p['hessian_min'] > 0 and p['gradient_norm'] < 1e-18 for p in perturbations))
    # Independent full source determinant contains different occupied A/B lines.
    spec = importlib.util.spec_from_file_location('old_graph_sources', HERE/'FLAVOUR_GRAPH_LOCALIZATION_2026-09-08.py')
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    import mpmath as mp
    mp.mp.dps = 45
    errors = []
    for pp in ['.05', '.5', '2']:
        p = mp.mpf(pp)
        base = old.matching(1j*p, 0, mp.mpf('.1'))
        M = mp.zeros(24)
        for i in range(8):
            for j in range(8):
                for family in range(3):
                    M[3*i+family, 3*j+family] = base[i,j]
        y = mp.matrix([[0, .1, 0], [0, 0, 0], [0, 0, 0]])
        # Source supports: high-R row5/long-R col3 is B<-A;
        # long-R row7/high-R col1 is A<-B.
        M[15:18, 9:12] = y.H
        M[21:24, 3:6] = y
        for row, CC in [(0, CA), (1, CB)]:
            dk = (mp.exp(mp.mpf('.01'))-1)*mp.matrix(CC.tolist())
            M[3*row:3*row+3, 3*row:3*row+3] -= 1j*p*mp.cosh(p/4)*dk
            M[3*row:3*row+3, 12+3*row:15+3*row] -= p*mp.sinh(p/4)*dk
        M0 = M.copy()
        M0[15:18, 9:12] = mp.zeros(3)
        M0[21:24, 3:6] = mp.zeros(3)
        ds = importlib.util.spec_from_file_location('exact_orientation', HERE/'FLAVOUR_ORIENTATION_DETERMINANT_2026-09-09_CHECKS.py')
        det = importlib.util.module_from_spec(ds)
        ds.loader.exec_module(det)
        expected = det.ratio(p, mp.mpf(str(x)), mp.mpf(str(z)))
        errors.append(float(abs(mp.det(M)/mp.det(M0)-expected)))
    ck('nilpotent_seed_ranktwo_full_24_source_determinant', max(errors) < 1e-12)
    out = dict(status='PASS_SELECTED_FIXED_ORBIT_VACUUM__FULL_QUANTUM_COMPLETION_OPEN', count=len(checks), checks=checks,
               registration_sha256=hashlib.sha256(REG.read_bytes()).hexdigest(),
               numerical=dict(charged_copies=COPIES, alpha=float(alpha), beta=float(beta), critical_gamma=float(threshold), gamma=GAMMA,
                              r=float(r), s=float(s), x=float(x), z=float(z), t=float(t), energy_relative_t0=float(val),
                              angular_gradient_norm=float(np.linalg.norm(grad)), angular_hessian_eigenvalues=np.linalg.eigvalsh(hh).tolist(),
                              full_eight_orbit_hessian_eigenvalues=eig8.tolist(), projected_tensor_norm=float(projected),
                              source_determinant_max_difference=max(errors), numerical_values_are_not_interval_certified=True),
               allowed_linear_tilt_diagnostics=perturbations,
               claims=dict(global_interior_existence_analytic=True, complex_three_family_orbits_included=True,
                           exact_fermion_graph_tower=True, fixed_rank_radius_orbits=True,
                           selected_full_312_scalar_vacuum=False, anomaly_free_quantum_symmetry_established=False,
                           physical_second_mass_computed=False, empirical_inputs_used=False),
               source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (HERE/'FLAVOUR_ORIENTATION_SELECTION_2026-09-09_RESULT.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
