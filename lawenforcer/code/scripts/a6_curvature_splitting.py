"""Stage H: a6 Clifford-curvature splitting of the composite between decuplet and sextet, and its size in l_F Lambda."""
import sys, pathlib, json, hashlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'_deps'))
import numpy as np, sympy as s
from core_model_II import Gam, cp, cm, C
from dynamics_model_III import DE, finitegen, sun
O = HERE.parent/'results'
checks = {}; record = {}
def dump():
    O.joinpath('a6_curvature_splitting.json').write_text(json.dumps(dict(record, checks=checks), indent=2, default=str), encoding='utf-8')
def check(name, ok):
    checks[name] = bool(ok); print(name, 'PASS' if ok else 'FAIL', flush=True); dump()
    if not ok: raise AssertionError(name)
def show(name, val):
    record[name] = val; print(name, '=', val, flush=True); dump()
proto = (HERE.parent/'RESULTS_2026-09-22_a6_curvature_splitting.md').read_bytes()
marker = b'(Results follow below; nothing above this line was edited after the run.)'
show('frozen_prefix_sha256', hashlib.sha256(proto[:proto.index(marker)+len(marker)]).hexdigest())
show('source_sha256', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
def tonp(M): return np.array([[complex(v) for v in row] for row in s.Matrix(M).tolist()])
I32 = np.eye(32)

# ---------------- Clifford data of the programme, in signature (6,4) ----------------
G10 = [tonp(g) for g in Gam]
# run-2 repair: the programme's Gam already realise Cl(6,4) (six Hermitian squaring to +1, four anti-Hermitian squaring to -1)
eps = np.array([1.0]*6 + [-1.0]*4)
Glow = list(G10)
check('H0_programme_gammas_are_Cl64_with_expected_signature', all(np.allclose(Glow[a]@Glow[a], eps[a]*I32) for a in range(10)) and all(np.allclose(g, g.conj().T) for g in Glow[:6]) and all(np.allclose(g, -g.conj().T) for g in Glow[6:]))
Gup = [eps[a]*Glow[a] for a in range(10)]
check('H0_Cl64', all(np.allclose(Glow[a]@Glow[b]+Glow[b]@Glow[a], 2*eps[a]*(a == b)*I32) for a in range(10) for b in range(10)))
cpn, cmn, Cn = tonp(cp), tonp(cm), tonp(C)
ci = [i for i in range(8) if abs(cpn[i, i]-1) < 1e-12]; wi = [i for i in range(4) if abs(cmn[i, i]-1) < 1e-12] + [i for i in range(4) if abs(cmn[i, i]+1) < 1e-12]
def unitv(n, i): v = np.zeros(n); v[i] = 1; return v
U = np.array([np.kron(unitv(8, i), unitv(4, j)) for i in ci for j in wi]).T
Tsp = np.hstack([U, Cn@U.conj()])
check('H0_particle_antiparticle_transformation_unitary', np.allclose(Tsp.conj().T@Tsp, I32))
def to_spin(M_pa): return Tsp@M_pa@Tsp.conj().T
# does the programme's finite gauge algebra sit inside spin(6) x spin(4) of these gammas?
ps_pa = [tonp(finitegen((c, s.zeros(2), s.zeros(2)))) for c in sun(4)] + [tonp(finitegen((s.zeros(4), l, s.zeros(2)))) for l in sun(2)] + [tonp(finitegen((s.zeros(4), s.zeros(2), r))) for r in sun(2)]
ps = [to_spin(g) for g in ps_pa]
def span_residual(mats, basis):
    Bm = np.array([b.ravel() for b in basis]).T; out = []
    for m in mats:
        c = np.linalg.lstsq(Bm, m.ravel(), rcond=None)[0]; out.append(float(np.linalg.norm(Bm@c - m.ravel())/np.linalg.norm(m)))
    return max(out)
bil6 = [Glow[a]@Glow[b] for a in range(6) for b in range(a+1, 6)]; bil4 = [Glow[a]@Glow[b] for a in range(6, 10) for b in range(a+1, 10)]
show('H0_su4_inside_spin6_of_gammas_residual', span_residual(ps[:15], bil6))
show('H0_su2_su2_inside_spin4_of_gammas_residual', span_residual(ps[15:], bil4))

# ---------------- fibre geometry: GL(4)/O(1,3) with the DeWitt metric, lambda = -1/2 ----------------
eta = np.diag([-1.0, 1, 1, 1]); lam = -0.5
hb = []
for m in range(4):
    for n in range(m, 4):
        E = np.zeros((4, 4)); E[m, n] = 1; E[n, m] = 1; hb.append(E)
Sgen = [np.linalg.inv(eta)@h/2 for h in hb]
def Ggen(A, B): return 4*(np.trace(A@B) + lam*np.trace(A)*np.trace(B))
Gram = np.array([[Ggen(a, b) for b in Sgen] for a in Sgen])
w, V = np.linalg.eigh(Gram); order = np.argsort(-w); w = w[order]; V = V[:, order]
check('H1_inertia_6_4', int((w > 0).sum()) == 6 and int((w < 0).sum()) == 4)
Ef = [sum(V[i, a]*Sgen[i] for i in range(10))/np.sqrt(abs(w[a])) for a in range(10)]
check('H1_orthonormal_frame_signs_match_gammas', np.allclose(np.array([[Ggen(Ef[a], Ef[b]) for b in range(10)] for a in range(10)]), np.diag(eps)))
comm = lambda A, B: A@B - B@A
def Rop(A, B, Cc): return -comm(comm(A, B), Cc)
R = np.zeros((10, 10, 10, 10))
for a in range(10):
    for b in range(10):
        for c in range(10):
            RC = Rop(Ef[a], Ef[b], Ef[c])
            for d in range(10): R[a, b, c, d] = Ggen(RC, Ef[d])
check('H1_riemann_symmetries', np.allclose(R, -R.transpose(1, 0, 2, 3)) and np.allclose(R, -R.transpose(0, 1, 3, 2)) and np.allclose(R, R.transpose(2, 3, 0, 1))
      and np.allclose(R + R.transpose(0, 2, 3, 1) + R.transpose(0, 3, 1, 2), 0))
Rscal = sum(eps[a]*eps[b]*R[a, b, b, a] for a in range(10) for b in range(10))
Riem2 = sum(eps[a]*eps[b]*eps[c]*eps[d]*R[a, b, c, d]**2 for a in range(10) for b in range(10) for c in range(10) for d in range(10))
show('H1_scalar_curvature', float(Rscal)); show('H1_riemann_squared', float(Riem2))
check('H1_R_F_minus_9_and_Riem2_27_over_2', abs(Rscal + 9) < 1e-9 and abs(Riem2 - 13.5) < 1e-9)

# ---------------- spin lift, curvature 2-form and the Clifford-contracted invariant ----------------
def Gmat(Mfun):
    """matrix M_ab = G(M e_a, e_b) of a linear map on the frame."""
    return np.array([[Ggen(Mfun(Ef[a]), Ef[b]) for b in range(10)] for a in range(10)])
def rho(Mab, sign=1.0):
    return sign*0.25*sum(Mab[a, b]*Gup[a]@Gup[b] for a in range(10) for b in range(10))
def Gamma_of(u): return sum(u[a]*Glow[a] for a in range(10))
# isotropy o(1,3): X^T eta + eta X = 0
iso = []
for i in range(4):
    for j in range(i+1, 4):
        X = np.zeros((4, 4)); X[i, j] = 1; X[j, i] = -1; X = np.linalg.inv(eta)@X; iso.append(X)   # eta^{-1} (antisymmetric) is eta-skew
check('H2_isotropy_is_eta_skew', all(np.allclose(X.T@eta + eta@X, 0) for X in iso))
def ad(X): return lambda S: comm(X, S)
check('H2_isotropy_preserves_m_and_G', all(np.allclose(np.array([[Ggen(ad(X)(Ef[a]), Ef[b]) + Ggen(Ef[a], ad(X)(Ef[b])) for b in range(10)] for a in range(10)]), 0) for X in iso))
rng = np.random.default_rng(2)
def coords(S): return np.array([eps[d]*Ggen(S, Ef[d]) for d in range(10)])
sign_ok = None
for sign in (1.0, -1.0):
    ok = True
    for X in iso:
        M = Gmat(ad(X)); u = rng.normal(size=10); Su = sum(u[a]*Ef[a] for a in range(10))
        lhs = comm(rho(M, sign), Gamma_of(u)); rhs = Gamma_of(coords(ad(X)(Su)))
        ok = ok and np.allclose(lhs, rhs, atol=1e-9)
    if ok: sign_ok = sign
show('H2_spin_lift_sign', sign_ok); check('H2_spin_lift_intertwines', sign_ok is not None)
Om = {}
for a in range(10):
    for b in range(10):
        Om[a, b] = rho(Gmat(lambda Cc, a=a, b=b: Rop(Ef[a], Ef[b], Cc)), sign_ok)
Om_formula = {(a, b): sign_ok*0.25*sum(R[a, b, c, d]*Gup[c]@Gup[d] for c in range(10) for d in range(10)) for a in range(10) for b in range(10)}
check('H2_curvature_two_form_formula', all(np.allclose(Om[k], Om_formula[k], atol=1e-9) for k in Om))
CR = sum(eps[a]*eps[b]*Om[a, b]@Om[a, b] for a in range(10) for b in range(10))
check('H2_CR_commutes_with_isotropy', all(np.allclose(comm(CR, rho(Gmat(ad(X)), sign_ok)), 0, atol=1e-9) for X in iso))
show('H3_trace_CR_and_minus4_Riem2', (float(np.real(np.trace(CR))), float(-4*Riem2)))
check('H3_trace_identity', abs(np.real(np.trace(CR)) + 4*Riem2) < 1e-8)
CRh = (CR + CR.conj().T)/2
show('H3_CR_antihermitian_fraction', float(np.linalg.norm(CR - CR.conj().T)/np.linalg.norm(CR)))

# ---------------- the quadratic form on the composite and its irrep decomposition ----------------
def E8(i, j):
    M = np.zeros((8, 8), complex); M[i, j] = 1; return M
Hbasis = []
for i in range(8):
    for j in range(i, 8):
        B = E8(i, j) + (E8(j, i) if j != i else 0); cc = 1/np.sqrt(2) if i == j else 0.5
        for ph in (1, 1j): Hbasis.append(ph*cc*B)
Phi = [to_spin(tonp(DE(s.zeros(2), s.Matrix(H)))) for H in Hbasis]
check('H4_phi_hermitian_and_norm', all(np.allclose(P, P.conj().T) for P in Phi) and all(abs(np.real(np.trace(P@P)) - 1.0) < 1e-9 for P in Phi))
Q = np.zeros((72, 72))
for A in range(72):
    for B in range(A, 72):
        v = 0.5*np.real(np.trace((Phi[A]@Phi[B] + Phi[B]@Phi[A])@CRh)); Q[A, B] = v; Q[B, A] = v
def sextet_part(H):
    S = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2): S[2*I+a, 2*J+b] = (H[2*I+a, 2*J+b] - H[2*I+b, 2*J+a])/2
    return S
def Hcoords(H): return np.array([2*np.real(np.trace(E.conj().T@H)) for E in Hbasis])
P6 = np.array([Hcoords(sextet_part(E)) for E in Hbasis]).T; P10 = np.eye(72) - P6
check('H4_projectors', np.allclose(P6@P6, P6) and int(round(np.trace(P6))) == 12)
def irrep_stats(P):
    Qr = 2*P@Q@P; d = int(round(np.trace(P)))
    ev = np.linalg.eigvalsh(Qr); ev = ev[np.argsort(-np.abs(ev))][:d]   # the d nonzero eigenvalues
    return dict(dim=d, average=float(np.trace(Qr)/d), min=float(ev.min()), max=float(ev.max()))
st10, st6 = irrep_stats(P10), irrep_stats(P6)
show('H4_decuplet_c10_stats', st10); show('H4_sextet_c6_stats', st6)
c10, c6 = st10['average'], st6['average']; dc = c6 - c10
show('H4_delta_c_sextet_minus_decuplet', dc)
show('H4_off_block_coupling_norm', float(np.linalg.norm(P6@Q@P10)))
# H5: Pati-Salam non-invariance of C_R
Mc = np.array([comm(g, CRh).ravel() for g in ps])
sv = np.linalg.svd(Mc, compute_uv=False)
kernel_dim = int(np.sum(sv < 1e-8*sv.max()))
show('H5_dimension_of_PS_subalgebra_commuting_with_CR', kernel_dim)
show('H5_relative_commutator_norms_SU4_SU2L_SU2R', [float(np.linalg.norm(comm(g, CRh))/np.linalg.norm(CRh)) for g in (ps[0], ps[15], ps[18])])
# H6: size
f = dict(fm2=1.0, f0=1.0, f2=1.0)
show('H6_ratio_a6_splitting_to_a4_curvature_mass_times_lFL2', float(f['fm2']*abs(dc)/(36*f['f0'])))
show('H6_ratio_a6_splitting_to_a2_cutoff_mass_times_lFL4', float(f['fm2']*abs(dc)/(24*f['f2'])))
favourable = dc < 0
show('H6_sign_favours_decuplet', bool(favourable))
thr = {}
for LoV in (60.0, 10.0):
    thr[f'Lambda_over_v_{int(LoV)}'] = float((f['fm2']*abs(dc)/(1152*np.pi**2*0.28)*LoV**2)**0.25)
show('H6_threshold_lF_Lambda_below_which_a6_could_reverse_shape', thr)
lF_cc = np.sqrt(9/(2*1.1e-52)); LamGeV = 2.4e15; Lam_m = LamGeV/1.973e-16
show('H6_lF_Lambda_if_RF_is_the_cosmological_constant', float(lF_cc*Lam_m))
show('H6_suppression_at_that_value', float((lF_cc*Lam_m)**-4))
verdict = ('PASS' if (favourable and min(thr.values()) >= 10) else 'FAIL') + ': sign favours decuplet = %s; threshold l_F Lambda = %s' % (favourable, thr)
checks['H7_physical_derivable_shape_sensitive_coupling'] = verdict.startswith('PASS'); dump()
show('H7_verdict', verdict)
print('STAGE H DONE', flush=True)
