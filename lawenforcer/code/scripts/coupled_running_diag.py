"""Stage D diagnostic: identify the unstable quartic direction of run 1 and decompose its one-loop drivers."""
import sys, pathlib, json
HERE = pathlib.Path(__file__).resolve().parent
sys.argv = ['coupled_running.py', '0.28', '0.25', '-14', '--validate-only']
import types
ns = {'__file__': str(HERE/'coupled_running.py'), '__name__': 'coupled_running_ns'}
try:
    exec(compile((HERE/'coupled_running.py').read_text(encoding='utf-8'), 'coupled_running.py', 'exec'), ns)  # validation block only
except SystemExit:
    pass
cr = types.SimpleNamespace(**ns)   # run-2 repair: importing raised SystemExit before binding the module name
import numpy as np
O = HERE.parent/'results'
rec = {}
def show(name, val):
    rec[name] = val; print(name, '=', val, flush=True)
    O.joinpath('coupled_running_diag.json').write_text(json.dumps(rec, indent=2, default=str), encoding='utf-8')
eng, nS, PI16 = cr.eng, cr.nS, cr.PI16
d = np.load(O/'coupled_running_run1_state.npz')
lam, Y, g, t = d['lam'], d['Y'], d['g'], float(d['t'])
show('checkpoint_t', t)
# reproduce step 9 (t = -2.25) with the same RK4 step as run 1
h = -0.25
k1 = cr.rhs(lam, Y, g)
k2 = cr.rhs(lam + h/2*k1[0], Y + h/2*k1[1], g + h/2*k1[2])
k3 = cr.rhs(lam + h/2*k2[0], Y + h/2*k2[1], g + h/2*k2[2])
k4 = cr.rhs(lam + h*k3[0], Y + h*k3[1], g + h*k3[2])
lam9 = lam + h*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0])/6
Y9 = Y + h*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])/6
g9 = g + h*(k1[2] + 2*k2[2] + 2*k3[2] + k4[2])/6
del k1, k2, k3, k4
t9 = t + h
rng = np.random.default_rng(11)
vmin, q = cr.sphere_min(lam9, rng)
show('t_of_unstable_state', t9); show('sphere_min_reproduced', vmin)
show('unstable_direction_phi_fraction', float(np.linalg.norm(q[72:])**2))
H = sum(q[A]*cr.Hbasis[A] for A in range(72))
sv = np.linalg.svd(H, compute_uv=False)
show('unstable_H_singular_values', [round(float(s), 5) for s in sv])
S6 = np.zeros((8, 8), complex)
for I in range(4):
    for a in range(2):
        for J in range(4):
            for b in range(2): S6[2*I+a, 2*J+b] = (H[2*I+a, 2*J+b] - H[2*I+b, 2*J+a])/2
D10 = H - S6
show('unstable_H_sextet_fraction', float(np.linalg.norm(S6)**2/np.linalg.norm(H)**2))
show('unstable_H_decuplet_fraction', float(np.linalg.norm(D10)**2/np.linalg.norm(H)**2))
HH = H.conj().T@H
show('unstable_H_tr_HdH_sq_over_norm4', float(np.real(np.trace(HH@HH))/np.linalg.norm(H)**4))
# charge content: which right-handed/colour entries are populated
mags = np.abs(H); top = np.argsort(mags.ravel())[::-1][:8]
show('unstable_H_largest_entries_(row,col,|h|)', [(int(i//8), int(i % 8), round(float(mags.ravel()[i]), 4)) for i in top])
# loop decomposition of 16 pi^2 dV(q)/dt at the unstable state, V = lambda q^4 / 24
def contract(T4, q):
    qq = np.kron(q, q); return float(qq@(T4.reshape(nS*nS, nS*nS)@qq))/24
L = lam9.reshape(nS*nS, nS*nS); S4 = (L@L).reshape(nS, nS, nS, nS)
scalar = contract(eng.three_channels(S4), q); del S4, L
vector = 12*contract(eng.three_channels(eng.vector_tensor(g9)), q)
fermion = -8*contract(eng.three_channels(eng.fermion_tensor(Y9)), q)
GammaY = np.real(np.einsum('aij,bij->ab', np.conj(Y9), Y9)); gamma16 = GammaY - 3*eng.C2S(g9)
G1 = np.tensordot(gamma16, lam9, axes=([1], [0]))
legs = contract(G1 + G1.transpose(1, 0, 2, 3) + G1.transpose(1, 2, 0, 3) + G1.transpose(1, 2, 3, 0), q); del G1
legsY = contract((lambda G: G + G.transpose(1, 0, 2, 3) + G.transpose(1, 2, 0, 3) + G.transpose(1, 2, 3, 0))(np.tensordot(GammaY, lam9, axes=([1], [0]))), q)
show('V_at_unstable_direction', contract(lam9, q))
show('16pi2_dV_dt_decomposition', dict(scalar_loop=scalar, vector_loop=vector, fermion_box=fermion, legs_total=legs, legs_yukawa_part=legsY, legs_gauge_part=legs-legsY, total=scalar+vector+fermion+legs))
show('dV_dt_per_efold', (scalar+vector+fermion+legs)/PI16)
show('yukawas_at_unstable_state', cr.yukawa_values(Y9)); show('gauge_at_unstable_state', [float(v) for v in g9])
# same decomposition along the tree-flattest direction (pure doublet) and along the cone rank-one direction
for name, qq in [('doublet', cr.qphi), ('cone_rank_one', cr.cone_coords(1, 0)/np.linalg.norm(cr.cone_coords(1, 0))), ('cone_spread', cr.cone_coords(1, 1)/np.linalg.norm(cr.cone_coords(1, 1)))]:
    L = lam9.reshape(nS*nS, nS*nS); S4 = (L@L).reshape(nS, nS, nS, nS)
    sc = contract(eng.three_channels(S4), qq); del S4, L
    ve = 12*contract(eng.three_channels(eng.vector_tensor(g9)), qq)
    fe = -8*contract(eng.three_channels(eng.fermion_tensor(Y9)), qq)
    G1 = np.tensordot(gamma16, lam9, axes=([1], [0]))
    le = contract(G1 + G1.transpose(1, 0, 2, 3) + G1.transpose(1, 2, 0, 3) + G1.transpose(1, 2, 3, 0), qq); del G1
    show(f'direction_{name}_V_and_16pi2_dVdt_parts', dict(V=contract(lam9, qq), scalar=sc, vector=ve, fermion=fe, legs=le, total=sc+ve+fe+le))
print('DIAG DONE', flush=True)
