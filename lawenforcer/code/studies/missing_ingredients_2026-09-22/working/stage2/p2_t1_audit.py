"""P2 T1: U(8) audit with a correct kernel count (100 samples > 64 generators)."""
import sys, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from p2_common import *
rng = np.random.default_rng(9)
G0SQ = 0.28; g0 = np.sqrt(G0SQ); y0 = g0/np.sqrt(2); yM0 = np.sqrt(8)*g0
Y0 = build_Y_PS(y0, yM0, True, False)
eng = Engine(ps_theta, ps_tauF, ps_grp, 3, 3, [4, 2, 2])
lam0 = Engine.three_channels(eng.fermion_tensor(Y0))/G0SQ
g = np.array([g0, g0, g0]); C2 = eng.C2S(g); gam, GammaY = eng.gamma16(Y0, g)
PH = np.zeros((nS, nS)); PH[:72, :72] = np.eye(72)
U8 = [anti(T) for T in su(8)] + [-1j*np.eye(8)/np.sqrt(8)]
thU = [theta_from(lambda H, t=t: t@H + H@t.T, lambda P: np.zeros((2, 2))) for t in U8]
# PS image inside u(8) for reference: su(4) x 1 + 1 x su(2)_R + u(1)
def kernel_dim(cols):
    A = np.array(cols); s = np.linalg.svd(A, compute_uv=False)
    return len(U8) - int(np.sum(s > 1e-9*max(1.0, s[0])))
def quartic_cols(T, sub=None, n=100):
    L = T.reshape(nS*nS, nS*nS); cols = []
    for _ in range(n):
        q = rng.normal(size=nS); q = sub@q if sub is not None else q
        grad = (L@np.kron(q, q)).reshape(nS, nS)@q; cols.append([float((th@q)@grad) for th in thU])
    return cols
def quad_cols(M, sub=None, n=100):
    cols = []
    for _ in range(n):
        q = rng.normal(size=nS); q = sub@q if sub is not None else q
        cols.append([float(2*(th@q)@(M@q)) for th in thU])
    return cols
out = {}
lamHH = lam0.copy(); lamHH[72:] = 0; lamHH[:, 72:] = 0; lamHH[:, :, 72:] = 0; lamHH[:, :, :, 72:] = 0
out['tree H quartic tr(H^dag H)^2'] = kernel_dim(quartic_cols(lamHH, PH))
out['full tree quartic incl. quaternionic-phi portal (phi inert)'] = kernel_dim(quartic_cols(lam0))
out['one-loop vector box on H'] = kernel_dim(quartic_cols(eng.vector_tensor(g), PH))
out['one-loop Majorana fermion box on H'] = kernel_dim(quartic_cols(-8*Engine.three_channels(eng.fermion_tensor(Y0)), PH))
out['gauge Casimir form (legs, thermal gauge mass, Lambda^2 gauge term) on H'] = kernel_dim(quad_cols(C2, PH))
out['Yukawa anomalous-dimension form on H'] = kernel_dim(quad_cols(GammaY, PH))
out['universal mass tr H^dag H'] = kernel_dim(quad_cols(PH, PH))
out['reference: dim of su(4)+su(2)_R+u(1) inside u(8)'] = 15 + 3 + 1
# complex bidoublet portal: B = I4 x Phi with Phi a general complex 2x2 -> tr(B^dag B N^dag N) = sum_a (Phi^dag Phi)_ab (tr_c N^dag N)_ba ; test u(8) invariance of that quadratic-in-H form for a fixed non-quaternionic Phi
Phi = np.array([[1.0, 0.0], [0.0, 0.3]], complex)       # m_u != m_d neutral vev
K = np.kron(I4, Phi.conj().T@Phi)                          # acts on the R index of psi_R
cols = []
for _ in range(100):
    q = PH@rng.normal(size=nS); H = H_of_q(q)
    def f(Hm): return float(np.real(np.trace(K@(Hm.conj().T@Hm))))
    cols.append([ (f(H + 1e-6*H_of_q(th@q)) - f(H - 1e-6*H_of_q(th@q)))/2e-6 for th in thU])
out['complex-bidoublet portal tr(B^dag B N^dag N) at Phi = diag(1, 0.3)'] = kernel_dim(cols)
for k, v in out.items(): print(k, '=', v)
(HERE/'p2_t1_audit.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
