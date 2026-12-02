"""
Auditor F, check F1 (general seed): image dimension of the normalized self-adjoint perturbation map
for a charge-preserving seed with N_f families (record RA sec3b / A.23: 8 + 16 + 16 = 40 real coordinates
when Y_u, Y_d, Y_nu - Y_u, Y_e - Y_d are linearly independent over C; equal-Yukawa degeneration -> 20).
Independent code: family index carried explicitly, J conjugates it, A_F acts as pi (x) 1_{N_f}.
Control: equal Yukawas must drop the rank to 20.
"""
import numpy as np
from numpy.linalg import svd
rng = np.random.default_rng(11)
OUT = []
def rep(s): print(s); OUT.append(s)
def quat(a):
    al = a[0] + 1j*a[1]; be = a[2] + 1j*a[3]
    return np.array([[al, be], [-np.conj(be), np.conj(al)]])
def J_apply(X):
    n = X.shape[0]//2
    P = np.zeros_like(X)
    P[:n,:n] = np.conj(X[n:,n:]); P[n:,n:] = np.conj(X[:n,:n])
    P[:n,n:] = np.conj(X[n:,:n]); P[n:,:n] = np.conj(X[:n,n:])
    return P
def run(Nf, Yu, Yd, Yn, Ye, YR, label):
    dimP = 16*Nf
    def pidx(I, s, f): return (4*I + s)*Nf + f
    def pi_RS(m, qL, qR):
        q = np.zeros((4,4), dtype=complex); q[:2,:2] = qL; q[2:,2:] = qR
        Z = np.zeros((dimP, dimP))
        top = np.kron(np.kron(np.eye(4), q), np.eye(Nf)); bot = np.kron(np.kron(m, np.eye(4)), np.eye(Nf))
        return np.block([[top, Z],[Z, bot]])
    # seed Dirac block
    A = np.zeros((dimP, dimP), dtype=complex)
    for I in range(4):
        Ys = (Yu, Yd) if I < 3 else (Yn, Ye)
        for al in range(2):
            for f in range(Nf):
                for g in range(Nf):
                    A[pidx(I, al, f), pidx(I, 2+al, g)] = Ys[al][f, g]
    A = A + A.conj().T
    # seed Majorana: H = e_nu e_nu^T (lepton colour, R1 slot) x YR
    M = np.zeros((dimP, dimP), dtype=complex)
    for f in range(Nf):
        for g in range(Nf):
            M[pidx(3, 2, f), pidx(3, 2, g)] = 1.3*YR[f, g]
    D0 = np.block([[A, M],[M.conj().T, np.conj(A)]])
    assert np.linalg.norm(J_apply(D0) - D0) < 1e-12 and np.linalg.norm(D0 - D0.conj().T) < 1e-12
    def elem(v):
        m = (v[:16] + 1j*v[16:32]).reshape(4,4)
        return (m, quat(v[32:36]), quat(v[36:40]))
    def mul(a, b): return (a[0]@b[0], a[1]@b[1], a[2]@b[2])
    def add(a, b): return (a[0]+b[0], a[1]+b[1], a[2]+b[2])
    def scal(s, a): return (s*a[0], s*a[1], s*a[2])
    def star(a): return (a[0].conj().T, a[1].conj().T, a[2].conj().T)
    ONE = (np.eye(4, dtype=complex), np.eye(2, dtype=complex), np.eye(2, dtype=complex))
    def pairs_from_params(p, K):
        pairs = []; S = scal(0, ONE)
        for k in range(K):
            x = elem(p[80*k:80*k+40]); y = elem(p[80*k+40:80*k+80])
            pairs.append((x, y)); pairs.append((star(y), star(x)))
            S = add(S, add(mul(x, y), mul(star(y), star(x))))
        c = add(ONE, scal(-1, S))
        pairs.append((scal(0.5, c), ONE)); pairs.append((ONE, scal(0.5, c)))
        return pairs
    def D_P(p, K):
        pairs = pairs_from_params(p, K)
        As = [pi_RS(*a) for a, b in pairs]; Bs = [pi_RS(*b) for a, b in pairs]
        D1 = sum(a @ D0 @ b for a, b in zip(As, Bs))
        return sum(J_apply(a) @ D1 @ J_apply(b) for a, b in zip(As, Bs))
    K = 3
    p = rng.normal(size=80*K)*0.5
    h = 1e-6
    cols = []
    for i in range(len(p)):
        e = np.zeros(len(p)); e[i] = h
        d = (D_P(p+e, K) - D_P(p-e, K))/(2*h)
        cols.append(np.concatenate([d.real.ravel(), d.imag.ravel()]))
    sv = svd(np.array(cols).T, compute_uv=False)
    r = int(np.sum(sv > 1e-6*sv[0]))
    rep(f"{label}: N_f={Nf}, Jacobian rank of the image = {r}; singular values at the gap {sv[r-2:r+2]}")
    return r
Nf = 2
def rc(): return rng.normal(size=(Nf,Nf)) + 1j*rng.normal(size=(Nf,Nf))
Yu, Yd, Yn, Ye = rc(), rc(), rc(), rc()
YR = rc(); YR = YR + YR.T
Mat = np.array([Yu.ravel(), Yd.ravel(), (Yn-Yu).ravel(), (Ye-Yd).ravel()])
rep(f"rank_C of (Y_u, Y_d, Y_nu-Y_u, Y_e-Y_d) = {np.linalg.matrix_rank(Mat)}")
r_gen = run(Nf, Yu, Yd, Yn, Ye, YR, "general seed")
Y = rc()
r_eq = run(Nf, Y, Y, Y, Y, YR, "control: equal Yukawas")
rep(f"[{'PASS' if r_gen == 40 else 'FAIL'}] general seed image dimension 40 (record: 8+16+16)")
rep(f"[{'PASS' if r_eq == 20 else 'FAIL'}] control: equal-Yukawa degeneration gives 20")
with open(__file__.replace('.py','_output.txt'), 'w') as fh:
    fh.write("\n".join(OUT) + "\n")
