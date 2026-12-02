"""rc1_independent_construction.py -- referee check for the indefinite-trace lemma (28 Oct 2026).

Independent of itl_checks.py and of the record's scripts: a different Clifford representation (Jordan-Wigner on five
qubits, V- generators placed FIRST, then the whole module conjugated by a random unitary), J found by solving a linear
system (not by searching products of gammas), a random (non-tensor) orthonormal basis of R, and the U(8) unitary V_W
built explicitly.  Only the algebraic definitions are shared with the record:
    chi_+ = i G1...G6,   chi_- = G7 G8 G9 G10,   gamma_F = chi_+ chi_-,   J G_a J^-1 = +G_a,  J = C o conj.
Checks:
  R1  Cl(6,4) relations; J^2 = +1; J chi_+ = -chi_+ J; J chi_- = +chi_- J; J unique up to phase.
  R2  commutant of so(6)+so(4) on C^32 has dim 4 (group elements and generators); controls: so(6)+su(2)_L -> 10,
      su(3)+su(2)_L+su(2)_R+u(1)_{B-L} subalgebra -> larger.
  R3  Majorana block in a random basis of R: spectrum = +-Takagi + 16 zeros; Hermitian, odd, J-real.
  R4  PS acts on H by H -> W H W^T with W = conj(g|_R) in a 18-dim subgroup of U(8); g D(H) g^dag = D(W H W^T).
  R5  explicit V_W: unitary, V_W D(H) V_W^dag = D(W H W^T), commutes with J, gamma_F, chi_+-, all P_s, and with any
      PS-invariant weight; does NOT commute with PS (so U(8) is an accidental symmetry of the Majorana sector only).
  R6  weighted traces with an extra factor (spectrum of both signs, operator-valued complex weights), non-linear
      functionals incl. the full complex det and functionals using J and gamma_F: U(8)-invariant; reduction formula.
      Control: sum_a Tr(T_a D T_a D) (uses the PS generators) is NOT U(8)-invariant (D5 vs entangled line).
  R7  odd part vanishes.
  R8  Krein forms as weights: k_R + k_Rb, YM sums, Tr(beta)/32 (Einstein-Hilbert weight), Majorana kinetic weight,
      bidoublet kinetic weight; and the composed internal Krein factor beta_F gamma_F of the BBB product rule.
  R9  (7,7) fundamental symmetries with a Dirac-representation base: phases, squares, hermiticity, Krein property.
Run:  python rc1_independent_construction.py
"""
import numpy as np

rng = np.random.default_rng(777)
TOL = 1e-9
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def mx(a):
    return float(np.max(np.abs(a)))


def rand_unitary(n):
    Zm = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Zm)
    return Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))


def fun_of_herm(Hm, f):
    w, V = np.linalg.eigh(Hm)
    return (V * f(w)) @ V.conj().T


out = []


def rep(tag, ok, msg):
    out.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {msg}")


# ------------------------------------------------------------------ R1 an independent Cl(6,4) module
JW = []
for k in range(5):
    pre = [Z] * k
    post = [I2] * (4 - k)
    JW.append(kron(*(pre + [X] + post)))
    JW.append(kron(*(pre + [Y] + post)))
U0 = rand_unitary(32)
pos = [U0 @ JW[j] @ U0.conj().T for j in range(4, 10)]          # six positive generators (square +1)
neg = [U0 @ (1j * JW[j]) @ U0.conj().T for j in range(0, 4)]    # four negative generators (square -1)
G = pos + neg
eta = [1] * 6 + [-1] * 4
N = 32
Id = np.eye(N)
cl = max(mx(G[a] @ G[b] + G[b] @ G[a] - (2 * eta[a] * Id if a == b else 0)) for a in range(10) for b in range(10))
chi_p = 1j * G[0] @ G[1] @ G[2] @ G[3] @ G[4] @ G[5]
chi_m = G[6] @ G[7] @ G[8] @ G[9]
gF = chi_p @ chi_m
# J = C o conj with C conj(G_a) C^-1 = +G_a: solve the linear system for C
rows = [np.kron(np.conj(Ga).T, Id) - np.kron(Id, Ga) for Ga in G]   # vec(C conj(G) - G C), column stacking
gram = sum(r.conj().T @ r for r in rows)
ev, evec = np.linalg.eigh(gram)
nullity = int(np.sum(ev < 1e-9 * ev[-1]))
C = evec[:, 0].reshape(N, N, order='F')
C = C / np.sqrt(np.real(np.trace(C.conj().T @ C)) / N)
Ci = np.linalg.inv(C)
J2 = C @ np.conj(C)
J2sign = complex(np.trace(J2) / N)


def Jop(Xm):
    return C @ np.conj(Xm) @ Ci


def Jv(v):
    return C @ np.conj(v)


ok1 = (cl < 1e-12 and nullity == 1 and mx(C @ C.conj().T - Id) < 1e-10 and mx(J2 - Id) < 1e-10
       and mx(Jop(chi_p) + chi_p) < 1e-10 and mx(Jop(chi_m) - chi_m) < 1e-10 and mx(Jop(gF) + gF) < 1e-10
       and mx(chi_p @ chi_p - Id) < 1e-12 and mx(chi_m @ chi_m - Id) < 1e-12)
rep('R1 module and J', ok1, f'Clifford dev {cl:.1e}; solutions C of C conj(G)=G C: {nullity} (unique up to phase); '
    f'J^2 = {J2sign.real:+.0f}; J chi_+ = -chi_+ J, J chi_- = +chi_- J, J gF = -gF J')

# ------------------------------------------------------------------ R2 the commutant
P = {'L': (Id + chi_p) @ (Id + chi_m) / 4, 'R': (Id + chi_p) @ (Id - chi_m) / 4,
     'Lb': (Id - chi_p) @ (Id + chi_m) / 4, 'Rb': (Id - chi_p) @ (Id - chi_m) / 4}
so6 = [0.5 * G[a] @ G[b] for a in range(6) for b in range(a + 1, 6)]
so4 = [0.5 * G[a] @ G[b] for a in range(6, 10) for b in range(a + 1, 10)]
PLw, PRw = (Id + chi_m) / 2, (Id - chi_m) / 2
suL = [0.5 * G[6] @ G[b] @ PLw for b in range(7, 10)]   # three independent generators on 2_L
suR = [0.5 * G[6] @ G[b] @ PRw for b in range(7, 10)]


def span_dim(mats):
    A = np.array([m.ravel() for m in mats])
    s = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(s > 1e-9 * s[0]))


def commutant_dim(gens):
    rws = [np.kron(np.eye(N), g) - np.kron(g.T, np.eye(N)) for g in gens]
    gr = sum(r.conj().T @ r for r in rws)
    e = np.linalg.eigvalsh(gr)
    return int(np.sum(e < 1e-9 * e[-1]))


PS = so6 + suL + suR
d_ps = commutant_dim(so6 + so4)
d_ps2 = commutant_dim(PS)
# group-element version: commutant of three random group elements exp(sum theta T)


def grp():
    T = sum(rng.normal() * t for t in so6 + so4)
    w, V = np.linalg.eig(T)
    return V @ np.diag(np.exp(w)) @ np.linalg.inv(V)


gs = [grp() for _ in range(3)]
d_grp = commutant_dim([g - np.eye(N) for g in gs])
d_ctrl_L = commutant_dim(so6 + suL)
# SM-type control: su(3) (so(6) gens commuting with one complex structure) is harder; use so(6) restricted to so(4)xso(2)
so4x2 = [0.5 * G[a] @ G[b] for a in range(4) for b in range(a + 1, 4)] + [0.5 * G[4] @ G[5]]
d_ctrl_sub = commutant_dim(so4x2 + suL + suR)
proj_in = all(max(mx(g @ P[s] - P[s] @ g) for g in PS) < 1e-10 for s in P)
ok2 = (d_ps == 4 and d_ps2 == 4 and d_grp == 4 and proj_in and d_ctrl_L == 10 and d_ctrl_sub > 4
       and span_dim(suL) == 3 and span_dim(suR) == 3 and span_dim(so6) == 15)
rep('R2 commutant', ok2, f'dim commutant: so(6)+so(4) gens {d_ps}, so(6)+su(2)L+su(2)R {d_ps2}, three group elements '
    f'{d_grp}; controls: drop su(2)_R -> {d_ctrl_L}; so(6) -> so(4)+so(2) -> {d_ctrl_sub}')

# ------------------------------------------------------------------ R3 the Majorana block in a random basis of R


def onb_of(Pm, n):
    Zm = rng.normal(size=(N, n)) + 1j * rng.normal(size=(N, n))
    Q, _ = np.linalg.qr(Pm @ Zm)
    return [Q[:, i] for i in range(n)]


rb = onb_of(P['R'], 8)


def Dmaj(H):
    M = sum(H[a, b] * np.outer(Jv(rb[a]), rb[b].conj()) for a in range(8) for b in range(8))
    return M + M.conj().T


def rand_sym(scale=1.0):
    Xm = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    return scale * (Xm + Xm.T) / 2


H0 = rand_sym()
D0 = Dmaj(H0)
sig = np.linalg.svd(H0, compute_uv=False)
ok3 = (mx(D0 - D0.conj().T) < 1e-12 and mx(D0 @ gF + gF @ D0) < 1e-12 and mx(Jop(D0) - D0) < 1e-10
       and mx(np.sort(np.linalg.eigvalsh(D0)) - np.sort(np.r_[sig, -sig, np.zeros(16)])) < 1e-10
       and all(mx(P[s] @ Jv(r)) < 1e-10 for s in ('L', 'R', 'Lb') for r in rb))
rep('R3 Majorana block', ok3, 'Hermitian, odd, J-real, maps R -> Rb; spec = +-Takagi values + 16 zeros (random basis)')

# ------------------------------------------------------------------ R4 PS acts on H through W H W^T, W in an 18-dim subgroup
Rmat = np.array(rb).T                                             # 32 x 8, columns r_a
gens_R = [Rmat.conj().T @ t @ Rmat for t in so6 + so4]            # restrictions to R in the r-basis
dim_img = span_dim(gens_R)
worst4 = 0.0
for _ in range(4):
    g = grp()
    u = Rmat.conj().T @ g @ Rmat
    Wm = np.conj(u)
    H = rand_sym()
    worst4 = max(worst4, mx(g @ Dmaj(H) @ np.linalg.inv(g) - Dmaj(Wm @ H @ Wm.T)))
ok4 = dim_img == 18 and worst4 < 1e-9
rep('R4 PS action on H', ok4, f'PS image in u(8) has dim {dim_img} (= su(4)+su(2)_R); g D(H) g^-1 = D(W H W^T), '
    f'W = conj(g|_R): dev {worst4:.1e}')

# ------------------------------------------------------------------ R5 the explicit U(8) unitary V_W
PRb = P['Rb']


def V_of(W):
    V = P['L'] + P['Lb'] + 0j
    for d in range(8):
        img = sum(np.conj(W[b, d]) * rb[b] for b in range(8))     # |r_d> -> sum_b conj(W_bd) |r_b>
        V = V + np.outer(img, rb[d].conj())
        imgb = sum(W[b, d] * Jv(rb[b]) for b in range(8))         # |J r_d> -> sum_b W_bd |J r_b>
        V = V + np.outer(imgb, Jv(rb[d]).conj())
    return V


W = rand_unitary(8)
VW = V_of(W)
Kw = sum((rng.normal() + 1j * rng.normal()) * P[s] for s in P)
H = rand_sym()
ok5 = (mx(VW @ VW.conj().T - Id) < 1e-10 and mx(VW @ Dmaj(H) @ VW.conj().T - Dmaj(W @ H @ W.T)) < 1e-10
       and mx(Jop(VW) - VW) < 1e-10 and mx(VW @ gF - gF @ VW) < 1e-12 and mx(VW @ chi_p - chi_p @ VW) < 1e-12
       and mx(VW @ chi_m - chi_m @ VW) < 1e-12 and all(mx(VW @ P[s] - P[s] @ VW) < 1e-12 for s in P)
       and mx(VW @ Kw - Kw @ VW) < 1e-12)
breaks_ps = max(mx(VW @ t - t @ VW) for t in PS)
rep('R5 V_W', ok5 and breaks_ps > 1e-3,
    f'unitary; V_W D(H) V_W^dag = D(W H W^T); commutes with J, gamma_F, chi_+-, P_s and a PS-invariant weight; '
    f'[V_W, PS] = {breaks_ps:.2f} (not a PS element)')

# ------------------------------------------------------------------ R6 weighted traces with an extra factor
n = 5
fs = {'gauss': lambda x: np.exp(-x ** 2), 'damped-cos': lambda x: np.exp(-x) * np.cos(3 * x),
      'complex': lambda x: np.exp(-(0.7 + 1.9j) * x), 'heat': lambda x: np.exp(-x)}
worst_inv, worst_red, worst_nl = 0.0, 0.0, 0.0
for trial in range(6):
    aspec = rng.uniform(-2.5, 2.0, n)
    Ua = rand_unitary(n)
    A = Ua @ np.diag(aspec) @ Ua.conj().T
    Ks = {s: rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)) for s in P}
    K = sum(np.kron(Ks[s], P[s]) for s in P)
    K2 = sum(np.kron(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)), P[s]) for s in P)
    H = rand_sym(rng.uniform(0.3, 1.5))
    W = rand_unitary(8)
    VW = np.kron(np.eye(n), V_of(W))
    sg = np.linalg.svd(H, compute_uv=False)
    Jbig = np.kron(np.eye(n), C)
    vals = []
    for HH in (H, W @ H @ W.T):
        D = np.kron(np.eye(n), Dmaj(HH))
        Big = np.kron(A, Id) + D @ D
        row = [np.trace(K @ fun_of_herm(Big, f)) for f in fs.values()]
        Fh = fun_of_herm(Big, fs['heat'])
        Fg = fun_of_herm(Big, fs['gauss'])
        gFb = np.kron(np.eye(n), gF)
        row += [np.trace(K @ Fh @ K2 @ Fg),                                   # nested
                np.linalg.det(np.eye(n * N) + 0.1 * K @ D @ D),               # full complex determinant
                np.trace(K @ gFb @ (Jbig @ np.conj(D) @ np.linalg.inv(Jbig)) @ D),   # uses J and gamma_F
                np.trace(K @ D @ K2 @ D)]                                     # D itself, two weights
        vals.append(np.array(row))
        if HH is H:
            red = []
            for f in fs.values():
                c0 = 8 * np.trace((Ks['L'] + Ks['Lb']) @ fun_of_herm(A, f))
                red.append(c0 + sum(np.trace((Ks['R'] + Ks['Rb']) @ fun_of_herm(A + x * np.eye(n), f)) for x in sg ** 2))
            worst_red = max(worst_red, mx((np.array(row[:4]) - np.array(red)) / np.maximum(1, np.abs(red))))
    worst_inv = max(worst_inv, mx((vals[0][:4] - vals[1][:4]) / np.maximum(1, np.abs(vals[0][:4]))))
    worst_nl = max(worst_nl, mx((vals[0][4:] - vals[1][4:]) / np.maximum(1, np.abs(vals[0][4:]))))
# control: a functional that uses the PS generators distinguishes D5 from the entangled rank-one line
cmat = np.zeros(8, complex)
# a product line and an entangled line need the tensor structure of R; find it from the PS action:
# diagonalise the su(2)_R Cartan and an su(4) Cartan on R to get a product basis
TR3 = Rmat.conj().T @ (1j * suR[0]) @ Rmat
w3, V3 = np.linalg.eigh(TR3)
# the su(4) part: so(6) element 0.5 G0G1 restricted to R, simultaneous with TR3
T4 = Rmat.conj().T @ (1j * so6[0] + 0.37j * so6[14] + 0.11j * so6[9]) @ Rmat
Mmix = TR3 + 1e-3 * T4
w_, V_ = np.linalg.eigh(Mmix)
# product vector: an eigenvector of both (generic Cartan combination) is a product state c (x) r
lprod = V_[:, 0]
# entangled: combine two eigenvectors with different su(2)_R weight and different colour weight
lent = (V_[:, 0] + V_[:, 7]) / np.sqrt(2)


def Hline(l):
    return np.outer(l, l)


def casimir_fun(Hm):
    D = Dmaj(Hm)
    return float(np.real(sum(np.trace(t @ D @ t @ D) for t in PS)))


cp, ce = casimir_fun(1.3 * Hline(lprod)), casimir_fun(1.3 * Hline(lent))
same_spec = mx(np.sort(np.linalg.eigvalsh(Dmaj(1.3 * Hline(lprod)))) -
               np.sort(np.linalg.eigvalsh(Dmaj(1.3 * Hline(lent))))) < 1e-10
ok6 = worst_inv < 1e-9 and worst_red < 1e-9 and worst_nl < 1e-8 and same_spec and abs(cp - ce) > 1e-3
rep('R6 U(8) invariance with an extra factor', ok6,
    f'4 cutoffs x 6 cases rel. dev {worst_inv:.1e}; reduction to Takagi values {worst_red:.1e}; nested, full complex '
    f'det, J/gamma_F functional, Tr(K D K2 D): {worst_nl:.1e}. Control sum_a Tr(T_a D T_a D): product line {cp:.4f} '
    f'vs entangled line {ce:.4f} (isospectral: {same_spec})')

# ------------------------------------------------------------------ R7 odd part
worst7 = 0.0
for _ in range(4):
    A = rand_unitary(n) @ np.diag(rng.uniform(-2, 2, n)) @ rand_unitary(n).conj().T
    A = (A + A.conj().T) / 2
    K = sum(np.kron(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)), P[s]) for s in P)
    D = np.kron(np.eye(n), Dmaj(rand_sym()))
    Big = np.kron(A, Id) + D @ D
    worst7 = max(worst7, abs(np.trace(K @ D @ fun_of_herm(Big, fs['gauss']))))
rep('R7 odd part', worst7 < 1e-10, f'Tr(K (1 x D) g(A x 1 + 1 x D^2)) max {worst7:.1e}')

# ------------------------------------------------------------------ R8 the Krein forms as weights
forms = {'1': Id, 'gamma_F': gF, 'chi_+': chi_p, 'chi_-': chi_m}
H1 = rand_sym()
DM1 = Dmaj(H1)
y = rng.normal(size=4)
Dphi = sum(1j * y[b] * G[6 + b] @ chi_p for b in range(4))       # colour-universal Dirac (bidoublet-type) block
okphi = (mx(Dphi - Dphi.conj().T) < 1e-12 and mx(Dphi @ gF + gF @ Dphi) < 1e-12 and mx(Jop(Dphi) - Dphi) < 1e-10
         and mx(P['L'] @ Dphi @ P['L']) < 1e-12 and mx(P['R'] @ Dphi @ P['L']) > 1e-3)
print('\nR8  the four finite Krein forms used as trace weights (independent module)')
print(f"{'beta':>8} | k_R+k_Rb | YM: -sum Tr(beta T^2) SU(4) SU(2)L SU(2)R | Tr(beta)/32 (EH) | Majorana kin. | "
      f"bidoublet kin. | composed beta_F gamma_F")
tab = {}
for nm, b in forms.items():
    wR = float(np.real(np.trace(b @ P['R']) + np.trace(b @ P['Rb'])) / 8)
    ym = [float(np.real(-sum(np.trace(b @ t @ t) for t in grp_))) for grp_ in (so6, suL, suR)]
    eh = float(np.real(np.trace(b))) / 32
    mk = float(np.real(np.trace(b @ DM1 @ DM1) / np.trace(DM1 @ DM1))) * 2
    bk = float(np.real(np.trace(b @ Dphi @ Dphi) / np.trace(Dphi @ Dphi))) * 4
    comp = b @ gF
    cname = [k for k, v in forms.items() if mx(v - comp) < 1e-10]
    tab[nm] = (wR, ym, eh, mk, bk, cname)
    print(f"{nm:>8} | {wR:+7.2f}  | {ym[0]:+8.2f} {ym[1]:+7.2f} {ym[2]:+7.2f}               | {eh:+6.2f}           | "
          f"{mk:+6.2f}        | {bk:+6.2f}         | {cname}")
ok8 = (okphi and abs(tab['1'][0] - 2) < 1e-9 and abs(tab['chi_-'][0] + 2) < 1e-9
       and abs(tab['gamma_F'][0]) < 1e-9 and abs(tab['chi_+'][0]) < 1e-9
       and np.allclose(tab['1'][1], [120, 12, 12]) and np.allclose(tab['chi_-'][1], [0, 12, -12], atol=1e-9)
       and np.allclose(tab['gamma_F'][1], 0, atol=1e-9) and np.allclose(tab['chi_+'][1], 0, atol=1e-9)
       and all(abs(tab[k][2]) < 1e-12 for k in ('gamma_F', 'chi_+', 'chi_-'))
       and abs(tab['chi_-'][3] + 2) < 1e-9 and abs(tab['chi_-'][4]) < 1e-9
       and tab['gamma_F'][5] == ['1'] and tab['chi_-'][5] == ['chi_+'] and tab['chi_+'][5] == ['chi_-'])
rep('R8 Krein table', ok8, 'reproduces the note (weights 2,0,0,-2; YM 120,12,12 / 0 / 0 / 0,12,-12). In addition: '
    'Tr(beta) = 0 for gamma_F, chi_+, chi_- (no EH term); chi_- gives a NEGATIVE Majorana kinetic weight (-2) and a '
    'ZERO bidoublet kinetic weight; the BBB composed internal factor beta_F gamma_F maps gamma_F -> 1, chi_- -> chi_+, '
    'chi_+ -> chi_-')

# ------------------------------------------------------------------ R9 (7,7) fundamental symmetries, Dirac-representation base
g0 = np.kron(Z, I2)
gi = [np.kron(1j * Y, s) for s in (X, Y, Z)]                    # gamma^i = [[0, s],[-s, 0]]
gm = [g0] + gi
etaM = [1, -1, -1, -1]
g5 = 1j * gm[0] @ gm[1] @ gm[2] @ gm[3]
G14 = [np.kron(g, Id) for g in gm] + [np.kron(g5, Ga) for Ga in G]
eta14 = etaM + eta
I128 = np.eye(4 * N)
cl14 = max(mx(G14[a] @ G14[b] + G14[b] @ G14[a] - (2 * eta14[a] * I128 if a == b else 0))
           for a in range(14) for b in range(14))
posi = [a for a in range(14) if eta14[a] > 0]
negi = [a for a in range(14) if eta14[a] < 0]
Pp = np.eye(4 * N, dtype=complex)
for a in posi:
    Pp = Pp @ G14[a]
Pn = np.eye(4 * N, dtype=complex)
for a in negi:
    Pn = Pn @ G14[a]
cP = complex(np.trace(Pp @ np.kron(g0, chi_p).conj().T) / (4 * N))
cN = complex(np.trace(Pn @ np.kron(gm[1] @ gm[2] @ gm[3], chi_m).conj().T) / (4 * N))
okP = mx(Pp - cP * np.kron(g0, chi_p)) < 1e-10
okN = mx(Pn - cN * np.kron(gm[1] @ gm[2] @ gm[3], chi_m)) < 1e-10
sqP, sqN = complex(np.trace(Pp @ Pp) / (4 * N)), complex(np.trace(Pn @ Pn) / (4 * N))
betaP = 1j * Pp                                                  # normalised: Hermitian involution
herm = mx(betaP - betaP.conj().T) < 1e-10 and mx(Pn - Pn.conj().T) < 1e-10
# Krein property: every generator is beta-self-adjoint (beta G^dag beta = G) or uniformly anti-self-adjoint
ksa_P = [mx(betaP @ g.conj().T @ betaP - g) < 1e-10 for g in G14]
ksa_N = [mx(Pn @ g.conj().T @ Pn + g) < 1e-10 for g in G14]
ok9 = cl14 < 1e-12 and okP and okN and herm and all(ksa_P) and all(ksa_N)
rep('R9 (7,7) fundamental symmetries', ok9,
    f'Cl(7,7) dev {cl14:.0e}; product of 7 positive = ({cP.real:+.0f}{cP.imag:+.0f}i) gamma^0 (x) chi_+, squares to '
    f'{sqP.real:+.0f} (so the fundamental symmetry is i x that product); product of 7 negative = ({cN.real:+.0f}'
    f'{cN.imag:+.0f}i) gamma^1 gamma^2 gamma^3 (x) chi_-, squares to {sqN.real:+.0f}; all 14 generators Krein-self-'
    f'adjoint for the first and Krein-anti-self-adjoint for the second')

print(f'\nSUMMARY rc1: {sum(out)}/{len(out)} pass')
