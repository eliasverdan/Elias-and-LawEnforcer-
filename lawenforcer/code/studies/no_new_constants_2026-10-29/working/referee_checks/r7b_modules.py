"""r7b_modules.py -- referee third pass (30 Oct 2026): reading (ii) on second-order modules built from first principles,
independently of the note's code.

Construction (not the note's):
  - eta = diag(1,1,1,-1); G^2_4 = {(A, Bt)}: phi(x) = A x + 1/2 Bt(x, x), composed as maps;
  - J^1(L_w) is DERIVED: a weight-w density pushes forward as g(y) = |det Dphi(phi^-1 y)|^(-w) f(phi^-1 y); its 1-jet
    at 0 is checked against an explicit Newton-inverse + finite-difference computation (B2);
  - every module is tested as a group homomorphism (B1); the Lie action is the numerical derivative of the group
    action, and the second-order symbol is rho_*(0, eps (x) k (x) k) on the FULL g_2, not through the trace;
  - forms are O(1,3)-invariant and sections SO+-fixed, imposed with group elements (expm), not Lie generators.
Three definitions of the gauge plane at a null k are compared:
  'lumped'   the note's P_k = sum over symbol orders (first- and second-order directions as independent);
  'prin'     the principal symbol only;
  'wave'     the plane-wave gauge modes xi = eps exp(i k.x) at fixed k: a COMPLEX subspace, with the hermitian
             extension of B (the Gupta-Bleuler count of modes at fixed momentum).
Three section conventions are compared: a chosen section, a generic (open dense) set of sections with B fixed,
and every nonzero natural section.
Run from this folder: python -B r7b_modules.py > r7b_modules_output.txt
"""
import numpy as np
from scipy.linalg import expm

ETA = np.diag([1.0, 1.0, 1.0, -1.0])
ETAI = np.linalg.inv(ETA)
P_REF = np.diag([-1.0, 1.0, 1.0, 1.0])
T_REF = np.diag([1.0, 1.0, 1.0, -1.0])
FAILS = []
rng = np.random.default_rng(7301)


def report(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


def nullspace(M, tol=1e-9):
    if M.shape[0] == 0:
        return np.eye(M.shape[1])
    _, s, vt = np.linalg.svd(M)
    r = int(np.sum(s > tol * max(s[0], 1.0)))
    return vt[r:].conj().T


def orth(cols, tol=1e-8):
    M = np.array(cols).T
    if M.size == 0:
        return M.reshape(len(cols[0]) if cols else 0, 0)
    u, s, _ = np.linalg.svd(M, full_matrices=False)
    r = int(np.sum(s > tol * max(s[0], 1.0))) if s.size and s[0] > 1e-12 else 0
    return u[:, :r]


# ---------------------------------------------------------------------------------------------------------------
# G^2_4 and the blocks
# ---------------------------------------------------------------------------------------------------------------
def compose(g, h):
    A1, B1 = g
    A2, B2 = h
    return (A1 @ A2, np.einsum('ad,dbc->abc', A1, B2) + np.einsum('ade,db,ec->abc', B1, A2, A2))


def theta(g):
    A, Bt = g
    return np.einsum('ba,abc->c', np.linalg.inv(A), Bt)          # d log det Dphi at 0


def rand_sym3():
    b = rng.normal(size=(4, 4, 4))
    return (b + b.transpose(0, 2, 1)) / 2


def rand_g(neg=False):
    A = np.eye(4) + 0.3 * rng.normal(size=(4, 4))
    if neg:
        A = A @ P_REF
    return (A, 0.3 * rand_sym3())


def _d(A, w, e):
    dt = np.linalg.det(A)
    return abs(dt) ** (-w) * np.sign(dt) ** e


def dens(w, e=0):
    return (1, lambda g: np.array([[_d(g[0], w, e)]]), f'L({w}){"o" if e else ""}')


def jordan(w):
    def r(g):
        ld = np.log(abs(np.linalg.det(g[0])))
        return _d(g[0], w, 0) * np.array([[1.0, ld], [0.0, 1.0]])
    return (2, r, f'Jordan({w})')


def cplx(a, b):
    def r(g):
        ld = np.log(abs(np.linalg.det(g[0])))
        c, s = np.cos(b * ld), np.sin(b * ld)
        return _d(g[0], a, 0) * np.array([[c, -s], [s, c]])
    return (2, r, f'C({a}+{b}i)')


def covec(w, e=0):
    return (4, lambda g: _d(g[0], w, e) * np.linalg.inv(g[0]).T, f'T*L({w})')


def vec(w, e=0):
    return (4, lambda g: _d(g[0], w, e) * g[0], f'TL({w})')


def J1(w, c, e=0):
    """(f0, f1) -> d (f0, A^-T (f1 - c f0 theta)). c = w is the genuine J^1(L_w) (B2); w = 0, c != 0 is the non-split
    weight-0 extension J^1(L_c) (x) L_-c."""
    def r(g):
        A = g[0]
        Ai = np.linalg.inv(A)
        d = _d(A, w, e)
        M = np.zeros((5, 5))
        M[0, 0] = d
        M[1:, 0] = -d * c * (Ai.T @ theta(g))
        M[1:, 1:] = d * Ai.T
        return M
    return (5, r, f'J1(w={w},c={c}){"o" if e else ""}')


SYMB = []
for i in range(4):
    for j in range(i, 4):
        S = np.zeros((4, 4))
        S[i, j] = S[j, i] = 1.0
        SYMB.append(S / np.linalg.norm(S))


def sym2s(v):
    def r(g):
        Ai = np.linalg.inv(g[0])
        return _d(g[0], v, 0) * np.array([[np.sum(a * (Ai.T @ b @ Ai)) for b in SYMB] for a in SYMB])
    return (10, r, f'Sym2T*L({v})')


class Mod:
    def __init__(self, name, blocks):
        self.name, self.blocks = name, blocks
        self.dims = [b[0] for b in blocks]
        self.off = np.cumsum([0] + self.dims)
        self.n = int(self.off[-1])

    def rho(self, g):
        out = np.zeros((self.n, self.n))
        for i, b in enumerate(self.blocks):
            out[self.off[i]:self.off[i + 1], self.off[i]:self.off[i + 1]] = b[1](g)
        return out

    def rho_star(self, X, b):
        """d/dt rho(I + tX, t b) at t = 0, five-point stencil."""
        h = 1e-3
        f = lambda t: self.rho((np.eye(4) + t * X, t * b))
        return (-f(2 * h) + 8 * f(h) - 8 * f(-h) + f(-2 * h)) / (12 * h)


ZB = np.zeros((4, 4, 4))
SO13 = [c.reshape(4, 4) for c in nullspace(np.array([(np.eye(16)[i].reshape(4, 4).T @ ETA + ETA @ np.eye(16)[i].reshape(4, 4)).ravel()
                                                     for i in range(16)]).T).T]
LOR = [expm(sum(0.6 * rng.normal() * X for X in SO13)) for _ in range(3)]
for L in LOR:
    assert np.allclose(L.T @ ETA @ L, ETA) and np.linalg.det(L) > 0 and L[3, 3] > 0


def forms(mod):
    """O(1,3)-invariant symmetric forms, from group elements."""
    n = mod.n
    basis = []
    for i in range(n):
        for j in range(i, n):
            S = np.zeros((n, n))
            S[i, j] = S[j, i] = 1.0
            basis.append(S)
    rows = []
    for G in [mod.rho((L, ZB)) for L in LOR] + [mod.rho((P_REF, ZB)), mod.rho((T_REF, ZB))]:
        rows.append(np.array([(G.T @ S @ G - S).ravel() for S in basis]).T)
    ns = nullspace(np.vstack(rows))
    return [sum(c * S for c, S in zip(col, basis)) for col in ns.T]


def sections(mod, reading=2):
    rows = [mod.rho((L, ZB)) - np.eye(mod.n) for L in LOR]
    if reading == 1:
        rows += [mod.rho((np.eye(4), rand_sym3())) - np.eye(mod.n) for _ in range(3)]
    return nullspace(np.vstack(rows))


def null_cov():
    n = rng.normal(size=3)
    n /= np.linalg.norm(n)
    return np.concatenate([n, [1.0]])


KS = [null_cov() for _ in range(6)]


def kk(eps, k):
    return np.einsum('a,b,c->abc', eps, k, k)


def directions(mod, s, k):
    first = [mod.rho_star(np.outer(np.eye(4)[i], k), ZB) @ s for i in range(4)]
    second = [mod.rho_star(np.zeros((4, 4)), kk(np.eye(4)[i], k)) @ s for i in range(4)]
    return first, second


def is_order2(mod, s):
    for a in range(4):
        for b in range(4):
            for c in range(b, 4):
                bt = np.zeros((4, 4, 4))
                bt[a, b, c] = bt[a, c, b] = 1.0
                if np.linalg.norm(mod.rho_star(np.zeros((4, 4)), bt) @ s) > 1e-7:
                    return True
    return False


def plane(mod, s, k, kind):
    first, second = directions(mod, s, k)
    if kind == 'lumped':
        return orth(first + second)
    if kind == 'prin':
        return orth(second) if is_order2(mod, s) else orth(first)
    if kind == 'wave':                                   # xi = eps e^{ik.x}: L_xi s = -(i rho_*(eps k^T) - rho_*(eps k k)) s
        return orth([-1j * f + q for f, q in zip(first, second)])
    raise KeyError(kind)


def inertia(B, tol=1e-8):
    ev = np.linalg.eigvalsh(B)
    sc = max(np.max(np.abs(ev)), 1e-300)
    return int(np.sum(ev > tol * sc)), int(np.sum(ev < -tol * sc)), int(np.sum(np.abs(ev) <= tol * sc))


def passes(B, P, tol=1e-7):
    """(N3a) and (N3b+) at one plane: B (hermitian extension) null on P, positive on P^perp/P."""
    d = P.shape[1]
    sc = max(np.max(np.abs(B)), 1.0)
    if d and np.max(np.abs(P.conj().T @ B @ P)) > tol * sc:
        return False, 'not null'
    Pp = nullspace((B @ P).conj().T) if d else np.eye(B.shape[0])
    ev = np.linalg.eigvalsh(Pp.conj().T @ B @ Pp)
    zero = int(np.sum(np.abs(ev) <= tol * sc))
    return bool(np.all(ev > -tol * sc) and zero == d), f'quotient: {int(np.sum(ev > tol * sc))}+, {int(np.sum(ev < -tol * sc))}-'


def passes_all(mod, B, s, kind):
    res = [passes(B, plane(mod, s, k, kind)) for k in KS]
    return all(r[0] for r in res), res[0][1]


# ---------------------------------------------------------------------------------------------------------------
print('== B1-B2. The modules are G^2-modules; J^1(L_w) is the 1-jet bundle of a weight-w density')
E1 = Mod('E1 = J1(L_0.3) + L(0) + L(0.2) + L(-0.5) + L(0.7) + L(1.1)  [the note\'s R2, (8,2)]',
         [J1(0.3, 0.3), dens(0.0), dens(0.2), dens(-0.5), dens(0.7), dens(1.1)])
E2 = Mod('E2 = (weight-0 extension, c = 1) + 5 x L(0)  [the note\'s R2, (9,1)]', [J1(0.0, 1.0)] + [dens(0.0)] * 5)
E3 = Mod('E3 = J1(L_0.3) + J1(L_-0.4)', [J1(0.3, 0.3), J1(-0.4, -0.4)])
E4 = Mod('E4 = J1(L_0.3) + 5 x L(0)', [J1(0.3, 0.3)] + [dens(0.0)] * 5)
E5 = Mod('E5 = twisted weight-0 extension + Jordan(0) + C(0.1+0.5i) + L(0)o', [J1(0.0, 1.0, e=1), jordan(0.0),
                                                                               cplx(0.1, 0.5), dens(0.0, e=1)])
C1 = Mod('C1 = Sym2T* (control)', [sym2s(0.0)])
MODS = [E1, E2, E3, E4, E5, C1]
hom_ok = True
for m in MODS:
    for _ in range(4):
        g, h = rand_g(neg=rng.random() < 0.5), rand_g(neg=rng.random() < 0.5)
        lhs, rhs = m.rho(compose(g, h)), m.rho(g) @ m.rho(h)
        hom_ok &= np.linalg.norm(lhs - rhs) < 1e-10 * max(1.0, np.linalg.norm(lhs))
report('B1', hom_ok and all(m.n == 10 for m in MODS),
       'all six modules (rank 10) are group homomorphisms of G^2_4, on random elements of both det signs')


def pushforward_jet(g, f0, f1, w):
    """Explicit 1-jet at 0 of g(y) = |det Dphi(phi^-1 y)|^-w f(phi^-1 y), f(x) = f0 + f1.x, by Newton + differences."""
    A, Bt = g
    phi = lambda x: A @ x + 0.5 * np.einsum('abc,b,c->a', Bt, x, x)
    Dphi = lambda x: A + np.einsum('abc,c->ab', Bt, x)

    def inv(y):
        x = np.linalg.solve(A, y)
        for _ in range(30):
            x = x - np.linalg.solve(Dphi(x), phi(x) - y)
        return x

    def gfun(y):
        x = inv(y)
        return abs(np.linalg.det(Dphi(x))) ** (-w) * (f0 + f1 @ x)

    h = 1e-4
    grad = np.array([(-gfun(2 * h * e) + 8 * gfun(h * e) - 8 * gfun(-h * e) + gfun(-2 * h * e)) / (12 * h)
                     for e in np.eye(4)])
    return np.concatenate([[gfun(np.zeros(4))], grad])


worst_jet, worst_flip = 0.0, np.inf
for w in (0.3, -0.7, 1.0):
    blk = Mod('J', [J1(w, w)])
    flip = Mod('J', [J1(w, -w)])
    for _ in range(4):
        # well-conditioned elements: the finite-difference reference loses digits when det A is near 0
        A = expm(0.3 * rng.normal(size=(4, 4))) @ (P_REF if rng.random() < 0.5 else np.eye(4))
        g = (A, 0.3 * rand_sym3())
        f0, f1 = rng.normal(), rng.normal(size=4)
        exact = pushforward_jet(g, f0, f1, w)
        x = np.concatenate([[f0], f1])
        worst_jet = max(worst_jet, np.linalg.norm(blk.rho(g) @ x - exact) / np.linalg.norm(exact))
        worst_flip = min(worst_flip, np.linalg.norm(flip.rho(g) @ x - exact) / np.linalg.norm(exact))
report('B2', worst_jet < 1e-8 and worst_flip > 1e-3,
       f'J1(w, c = w) reproduces the explicit pushforward of a weight-w density\'s 1-jet (w = 0.3, -0.7, 1; worst '
       f'relative error {worst_jet:.1e}; the opposite link sign is off by at least {worst_flip:.1e}), so the link '
       f'constant is c = w, nonzero for w != 0')

# ---------------------------------------------------------------------------------------------------------------
print('\n== B3-B5. Sections and gauge planes under reading (ii), second-order symbol on the full g_2')
info = {}
for m in MODS:
    F2, F1 = sections(m, 2), sections(m, 1)
    s = F2 @ rng.normal(size=F2.shape[1])
    dl = max(plane(m, s, k, 'lumped').shape[1] for k in KS)
    dp = max(plane(m, s, k, 'prin').shape[1] for k in KS)
    dw = max(plane(m, s, k, 'wave').shape[1] for k in KS)
    sec_line = True
    for k in KS:
        _, second = directions(m, s, k)
        sec_line &= orth(second).shape[1] <= 1
        e0 = nullspace(np.array([k]))[:, 0]
        sec_line &= np.linalg.norm(m.rho_star(np.zeros((4, 4)), kk(e0, k)) @ s) < 1e-8
    info[m.name] = dict(F=F2, s=s)
    print(f'  {m.name}: sections (ii)/(i) = {F2.shape[1]}/{F1.shape[1]}; dim P_k lumped {dl}, principal {dp}, '
          f'plane-wave (complex) {dw}; second-order part one line, zero at k.eps = 0: {sec_line}')
    info[m.name].update(dl=dl, dp=dp, dw=dw, sec_line=sec_line, F1=F1.shape[1])
rivals = [E1, E2, E3, E4, E5]
report('B3', all(info[m.name]['F'].shape[1] > info[m.name]['F1'] for m in rivals),
       'every rival gains a section under reading (ii) that is not B_1-fixed')
report('B4', [info[m.name]['dl'] for m in MODS] == [2, 1, 2, 2, 2, 4] and all(info[m.name]['sec_line'] for m in MODS),
       'lumped dim P_k = 2, 1, 2, 2, 2 on E1-E5 and 4 on Sym^2 (Lemma A\' bound attained); the second-order directions '
       'rho_*(eps k k) s span one line and vanish at k.eps = 0, computed on the full g_2')
report('B5', all(info[m.name]['dp'] <= 1 and info[m.name]['dw'] <= 1 for m in rivals)
       and info[C1.name]['dp'] == 4 and info[C1.name]['dw'] == 4,
       'with the principal symbol, or with plane-wave modes at fixed k (complex), dim P_k <= 1 on every rival (4 on Sym^2)')


# ---------------------------------------------------------------------------------------------------------------
print('\n== B6. Chosen-section rivals under the note\'s lumped P_k: (N3a), (N3b+), (N0) hold; only (N2) excludes')
def rival_form(m, s, want):
    """S on the SO+-fixed part F (hyperbolic pair on the first-order direction if want == (8,2), positive otherwise) plus
    eta^-1 on the (1/2,1/2) block; written in the module's basis via F and its complement."""
    F = info[m.name]['F']
    mvec = m.rho_star(np.eye(4), ZB) @ s                     # rho_1(1) s, lies in F
    c = F.T @ mvec
    S = np.eye(F.shape[1])
    if want == (8, 2):
        ch = c / np.linalg.norm(c)
        PF = F.T @ m.rho((P_REF, ZB)) @ F                     # P on F; the pair must stay in one parity sector
        par = ch @ PF @ ch
        assert abs(abs(par) - 1) < 1e-9, 'first-order direction of mixed parity'
        sector = nullspace(PF - par * np.eye(len(ch)))
        f = orth(list((sector - np.outer(ch, ch @ sector)).T))[:, 0]
        S = S - np.outer(ch, ch) - np.outer(f, f) + np.outer(ch, f) + np.outer(f, ch)
    Bm = F @ S @ F.T
    Bm[1:5, 1:5] += ETAI                                      # eta^-1 on the T* block of the J1 block (block 0)
    return Bm


ok6 = True
results6 = []
for m, want, sec in [(E1, (8, 2), None), (E2, (9, 1), None), (E4, (8, 2), None), (E5, (8, 2), None),
                     (E5, (9, 1), 'kernel')]:
    F = info[m.name]['F']
    if sec == 'kernel':                                   # a section in ker rho_1(1) with a nonzero J1-top component
        K = nullspace((m.rho_star(np.eye(4), ZB) @ F))
        s = F @ (K @ rng.normal(size=K.shape[1]))
    else:
        s = info[m.name]['s']
    B = rival_form(m, s, want)
    Fs = forms(m)
    A = np.array([b.ravel() for b in Fs]).T
    inv_ok = np.linalg.norm(A @ np.linalg.lstsq(A, B.ravel(), rcond=None)[0] - B.ravel()) < 1e-8 * np.linalg.norm(B)
    p, q, z = inertia(B)
    good, _ = passes_all(m, B, s, 'lumped')
    dP = max(plane(m, s, k, 'lumped').shape[1] for k in KS)
    lor = any(np.linalg.norm(m.rho((L, ZB)) - np.eye(m.n)) > 1e-6 for L in LOR)
    this = inv_ok and z == 0 and good and (p, q) == want == (10 - dP, dP) and lor
    ok6 &= this
    results6.append((m.name.split(' =')[0], want, sec, this))
    print(f'  {m.name.split(" =")[0]} at a {"special" if sec else "generic"} section: O(1,3)-invariant {inv_ok}, '
          f'signature {(p, q)}, dim P_k {dP}, passes (N3a)+(N3b+) at all k: {good}, Lorentz acts: {lor}')
report('B6', ok6, 'R2-type rivals: (8,2) on E1, E4, E5 and (9,1) on E2 and on E5 at a section in ker rho_1(1); '
                  'each is O(1,3)-invariant, nondegenerate, passes (N3a) and (N3b+), and satisfies (N0)')

# ---------------------------------------------------------------------------------------------------------------
print('\n== B7. Generic-section convention (B fixed, (N3) on an open dense set of sections)')
s1 = info[E1.name]['s']
B1f = rival_form(E1, s1, (8, 2))
F1s = info[E1.name]['F']
fail_near = 0
for _ in range(10):
    s_new = s1 + 0.05 * (F1s @ rng.normal(size=F1s.shape[1]))
    fail_near += not passes_all(E1, B1f, s_new, 'lumped')[0]
gen_ok = {}
for m, want in [(E4, (8, 2)), (E2, (9, 1))]:
    s0 = info[m.name]['s']
    B = rival_form(m, s0, want)
    F = info[m.name]['F']
    gen_ok[m.name.split(' =')[0]] = all(passes_all(m, B, F @ rng.normal(size=F.shape[1]), 'lumped')[0]
                                        for _ in range(10))
report('B7', fail_near == 10 and all(gen_ok.values()),
       f'E1\'s (8,2) form (the note\'s R2 example) fails (N3a)/(N3b+) at {fail_near}/10 nearby sections, so it is a '
       f'rival only at its chosen section; on E4 (8,2) and E2 (9,1) one fixed form passes at 10/10 random sections '
       f'{gen_ok}')

# ---------------------------------------------------------------------------------------------------------------
print('\n== B8. Every-nonzero-section convention: no rival survives (N3a) + (N3b+), with no use of (N2)')
ok8 = True
for m in [E1, E2, E4, E5]:
    F = info[m.name]['F']
    # sections with no gauge direction at any k: the common kernel, on F, of all first- and second-order symbols
    lin = ([m.rho_star(np.outer(e, k), ZB) @ F for k in KS for e in np.eye(4)]
           + [m.rho_star(np.zeros((4, 4)), kk(e, k)) @ F for k in KS for e in np.eye(4)])
    K = nullspace(np.vstack(lin))
    sprime = F @ K[:, 0] if K.shape[1] else None
    zero_planes = sprime is not None and all(plane(m, sprime, k, 'lumped').shape[1] == 0 for k in KS)
    # no positive definite invariant form: a vector null for every O(1,3)-invariant form (a null k in the T* block)
    v = np.zeros(m.n)
    v[1:5] = KS[0]                                              # the T* block's forms are c eta^-1, and k is null
    always_null = all(abs(v @ b @ v) < 1e-9 * max(1.0, np.max(np.abs(b))) for b in forms(m))
    ok8 &= zero_planes and always_null
    print(f'  {m.name.split(" =")[0]}: nonzero section with P_k = 0 at every k: {zero_planes}; a vector null for '
          f'every invariant form (so no definite form): {always_null}')
# E3: every nonzero section has P_k != 0, but (N3a) at all sections forces B = 0 on F, hence B degenerate
F3 = info[E3.name]['F']
fs3 = forms(E3)
rows = []
for _ in range(12):
    s = F3 @ rng.normal(size=F3.shape[1])
    for k in KS[:3]:
        P = plane(E3, s, k, 'lumped')
        for a in range(P.shape[1]):
            for b in range(a, P.shape[1]):
                rows.append([P[:, a] @ B @ P[:, b] for B in fs3])
ns = nullspace(np.array(rows))
L_all = [sum(c * B for c, B in zip(col, fs3)) for col in ns.T]
max_rank = max(np.linalg.matrix_rank(sum(rng.normal() * B for B in L_all), tol=1e-8) for _ in range(20)) if L_all else 0
vanish_F = all(np.linalg.norm(F3.T @ B @ F3) < 1e-8 for B in L_all)
min_dimP = min(max(plane(E3, F3 @ rng.normal(size=2), k, 'lumped').shape[1] for k in KS) for _ in range(10))
ok8 &= vanish_F and max_rank < 10 and min_dimP == 2
print(f'  E3: dim P_k = 2 at every sampled section (min {min_dimP}); forms passing (N3a) at all sections: '
      f'{len(L_all)}, all vanish on F: {vanish_F}, largest rank {max_rank} < 10')
report('B8', ok8, 'with (N3) imposed at every nonzero natural section, E1, E2, E4, E5 fail (N3b+) at a section with '
                  'P_k = 0 and E3 has no nondegenerate (N3a) form, whatever the signature: (N2) is again used only '
                  'for the rank')

# ---------------------------------------------------------------------------------------------------------------
print('\n== B9-B10. Other definitions of the gauge plane')
ok9 = True
for m, want in [(E1, (8, 2)), (E4, (8, 2))]:
    s = info[m.name]['s']
    B82 = rival_form(m, s, (8, 2))
    B91 = rival_form(m, s, (9, 1))                       # positive on F, eta^-1 on the T* block
    a82, msg82 = passes_all(m, B82, s, 'prin')
    a91, _ = passes_all(m, B91, s, 'prin')
    ok9 &= (not a82) and a91
    print(f'  {m.name.split(" =")[0]}, principal symbol: (8,2) form passes: {a82} ({msg82}); '
          f'(9,1) form passes: {a91}')
report('B9', ok9, 'principal symbol only: the (8,2) rivals fail (N3b+) (a negative direction is left in the quotient), '
                  'and (9,1) forms pass instead; Theorem 2\' is unaffected, but "everything below holds for it too" '
                  'does not hold for the bound 2 or for R2\'s (8,2)')
ok10 = True
for m in [E1, E4]:
    s = info[m.name]['s']
    a, msg = passes_all(m, rival_form(m, s, (8, 2)), s, 'wave')
    a91, msg91 = passes_all(m, rival_form(m, s, (9, 1)), s, 'wave')     # rho_1(1) s != 0 here, so (9,1) must fail
    ok10 &= (not a) and (not a91)
    print(f'  {m.name.split(" =")[0]}, plane waves at fixed k (hermitian): (8,2) form passes: {a} ({msg}); '
          f'(9,1) form passes: {a91} ({msg91}; rho_1(1) s != 0 is not null for a definite B_F)')
a2, _ = passes_all(E2, rival_form(E2, info[E2.name]['s'], (9, 1)), info[E2.name]['s'], 'wave')
aC = True
sC = info[C1.name]['s']
fC = forms(C1)
rowsC = []
for k in KS:
    P = plane(C1, sC, k, 'lumped')
    for i in range(P.shape[1]):
        for j in range(i, P.shape[1]):
            rowsC.append([P[:, i] @ B @ P[:, j] for B in fC])
nsC = nullspace(np.array(rowsC))
BC = sum(c * B for c, B in zip(nsC[:, 0], fC))
BC = BC if inertia(BC)[1] == 4 else -BC
for kind in ('lumped', 'prin', 'wave'):
    aC &= passes_all(C1, BC, sC, kind)[0]
ok10 &= a2 and aC and nsC.shape[1] == 1 and inertia(BC)[:2] == (6, 4)
print(f'  E2 (9,1) passes with plane waves: {a2}; Sym^2T*: one (N3a) form, signature {inertia(BC)[:2]}, '
      f'passes under all three definitions: {aC}')
report('B10', ok10, 'plane-wave gauge modes at fixed k (hermitian B): the (8,2) rivals fail, the (9,1) rival passes, '
                    'and Sym^2 gives (6,4) as before')
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" ({FAILS})" if FAILS else ''))
