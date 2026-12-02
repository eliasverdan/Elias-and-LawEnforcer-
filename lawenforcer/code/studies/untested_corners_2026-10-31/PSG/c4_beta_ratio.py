"""c4_beta_ratio.py -- Test PSG control C4 and the gauge form factors (31 Oct 2026).

C4: with explicit Euclidean gamma matrices and random non-abelian field strengths, the Gilkey a4 coefficient
tr(E^2/2 + Omega^2/12) of
   (D) a Dirac fermion (4 spinor components) in the fundamental: E = (1/2) g^mu g^nu F_munu, Omega = F;
   (V) the background-field Feynman-gauge vector operator on (mu, adjoint): E_(mu a),(nu c) = 2 ad(F_munu)_ac,
       Omega = 1_4 (x) ad F;
   (G) the Faddeev-Popov ghost (adjoint scalar): E = 0, Omega = ad F;
weighted by the common-regulator statistics of the induced action (Dirac +1/2 Tr f(D^2); real vector -1/2;
complex ghost +1), must give  [V + G] : [D] = -(11/3) C_A : +(4/3) T_F.
Then the momentum form factors used for health in PSG-3 (Barvinsky-Vilkovisky second-order heat kernel,
f_E(x) = f(x)/2, f_Omega(x) = -(f(x)-1)/(2x), f(x) = int_0^1 exp(-a x), a = xi(1-xi)):
   fermion:   2 f_E - 4 f_Omega = -4 f'(x)  -> RS pi_f(q) = 4 int a f(a q) dxi     (pi_f(0) = 2/3)
   vector-2 ghosts:  4 f_E - 2 f_Omega       -> pi_V(q) = int (3/2 + 2a) f(a q) dxi (pi_V(0) = 11/6)
checked as identities for the heat kernel and evaluated for the three PSG cutoffs.
Run:  python c4_beta_ratio.py   (writes c4_output.txt)
"""
import numpy as np, io, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import psg_common as pc

buf = io.StringIO()
def say(s=''):
    print(s); buf.write(s + '\n')

rng = np.random.default_rng(31104)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2)
gam = [np.kron(s1, s) for s in (s1, s2, s3)] + [np.kron(s2, I2)]
assert all(np.allclose(gam[m] @ gam[n] + gam[n] @ gam[m], 2 * (m == n) * np.eye(4)) for m in range(4) for n in range(4))

def adjoint(gens):
    n = len(gens)
    def ad(X):
        return np.array([[2 * np.trace(pc.dag(gens[c]) @ (X @ gens[b] - gens[b] @ X)) for b in range(n)] for c in range(n)])
    return ad

def a4_F2(gens):
    """returns (Dirac, vector, ghost) a4 F^2 coefficients per sum_{mu nu a} (F^a_munu)^2, and C_A, T_F."""
    n = len(gens); ad = adjoint(gens)
    Fa = rng.normal(size=(4, 4, n)); Fa = Fa - Fa.transpose(1, 0, 2)
    F2 = np.sum(Fa ** 2)
    Ff = [[sum(Fa[m, v, a] * gens[a] for a in range(n)) for v in range(4)] for m in range(4)]
    Fad = [[ad(Ff[m][v]) for v in range(4)] for m in range(4)]
    dimR = gens[0].shape[0]
    # Dirac
    E = 0.5 * sum(np.kron(gam[m] @ gam[v], Ff[m][v]) for m in range(4) for v in range(4))
    Om2 = sum(np.kron(np.eye(4), Ff[m][v] @ Ff[m][v]) for m in range(4) for v in range(4))
    aD = np.real(0.5 * np.trace(E @ E) + np.trace(Om2) / 12) / F2
    # vector: space (mu, a)
    Ev = np.zeros((4 * n, 4 * n), complex)
    for m in range(4):
        for v in range(4):
            Ev[m * n:(m + 1) * n, v * n:(v + 1) * n] = 2 * Fad[m][v]
    Om2v = sum(np.kron(np.eye(4), Fad[m][v] @ Fad[m][v]) for m in range(4) for v in range(4))
    aV = np.real(0.5 * np.trace(Ev @ Ev) + np.trace(Om2v) / 12) / F2
    aG = np.real(sum(np.trace(Fad[m][v] @ Fad[m][v]) for m in range(4) for v in range(4)) / 12) / F2
    CA = -np.real(np.trace(ad(gens[0]) @ ad(gens[0])))
    TF = np.real(np.trace(pc.dag(gens[0]) @ gens[0]))
    return aD, aV, aG, CA, TF

say('C4  induced F^2 coefficients from a4, common regulator, statistics weights (Dirac +1/2, vector -1/2, ghost +1)')
ok4 = True
for nm, gens in (('SU(2)', pc.SU2), ('SU(3)', pc.sun_std(3)), ('SU(4)', pc.SU4)):
    aD, aV, aG, CA, TF = a4_F2(gens)
    ferm = 0.5 * aD
    vec = -0.5 * aV + 1.0 * aG
    ratio = vec / ferm
    target = (-(11 / 3) * CA) / ((4 / 3) * TF)
    ok4 &= abs(ratio - target) < 1e-9
    say(f'    {nm}: a4(D) = {aD:.6f} [(2/3) T_F = {2*TF/3:.6f}], a4(V) = {aV:.6f} [(5/3) C_A = {5*CA/3:.6f}], '
        f'a4(gh) = {aG:.6f} [-(1/12) C_A = {-CA/12:.6f}]')
    say(f'           Dirac {ferm:+.6f}, vector+ghosts {vec:+.6f}; ratio {ratio:+.6f} vs -(11/3)C_A/((4/3)T_F) = {target:+.6f}')
say(f'    -> {"PASS" if ok4 else "FAIL"}')
say('    The vector sector\'s own trace S_V = Tr f(P_V) - 2 Tr f(P_gh) has F^2 coefficient +(11/6) C_A (a positive trace);')
say('    with the statistics weight w_stat = -1/2 it gives -(11/12) C_A, the antiscreening of asymptotic freedom.')

say('Form factors (identities, heat kernel)')
xs = np.array([1e-3, 0.1, 0.5, 1.0, 3.0, 10.0])
xi = np.linspace(0, 1, 20001); a = xi * (1 - xi)
fBV = lambda x: np.trapezoid(np.exp(-a * x), xi)
dfBV = lambda x: -np.trapezoid(a * np.exp(-a * x), xi)
dev1 = max(abs(fBV(x) + 2 * (fBV(x) - 1) / x + 4 * dfBV(x)) for x in xs)
dev2 = max(abs(-(fBV(x) - 1) / (2 * x) - 0.25 * np.trapezoid((1 - 2 * xi) ** 2 * np.exp(-a * x), xi)) for x in xs)
dev3 = max(abs((4 * fBV(x) / 2 + (fBV(x) - 1) / x) - np.trapezoid((1.5 + 2 * a) * np.exp(-a * x), xi)) for x in xs)
say(f'    fermion 2f_E - 4f_Omega = -4 f\': {dev1:.1e};  f_Omega = (1/4) int (1-2xi)^2 e^(-a x): {dev2:.1e};  '
    f'vector 4f_E - 2f_Omega = int (3/2+2a) e^(-a x): {dev3:.1e}')
say('    pi_f(0), pi_V(0) and the health ratio r(q) = pi_f(q)/pi_V(q) for the PSG cutoffs:')
for cut in ('exp', 'cubic', 'step'):
    f = pc.CUTOFFS[cut]['f']
    qs = [0.0, 4e-6, 1.2e-3, 0.04, 1.2]
    rr = [pc.pi_f(f, q) / pc.pi_V(f, q) for q in qs]
    say(f'    {cut:5s}: pi_f(0) = {pc.pi_f(f, 0):.6f}, pi_V(0) = {pc.pi_V(f, 0):.6f}; r(q) at q = {qs}: '
        f'{[round(float(v), 6) for v in rr]}')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'c4_output.txt'), 'w').write(buf.getvalue())
