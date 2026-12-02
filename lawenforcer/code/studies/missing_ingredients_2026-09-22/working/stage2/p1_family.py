"""P1 stage 2, part 2: family-graded traces. Imports the helper definitions from p1_graded.py (same folder)."""
import sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from p1_graded import *
nf = 3
G4f = [finitegen(a, Z2, Z2, nf) for a in sun(4)]
GLf = [finitegen(Z4, a, Z2, nf) for a in sun(2)]
GRf = [finitegen(Z4, Z2, a, nf) for a in sun(2)]
# covariance check with families
phi0 = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)); H0 = composite(rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)))
K = np.diag([0.9, 1.0, 1.25]).astype(complex); Y = np.diag([0.3, 0.6, 1.1]).astype(complex)
c, l, r = sun(4)[3]*0.7 + sun(4)[10]*0.2, sun(2)[1], sun(2)[2]*0.4
dphi, dH = variation(phi0, H0, c, l, r); g = finitegen(c, l, r, nf)
print("CHECK family covariance:", np.allclose(DE(dphi, dH, K, Y), g @ DE(phi0, H0, K, Y) - DE(phi0, H0, K, Y) @ g))
print("CHECK nf=3 with K=Y=1 reduces to 3 x one-family traces:",
      np.isclose(np.trace(np.linalg.matrix_power(DE(phi0, H0, np.eye(3), np.eye(3)), 4)), 3*np.trace(np.linalg.matrix_power(DE(phi0, H0), 4))))
def quantities(Wf, K, Y):
    eps = np.kron(np.eye(32), Wf)
    sol, res = fit_shape(lambda x, y: np.trace(eps @ np.linalg.matrix_power(DE(np.zeros((2, 2)), composite(cone_X(x, y)), K, Y*0), 4)).real)
    gk = [(-sum(np.trace(eps @ t @ t) for t in G)/len(G)).real for G in (G4f, GLf, GRf)]
    Hdir = np.zeros((8, 8), complex); Hdir[6, 6] = 1
    kM = np.trace(eps @ DE(np.zeros((2, 2)), Hdir, K, 0*Y) @ DE(np.zeros((2, 2)), Hdir, K, 0*Y)).real
    phid = np.zeros((2, 2), complex); phid[0, 0] = 1
    kH = np.trace(eps @ DE(phid, 0*Hdir, K, Y) @ DE(phid, 0*Hdir, K, Y)).real
    hq = np.trace(eps @ np.linalg.matrix_power(DE(phid, 0*Hdir, K, Y), 4)).real
    m2M = np.trace(eps @ DE(np.zeros((2, 2)), Hdir, K, 0*Y) @ DE(np.zeros((2, 2)), Hdir, K, 0*Y)).real
    return sol, res, gk, kM, kH, hq
print("\nFamily weight Wf, Majorana Yukawa K=diag(r), Dirac Y=diag(y):")
cases = [("eps=1, r=(1,1,1)", np.eye(3), np.diag([1, 1, 1.0]), np.diag([0.3, 0.6, 1.1])),
         ("eps=(+,+,-), r=(1,1,1.3)", np.diag([1, 1, -1.0]), np.diag([1, 1, 1.3]), np.diag([0.3, 0.6, 1.1])),
         ("eps=(+,+,-), r=(1,1,1.1)", np.diag([1, 1, -1.0]), np.diag([1, 1, 1.1]), np.diag([0.3, 0.6, 1.1])),
         ("eps=(+,+,-), r=(0.01,0.1,1) hierarchical", np.diag([1, 1, -1.0]), np.diag([0.01, 0.1, 1.0]), np.diag([0.3, 0.6, 1.1])),
         ("eps=(+,+,-), r=(1,1,1.3), top in fam 1", np.diag([1, 1, -1.0]), np.diag([1, 1, 1.3]), np.diag([1.1, 0.6, 0.3]))]
for name, Wf, Kc, Yc in cases:
    sol, res, gk, kM, kH, hq = quantities(Wf.astype(complex), Kc.astype(complex), Yc.astype(complex))
    r = np.diag(Kc).real; e = np.diag(Wf).real; yv = np.diag(Yc).real
    print(f"  {name}:")
    print(f"     Majorana quartic (alpha,eta,kappa) = ({sol[0]:.4f},{sol[1]:.4f},{sol[2]:.4f}) eta/alpha={sol[1]/sol[0]:.4f} resid {res:.1e};"
          f" predicted alpha = 2*sum eps r^4 = {2*np.sum(e*r**4):.4f}")
    print(f"     gauge kinetic su4/L/R = {np.round(gk,3)} (pred. prop. to sum eps = {e.sum():.0f}); Majorana kinetic {kM:.4f} (pred 2 sum eps r^2 = {2*np.sum(e*r**2):.4f});"
          f" bidoublet kinetic {kH:.4f}; Higgs quartic {hq:.4f} (pred prop. sum eps y^4 = {np.sum(e*yv**4):.4f})")
# window for (+,+,-), r=(1,1,r3): sum eps r^2 > 0 and sum eps r^4 < 0
print("\nwindow for eps=(+,+,-), r=(1,1,r3): Majorana kinetic > 0 needs r3 < sqrt2 = %.4f; Li sign needs r3 > 2^(1/4) = %.4f" % (2**0.5, 2**0.25))

# ---- exact (untruncated) flat-space functional along rays on the cone ----
# per eigenvalue m^2 of D_F^2, flat-space functional density prop. to G(m^2/L^2), G(s) = 1/2 int_s^inf (u-s) f(u) du
from scipy.integrate import quad
fcuts = {"heat f=e^-u": lambda u: np.exp(-u),
         "smooth step f=1/(1+e^{10(u-1)})": lambda u: 1/(1+np.exp(10*(u-1)))}
def Gfun(f):
    return lambda s: 0.5*quad(lambda u: (u-s)*f(u), s, s+60, limit=200)[0]
print("\nExact flat functional V = sum_fam eps_f sum_k G(r_f^2 sigma_k), sigma = spec(H^dag H) = (x^4, x^2y^2, x^2y^2, y^4), eps=(+,+,-), r=(1,1,1.3):")
e = np.array([1, 1, -1.0]); rr = np.array([1, 1, 1.3])
for nm, f in fcuts.items():
    G = Gfun(f)
    def V(x, y):
        sig = [x**4, x*x*y*y, x*x*y*y, y**4]
        return sum(e[i]*G(rr[i]**2*sgm) for i in range(3) for sgm in sig)
    # scan along rays at fixed shape: rank one (y=0) and max spread (x=y)
    for shape, (cx, cy) in {"rank one": (1, 0), "spread x=y": (2**-0.5, 2**-0.5)}.items():
        vals = [(t, V(t*cx, t*cy)) for t in np.linspace(0, 3.0, 31)]
        vv = np.array([v for _, v in vals]); diffs = np.diff(vv)
        print(f"   {nm:34s} {shape:11s}: V(0)={vv[0]:.4f} V(3)={vv[-1]:.4f} monotone decreasing: {bool(np.all(diffs < 1e-12))}; min at t={vals[int(np.argmin(vv))][0]:.2f}")
