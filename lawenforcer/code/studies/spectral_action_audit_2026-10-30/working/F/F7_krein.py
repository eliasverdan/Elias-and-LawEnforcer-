"""
Auditor F, check F7: the Krein (rho-adjoint) sector of the full-grading twist,
 D = -i gamma.d (x) 1 + Pi_+ (x) A + Pi_- (x) B,  Pi_pm = (1 pm gamma5)/2,  B = -A^dagger  (A not Hermitian).
Claims (RESULTS_2026-09-22_krein_sector.md; RA sec7 l.486-519):
 omega = 0 (no first-order term), V = -c2 tr(A^dag A) + c4 tr[(A^dag A)^2], kinetic +c4 tr(dA^dag dA),
 on the composite slice (alpha, eta, kappa) = (2,-8,8) c4; off-diagonal tr(A^dag A) = 2 z+ z-,
 tr[(A^dag A)^2] = 2 p2+ p2-.
Method: explicit 4 x 4 gammas (x) finite matrices; D(p)^dag D(p) for constant fields gives the p-linear term
(first-order coefficient) and the constant term E; plane-wave derivative term from E_d = i gamma^mu (Pi_+ dA + Pi_- dB).
Normalisation: V = (c2/4) tr E + (c4/2) tr E^2/2 reproduces c4 Tr D_F^4 - c2 Tr D_F^2 on the untwisted slice A = -B = D_F.
Controls: Hermitian slice B = +A (S-direction) has nonzero first-order term and negative kinetic sign.
"""
import numpy as np
rng = np.random.default_rng(21)
OUT = []
def rep(s): print(s); OUT.append(s)
s0 = np.eye(2); s1 = np.array([[0,1],[1,0]],complex); s2 = np.array([[0,-1j],[1j,0]]); s3 = np.diag([1.,-1]).astype(complex)
g = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s2, s0)]
g5 = g[0]@g[1]@g[2]@g[3]; g5 = g5 if np.linalg.norm(g5@g5-np.eye(4)) < 1e-12 else 1j*g5
Pp = (np.eye(4)+g5)/2; Pm = (np.eye(4)-g5)/2
n = 6
def rc(*s): return rng.normal(size=s) + 1j*rng.normal(size=s)
def ops(A, B):
    Dfin = np.kron(Pp, A) + np.kron(Pm, B)
    return Dfin
def first_order_coeff(A, B):
    # D(p) = gamma.p (x) 1 + Dfin ; D^dag D = p^2 + p_mu X_mu + C ; X_mu = gamma_mu Dfin + Dfin^dag gamma_mu
    Dfin = ops(A, B)
    X = [np.kron(g[m], np.eye(n)) @ Dfin + Dfin.conj().T @ np.kron(g[m], np.eye(n)) for m in range(4)]
    C = Dfin.conj().T @ Dfin
    return X, C
A = rc(n, n)
X, C = first_order_coeff(A, -A.conj().T)
rep(f"[{'PASS' if max(np.linalg.norm(x) for x in X) < 1e-12 else 'FAIL'}] Krein B = -A^dag: first-order (omega) term vanishes")
Xh, _ = first_order_coeff((A + A.conj().T)/2, (A + A.conj().T)/2)
rep(f"[{'PASS' if max(np.linalg.norm(x) for x in Xh) > 1e-3 else 'FAIL'}] control: Hermitian S slice (B = +A) has a nonzero first-order term")
# constant part: E = -C (no omega)
E = -C
c2, c4 = 0.37, 0.81
V = (c2/4)*np.trace(E).real + (c4/2)*0.5*np.trace(E@E).real
pred = -c2*np.trace(A.conj().T@A).real + c4*np.trace(np.linalg.matrix_power(A.conj().T@A, 2)).real
rep(f"[{'PASS' if abs(V-pred) < 1e-10*abs(pred) else 'FAIL'}] V = -c2 tr(A^dag A) + c4 tr[(A^dag A)^2]  ({V:.8f} vs {pred:.8f})")
# untwisted normalisation check: A = D_F = -B Hermitian -> D = gamma.p + gamma5 D_F
DF = rc(n, n); DF = DF + DF.conj().T
_, Cu = first_order_coeff(DF, -DF)
Vu = (c2/4)*np.trace(-Cu).real + (c4/2)*0.5*np.trace(Cu@Cu).real
rep(f"[{'PASS' if abs(Vu - (c4*np.trace(np.linalg.matrix_power(DF,4)).real - c2*np.trace(DF@DF).real)) < 1e-9 else 'FAIL'}] normalisation: untwisted slice gives c4 Tr D^4 - c2 Tr D^2")
# kinetic: E_d = i gamma^mu (Pi_+ dA_mu + Pi_- dB_mu); a4 piece tr(E_d^2)/2 times c4/2 (same normalisation)
dA = [rc(n, n) for _ in range(4)]
def kin(dAl, dBl):
    Ed = sum(1j*np.kron(g[m]@Pp, dAl[m]) + 1j*np.kron(g[m]@Pm, dBl[m]) for m in range(4))
    return (c4/2)*0.5*np.trace(Ed@Ed).real
Kk = kin(dA, [-x.conj().T for x in dA])
predk = c4*sum(np.trace(x.conj().T@x).real for x in dA)
rep(f"[{'PASS' if abs(Kk-predk) < 1e-9*abs(predk) else 'FAIL'}] Krein kinetic = +c4 tr(dA^dag dA) ({Kk:.6f} vs {predk:.6f}) -> positive")
dS = [rc(n, n) for _ in range(4)]; dS = [(x + x.conj().T)/2 for x in dS]
Ks = kin(dS, dS)
rep(f"[{'PASS' if Ks < 0 else 'FAIL'}] control: Hermitian S direction (dA = dB = dS) gives negative c4-weighted kinetic ({Ks:.4f}); omega pieces omitted here")
# mixed bilinear identities on the cone
def Mmix(X, Y):
    M = np.zeros((8,8), dtype=complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    M[2*I+a, 2*J+b] = X[J,a]*Y[I,b]
    return M
Xp, Xm = rc(4,2), rc(4,2)
M1 = Mmix(Xp, Xm)
zp, zm = np.trace(Xp.conj().T@Xp).real, np.trace(Xm.conj().T@Xm).real
p2p = np.trace(np.linalg.matrix_power(Xp.conj().T@Xp, 2)).real; p2m = np.trace(np.linalg.matrix_power(Xm.conj().T@Xm, 2)).real
t2 = np.trace(M1.conj().T@M1).real; t4 = np.trace(np.linalg.matrix_power(M1.conj().T@M1, 2)).real
rep(f"[{'PASS' if abs(t2 - zp*zm) < 1e-9*t2 and abs(t4 - p2p*p2m) < 1e-9*t4 else 'FAIL'}] mixed bilinear: tr(M^dag M) = z+ z-, tr[(M^dag M)^2] = p2+ p2- per slot (x2 for the two slots)")
# shape on the diagonal slice: A has the two slots H(X) and H(X)^dag -> 2 c4 (z^2-2d)^2
rows=[]; vals=[]
for _ in range(8):
    X = rc(4,2); H = Mmix(X, X)
    Afull = np.zeros((16,16), dtype=complex); Afull[:8,8:] = H; Afull[8:,:8] = H.conj().T
    s = np.linalg.svd(X, compute_uv=False); z = s[0]**2+s[1]**2; d = s[0]**2*s[1]**2
    rows.append([z**4, z**2*d, d**2]); vals.append(np.trace(np.linalg.matrix_power(Afull.conj().T@Afull, 2)).real)
cf, *_ = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)
rep(f"[{'PASS' if np.allclose(cf, [2,-8,8], atol=1e-8) else 'FAIL'}] Krein quartic on the diagonal slice: (alpha, eta, kappa)/c4 = {np.round(cf,8)}")
with open(__file__.replace('.py','_output.txt'), 'w') as fh:
    fh.write("\n".join(OUT) + "\n")
