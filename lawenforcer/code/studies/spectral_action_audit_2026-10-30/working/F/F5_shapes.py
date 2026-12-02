"""
Auditor F, check F5: shapes of quartic invariants restricted to the composite cone H(X)_{Ia,Jb} = X_{Ja} X_{Ib}
(RS prop:shapes l.1835-1870; RA sec7 l.499-511; SYNTHESIS sec 2.2).
On X with singular values x, y: z = x^2 + y^2, d = x^2 y^2.  Fit each invariant to alpha z^4 + eta z^2 d + kappa d^2
on random X (not only the record's two-parameter family), with controls.
"""
import numpy as np
rng = np.random.default_rng(9)
OUT = []
def rep(s): print(s); OUT.append(s)
def H_of_X(X):
    H = np.zeros((8,8), dtype=complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2*I+a, 2*J+b] = X[J,a]*X[I,b]
    return H
def ptrace(Mt, keep):
    # Mt on C^4 (colour) x C^2 (weak); keep = 'c' or 'w'
    R = Mt.reshape(4,2,4,2)
    return np.einsum('iaja->ij', R) if keep == 'c' else np.einsum('iaib->ab', R)
invs = {
  "single tr[(H^dag H)^2]": lambda H: np.trace((H.conj().T@H)@(H.conj().T@H)).real,
  "double (tr H^dag H)^2": lambda H: np.trace(H.conj().T@H).real**2,
  "weak partial tr_c[(tr_w H^dag H)^2]": lambda H: np.trace(ptrace(H.conj().T@H,'c')@ptrace(H.conj().T@H,'c')).real,
  "colour partial tr_w[(tr_c H^dag H)^2]": lambda H: np.trace(ptrace(H.conj().T@H,'w')@ptrace(H.conj().T@H,'w')).real,
  "control |tr(H H)|^2 (not a cone shape?)": lambda H: abs(np.trace(H@H))**2,
}
Xs = [rng.normal(size=(4,2)) + 1j*rng.normal(size=(4,2)) for _ in range(12)]
rows = []
for X in Xs:
    s = np.linalg.svd(X, compute_uv=False); x2, y2 = s**2
    z = x2 + y2; d = x2*y2; rows.append([z**4, z**2*d, d**2])
A = np.array(rows)
res = {}
for name, fn in invs.items():
    v = np.array([fn(H_of_X(X)) for X in Xs])
    c, *_ = np.linalg.lstsq(A, v, rcond=None)
    r = np.max(np.abs(A@c - v))/np.max(np.abs(v))
    res[name] = (c, r)
    rep(f"{name:42s}: (alpha, eta, kappa) = {np.round(c, 6)}   rel. fit residual {r:.1e}")
ok = (np.allclose(res["single tr[(H^dag H)^2]"][0], [1,-4,4], atol=1e-8) and np.allclose(res["double (tr H^dag H)^2"][0], [1,0,0], atol=1e-8)
      and np.allclose(res["weak partial tr_c[(tr_w H^dag H)^2]"][0], [1,-2,0], atol=1e-8) and np.allclose(res["colour partial tr_w[(tr_c H^dag H)^2]"][0], [1,-2,0], atol=1e-8))
rep(f"[{'PASS' if ok else 'FAIL'}] shapes (1,-4,4), (1,0,0), (1,-2,0), (1,-2,0) on random cone points")
# fixed-norm criterion: rank one (d=0) among the minima at fixed z iff eta >= 0 and eta + kappa/4 >= 0
def rank1_min(al, et, ka, n=401):
    z = 1.0; ds = np.linspace(0, 0.25, n)
    q = al*z**4 + et*z**2*ds + ka*ds**2
    return np.all(q >= q[0] - 1e-14), np.all(q[1:] > q[0] + 1e-14)
crit_ok = True
for _ in range(2000):
    al, et, ka = rng.normal(size=3)
    weak, strict = rank1_min(al, et, ka)
    crit_ok &= (weak == (et >= 0 and et + ka/4 >= 0))
rep(f"[{'PASS' if crit_ok else 'FAIL'}] criterion 'rank one among fixed-norm minima iff eta >= 0 and eta + kappa/4 >= 0' (2000 random quartics)")
# Li's regime: -c1 single + c2 double
c1, c2 = 0.7, 1.3
al, et, ka = c2 - c1, 4*c1, -4*c1
rep(f"Li regime c1={c1}, c2={c2}: (alpha, eta, kappa) = ({al:.2f}, {et:.2f}, {ka:.2f}); rank-one strict min: {rank1_min(al,et,ka)[1]}")
# control: single trace has rank one as the fixed-norm MAXIMUM
z=1.0; ds=np.linspace(0,0.25,11); q=(z**2-2*ds)**2
rep(f"[{'PASS' if np.argmax(q)==0 and np.argmin(q)==len(ds)-1 else 'FAIL'}] single trace: max at d = 0 (rank one), min at d = z^2/4 (spread)")
# nonnegative combinations p*(1,-4,4) + q*(1,0,0): never a strict fixed-norm min at rank one
anyc = False
for p in np.linspace(0, 2, 21):
    for qq in np.linspace(0, 2, 21):
        if p == 0 and qq == 0: continue
        anyc |= rank1_min(p+qq, -4*p, 4*p)[1]
rep(f"[{'PASS' if not anyc else 'FAIL'}] no nonnegative combination of single and double trace has a strict rank-one fixed-norm minimum")
with open(__file__.replace('.py','_output.txt'), 'w') as fh:
    fh.write("\n".join(OUT) + "\n")
