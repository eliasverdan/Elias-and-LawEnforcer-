"""
Gate 378 -- independent verification of prop:gauge-signature and
prop:coset-killing-norms (ledger items C6 and C4).

Both were already repaired in the monolith:
  * prop:gauge-signature's table now reads (2,2)->(5,5) and (0,4)->(9,1), with
    the quadratic-in-g^{-1} argument for the latter.
  * prop:coset-killing-norms now derives the A_0i norm as -8 (it was 0), computes
    the trace-mode norm, and totals (6,4).

This gate checks both numerically, and found one residual defect in the second:
the table mixed two normalisations across its rows.  That is now fixed.

  W1  DeWitt Gram spectrum for all four base signatures
  W2  the four Killing norms and their signs
  W3  the diagonal-sector Gram and its eigenvalues (the residual defect)
  W4  the (6,4) total over an explicit 10-generator basis
"""
import numpy as np

checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

LAM = -0.5
def E(m, n):
    M = np.zeros((4, 4)); M[m, n] = 1.0; return M

print("="*78)
print("Gate 378: DeWitt signature table and coset Killing norms")
print("="*78)

# ---------------- W1: the signature table, all four base signatures ---------
def gram_spectrum(sig, lam=LAM):
    g = np.diag(sig).astype(float); gi = np.linalg.inv(g)
    B = []
    for m in range(4):
        for n in range(m, 4):
            M = np.zeros((4, 4))
            if m == n: M[m, m] = 1.0
            else: M[m, n] = M[n, m] = 1.0
            B.append(M)
    G = np.array([[np.trace(gi@h@gi@k) + lam*np.trace(gi@h)*np.trace(gi@k)
                   for k in B] for h in B])
    ev = np.linalg.eigvalsh(G)
    return int((ev > 1e-9).sum()), int((ev < -1e-9).sum())

print("\n--- W1: DeWitt Gram spectrum, lambda = -1/2 ---")
CLAIM = {"(1,3) Lorentzian": ([1, -1, -1, -1], (6, 4)),
         "(4,0) Euclidean":  ([1, 1, 1, 1],    (9, 1)),
         "(2,2) split":      ([1, 1, -1, -1],  (5, 5)),
         "(0,4)":            ([-1, -1, -1, -1], (9, 1))}
ok1 = True
for name, (sig, want) in CLAIM.items():
    got = gram_spectrum(sig)
    ok1 &= got == want
    print(f"    {name:18s} -> {got}   table says {want}   {'ok' if got == want else 'MISMATCH'}")
check("W1 all four rows of prop:gauge-signature reproduce by direct "
      "diagonalisation of the 10x10 Gram matrix", ok1)

# ---------------------- W2: the coset Killing norms -------------------------
eta = np.diag([1.0, -1, -1, -1]); ei = np.linalg.inv(eta)
def xi(X): return X.T@eta + eta@X
def G(a, b): return np.trace(ei@a@ei@b) + LAM*np.trace(ei@a)*np.trace(ei@b)

print("\n--- W2: coset Killing norms ---")
S = xi(E(1, 2)+E(2, 1)); nS = G(S, S)
A = xi(E(0, 1)-E(1, 0)); nA = G(A, A)
Dm = xi(E(1, 1)); nD = G(Dm, Dm)
print(f"    S_ij = E_ij + E_ji   (symmetric spatial)   {nS:+8.3f}   table +8")
print(f"    A_0i = E_0i - E_i0   (antisym temporal)    {nA:+8.3f}   table -8")
print(f"    individual D_mu = E_mu,mu                  {nD:+8.3f}   (proof's +2)")
check("W2 the off-diagonal Killing norms are exactly +8 and -8, and the "
      "individual diagonal generator is +2, as the proof derives",
      abs(nS-8) < 1e-9 and abs(nA+8) < 1e-9 and abs(nD-2) < 1e-9)

# ------------- W3: the diagonal sector -- the residual defect ---------------
print("\n--- W3: the diagonal sector Gram (where the table was inconsistent) ---")
D = [xi(E(m, m)) for m in range(4)]
Gd = np.array([[G(a, b) for b in D] for a in D])
print("    Gram in the D_mu basis (= 4 I - 2 J):")
for r in Gd: print("     ", np.array2string(r, precision=1, suppress_small=True))
ev = np.linalg.eigvalsh(Gd)
print(f"    eigenvalues {np.array2string(ev, precision=3)}  -> signature "
      f"({int((ev>1e-9).sum())},{int((ev<-1e-9).sum())})")
print("    The D_mu are NOT mutually G-orthogonal, so the individual norm +2 is")
print("    not the norm of a traceless-diagonal direction.  The eigenvalues are")
print("    +4 (x3) and -4 (x1).  The table previously quoted +2 and -2, mixing")
print("    conventions against the raw +8/-8 of the off-diagonal rows; corrected.")
check("W3 the diagonal sector has Gram 4I-2J with eigenvalues (+4,+4,+4,-4), "
      "signature (3,1) -- the table's +2/-2 were a different normalisation and "
      "are now +4/-4",
      abs(ev[0]+4) < 1e-9 and abs(ev[-1]-4) < 1e-9
      and int((ev > 1e-9).sum()) == 3 and int((ev < -1e-9).sum()) == 1)

# --------------------- W4: the (6,4) total, explicit basis -----------------
print("\n--- W4: the (6,4) total over an explicit 10-generator basis ---")
gens = [E(i, j)+E(j, i) for i, j in ((1, 2), (1, 3), (2, 3))]
gens += [E(1, 1)-E(2, 2), E(2, 2)-E(3, 3), E(1, 1)+E(2, 2)+E(3, 3)-3*E(0, 0)]
gens += [np.eye(4)]
gens += [E(0, i)-E(i, 0) for i in (1, 2, 3)]
vals = [G(xi(X), xi(X)) for X in gens]
npos = sum(1 for v in vals if v > 1e-9); nneg = sum(1 for v in vals if v < -1e-9)
print(f"    norms: {[round(float(v), 1) for v in vals]}")
print(f"    positive {npos}, negative {nneg}  -> ({npos},{nneg})   proposition says (6,4)")
check("W4 the coset signature is (6,4), as prop:coset-killing-norms states",
      (npos, nneg) == (6, 4))

print("\n"+"="*78); print(f"Gate 378: {sum(checks)}/{len(checks)}"); print("="*78)
raise SystemExit(0 if all(checks) else 1)
